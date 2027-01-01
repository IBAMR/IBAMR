// ---------------------------------------------------------------------
//
// Copyright (c) 2027 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

// After initialization, the program prints the angular velocity W that GeneralizedIBMethod interpolates to each point
// of one structure on the coarsest level. For the velocity of a rigid rotation, W equals its angular velocity. The
// program then prints (N, W) and (f, u) for the fluid velocity u with homogeneous boundary conditions, the angular
// velocity W interpolated from it, and the force f spread from a torque N of each point with no force F. The two are
// equal if spreading the torque is the adjoint of interpolating the angular velocity.

#include <ibamr/GeneralizedIBMethod.h>
#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IBRedundantInitializer.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>
#include <ibamr/StaggeredStokesPhysicalBoundaryHelper.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_CHKERRQ.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/LData.h>
#include <ibtk/LDataManager.h>
#include <ibtk/LMesh.h>
#include <ibtk/LNode.h>
#include <ibtk/RobinPhysBdryPatchStrategy.h>
#include <ibtk/muParserCartGridFunction.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <petscvec.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <LoadBalancer.h>
#include <RefineAlgorithm.h>
#include <RefineSchedule.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <iomanip>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include <ibamr/app_namespaces.h>

namespace
{
std::vector<IBTK::Point> positions;

void
generate_structure(const unsigned int& /*struct_num*/,
                   const int& /*ln*/,
                   int& num_vertices,
                   std::vector<IBTK::Point>& vertex_posn,
                   void* /*ctx*/)
{
    num_vertices = static_cast<int>(positions.size());
    vertex_posn = positions;
}

void
generate_directors(const unsigned int& /*struct_num*/,
                   const int& /*ln*/,
                   std::vector<std::vector<double>>& director_spec,
                   std::multimap<int, IBRedundantInitializer::Edge>& /*rod_edge_map*/,
                   std::map<IBRedundantInitializer::Edge,
                            IBRedundantInitializer::RodSpec,
                            IBRedundantInitializer::EdgeComp>& /*rod_spec*/,
                   void* /*ctx*/)
{
    director_spec.assign(positions.size(), { 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 });
}

// GeneralizedIBMethod creates the torque of a time step without a name in the Lagrangian data manager, so the test sets
// it through this class.
class TorqueTestIBMethod : public GeneralizedIBMethod
{
public:
    using GeneralizedIBMethod::GeneralizedIBMethod;

    // Set the torque of each point on level ln at the current time to N.
    void setCurrentTorque(const int ln, const IBTK::Vector& N)
    {
        boost::multi_array_ref<double, 2>& N_data = *d_N_current_data[ln]->getLocalFormVecArray();
        for (unsigned int k = 0; k < d_N_current_data[ln]->getLocalNodeCount(); ++k)
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                N_data[k][d] = N[d];
            }
        }
        d_N_current_data[ln]->restoreArrays();
        d_N_current_needs_ghost_fill = true;
    }
};

// Return the inner product (f, u) of side-centered data on a level: the sum over the faces, each counted once, weighted
// by the cell volume, or by half of it at the faces on a physical boundary, whose momentum equation has half the
// control volume of a cell.
double
compute_eulerian_inner_product(Pointer<PatchLevel<NDIM>> level, const int f_idx, const int u_idx)
{
    double f_dot_u = 0.0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const Box<NDIM>& patch_box = patch->getBox();
        Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
        const double* const dx = pgeom->getDx();
        const double cell_volume = dx[0] * dx[1] * dx[2];
        Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_idx);
        Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_idx);
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch_box, axis)); b; b++)
            {
                // A face on a patch boundary is shared with another patch or lies on a physical boundary.
                const bool on_patch_boundary =
                    b()(axis) == patch_box.lower(axis) || b()(axis) == patch_box.upper(axis) + 1;
                const double weight = on_patch_boundary ? 0.5 * cell_volume : cell_volume;
                f_dot_u += weight * f_data->getArrayData(axis)(b(), 0) * u_data->getArrayData(axis)(b(), 0);
            }
        }
    }
    return IBTK_MPI::sumReduction(f_dot_u);
}
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    // Suppress the warning caused by running without Silo.
    SAMRAI::tbox::Logger::getInstance()->setWarning(false);

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "IB.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        Pointer<INSHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<TorqueTestIBMethod> ib_method_ops =
            new TorqueTestIBMethod("GeneralizedIBMethod", app_initializer->getComponentDatabase("GeneralizedIBMethod"));
        Pointer<IBHierarchyIntegrator> time_integrator =
            new IBExplicitHierarchyIntegrator("IBHierarchyIntegrator",
                                              app_initializer->getComponentDatabase("IBHierarchyIntegrator"),
                                              ib_method_ops,
                                              navier_stokes_integrator);
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<StandardTagAndInitialize<NDIM>> error_detector =
            new StandardTagAndInitialize<NDIM>("StandardTagAndInitialize",
                                               time_integrator,
                                               app_initializer->getComponentDatabase("StandardTagAndInitialize"));
        Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
        Pointer<LoadBalancer<NDIM>> load_balancer =
            new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
        Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
            new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                        app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                        error_detector,
                                        box_generator,
                                        load_balancer);

        Pointer<CartGridFunction> u_init = new muParserCartGridFunction(
            "u_init", app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry);
        navier_stokes_integrator->registerVelocityInitialConditions(u_init);
        std::vector<std::unique_ptr<RobinBcCoefStrategy<NDIM>>> u_bc_coefs;
        std::vector<RobinBcCoefStrategy<NDIM>*> u_bc_coef_ptrs;
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            const std::string bc_coefs_name = "VelocityBcCoefs_" + std::to_string(d);
            u_bc_coefs.emplace_back(std::make_unique<muParserRobinBcCoefs>(
                bc_coefs_name, app_initializer->getComponentDatabase(bc_coefs_name), grid_geometry));
            u_bc_coef_ptrs.push_back(u_bc_coefs.back().get());
        }
        navier_stokes_integrator->registerPhysicalBoundaryConditions(u_bc_coef_ptrs);

        Pointer<Database> test_db = input_db->getDatabase("test");
        const SAMRAI::tbox::Array<double> test_positions = test_db->getDoubleArray("positions");
        TBOX_ASSERT(test_positions.size() % NDIM == 0);
        for (int k = 0; k < test_positions.size(); k += NDIM)
        {
            positions.emplace_back(test_positions[k], test_positions[k + 1], test_positions[k + 2]);
        }
        Pointer<IBRedundantInitializer> ib_initializer = new IBRedundantInitializer(
            "IBRedundantInitializer", app_initializer->getComponentDatabase("IBRedundantInitializer"));
        ib_initializer->setStructureNamesOnLevel(0, { "structure 0" });
        ib_initializer->registerInitStructureFunction(generate_structure);
        ib_initializer->registerInitDirectorAndRodFunction(generate_directors);
        ib_method_ops->registerLInitStrategy(ib_initializer);

        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);

        const int ln = 0;
        LDataManager* l_data_manager = ib_method_ops->getLDataManager();
        Pointer<LData> W_data = l_data_manager->getLData("W", ln);

        // Collect W by Lagrangian index, so that the output does not depend on which process holds which point.
        std::vector<double> W_all(NDIM * positions.size(), 0.0);
        const boost::multi_array_ref<double, 2>& W_local = *W_data->getLocalFormVecArray();
        for (const LNode* const node : l_data_manager->getLMesh(ln)->getLocalNodes())
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                W_all[NDIM * node->getLagrangianIndex() + d] = W_local[node->getLocalPETScIndex()][d];
            }
        }
        W_data->restoreArrays();
        IBTK_MPI::sumReduction(W_all.data(), static_cast<int>(W_all.size()));
        plog << std::setprecision(12);
        for (std::size_t k = 0; k < positions.size(); ++k)
        {
            plog << "W = " << W_all[NDIM * k] << " " << W_all[NDIM * k + 1] << " " << W_all[NDIM * k + 2] << "\n";
        }

        // Regrid, as between time steps, to set up the Lagrangian indices in ghost cells. Preprocessing sets up the
        // Lagrangian data of the time step.
        time_integrator->regridHierarchy();
        const double time = time_integrator->getIntegratorTime();
        time_integrator->preprocessIntegrateHierarchy(time, time + time_integrator->getMaximumTimeStepSize(), 1);

        // Copy the fluid velocity, with homogeneous boundary conditions, into data with the ghost cell width of the IB
        // velocity, which is one cell wider with a TRACTION condition with b != 0.
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        const Pointer<hier::Variable<NDIM>> u_var = navier_stokes_integrator->getVelocityVariable();
        const bool wide_u_ghosts = navier_stokes_integrator->usesTractionGhostCellWidth(*grid_geometry);
        const IntVector<NDIM> u_ghosts =
            ib_method_ops->getMinimumGhostCellWidth() + IntVector<NDIM>(wide_u_ghosts ? 1 : 0);
        const int u_idx =
            var_db->registerVariableAndContext(u_var, var_db->getContext("generalized_ib_angular_velocity"), u_ghosts);
        const int f_idx = var_db->registerClonedPatchDataIndex(u_var, u_idx);
        const int u_current_idx =
            var_db->mapVariableAndContextToIndex(u_var, navier_stokes_integrator->getCurrentContext());
        level->allocatePatchData(u_idx, time);
        level->allocatePatchData(f_idx, time);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            patch->getPatchData(u_idx)->copy(*patch->getPatchData(u_current_idx));
            Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_idx);
            f_data->fillAll(0.0);
        }
        StaggeredStokesPhysicalBoundaryHelper bc_helper;
        bc_helper.cacheBcCoefData(u_bc_coef_ptrs, time, patch_hierarchy);
        bc_helper.enforceNormalVelocityBoundaryConditions(
            u_idx, IBTK::invalid_index, u_bc_coef_ptrs, time, /*homogeneous_bc*/ true, ln, ln);
        RobinPhysBdryPatchStrategy* bdry_op = time_integrator->getVelocityPhysBdryOp();
        bdry_op->setPatchDataIndex(u_idx);
        bdry_op->setHomogeneousBc(true);
        Pointer<RefineAlgorithm<NDIM>> ghost_fill_alg = new RefineAlgorithm<NDIM>();
        ghost_fill_alg->registerRefine(u_idx, u_idx, u_idx, nullptr);
        const std::vector<Pointer<RefineSchedule<NDIM>>> ghost_fill_scheds = { ghost_fill_alg->createSchedule(
            level, bdry_op) };

        // Interpolate W from u, and spread f from N with F = 0.
        int ierr = VecSet(l_data_manager->getLData("F", ln)->getVec(), 0.0);
        IBTK_CHKERRQ(ierr);
        IBTK::Vector N;
        test_db->getDoubleArray("torque", N.data(), NDIM);
        ib_method_ops->setCurrentTorque(ln, N);
        ib_method_ops->interpolateVelocity(
            u_idx, std::vector<Pointer<CoarsenSchedule<NDIM>>>(), ghost_fill_scheds, time);
        W_data = l_data_manager->getLData("W", ln);
        double N_dot_W = 0.0;
        for (auto&& W : *W_data->getVecArray())
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                N_dot_W += N[d] * W[d];
            }
        }
        W_data->restoreArrays();
        ib_method_ops->spreadForce(f_idx, bdry_op, std::vector<Pointer<RefineSchedule<NDIM>>>(), time);
        plog << "(N, W) = " << IBTK_MPI::sumReduction(N_dot_W) << "\n"
             << "(f, u) = " << compute_eulerian_inner_product(level, f_idx, u_idx) << "\n";
        level->deallocatePatchData(u_idx);
        level->deallocatePatchData(f_idx);
    }
}
