// ---------------------------------------------------------------------
//
// Copyright (c) 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

// Check that IB force spreading S is the adjoint of IB velocity interpolation J on a level with several patches,
// (F, J u) = (S F, u) for a force F and a velocity u, with side-centered data and the velocity boundary conditions or
// with node-centered data. The IB points are first displaced by ib_point_displacement grid cells toward the center of
// the domain and then shifted by ib_point_shift grid cells along each axis (see shift_ib_points).
//
// The fluid solver is INSVCStaggeredNonConservativeHierarchyIntegrator if solver_type in Main is VC_STAGGERED.

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IBMethod.h>
#include <ibamr/IBRedundantInitializer.h>
#include <ibamr/IBStandardForceGen.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>
#include <ibamr/INSVCStaggeredNonConservativeHierarchyIntegrator.h>
#include <ibamr/StaggeredStokesPhysicalBoundaryHelper.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/HierarchyMathOps.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/LData.h>
#include <ibtk/LDataManager.h>
#include <ibtk/LMesh.h>
#include <ibtk/LNode.h>
#include <ibtk/RobinPhysBdryPatchStrategy.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/muParserCartGridFunction.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellVariable.h>
#include <HierarchySideDataOpsReal.h>
#include <LoadBalancer.h>
#include <NodeData.h>
#include <NodeGeometry.h>
#include <NodeIndex.h>
#include <NodeVariable.h>
#include <RefineAlgorithm.h>
#include <RefineSchedule.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideIndex.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <array>
#include <cmath>
#include <iomanip>
#include <memory>
#include <string>
#include <vector>

#include "../tests.h"

#include <ibamr/app_namespaces.h>

namespace
{
struct IBPointParameters
{
    int finest_ln = 0;
    int num_cells = 0;
    std::array<double, NDIM> x_lower{};
    std::array<double, NDIM> x_upper{};
};

// Place IB points on lines parallel to each axis, a fraction of a grid cell from a lower or an upper boundary normal to
// each other axis. The kernels then overlap physical boundaries, corners, and patch boundaries.
void
generate_ib_points(const unsigned int& /*strct_num*/,
                   const int& ln,
                   int& num_vertices,
                   std::vector<IBTK::Point>& vertex_posn,
                   void* ctx)
{
    const IBPointParameters& params = *static_cast<const IBPointParameters*>(ctx);
    vertex_posn.clear();
    if (ln == params.finest_ln)
    {
        std::array<double, NDIM> length{};
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            length[d] = params.x_upper[d] - params.x_lower[d];
        }
        const int num_along_line = 2 * params.num_cells;
        int num_sides = 1;
        for (unsigned int d = 1; d < NDIM; ++d)
        {
            num_sides *= 2;
        }
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            // Each other axis contributes a lower or an upper offset.
            for (int sides = 0; sides < num_sides; ++sides)
            {
                for (int k = 0; k < num_along_line; ++k)
                {
                    IBTK::Point X;
                    int remaining_sides = sides;
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        if (d == axis)
                        {
                            X[d] = params.x_lower[d] + length[d] * (k + 0.5) / num_along_line;
                        }
                        else
                        {
                            const bool upper = remaining_sides % 2 == 1;
                            remaining_sides /= 2;
                            const double h = length[d] / params.num_cells;
                            X[d] = upper ? params.x_upper[d] - (0.35 + 0.05 * d) * h :
                                           params.x_lower[d] + (0.3 + 0.05 * d) * h;
                        }
                    }
                    vertex_posn.push_back(X);
                }
            }
        }
    }
    num_vertices = static_cast<int>(vertex_posn.size());
    return;
} // generate_ib_points

// One IB point on the coarsest level and one on the finest level, for check_composite_spread_total().
struct CompositePointParameters
{
    int finest_ln = 0;
    IBTK::Point coarse_point, fine_point;
};

void
generate_composite_points(const unsigned int& /*strct_num*/,
                          const int& ln,
                          int& num_vertices,
                          std::vector<IBTK::Point>& vertex_posn,
                          void* ctx)
{
    const CompositePointParameters& params = *static_cast<const CompositePointParameters*>(ctx);
    vertex_posn.clear();
    if (ln == 0) vertex_posn.push_back(params.coarse_point);
    if (ln == params.finest_ln) vertex_posn.push_back(params.fine_point);
    num_vertices = static_cast<int>(vertex_posn.size());
    return;
} // generate_composite_points

// Move each IB point by the given number of grid cells along each axis toward the center of the domain, without
// assigning the IB points to patches again, as when IB points move between regrids. Update the ghost values.
void
displace_ib_points(Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
                   Pointer<IBMethod> ib_method_ops,
                   const double displacement)
{
    const int ln = patch_hierarchy->getFinestLevelNumber();
    Pointer<CartesianGridGeometry<NDIM>> grid_geom = patch_hierarchy->getGridGeometry();
    const IntVector<NDIM>& ratio = patch_hierarchy->getPatchLevel(ln)->getRatio();
    const double* const x_lower = grid_geom->getXLower();
    const double* const x_upper = grid_geom->getXUpper();
    const double* const dx_coarsest = grid_geom->getDx();
    LDataManager* l_data_manager = ib_method_ops->getLDataManager();
    Pointer<LData> X_data = l_data_manager->getLData("X", ln);
    {
        boost::multi_array_ref<double, 2>& X = *X_data->getLocalFormVecArray();
        for (const auto& node : l_data_manager->getLMesh(ln)->getLocalNodes())
        {
            const int petsc_idx = node->getLocalPETScIndex();
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                const double center = 0.5 * (x_lower[d] + x_upper[d]);
                const double h = dx_coarsest[d] / ratio(d);
                X[petsc_idx][d] += (X[petsc_idx][d] < center ? 1.0 : -1.0) * displacement * h;
            }
        }
        X_data->restoreArrays();
    }
    X_data->beginGhostUpdate();
    X_data->endGhostUpdate();
    return;
} // displace_ib_points

// Move each IB point by shift grid cells along each axis, without assigning the IB points to patches again.
void
shift_ib_points(Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
                Pointer<IBMethod> ib_method_ops,
                const std::array<double, NDIM>& shift)
{
    const int ln = patch_hierarchy->getFinestLevelNumber();
    Pointer<CartesianGridGeometry<NDIM>> grid_geom = patch_hierarchy->getGridGeometry();
    const IntVector<NDIM>& ratio = patch_hierarchy->getPatchLevel(ln)->getRatio();
    LDataManager* l_data_manager = ib_method_ops->getLDataManager();
    Pointer<LData> X_data = l_data_manager->getLData("X", ln);
    {
        boost::multi_array_ref<double, 2>& X = *X_data->getLocalFormVecArray();
        for (const auto& node : l_data_manager->getLMesh(ln)->getLocalNodes())
        {
            const int petsc_idx = node->getLocalPETScIndex();
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                X[petsc_idx][d] += shift[d] * grid_geom->getDx()[d] / ratio(d);
            }
        }
        X_data->restoreArrays();
    }
    X_data->beginGhostUpdate();
    X_data->endGhostUpdate();
    return;
} // shift_ib_points

// Check (F, J u) = (S F, u). The Eulerian inner product is the sum over the degrees of freedom, each counted once,
// weighted by the cell volume, or by half of it at the side-centered faces on a physical boundary. The side-centered
// velocity of the fluid solver has homogeneous velocity boundary conditions. The node-centered field is zero beyond the
// physical boundaries.
void
check_interpolation_spreading_adjoint(Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
                                      Pointer<INSHierarchyIntegrator> ins_integrator,
                                      Pointer<IBHierarchyIntegrator> ib_integrator,
                                      Pointer<IBMethod> ib_method_ops,
                                      const std::vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
                                      const bool use_node_data)
{
    const int ln = patch_hierarchy->getFinestLevelNumber();
    Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
    const double time = ib_integrator->getIntegratorTime();
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const Pointer<hier::Variable<NDIM>> u_var =
        use_node_data ?
            Pointer<hier::Variable<NDIM>>(new NodeVariable<NDIM, double>("interpolation_spreading_adjoint_u", NDIM)) :
            ins_integrator->getVelocityVariable();
    // The IB velocity data are one cell wider with a TRACTION condition with b != 0, as in IBHierarchyIntegrator.
    const bool wide_u_ghosts =
        !use_node_data && ins_integrator->usesTractionGhostCellWidth(
                              *Pointer<CartesianGridGeometry<NDIM>>(patch_hierarchy->getGridGeometry()));
    const IntVector<NDIM> u_ghosts = ib_method_ops->getMinimumGhostCellWidth() + IntVector<NDIM>(wide_u_ghosts ? 1 : 0);
    const int u_idx =
        var_db->registerVariableAndContext(u_var, var_db->getContext("interpolation_spreading_adjoint"), u_ghosts);
    const int f_idx = var_db->registerClonedPatchDataIndex(u_var, u_idx);
    level->allocatePatchData(u_idx, time);
    level->allocatePatchData(f_idx, time);

    RobinPhysBdryPatchStrategy* bdry_op = use_node_data ? nullptr : ib_integrator->getVelocityPhysBdryOp();
    if (bdry_op)
    {
        bdry_op->setPatchDataIndex(u_idx);
        bdry_op->setHomogeneousBc(true);
    }
    Pointer<RefineAlgorithm<NDIM>> ghost_fill_alg = new RefineAlgorithm<NDIM>();
    ghost_fill_alg->registerRefine(u_idx, u_idx, u_idx, nullptr);
    std::vector<Pointer<RefineSchedule<NDIM>>> ghost_fill_scheds(ln + 1);
    ghost_fill_scheds[ln] = ghost_fill_alg->createSchedule(level, bdry_op);

    // Set a field that depends only on position. For the side-centered velocity, then set the faces on boundaries with
    // a prescribed normal velocity to the boundary values, so that the velocity satisfies those conditions.
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const Box<NDIM>& patch_box = patch->getBox();
        Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
        const double* const x_lower = pgeom->getXLower();
        const double* const dx = pgeom->getDx();
        if (use_node_data)
        {
            Pointer<NodeData<NDIM, double>> u_data = patch->getPatchData(u_idx);
            u_data->fillAll(0.0);
            for (Box<NDIM>::Iterator b(NodeGeometry<NDIM>::toNodeBox(patch_box)); b; b++)
            {
                const NodeIndex<NDIM> i(b(), NodeIndex<NDIM>::LowerLeft);
                for (unsigned int depth = 0; depth < NDIM; ++depth)
                {
                    double phase = 1.7 * depth;
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        phase += (3.1 + 2.2 * d) * (x_lower[d] + dx[d] * (i(d) - patch_box.lower(d)));
                    }
                    (*u_data)(i, depth) = std::sin(phase);
                }
            }
            continue;
        }
        Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_idx);
        u_data->fillAll(0.0);
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch_box, axis)); b; b++)
            {
                double phase = 1.7 * axis;
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    const double x = x_lower[d] + dx[d] * (b()(d) - patch_box.lower(d) + (d == axis ? 0.0 : 0.5));
                    phase += (3.1 + 2.2 * d) * x;
                }
                u_data->getArrayData(axis)(b(), 0) = std::sin(phase);
            }
        }
    }
    if (!use_node_data)
    {
        Pointer<StaggeredStokesPhysicalBoundaryHelper> bc_helper = new StaggeredStokesPhysicalBoundaryHelper();
        bc_helper->cacheBcCoefData(u_bc_coefs, time, patch_hierarchy);
        bc_helper->enforceNormalVelocityBoundaryConditions(
            u_idx, IBTK::invalid_index, u_bc_coefs, time, /*homogeneous_bc*/ true, ln, ln);
    }
    ghost_fill_scheds[ln]->fillData(time);

    // Interpolate u, and set a force that depends only on the Lagrangian index.
    LDataManager* l_data_manager = ib_method_ops->getLDataManager();
    Pointer<LData> X_data = l_data_manager->getLData("X", ln);
    Pointer<LData> U_data = l_data_manager->createLData("interpolation_spreading_adjoint_U", ln, NDIM);
    Pointer<LData> F_data = l_data_manager->createLData("interpolation_spreading_adjoint_F", ln, NDIM);
    l_data_manager->interp(u_idx, U_data, X_data, ln, ghost_fill_scheds, time);
    double F_dot_Ju = 0.0;
    {
        boost::multi_array_ref<double, 2>& U = *U_data->getLocalFormVecArray();
        boost::multi_array_ref<double, 2>& F = *F_data->getLocalFormVecArray();
        for (const auto& node : l_data_manager->getLMesh(ln)->getLocalNodes())
        {
            const int lag_idx = node->getLagrangianIndex();
            const int petsc_idx = node->getLocalPETScIndex();
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                F[petsc_idx][d] = std::cos(1.3 * lag_idx + 0.7 * d + 0.2);
                F_dot_Ju += F[petsc_idx][d] * U[petsc_idx][d];
            }
        }
        U_data->restoreArrays();
        F_data->restoreArrays();
    }

    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<PatchData<NDIM>> f_data = level->getPatch(p())->getPatchData(f_idx);
        if (use_node_data)
        {
            Pointer<NodeData<NDIM, double>> f_nc_data = f_data;
            f_nc_data->fillAll(0.0);
        }
        else
        {
            Pointer<SideData<NDIM, double>> f_sc_data = f_data;
            f_sc_data->fillAll(0.0);
        }
    }
    l_data_manager->spread(f_idx, F_data, X_data, bdry_op, ln, time);
    double SF_dot_u = 0.0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const Box<NDIM>& patch_box = patch->getBox();
        Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
        const double* const dx = pgeom->getDx();
        double cell_volume = 1.0;
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            cell_volume *= dx[d];
        }
        if (use_node_data)
        {
            Pointer<NodeData<NDIM, double>> u_data = patch->getPatchData(u_idx);
            Pointer<NodeData<NDIM, double>> f_data = patch->getPatchData(f_idx);
            for (Box<NDIM>::Iterator b(NodeGeometry<NDIM>::toNodeBox(patch_box)); b; b++)
            {
                // Nodes on a patch boundary that is not a physical boundary are shared with other patches.
                const NodeIndex<NDIM> i(b(), NodeIndex<NDIM>::LowerLeft);
                double weight = cell_volume;
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    if ((i(d) == patch_box.lower(d) && !pgeom->getTouchesRegularBoundary(d, 0)) ||
                        (i(d) == patch_box.upper(d) + 1 && !pgeom->getTouchesRegularBoundary(d, 1)))
                    {
                        weight *= 0.5;
                    }
                }
                for (unsigned int depth = 0; depth < NDIM; ++depth)
                {
                    SF_dot_u += weight * (*f_data)(i, depth) * (*u_data)(i, depth);
                }
            }
            continue;
        }
        Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_idx);
        Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_idx);
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch_box, axis)); b; b++)
            {
                // Faces on a patch boundary that is not a physical boundary are shared with another patch.
                const bool on_lower_face = b()(axis) == patch_box.lower(axis);
                const bool on_upper_face = b()(axis) == patch_box.upper(axis) + 1;
                const bool shared = (on_lower_face && !pgeom->getTouchesRegularBoundary(axis, 0)) ||
                                    (on_upper_face && !pgeom->getTouchesRegularBoundary(axis, 1));
                // The momentum equation of a face on a physical boundary has half the control volume of a cell. The
                // velocity is zero at the faces where the normal velocity is prescribed.
                const bool physical = (on_lower_face && pgeom->getTouchesRegularBoundary(axis, 0)) ||
                                      (on_upper_face && pgeom->getTouchesRegularBoundary(axis, 1));
                const double weight = (shared || physical) ? 0.5 * cell_volume : cell_volume;
                SF_dot_u += weight * f_data->getArrayData(axis)(b(), 0) * u_data->getArrayData(axis)(b(), 0);
            }
        }
    }
    level->deallocatePatchData(u_idx);
    level->deallocatePatchData(f_idx);
    pout << "patches on the level = " << level->getNumberOfPatches() << '\n';
    F_dot_Ju = IBTK_MPI::sumReduction(F_dot_Ju);
    SF_dot_u = IBTK_MPI::sumReduction(SF_dot_u);
    if (!IBTK::rel_equal_eps(F_dot_Ju, SF_dot_u, 1.0e-12))
    {
        TBOX_ERROR("check_interpolation_spreading_adjoint():\n  (F, J u) = " << F_dot_Ju << " and (S F, u) = "
                                                                             << SF_dot_u << " differ\n");
    }
    pout << std::setprecision(12) << "(F, J u) = " << F_dot_Ju << '\n' << "(S F, u) = " << SF_dot_u << '\n';
    return;
} // check_interpolation_spreading_adjoint

// IBMethod with access to the prolongation schedules of the IB integrator.
class IBMethodWithProlongSchedules : public IBMethod
{
public:
    using IBMethod::IBMethod;
    using IBStrategy::getProlongRefineSchedules;
};

// Spread the forces of the IB points on all levels with the prolongation of the IB integrator, and print the composite
// total of the spread force next to its total on level 0 and the applied total. The side weights of HierarchyMathOps
// count each face once, skip the faces covered by a finer level, and give a face on a physical boundary half a cell
// volume, the control volume of its momentum equation. The IB points must lie away from the coarse-fine interfaces.
void
check_composite_spread_total(Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
                             Pointer<INSHierarchyIntegrator> ins_integrator,
                             Pointer<IBHierarchyIntegrator> ib_integrator,
                             Pointer<IBMethodWithProlongSchedules> ib_method_ops,
                             const IBTK::Vector& applied_total)
{
    const double time = ib_integrator->getIntegratorTime();
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const int f_idx = var_db->mapVariableAndContextToIndex(ins_integrator->getBodyForceVariable(),
                                                           var_db->getContext(ib_integrator->getName() + "::IB"));
    HierarchySideDataOpsReal<NDIM, double> f_ops(patch_hierarchy);
    f_ops.setToScalar(f_idx, 0.0, /*interior_only*/ false);
    ib_method_ops->computeLagrangianForce(time);
    ib_method_ops->spreadForce(f_idx,
                               ib_integrator->getVelocityPhysBdryOp(),
                               ib_method_ops->getProlongRefineSchedules(ib_integrator->getName() + "::f"),
                               time);

    const auto total = [&](const std::string& name, const int finest_ln)
    {
        HierarchyMathOps hier_math_ops(name, patch_hierarchy, 0, finest_ln);
        const int wgt_idx = hier_math_ops.getSideWeightPatchDescriptorIndex();
        IBTK::Vector sum = IBTK::Vector::Zero();
        for (int ln = 0; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_idx);
                Pointer<SideData<NDIM, double>> wgt_data = patch->getPatchData(wgt_idx);
                for (unsigned int axis = 0; axis < NDIM; ++axis)
                {
                    for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch->getBox(), axis)); b; b++)
                    {
                        const SideIndex<NDIM> i(b(), axis, SideIndex<NDIM>::Lower);
                        sum[axis] += (*wgt_data)(i) * (*f_data)(i);
                    }
                }
            }
        }
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            sum[d] = IBTK_MPI::sumReduction(sum[d]);
        }
        return sum;
    };
    const int finest_ln = patch_hierarchy->getFinestLevelNumber();
    const IBTK::Vector composite_total = total("composite_spread_total", finest_ln);
    const IBTK::Vector level_0_total = total("level_0_spread_total", 0);
    pout << std::setprecision(12);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        pout << "component " << d << ": composite total of the spread force = " << composite_total[d]
             << ", total on level 0 = " << level_0_total[d] << ", applied total = " << applied_total[d] << '\n';
    }
    return;
} // check_composite_spread_total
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

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<INSHierarchyIntegrator> ins_integrator;
        const std::string solver_type =
            app_initializer->getComponentDatabase("Main")->getStringWithDefault("solver_type", "STAGGERED");
        if (solver_type != "STAGGERED" && solver_type != "VC_STAGGERED")
        {
            TBOX_ERROR("Unsupported solver type: " << solver_type << "\n"
                                                   << "Valid options are: STAGGERED, VC_STAGGERED");
        }
        if (solver_type == "VC_STAGGERED")
        {
            Pointer<INSVCStaggeredHierarchyIntegrator> vc_integrator =
                new INSVCStaggeredNonConservativeHierarchyIntegrator(
                    "INSVCStaggeredNonConservativeHierarchyIntegrator",
                    app_initializer->getComponentDatabase("INSVCStaggeredNonConservativeHierarchyIntegrator"));
            // The integrator requires the density or the viscosity to be a field.
            Pointer<CellVariable<NDIM, double>> rho_var = new CellVariable<NDIM, double>("rho");
            Pointer<CartGridFunction> rho_fcn = new muParserCartGridFunction(
                "rho_fcn", app_initializer->getComponentDatabase("DensityFunction"), grid_geometry);
            vc_integrator->registerMassDensityVariable(rho_var);
            vc_integrator->registerMassDensityInitialConditions(rho_fcn);
            vc_integrator->registerResetFluidDensityFcn(&callSetFluidPropertyCallbackFunction,
                                                        static_cast<void*>(rho_fcn.getPointer()));
            ins_integrator = vc_integrator;
        }
        else
        {
            ins_integrator = new INSStaggeredHierarchyIntegrator(
                "INSStaggeredHierarchyIntegrator",
                app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        }
        Pointer<IBMethodWithProlongSchedules> ib_method_ops =
            new IBMethodWithProlongSchedules("IBMethod", app_initializer->getComponentDatabase("IBMethod"));
        Pointer<IBHierarchyIntegrator> ib_integrator =
            new IBExplicitHierarchyIntegrator("IBHierarchyIntegrator",
                                              app_initializer->getComponentDatabase("IBHierarchyIntegrator"),
                                              ib_method_ops,
                                              ins_integrator);
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<StandardTagAndInitialize<NDIM>> error_detector =
            new StandardTagAndInitialize<NDIM>("StandardTagAndInitialize",
                                               ib_integrator,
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

        Pointer<Database> test_db = input_db->getDatabase("test");
        IBPointParameters ib_point_params{ input_db->getInteger("MAX_LEVELS") - 1, input_db->getInteger("N"), {}, {} };
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            ib_point_params.x_lower[d] = grid_geometry->getXLower()[d];
            ib_point_params.x_upper[d] = grid_geometry->getXUpper()[d];
        }
        Pointer<IBRedundantInitializer> ib_initializer = new IBRedundantInitializer(
            "IBRedundantInitializer", app_initializer->getComponentDatabase("IBRedundantInitializer"));
        Pointer<IBStandardForceGen> ib_force_fcn = new IBStandardForceGen();
        // With coarse_point, one IB point on the coarsest level and one on the finest level carry uniform forces, and
        // the test prints the composite total of the spread force instead of the adjoint check.
        const bool check_composite_total = test_db->keyExists("coarse_point");
        CompositePointParameters composite_point_params{ ib_point_params.finest_ln, {}, {} };
        IBTK::Vector applied_total = IBTK::Vector::Zero();
        if (check_composite_total)
        {
            test_db->getDoubleArray("coarse_point", composite_point_params.coarse_point.data(), NDIM);
            test_db->getDoubleArray("fine_point", composite_point_params.fine_point.data(), NDIM);
            IBTK::Vector coarse_force, fine_force;
            test_db->getDoubleArray("coarse_point_force", coarse_force.data(), NDIM);
            test_db->getDoubleArray("fine_point_force", fine_force.data(), NDIM);
            applied_total = coarse_force + fine_force;
            ib_initializer->setStructureNamesOnLevel(0, { "coarse_point" });
            ib_initializer->setStructureNamesOnLevel(composite_point_params.finest_ln, { "fine_point" });
            ib_initializer->registerInitStructureFunction(generate_composite_points, &composite_point_params);
            ib_force_fcn->setUniformBodyForce(coarse_force, 0, 0);
            ib_force_fcn->setUniformBodyForce(fine_force, 0, composite_point_params.finest_ln);
        }
        else
        {
            ib_initializer->setStructureNamesOnLevel(ib_point_params.finest_ln, { "ib_points" });
            ib_initializer->registerInitStructureFunction(generate_ib_points, &ib_point_params);
        }
        ib_method_ops->registerLInitStrategy(ib_initializer);
        ib_method_ops->registerIBLagrangianForceFunction(ib_force_fcn);

        Pointer<CartGridFunction> u_init = new muParserCartGridFunction(
            "u_init", app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry);
        ins_integrator->registerVelocityInitialConditions(u_init);
        std::vector<std::unique_ptr<muParserRobinBcCoefs>> u_bc_coef_owners;
        std::vector<RobinBcCoefStrategy<NDIM>*> u_bc_coefs;
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            u_bc_coef_owners.push_back(std::make_unique<muParserRobinBcCoefs>(
                "u_bc_coefs_" + std::to_string(d),
                app_initializer->getComponentDatabase("VelocityBcCoefs_" + std::to_string(d)),
                grid_geometry));
            u_bc_coefs.push_back(u_bc_coef_owners.back().get());
        }
        ins_integrator->registerPhysicalBoundaryConditions(u_bc_coefs);

        ib_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);
        ib_method_ops->freeLInitStrategy();
        ib_initializer.setNull();

        // Regrid, as between time steps, to set up the Lagrangian indices in ghost cells. Preprocessing sets up the
        // velocity boundary conditions.
        ib_integrator->regridHierarchy();
        const double current_time = ib_integrator->getIntegratorTime();
        ib_integrator->preprocessIntegrateHierarchy(
            current_time, current_time + ib_integrator->getMaximumTimeStepSize(), 1);
        if (check_composite_total)
        {
            check_composite_spread_total(patch_hierarchy, ins_integrator, ib_integrator, ib_method_ops, applied_total);
        }
        else
        {
            const double ib_point_displacement = test_db->getDouble("ib_point_displacement");
            if (!(std::abs(ib_point_displacement) < 1.0))
            {
                TBOX_ERROR("main():\n  ib_point_displacement = " << ib_point_displacement
                                                                 << " must be less than one grid cell in magnitude\n");
            }
            displace_ib_points(patch_hierarchy, ib_method_ops, ib_point_displacement);
            std::array<double, NDIM> ib_point_shift{};
            if (test_db->keyExists("ib_point_shift"))
            {
                test_db->getDoubleArray("ib_point_shift", ib_point_shift.data(), NDIM);
            }
            shift_ib_points(patch_hierarchy, ib_method_ops, ib_point_shift);
            check_interpolation_spreading_adjoint(patch_hierarchy,
                                                  ins_integrator,
                                                  ib_integrator,
                                                  ib_method_ops,
                                                  u_bc_coefs,
                                                  test_db->getString("data_centering") == "NODE");
        }
    }
} // main
