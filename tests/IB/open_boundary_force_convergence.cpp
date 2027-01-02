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

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IBLagrangianForceStrategy.h>
#include <ibamr/IBMethod.h>
#include <ibamr/IBRedundantInitializer.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>
#include <ibamr/StaggeredStokesSolver.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/HierarchyMathOps.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_CHKERRQ.h>
#include <ibtk/LData.h>
#include <ibtk/LDataManager.h>
#include <ibtk/LMesh.h>
#include <ibtk/LNode.h>
#include <ibtk/PETScKrylovLinearSolver.h>
#include <ibtk/muParserCartGridFunction.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <tbox/DatabaseBox.h>
#include <tbox/Logger.h>

#include <petscksp.h>

#include <ArrayData.h>
#include <BergerRigoutsos.h>
#include <BoundaryBox.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellIterator.h>
#include <GriddingAlgorithm.h>
#include <HierarchyCellDataOpsReal.h>
#include <HierarchySideDataOpsReal.h>
#include <LoadBalancer.h>
#include <SAMRAI_config.h>
#include <StandardTagAndInitialize.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <memory>
#include <string>
#include <vector>

#include <ibamr/app_namespaces.h>

/*******************************************************************************
 * For each run, the input filename must be given on the command line.  In all *
 * cases, the command line is:                                                 *
 *                                                                             *
 *    executable <input file name>                                             *
 *                                                                             *
 *******************************************************************************/

// This program tests the convergence of the velocity and pressure when IB forces act near open boundaries. It takes
// one backward Euler step from u = 0 with rho = 0 and creeping flow, which solves the steady Stokes equations, on the
// unit square with TRACTION conditions at x = 0 and x = 1 and no slip at y = 0 and y = 1. The IB points, the forces,
// and the traction data are set from the test database of the input, and the points are refined with the grid. The
// structure is one of:
//
//     BODY_FORCE: points that fill the domain, with force grad(phi) times the area per point, for which u = 0 and
//                 p = phi.
//
//     WALLS:      two straight walls from (0, wall_y0[i]) to (1, wall_y1[i]). The force per unit length on a wall is
//                 pressure_between_walls, along the normal into the region between the walls, plus
//                 wall_tangential_force, along the wall. The pressure is pressure_between_walls between the walls and
//                 zero outside them. The exact velocity is given by ExactVelocity of the input.
//
// The normal traction data at x = 0 and x = 1 are minus the exact pressure, averaged over the boundary face if the
// pressure is discontinuous. The program prints the norms of the errors of the velocity and pressure for each N of the
// list test.resolutions and the observed orders of convergence between consecutive N.

namespace
{
struct Errors
{
    double max = 0.0, l2 = 0.0, l1 = 0.0;
};

// The norms of the data with patch data index idx and weights wgt_idx on the coarsest level, which is the only one.
template <typename Var>
Errors
error_norms(Pointer<PatchHierarchy<NDIM>> hierarchy, Pointer<Var> var, const int idx, const int wgt_idx)
{
    SAMRAIVectorReal<NDIM, double> vec("e", hierarchy, 0, 0);
    vec.addComponent(var, idx, wgt_idx);
    Errors e;
    e.max = vec.maxNorm();
    e.l2 = vec.L2Norm();
    e.l1 = vec.L1Norm();
    return e;
}

// The exact pressure and the geometry of the structure.
struct Problem
{
    bool has_walls = false;
    std::vector<double> wall_y0, wall_y1;
    double pressure_between_walls = 0.0, wall_tangential_force = 0.0;

    // The potential of the body force, a smooth bump in y times a cosine in x.
    static double phi(const double x, const double y)
    {
        if (std::abs(y - 0.5) >= 0.375) return 0.0;
        const double c = std::cos(M_PI * (y - 0.5) / 0.75);
        return std::cos(1.0 + 2.0 * x) * c * c * c * c;
    }

    static IBTK::Vector grad_phi(const double x, const double y)
    {
        IBTK::Vector grad = IBTK::Vector::Zero();
        if (std::abs(y - 0.5) >= 0.375) return grad;
        const double theta = M_PI * (y - 0.5) / 0.75;
        const double c = std::cos(theta);
        grad(0) = -2.0 * std::sin(1.0 + 2.0 * x) * c * c * c * c;
        grad(1) = -std::cos(1.0 + 2.0 * x) * 4.0 * c * c * c * std::sin(theta) * M_PI / 0.75;
        return grad;
    }

    double wall_height(const int wall, const double x) const
    {
        return wall_y0[wall] + (wall_y1[wall] - wall_y0[wall]) * x;
    }

    double pressure(const double x, const double y) const
    {
        if (!has_walls) return phi(x, y);
        return (y > wall_height(0, x) && y < wall_height(1, x)) ? pressure_between_walls : 0.0;
    }

    // The average of the pressure over the cell with center (x, y) and side h. The discontinuous pressure of the walls
    // is sampled at 16 x 16 points; the smooth pressure is evaluated at the center.
    double cell_pressure(const double x, const double y, const double h) const
    {
        if (!has_walls) return pressure(x, y);
        constexpr int m = 16;
        double sum = 0.0;
        for (int l = 0; l < m; ++l)
        {
            for (int k = 0; k < m; ++k)
            {
                sum += pressure(x + ((k + 0.5) / m - 0.5) * h, y + ((l + 0.5) / m - 0.5) * h);
            }
        }
        return sum / (m * m);
    }

    // The average of the pressure over the face of the boundary x = const with center (x, y) and length h.
    double face_pressure(const double x, const double y, const double h) const
    {
        if (!has_walls) return pressure(x, y);
        const double length = std::min(y + 0.5 * h, wall_height(1, x)) - std::max(y - 0.5 * h, wall_height(0, x));
        return pressure_between_walls * std::max(length, 0.0) / h;
    }
};

// The conditions of the normal velocity component u_0, with the normal traction data at x = 0 and x = 1 set from the
// exact pressure, which the input cannot express because it depends on the grid spacing.
class NormalVelocityBcCoefs : public muParserRobinBcCoefs
{
public:
    NormalVelocityBcCoefs(const std::string& object_name,
                          Pointer<Database> input_db,
                          Pointer<CartesianGridGeometry<NDIM>> grid_geometry,
                          const Problem& problem)
        : muParserRobinBcCoefs(object_name, input_db, grid_geometry), d_problem(problem)
    {
    }

    void setBcCoefs(Pointer<ArrayData<NDIM, double>>& acoef_data,
                    Pointer<ArrayData<NDIM, double>>& bcoef_data,
                    Pointer<ArrayData<NDIM, double>>& gcoef_data,
                    const Pointer<hier::Variable<NDIM>>& variable,
                    const Patch<NDIM>& patch,
                    const BoundaryBox<NDIM>& bdry_box,
                    const double fill_time) const override
    {
        muParserRobinBcCoefs::setBcCoefs(acoef_data, bcoef_data, gcoef_data, variable, patch, bdry_box, fill_time);
        if (!gcoef_data || bdry_box.getLocationIndex() / 2 != 0) return;
        Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
        const double* const x_lower = pgeom->getXLower();
        const double* const dx = pgeom->getDx();
        const hier::Index<NDIM>& patch_lower = patch.getBox().lower();
        for (Box<NDIM>::Iterator b(gcoef_data->getBox()); b; b++)
        {
            const hier::Index<NDIM>& i = b();
            const double x = x_lower[0] + dx[0] * (i(0) - patch_lower(0));
            const double y = x_lower[1] + dx[1] * (i(1) - patch_lower(1) + 0.5);
            (*gcoef_data)(i, 0) = -d_problem.face_pressure(x, y, dx[1]);
        }
    }

private:
    Problem d_problem;
};

// The initial positions of the IB points and the force on each point, indexed by the Lagrangian index.
struct Points
{
    std::vector<IBTK::Point> X;
    std::vector<IBTK::Vector> F;
};

Points
make_points(const Problem& problem, const int N)
{
    Points points;
    const double h = 1.0 / N;
    if (!problem.has_walls)
    {
        const double spacing = 0.5 * h;
        for (int j = 0; j < 2 * N; ++j)
        {
            for (int i = 0; i < 2 * N; ++i)
            {
                const double x = (i + 0.5) * spacing;
                const double y = (j + 0.5) * spacing;
                points.X.emplace_back(x, y);
                points.F.push_back(Problem::grad_phi(x, y) * spacing * spacing);
            }
        }
        return points;
    }

    // The points on a wall have equal spacing of about h/2, and the first and last are half a spacing from the ends.
    for (int wall = 0; wall < 2; ++wall)
    {
        const double rise = problem.wall_y1[wall] - problem.wall_y0[wall];
        const double length = std::hypot(1.0, rise);
        const int num_points = std::max(1, static_cast<int>(std::lround(length / (0.5 * h))));
        const double ds = length / num_points;
        const double tx = 1.0 / length, ty = rise / length;
        // The normal (-ty, tx) points into the region between the walls for the lower wall.
        const double normal_force = (wall == 0 ? 1.0 : -1.0) * problem.pressure_between_walls;
        const double tangential_force = problem.wall_tangential_force;
        const IBTK::Vector F(ds * (tangential_force * tx - normal_force * ty),
                             ds * (tangential_force * ty + normal_force * tx));
        for (int k = 0; k < num_points; ++k)
        {
            const double a = (k + 0.5) / num_points;
            points.X.emplace_back(a, problem.wall_height(wall, a));
            points.F.push_back(F);
        }
    }
    return points;
}

void
initialize_structure(const unsigned int& /*strct_num*/,
                     const int& /*ln*/,
                     int& num_vertices,
                     std::vector<IBTK::Point>& vertex_posn,
                     void* ctx)
{
    const Points* const points = static_cast<Points*>(ctx);
    num_vertices = static_cast<int>(points->X.size());
    vertex_posn = points->X;
}

// Applies the prescribed force to each point, independent of its position.
class PrescribedForce : public IBLagrangianForceStrategy
{
public:
    explicit PrescribedForce(const std::vector<IBTK::Vector>& force) : d_force(force)
    {
    }

    void computeLagrangianForce(Pointer<IBTK::LData> F_data,
                                Pointer<IBTK::LData> /*X_data*/,
                                Pointer<IBTK::LData> /*U_data*/,
                                Pointer<PatchHierarchy<NDIM>> /*hierarchy*/,
                                const int level_number,
                                const double /*data_time*/,
                                IBTK::LDataManager* const l_data_manager) override
    {
        boost::multi_array_ref<double, 2>& F = *F_data->getLocalFormVecArray();
        for (const auto& node : l_data_manager->getLMesh(level_number)->getLocalNodes())
        {
            const int lag_idx = node->getLagrangianIndex();
            for (int d = 0; d < NDIM; ++d) F[node->getLocalPETScIndex()][d] += d_force[lag_idx](d);
        }
        F_data->restoreArrays();
    }

private:
    std::vector<IBTK::Vector> d_force;
};
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    // Suppress the warning caused by running without Silo.
    tbox::Logger::getInstance()->setWarning(false);
    SAMRAIManager::setMaxNumberPatchDataEntries(2500);

    { // cleanup dynamically allocated objects prior to shutdown
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "open_boundary_force_convergence.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        Pointer<Database> test_db = input_db->getDatabase("test");
        const tbox::Array<int> resolutions = test_db->getIntegerArray("resolutions");
        const std::string structure = test_db->getString("structure");
        Problem problem;
        if (structure == "WALLS")
        {
            problem.has_walls = true;
            const tbox::Array<double> wall_y0 = test_db->getDoubleArray("wall_y0");
            const tbox::Array<double> wall_y1 = test_db->getDoubleArray("wall_y1");
            TBOX_ASSERT(wall_y0.size() == 2 && wall_y1.size() == 2);
            for (int wall = 0; wall < 2; ++wall)
            {
                problem.wall_y0.push_back(wall_y0[wall]);
                problem.wall_y1.push_back(wall_y1[wall]);
            }
            problem.pressure_between_walls = test_db->getDoubleWithDefault("pressure_between_walls", 0.0);
            problem.wall_tangential_force = test_db->getDoubleWithDefault("wall_tangential_force", 0.0);
        }
        else if (structure != "BODY_FORCE")
        {
            TBOX_ERROR("test.structure must be BODY_FORCE or WALLS.\n");
        }

        // The exact data. They are registered once and allocated for each resolution.
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<VariableContext> ctx = var_db->getContext("open_boundary_force_convergence");
        Pointer<SideVariable<NDIM, double>> u_exact_var = new SideVariable<NDIM, double>("u_exact");
        Pointer<CellVariable<NDIM, double>> p_exact_var = new CellVariable<NDIM, double>("p_exact");
        const int u_exact_idx = var_db->registerVariableAndContext(u_exact_var, ctx, IntVector<NDIM>(0));
        const int p_exact_idx = var_db->registerVariableAndContext(p_exact_var, ctx, IntVector<NDIM>(0));

        std::vector<Errors> u_errors, p_errors;
        for (int k = 0; k < resolutions.size(); ++k)
        {
            const int N = resolutions[k];
            const std::string name = "N" + std::to_string(N);

            int lower[NDIM], upper[NDIM];
            for (int d = 0; d < NDIM; ++d)
            {
                lower[d] = 0;
                upper[d] = N - 1;
            }
            tbox::Array<tbox::DatabaseBox> domain(1);
            domain[0] = tbox::DatabaseBox(NDIM, lower, upper);
            app_initializer->getComponentDatabase("CartesianGeometry")->putDatabaseBoxArray("domain_boxes", domain);
            Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
                "CartesianGeometry_" + name, app_initializer->getComponentDatabase("CartesianGeometry"));

            // The boundary condition objects outlive the integrators that use them.
            NormalVelocityBcCoefs u0_bc_coef("u_bc_coefs_0_" + name,
                                             app_initializer->getComponentDatabase("VelocityBcCoefs_0"),
                                             grid_geometry,
                                             problem);
            muParserRobinBcCoefs u1_bc_coef(
                "u_bc_coefs_1_" + name, app_initializer->getComponentDatabase("VelocityBcCoefs_1"), grid_geometry);
            const std::vector<RobinBcCoefStrategy<NDIM>*> u_bc_coefs{ &u0_bc_coef, &u1_bc_coef };

            Points points = make_points(problem, N);

            Pointer<INSStaggeredHierarchyIntegrator> ins_integrator = new INSStaggeredHierarchyIntegrator(
                "INSStaggeredHierarchyIntegrator_" + name,
                app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
            Pointer<IBMethod> ib_method_ops =
                new IBMethod("IBMethod_" + name, app_initializer->getComponentDatabase("IBMethod"));
            Pointer<IBHierarchyIntegrator> time_integrator =
                new IBExplicitHierarchyIntegrator("IBHierarchyIntegrator_" + name,
                                                  app_initializer->getComponentDatabase("IBHierarchyIntegrator"),
                                                  ib_method_ops,
                                                  ins_integrator);
            Pointer<PatchHierarchy<NDIM>> patch_hierarchy =
                new PatchHierarchy<NDIM>("PatchHierarchy_" + name, grid_geometry);
            Pointer<StandardTagAndInitialize<NDIM>> error_detector =
                new StandardTagAndInitialize<NDIM>("StandardTagAndInitialize_" + name,
                                                   time_integrator,
                                                   app_initializer->getComponentDatabase("StandardTagAndInitialize"));
            Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
            Pointer<LoadBalancer<NDIM>> load_balancer =
                new LoadBalancer<NDIM>("LoadBalancer_" + name, app_initializer->getComponentDatabase("LoadBalancer"));
            Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
                new GriddingAlgorithm<NDIM>("GriddingAlgorithm_" + name,
                                            app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                            error_detector,
                                            box_generator,
                                            load_balancer);

            Pointer<IBRedundantInitializer> ib_initializer = new IBRedundantInitializer(
                "IBRedundantInitializer_" + name, app_initializer->getComponentDatabase("IBRedundantInitializer"));
            ib_initializer->setStructureNamesOnLevel(0, { "points" });
            ib_initializer->registerInitStructureFunction(initialize_structure, &points);
            ib_method_ops->registerLInitStrategy(ib_initializer);
            Pointer<IBLagrangianForceStrategy> force_fcn = new PrescribedForce(points.F);
            ib_method_ops->registerIBLagrangianForceFunction(force_fcn);

            ins_integrator->registerVelocityInitialConditions(new muParserCartGridFunction(
                "u_init_" + name, app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry));
            ins_integrator->registerPressureInitialConditions(new muParserCartGridFunction(
                "p_init_" + name, app_initializer->getComponentDatabase("PressureInitialConditions"), grid_geometry));
            ins_integrator->registerPhysicalBoundaryConditions(u_bc_coefs);

            time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);
            ib_method_ops->freeLInitStrategy();

            const double dt = time_integrator->getMaximumTimeStepSize();
            time_integrator->advanceHierarchy(dt);

            Pointer<PETScKrylovLinearSolver> stokes_solver = ins_integrator->getStokesSolver();
            TBOX_ASSERT(stokes_solver);
            KSPConvergedReason reason;
            const int ierr = KSPGetConvergedReason(stokes_solver->getPETScKSP(), &reason);
            IBTK_CHKERRQ(ierr);

            // The errors are the differences of the computed and exact data.
            const int u_idx = var_db->mapVariableAndContextToIndex(ins_integrator->getVelocityVariable(),
                                                                   ins_integrator->getCurrentContext());
            const int p_idx = var_db->mapVariableAndContextToIndex(ins_integrator->getPressureVariable(),
                                                                   ins_integrator->getCurrentContext());
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(0);
            level->allocatePatchData(u_exact_idx);
            level->allocatePatchData(p_exact_idx);
            muParserCartGridFunction u_exact_fcn(
                "u_exact_" + name, app_initializer->getComponentDatabase("ExactVelocity"), grid_geometry);
            u_exact_fcn.setDataOnPatchHierarchy(u_exact_idx, u_exact_var, patch_hierarchy, dt);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
                const double* const x_lower = pgeom->getXLower();
                const double h = pgeom->getDx()[0];
                const hier::Index<NDIM>& patch_lower = patch->getBox().lower();
                Pointer<CellData<NDIM, double>> p_exact_data = patch->getPatchData(p_exact_idx);
                for (CellIterator<NDIM> c(patch->getBox()); c; c++)
                {
                    const hier::Index<NDIM>& i = c();
                    (*p_exact_data)(i) = problem.cell_pressure(x_lower[0] + h * (i(0) - patch_lower(0) + 0.5),
                                                               x_lower[1] + h * (i(1) - patch_lower(1) + 0.5),
                                                               h);
                }
            }
            HierarchySideDataOpsReal<NDIM, double> u_ops(patch_hierarchy, 0, 0);
            HierarchyCellDataOpsReal<NDIM, double> p_ops(patch_hierarchy, 0, 0);
            u_ops.subtract(u_exact_idx, u_idx, u_exact_idx);
            p_ops.subtract(p_exact_idx, p_idx, p_exact_idx);

            // The side weights count each face once and give the faces on the boundary half of the cell volume.
            HierarchyMathOps hier_math_ops("hier_math_ops_" + name, patch_hierarchy);
            const int wgt_sc_idx = hier_math_ops.getSideWeightPatchDescriptorIndex();
            const int wgt_cc_idx = hier_math_ops.getCellWeightPatchDescriptorIndex();
            u_errors.push_back(error_norms(patch_hierarchy, u_exact_var, u_exact_idx, wgt_sc_idx));
            p_errors.push_back(error_norms(patch_hierarchy, p_exact_var, p_exact_idx, wgt_cc_idx));

            plog << std::setprecision(6) << "N = " << N << "\n"
                 << "  converged: " << (reason > 0 ? "yes" : "no") << "\n"
                 << "  velocity errors: max = " << u_errors.back().max << ", L2 = " << u_errors.back().l2
                 << ", L1 = " << u_errors.back().l1 << "\n"
                 << "  pressure errors: max = " << p_errors.back().max << ", L2 = " << p_errors.back().l2
                 << ", L1 = " << p_errors.back().l1 << "\n";

            level->deallocatePatchData(u_exact_idx);
            level->deallocatePatchData(p_exact_idx);
        }

        const auto order = [](const double coarse, const double fine) { return std::log2(coarse / fine); };
        for (std::size_t k = 1; k < u_errors.size(); ++k)
        {
            plog << std::setprecision(4) << "Observed order from N = " << resolutions[k - 1] << " to " << resolutions[k]
                 << "\n"
                 << "  velocity: max = " << order(u_errors[k - 1].max, u_errors[k].max)
                 << ", L2 = " << order(u_errors[k - 1].l2, u_errors[k].l2)
                 << ", L1 = " << order(u_errors[k - 1].l1, u_errors[k].l1) << "\n"
                 << "  pressure: max = " << order(p_errors[k - 1].max, p_errors[k].max)
                 << ", L2 = " << order(p_errors[k - 1].l2, p_errors[k].l2)
                 << ", L1 = " << order(p_errors[k - 1].l1, p_errors[k].l1) << "\n";
        }
    } // cleanup dynamically allocated objects prior to shutdown
} // main
