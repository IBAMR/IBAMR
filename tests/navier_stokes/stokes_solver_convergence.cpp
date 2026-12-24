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

#include <ibamr/INSIntermediateVelocityBcCoef.h>
#include <ibamr/INSProjectionBcCoef.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>
#include <ibamr/INSStaggeredPressureBcCoef.h>
#include <ibamr/INSStaggeredVelocityBcCoef.h>
#include <ibamr/StaggeredStokesOperator.h>
#include <ibamr/StaggeredStokesPhysicalBoundaryHelper.h>
#include <ibamr/StaggeredStokesSolver.h>
#include <ibamr/StaggeredStokesSolverManager.h>
#include <ibamr/StokesSpecifications.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/HierarchyMathOps.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/KrylovLinearSolver.h>
#include <ibtk/muParserCartGridFunction.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <tbox/DatabaseBox.h>
#include <tbox/Logger.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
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

// This program is the shared set-up for the convergence tests of the solvers of the staggered Stokes equations. It
// solves the unsteady Stokes equations
//
//     C u - mu Lap u + grad p = f_u,    -div u = f_p,    C = rho/dt > 0,
//
// that is the system of an implicit time step, for the manufactured solution u, p of the input. It uses the
// muParser set-up of stokes_operator: the input gives u, p, f_u, f_p, and the Robin coefficients as functions of
// space. The mass term makes the problem well posed on a hierarchy with several levels, which the steady equations
// are not. The solver is a PETSc Krylov solver, configured by solver_db, with the preconditioner chosen by
// precond_type of the input, through the StaggeredStokesSolverManager, and configured by precond_db. As in the INS
// integrators, the preconditioner gets the boundary conditions of the intermediate velocity. The solver solves on the
// levels solver_coarsest_ln to the finest level.
//
// For each N of the list resolutions, the program builds a hierarchy with two levels, in which the fine level covers
// the domain and has N cells in each direction, solves the problem, and prints whether the solve converged and the
// norms of the errors of the velocity and pressure on the fine level. It also prints the largest errors
// of the pressure and of the normal stress -p + 2 mu du_0/dx in the cells next to the boundary x = 0, which has the
// TRACTION conditions of the inputs. After the last resolution it prints the observed order of convergence between the
// resolutions. Every input runs these steps.

namespace
{
// A refinement ratio of 2 makes the cubic coarsening of the solvers warn that it reverts to weighted averaging. The
// appender logs the message without the name and line of the source file, which the output would otherwise contain.
class WarningAppender : public tbox::Logger::Appender
{
public:
    void logMessage(const std::string& message, const std::string& /*filename*/, const int /*line*/) override
    {
        plog << "WARNING: " << message.c_str() << "\n";
    }
};

struct Errors
{
    double max = 0.0, l2 = 0.0, l1 = 0.0;
};

// The largest errors of the pressure and of the normal stress -p + 2 mu du_0/dx in the cells of the fine level next to
// the boundary x = 0. The data e_u_idx and e_p_idx are the errors of the velocity and the pressure. The normal stress
// is evaluated at the cell centers, with the centered difference of the normal velocities on the faces of the cell.
struct BoundaryErrors
{
    double p_max = 0.0, normal_stress_max = 0.0;
};

BoundaryErrors
boundary_errors(Pointer<PatchLevel<NDIM>> level, const int e_u_idx, const int e_p_idx, const double mu)
{
    const int i_lower = level->getPhysicalDomain()[0].lower(0);
    BoundaryErrors e;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const Box<NDIM>& patch_box = patch->getBox();
        if (patch_box.lower(0) != i_lower) continue;
        Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
        const double dx = pgeom->getDx()[0];
        Pointer<SideData<NDIM, double>> e_u_data = patch->getPatchData(e_u_idx);
        Pointer<CellData<NDIM, double>> e_p_data = patch->getPatchData(e_p_idx);
        Box<NDIM> boundary_cells = patch_box;
        boundary_cells.upper(0) = i_lower;
        for (Box<NDIM>::Iterator b(boundary_cells); b; b++)
        {
            const hier::Index<NDIM>& i = b();
            const double e_p = (*e_p_data)(i);
            const double du_0_dx = ((*e_u_data)(SideIndex<NDIM>(i, 0, SideIndex<NDIM>::Upper)) -
                                    (*e_u_data)(SideIndex<NDIM>(i, 0, SideIndex<NDIM>::Lower))) /
                                   dx;
            e.p_max = std::max(e.p_max, std::abs(e_p));
            e.normal_stress_max = std::max(e.normal_stress_max, std::abs(-e_p + 2.0 * mu * du_0_dx));
        }
    }
    e.p_max = IBTK_MPI::maxReduction(e.p_max);
    e.normal_stress_max = IBTK_MPI::maxReduction(e.normal_stress_max);
    return e;
}

// The norms, over the part of the hierarchy that is not covered by a finer level, of the data with patch data index
// idx and weights wgt_idx.
template <typename Var>
Errors
error_norms(Pointer<PatchHierarchy<NDIM>> hierarchy, Pointer<Var> var, const int idx, const int wgt_idx)
{
    SAMRAIVectorReal<NDIM, double> vec("e", hierarchy, 0, hierarchy->getFinestLevelNumber());
    vec.addComponent(var, idx, wgt_idx);
    Errors e;
    e.max = vec.maxNorm();
    e.l2 = vec.L2Norm();
    e.l1 = vec.L1Norm();
    return e;
}
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    { // cleanup dynamically allocated objects prior to shutdown
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "stokes_solver_convergence.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        tbox::Logger::getInstance()->setWarningAppender(Pointer<tbox::Logger::Appender>(new WarningAppender()));

        const std::string precond_type = input_db->getString("precond_type");
        const int coarsest_ln = input_db->getInteger("solver_coarsest_ln");
        const int ratio = input_db->getInteger("refinement_ratio");
        const double C = input_db->getDouble("C");
        const double rel_residual_tol = input_db->getDouble("rel_residual_tol");
        const int max_iterations = input_db->getInteger("max_iterations");
        const double solution_time = 0.0;
        tbox::Array<int> resolutions = input_db->getIntegerArray("resolutions");

        // The data of the solve. They are registered once and allocated for each resolution.
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<VariableContext> ctx = var_db->getContext("stokes_solver_convergence");
        Pointer<SideVariable<NDIM, double>> u_var = new SideVariable<NDIM, double>("u");
        Pointer<SideVariable<NDIM, double>> f_u_var = new SideVariable<NDIM, double>("f_u");
        Pointer<SideVariable<NDIM, double>> u_exact_var = new SideVariable<NDIM, double>("u_exact");
        Pointer<CellVariable<NDIM, double>> p_var = new CellVariable<NDIM, double>("p");
        Pointer<CellVariable<NDIM, double>> f_p_var = new CellVariable<NDIM, double>("f_p");
        Pointer<CellVariable<NDIM, double>> p_exact_var = new CellVariable<NDIM, double>("p_exact");
        Pointer<SideVariable<NDIM, double>> r_u_var = new SideVariable<NDIM, double>("r_u");
        Pointer<SideVariable<NDIM, double>> e_u_var = new SideVariable<NDIM, double>("e_u");
        Pointer<CellVariable<NDIM, double>> r_p_var = new CellVariable<NDIM, double>("r_p");
        Pointer<CellVariable<NDIM, double>> e_p_var = new CellVariable<NDIM, double>("e_p");
        // The inputs have TRACTION conditions on a side of the domain, whose normal stress term the coarse-fine fills
        // of the operators and solvers read in two layers of the temporary coarse patches, so the data have two ghost
        // cells.
        const IntVector<NDIM> ghosts(2);
        const int u_idx = var_db->registerVariableAndContext(u_var, ctx, ghosts);
        const int f_u_idx = var_db->registerVariableAndContext(f_u_var, ctx, ghosts);
        const int u_exact_idx = var_db->registerVariableAndContext(u_exact_var, ctx, ghosts);
        const int p_idx = var_db->registerVariableAndContext(p_var, ctx, ghosts);
        const int f_p_idx = var_db->registerVariableAndContext(f_p_var, ctx, ghosts);
        const int p_exact_idx = var_db->registerVariableAndContext(p_exact_var, ctx, ghosts);
        const int r_u_idx = var_db->registerVariableAndContext(r_u_var, ctx, ghosts);
        const int e_u_idx = var_db->registerVariableAndContext(e_u_var, ctx, ghosts);
        const int r_p_idx = var_db->registerVariableAndContext(r_p_var, ctx, ghosts);
        const int e_p_idx = var_db->registerVariableAndContext(e_p_var, ctx, ghosts);

        std::vector<Errors> u_errors, p_errors;
        std::vector<BoundaryErrors> boundary_errors_list;
        for (int k = 0; k < resolutions.size(); ++k)
        {
            const int N = resolutions[k];
            const std::string name = "N" + std::to_string(N);

            // The coarse level has N/ratio cells in each direction and the fine level covers the domain.
            int lower[NDIM], coarse_upper[NDIM];
            for (int d = 0; d < NDIM; ++d)
            {
                lower[d] = 0;
                coarse_upper[d] = N / ratio - 1;
            }
            tbox::Array<tbox::DatabaseBox> coarse_domain(1);
            coarse_domain[0] = tbox::DatabaseBox(NDIM, lower, coarse_upper);
            app_initializer->getComponentDatabase("CartesianGeometry")
                ->putDatabaseBoxArray("domain_boxes", coarse_domain);
            app_initializer->getComponentDatabase("StandardTagAndInitialize")
                ->getDatabase("RefineBoxes")
                ->putDatabaseBoxArray("level_0", coarse_domain);

            Pointer<INSHierarchyIntegrator> ins_integrator = new INSStaggeredHierarchyIntegrator(
                "INSStaggeredHierarchyIntegrator_" + name,
                app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
            Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
                "CartesianGeometry_" + name, app_initializer->getComponentDatabase("CartesianGeometry"));
            Pointer<PatchHierarchy<NDIM>> patch_hierarchy =
                new PatchHierarchy<NDIM>("PatchHierarchy_" + name, grid_geometry);
            Pointer<StandardTagAndInitialize<NDIM>> error_detector =
                new StandardTagAndInitialize<NDIM>("StandardTagAndInitialize_" + name,
                                                   nullptr,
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

            std::vector<std::unique_ptr<muParserRobinBcCoefs>> u_bc_coef_owners;
            std::vector<RobinBcCoefStrategy<NDIM>*> u_bc_coefs;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                u_bc_coef_owners.push_back(std::make_unique<muParserRobinBcCoefs>(
                    "u_bc_coefs_" + std::to_string(d) + "_" + name,
                    app_initializer->getComponentDatabase("VelocityBcCoefs_" + std::to_string(d)),
                    grid_geometry));
                u_bc_coefs.push_back(u_bc_coef_owners.back().get());
            }
            ins_integrator->registerPhysicalBoundaryConditions(u_bc_coefs);

            // The boundary condition objects of the integrator need the hierarchy. The integrator advances no data, so
            // the program builds the levels.
            ins_integrator->initializeHierarchyIntegrator(patch_hierarchy, gridding_algorithm);
            gridding_algorithm->makeCoarsestLevel(patch_hierarchy, solution_time);
            gridding_algorithm->makeFinerLevel(patch_hierarchy, solution_time, 0, /*tag_buffer*/ 0);
            Pointer<PatchLevel<NDIM>> fine_level = patch_hierarchy->getPatchLevel(1);
            int fine_cells = 0;
            for (int i = 0; i < fine_level->getBoxes().size(); ++i) fine_cells += fine_level->getBoxes()[i].size();
            if (patch_hierarchy->getFinestLevelNumber() != 1 || fine_cells != static_cast<int>(std::pow(N, NDIM)))
            {
                TBOX_ERROR("The fine level must cover the domain with " << N << " cells in each direction.\n");
            }

            // The boundary condition objects of the integrator impose the traction conditions.
            const vector<RobinBcCoefStrategy<NDIM>*>& U_bc_coefs = ins_integrator->getVelocityBoundaryConditions();
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                auto U_bc_coef = dynamic_cast<INSStaggeredVelocityBcCoef*>(U_bc_coefs[d]);
                U_bc_coef->setStokesSpecifications(ins_integrator->getStokesSpecifications());
                U_bc_coef->setPhysicalBcCoefs(u_bc_coefs);
                U_bc_coef->setSolutionTime(solution_time);
            }
            RobinBcCoefStrategy<NDIM>* P_bc_coef = ins_integrator->getPressureBoundaryConditions();
            auto P_ins_bc_coef = dynamic_cast<INSStaggeredPressureBcCoef*>(P_bc_coef);
            P_ins_bc_coef->setPhysicalBcCoefs(u_bc_coefs);
            P_ins_bc_coef->setSolutionTime(solution_time);

            // Without initial conditions, the integrator gives the objects of the intermediate velocity and of the
            // projection the conditions of zero velocity until its first time step, which the program does not take.
            for (RobinBcCoefStrategy<NDIM>* U_star_bc_coef :
                 ins_integrator->getIntermediateVelocityBoundaryConditions())
            {
                dynamic_cast<INSIntermediateVelocityBcCoef*>(U_star_bc_coef)->setPhysicalBcCoefs(u_bc_coefs);
            }
            dynamic_cast<INSProjectionBcCoef*>(ins_integrator->getProjectionBoundaryConditions())
                ->setPhysicalBcCoefs(u_bc_coefs);

            for (int ln = 0; ln <= 1; ++ln)
            {
                Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
                for (const int idx :
                     { u_idx, f_u_idx, u_exact_idx, p_idx, f_p_idx, p_exact_idx, r_u_idx, e_u_idx, r_p_idx, e_p_idx })
                {
                    level->allocatePatchData(idx, solution_time);
                }
            }

            // The exact solution and the right-hand side.
            muParserCartGridFunction u_fcn("u", app_initializer->getComponentDatabase("u"), grid_geometry);
            muParserCartGridFunction p_fcn("p", app_initializer->getComponentDatabase("p"), grid_geometry);
            muParserCartGridFunction f_u_fcn("f_u", app_initializer->getComponentDatabase("f_u"), grid_geometry);
            muParserCartGridFunction f_p_fcn("f_p", app_initializer->getComponentDatabase("f_p"), grid_geometry);
            u_fcn.setDataOnPatchHierarchy(u_exact_idx, u_exact_var, patch_hierarchy, solution_time);
            p_fcn.setDataOnPatchHierarchy(p_exact_idx, p_exact_var, patch_hierarchy, solution_time);
            f_u_fcn.setDataOnPatchHierarchy(f_u_idx, f_u_var, patch_hierarchy, solution_time);
            f_p_fcn.setDataOnPatchHierarchy(f_p_idx, f_p_var, patch_hierarchy, solution_time);

            // The solver solves A e = r with homogeneous boundary conditions, as the FAC strategies and the level
            // solvers of the integrators do. The program iterates x <- x + e for r = b - A x, in which b contains the
            // boundary data, until the residual has fallen by rel_residual_tol. The iteration is the same for every
            // solver.
            HierarchyMathOps hier_math_ops("hier_math_ops_" + name, patch_hierarchy);
            const int wgt_sc_idx = hier_math_ops.getSideWeightPatchDescriptorIndex();
            const int wgt_cc_idx = hier_math_ops.getCellWeightPatchDescriptorIndex();
            Pointer<StaggeredStokesPhysicalBoundaryHelper> bc_helper = new StaggeredStokesPhysicalBoundaryHelper();
            bc_helper->cacheBcCoefData(U_bc_coefs, solution_time, patch_hierarchy);
            const auto make_vector = [&](const std::string& vec_name,
                                         Pointer<SideVariable<NDIM, double>> u,
                                         const int u_data_idx,
                                         Pointer<CellVariable<NDIM, double>> p,
                                         const int p_data_idx,
                                         const int coarsest)
            {
                auto vec = std::make_unique<SAMRAIVectorReal<NDIM, double>>(vec_name, patch_hierarchy, coarsest, 1);
                vec->addComponent(u, u_data_idx, wgt_sc_idx);
                vec->addComponent(p, p_data_idx, wgt_cc_idx);
                return vec;
            };
            const auto x_all = make_vector("x_all", u_var, u_idx, p_var, p_idx, 0);
            const auto b_all = make_vector("b_all", f_u_var, f_u_idx, f_p_var, f_p_idx, 0);
            const auto r_all = make_vector("r_all", r_u_var, r_u_idx, r_p_var, r_p_idx, 0);
            const auto e_all = make_vector("e_all", e_u_var, e_u_idx, e_p_var, e_p_idx, 0);
            const auto r_solver = make_vector("r_solver", r_u_var, r_u_idx, r_p_var, r_p_idx, coarsest_ln);
            const auto e_solver = make_vector("e_solver", e_u_var, e_u_idx, e_p_var, e_p_idx, coarsest_ln);
            x_all->setToScalar(0.0, /*interior_only*/ false);
            e_all->setToScalar(0.0, /*interior_only*/ false);
            r_all->setToScalar(0.0, /*interior_only*/ false);

            PoissonSpecifications spec("spec");
            spec.setCConstant(C);
            spec.setDConstant(-ins_integrator->getStokesSpecifications()->getMu());

            // The boundary data move to the right-hand side.
            StaggeredStokesOperator bc_op("bc_op", /*homogeneous_bc*/ false);
            bc_op.setVelocityPoissonSpecifications(spec);
            bc_op.setPhysicalBcCoefs(U_bc_coefs, P_bc_coef);
            bc_op.setPhysicalBoundaryHelper(bc_helper);
            bc_op.setSolutionTime(solution_time);
            bc_op.setTimeInterval(solution_time, solution_time);
            bc_op.initializeOperatorState(*x_all, *b_all);
            bc_op.modifyRhsForBcs(*b_all);
            bc_op.deallocateOperatorState();

            StaggeredStokesOperator op("op", /*homogeneous_bc*/ true);
            op.setVelocityPoissonSpecifications(spec);
            op.setPhysicalBcCoefs(U_bc_coefs, P_bc_coef);
            op.setPhysicalBoundaryHelper(bc_helper);
            op.setSolutionTime(solution_time);
            op.setTimeInterval(solution_time, solution_time);
            op.initializeOperatorState(*x_all, *b_all);

            Pointer<StaggeredStokesSolver> solver =
                StaggeredStokesSolverManager::getManager()->allocateSolver("PETSC_KRYLOV_SOLVER",
                                                                           "solver_" + name,
                                                                           input_db->getDatabase("solver_db"),
                                                                           "solver_",
                                                                           precond_type,
                                                                           "precond_" + name,
                                                                           input_db->getDatabase("precond_db"),
                                                                           "precond_");
            solver->setVelocityPoissonSpecifications(spec);
            solver->setComponentsHaveNullSpace(false, false);
            solver->setPhysicalBcCoefs(U_bc_coefs, P_bc_coef);
            const std::vector<RobinBcCoefStrategy<NDIM>*> U_star_bc_coefs =
                ins_integrator->getIntermediateVelocityBoundaryConditions();
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                auto U_star_bc_coef = dynamic_cast<INSIntermediateVelocityBcCoef*>(U_star_bc_coefs[d]);
                U_star_bc_coef->setSolutionTime(solution_time);
                U_star_bc_coef->setTimeInterval(solution_time, solution_time);
            }
            auto Phi_bc_coef = dynamic_cast<INSProjectionBcCoef*>(ins_integrator->getProjectionBoundaryConditions());
            Phi_bc_coef->setSolutionTime(solution_time);
            Phi_bc_coef->setTimeInterval(solution_time, solution_time);
            Pointer<StaggeredStokesSolver> precond =
                dynamic_cast<KrylovLinearSolver*>(solver.getPointer())->getPreconditioner();
            precond->setPhysicalBcCoefs(U_star_bc_coefs, Phi_bc_coef);
            solver->setPhysicalBoundaryHelper(bc_helper);
            solver->setSolutionTime(solution_time);
            solver->setTimeInterval(solution_time, solution_time);
            solver->setHomogeneousBc(true);
            solver->initializeSolverState(*e_solver, *r_solver);

            int iterations = 0;
            bool converged = false;
            double r_norm = 0.0, r_norm_0 = 0.0;
            while (true)
            {
                op.apply(*x_all, *r_all);
                r_all->subtract(Pointer<SAMRAIVectorReal<NDIM, double>>(b_all.get(), false),
                                Pointer<SAMRAIVectorReal<NDIM, double>>(r_all.get(), false));
                r_norm = r_all->maxNorm();
                if (iterations == 0) r_norm_0 = r_norm;
                if (r_norm <= rel_residual_tol * r_norm_0)
                {
                    converged = true;
                    break;
                }
                if (iterations == max_iterations) break;
                e_all->setToScalar(0.0, /*interior_only*/ false);
                solver->solveSystem(*e_solver, *r_solver);
                x_all->add(Pointer<SAMRAIVectorReal<NDIM, double>>(x_all.get(), false),
                           Pointer<SAMRAIVectorReal<NDIM, double>>(e_all.get(), false));
                ++iterations;
            }
            solver->deallocateSolverState();
            op.deallocateOperatorState();

            // The solution has the prescribed normal velocities at the boundary.
            bc_helper->enforceNormalVelocityBoundaryConditions(
                u_idx, p_idx, U_bc_coefs, solution_time, /*homogeneous_bc*/ false);

            // The errors are the differences from the exact solution on the fine level, which covers the domain.
            HierarchySideDataOpsReal<NDIM, double> u_ops(patch_hierarchy, 0, 1);
            HierarchyCellDataOpsReal<NDIM, double> p_ops(patch_hierarchy, 0, 1);
            u_ops.subtract(u_idx, u_idx, u_exact_idx);
            p_ops.subtract(p_idx, p_idx, p_exact_idx);
            u_errors.push_back(error_norms(patch_hierarchy, u_var, u_idx, wgt_sc_idx));
            p_errors.push_back(error_norms(patch_hierarchy, p_var, p_idx, wgt_cc_idx));
            boundary_errors_list.push_back(boundary_errors(
                patch_hierarchy->getPatchLevel(1), u_idx, p_idx, ins_integrator->getStokesSpecifications()->getMu()));

            plog << std::setprecision(10) << "N = " << N << "\n"
                 << "  converged: " << (converged ? "yes" : "no") << "\n"
                 << "  velocity errors: max = " << u_errors.back().max << ", L2 = " << u_errors.back().l2
                 << ", L1 = " << u_errors.back().l1 << "\n"
                 << "  pressure errors: max = " << p_errors.back().max << ", L2 = " << p_errors.back().l2
                 << ", L1 = " << p_errors.back().l1 << "\n"
                 << "  errors in the cells next to x = 0: pressure max = " << boundary_errors_list.back().p_max
                 << ", normal stress max = " << boundary_errors_list.back().normal_stress_max << "\n";

            for (int ln = 0; ln <= 1; ++ln)
            {
                Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
                for (const int idx :
                     { u_idx, f_u_idx, u_exact_idx, p_idx, f_p_idx, p_exact_idx, r_u_idx, e_u_idx, r_p_idx, e_p_idx })
                {
                    level->deallocatePatchData(idx);
                }
            }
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
                 << ", L1 = " << order(p_errors[k - 1].l1, p_errors[k].l1) << "\n"
                 << "  next to x = 0: pressure max = "
                 << order(boundary_errors_list[k - 1].p_max, boundary_errors_list[k].p_max) << ", normal stress max = "
                 << order(boundary_errors_list[k - 1].normal_stress_max, boundary_errors_list[k].normal_stress_max)
                 << "\n";
        }
    } // cleanup dynamically allocated objects prior to shutdown
} // main
