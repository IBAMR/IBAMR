// ---------------------------------------------------------------------
//
// Copyright (c) 2019 - 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

// Config files

#include <SAMRAI_config.h>

// Headers for basic PETSc objects
#include <petscsys.h>

// Headers for major SAMRAI objects
#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <StandardTagAndInitialize.h>

// Headers for application-specific algorithm/data structure objects
#include <ibtk/AppInitializer.h>
#include <ibtk/FACPreconditioner.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/KrylovLinearSolver.h>
#include <ibtk/SCLaplaceOperator.h>
#include <ibtk/SCPoissonSolverManager.h>
#include <ibtk/SideNoCornersFillPattern.h>
#include <ibtk/muParserCartGridFunction.h>

#include <tbox/Logger.h>

#include <LocationIndexRobinBcCoefs.h>

#include "../coarse_fine_ghost_values.h"
#include "../tests.h"

// Set up application namespace declarations
#include <ibtk/app_namespaces.h>

// Solve C*u + D*Laplacian(u) = f with a side-centered solver. Because the discrete operator generates the right-hand
// side, the error is the algebraic error of the solver. With test::check_coarse_fine_ghost_values, compare instead the
// coarse-fine ghost values of the FAC smoother with those of the ghost cell fill of the residual on a two-level
// hierarchy, also next to the physical boundaries with test::compare_near_physical_boundaries, except on the faces on a
// physical boundary normal to it, which the smoother masks as Dirichlet rows.

int
main(int argc, char* argv[])
{
    // Initialize IBAMR and libraries. Deinitialization is handled by this object as well.
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    // Do not print file names or line numbers to the output file.
    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);

    // prevent a warning about timer initializations
    TimerManager::createManager(nullptr);
    { // cleanup dynamically allocated objects prior to shutdown

        // Parse command line options, set some standard options from the input
        // file, and enable file logging.
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "sc_poisson.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        Pointer<Database> test_db = input_db->isDatabase("test") ? input_db->getDatabase("test") : nullptr;
        const bool check_coarse_fine_ghost_values =
            test_db && test_db->getBoolWithDefault("check_coarse_fine_ghost_values", false);

        // Create major algorithm and data objects that comprise the
        // application.  These objects are configured from the input database.
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<StandardTagAndInitialize<NDIM>> error_detector = new StandardTagAndInitialize<NDIM>(
            "StandardTagAndInitialize", nullptr, app_initializer->getComponentDatabase("StandardTagAndInitialize"));
        Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
        Pointer<LoadBalancer<NDIM>> load_balancer =
            new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
        Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
            new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                        app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                        error_detector,
                                        box_generator,
                                        load_balancer);

        // Create variables and register them with the variable database.
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<VariableContext> ctx = var_db->getContext("context");

        Pointer<SideVariable<NDIM, double>> u_sc_var = new SideVariable<NDIM, double>("u_sc");
        Pointer<SideVariable<NDIM, double>> f_sc_var = new SideVariable<NDIM, double>("f_sc");
        Pointer<SideVariable<NDIM, double>> e_sc_var = new SideVariable<NDIM, double>("e_sc");
        Pointer<SideVariable<NDIM, double>> r_sc_var = new SideVariable<NDIM, double>("r_sc");

        const int u_sc_idx = var_db->registerVariableAndContext(u_sc_var, ctx, IntVector<NDIM>(1));
        const int f_sc_idx = var_db->registerVariableAndContext(f_sc_var, ctx, IntVector<NDIM>(1));
        const int e_sc_idx = var_db->registerVariableAndContext(e_sc_var, ctx, IntVector<NDIM>(1));
        const int r_sc_idx = var_db->registerVariableAndContext(r_sc_var, ctx, IntVector<NDIM>(1));

        // Initialize the AMR patch hierarchy.
        gridding_algorithm->makeCoarsestLevel(patch_hierarchy, 0.0);
        int tag_buffer = 1;
        int level_number = 0;
        bool done = false;
        while (!done && (gridding_algorithm->levelCanBeRefined(level_number)))
        {
            gridding_algorithm->makeFinerLevel(patch_hierarchy, 0.0, 0.0, tag_buffer);
            done = !patch_hierarchy->finerLevelExists(level_number);
            ++level_number;
        }

        // Allocate data on each level of the patch hierarchy.
        for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            level->allocatePatchData(u_sc_idx, 0.0);
            level->allocatePatchData(f_sc_idx, 0.0);
            level->allocatePatchData(e_sc_idx, 0.0);
            level->allocatePatchData(r_sc_idx, 0.0);
        }

        // Set up vector objects.
        HierarchyMathOps hier_math_ops("hier_math_ops", patch_hierarchy);
        const int h_sc_idx = hier_math_ops.getSideWeightPatchDescriptorIndex();

        SAMRAIVectorReal<NDIM, double> u_vec("u", patch_hierarchy, 0, patch_hierarchy->getFinestLevelNumber());
        SAMRAIVectorReal<NDIM, double> f_vec("f", patch_hierarchy, 0, patch_hierarchy->getFinestLevelNumber());
        SAMRAIVectorReal<NDIM, double> e_vec("e", patch_hierarchy, 0, patch_hierarchy->getFinestLevelNumber());
        SAMRAIVectorReal<NDIM, double> r_vec("r", patch_hierarchy, 0, patch_hierarchy->getFinestLevelNumber());

        u_vec.addComponent(u_sc_var, u_sc_idx, h_sc_idx);
        f_vec.addComponent(f_sc_var, f_sc_idx, h_sc_idx);
        e_vec.addComponent(e_sc_var, e_sc_idx, h_sc_idx);
        r_vec.addComponent(r_sc_var, r_sc_idx, h_sc_idx);

        u_vec.setToScalar(0.0);
        f_vec.setToScalar(0.0);
        e_vec.setToScalar(0.0);
        r_vec.setToScalar(0.0);

        // Set up the exact solution.
        muParserCartGridFunction u_fcn("u", app_initializer->getComponentDatabase("u"), grid_geometry);
        u_fcn.setDataOnPatchHierarchy(e_sc_idx, e_sc_var, patch_hierarchy, 0.0);

        // Set up the Poisson operator and generate the right-hand side from the exact solution.
        PoissonSpecifications poisson_spec("poisson_spec");
        poisson_spec.setCConstant(input_db->getDouble("C"));
        poisson_spec.setDConstant(input_db->getDouble("D"));
        // The comparison of ghost values needs homogeneous Dirichlet condition objects for the ghost cell fill.
        LocationIndexRobinBcCoefs<NDIM> dirichlet_bc_coef("dirichlet_bc_coef", nullptr);
        for (int location = 0; location < 2 * NDIM; ++location)
        {
            dirichlet_bc_coef.setBoundaryValue(location, 0.0);
        }
        const vector<RobinBcCoefStrategy<NDIM>*> bc_coefs(
            NDIM, check_coarse_fine_ghost_values ? &dirichlet_bc_coef : nullptr);
        Pointer<Database> laplace_db =
            input_db->isDatabase("laplace_op") ? input_db->getDatabase("laplace_op") : nullptr;
        SCLaplaceOperator laplace_op("laplace_op", laplace_db);
        laplace_op.setPoissonSpecifications(poisson_spec);
        laplace_op.setPhysicalBcCoefs(bc_coefs);
        laplace_op.initializeOperatorState(u_vec, f_vec);
        laplace_op.apply(e_vec, f_vec);

        // Set up the Poisson solver.
        string solver_type = input_db->getString("solver_type");
        Pointer<Database> solver_db = input_db->getDatabase("solver_db");
        string precond_type = input_db->getString("precond_type");
        Pointer<Database> precond_db = input_db->getDatabase("precond_db");
        Pointer<PoissonSolver> poisson_solver = SCPoissonSolverManager::getManager()->allocateSolver(
            solver_type, "poisson_solver", solver_db, "", precond_type, "poisson_precond", precond_db, "");
        // The optional input "patch_data_coefficient" ("C" or "D") gives the solver, but not laplace_op, that
        // coefficient as patch data.
        PoissonSpecifications solver_spec("solver_spec", poisson_spec);
        if (input_db->keyExists("patch_data_coefficient"))
        {
            Pointer<SideVariable<NDIM, double>> coef_var = new SideVariable<NDIM, double>("coef", 1);
            const int coef_idx = var_db->registerVariableAndContext(coef_var, ctx, IntVector<NDIM>(0));
            const string coef_name = input_db->getString("patch_data_coefficient");
            if (coef_name == "C")
            {
                solver_spec.setCPatchDataId(coef_idx);
            }
            else if (coef_name == "D")
            {
                solver_spec.setDPatchDataId(coef_idx);
            }
            else
            {
                TBOX_ERROR("unknown patch_data_coefficient: " << coef_name << "\n");
            }
        }
        poisson_solver->setPoissonSpecifications(solver_spec);
        poisson_solver->setPhysicalBcCoefs(bc_coefs);
        poisson_solver->initializeSolverState(u_vec, f_vec);

        if (check_coarse_fine_ghost_values)
        {
            Pointer<KrylovLinearSolver> krylov_solver = poisson_solver;
            if (!krylov_solver) TBOX_ERROR("test::check_coarse_fine_ghost_values requires a Krylov solver\n");
            Pointer<FACPreconditioner> fac_preconditioner = krylov_solver->getPreconditioner();
            if (!fac_preconditioner) TBOX_ERROR("test::check_coarse_fine_ghost_values requires a FAC preconditioner\n");
            const coarse_fine_ghost_values::NearPhysicalBoundary near_boundary =
                test_db->getBoolWithDefault("compare_near_physical_boundaries", false) ?
                    coarse_fine_ghost_values::NearPhysicalBoundary::EXCEPT_NORMAL_FACES :
                    coarse_fine_ghost_values::NearPhysicalBoundary::NONE;
            coarse_fine_ghost_values::compare_fac_coarse_fine_ghost_values(
                fac_preconditioner->getFACPreconditionerStrategy(),
                u_vec,
                f_vec,
                bc_coefs,
                new SideNoCornersFillPattern(1, /*overwrite_interior*/ false),
                near_boundary);
            return 0;
        }

        // Solve C*u + D*Laplacian(u) = f.
        u_vec.setToScalar(0.0);
        poisson_solver->solveSystem(u_vec, f_vec);

        // Compute error and print error norms.
        e_vec.subtract(Pointer<SAMRAIVectorReal<NDIM, double>>(&e_vec, false),
                       Pointer<SAMRAIVectorReal<NDIM, double>>(&u_vec, false));
        plog << "|e|_oo = " << e_vec.maxNorm() << "\n";
        plog << "|e|_2  = " << e_vec.L2Norm() << "\n";
        plog << "|e|_1  = " << e_vec.L1Norm() << "\n";

        // Compute the residual and print residual norms.
        laplace_op.apply(u_vec, r_vec);
        r_vec.subtract(Pointer<SAMRAIVectorReal<NDIM, double>>(&f_vec, false),
                       Pointer<SAMRAIVectorReal<NDIM, double>>(&r_vec, false));
        plog << "|r|_oo = " << r_vec.maxNorm() << "\n";
        plog << "|r|_2  = " << r_vec.L2Norm() << "\n";
        plog << "|r|_1  = " << r_vec.L1Norm() << "\n";
    } // cleanup dynamically allocated objects prior to shutdown
} // main
