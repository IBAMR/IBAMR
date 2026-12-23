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

#include <ibamr/StaggeredStokesPhysicalBoundaryHelper.h>
#include <ibamr/StaggeredStokesSolver.h>
#include <ibamr/StaggeredStokesSolverManager.h>

#include <ibtk/HierarchyMathOps.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/LinearSolver.h>
#include <ibtk/muParserCartGridFunction.h>

#include <BoxArray.h>
#include <CartesianGridGeometry.h>
#include <CellVariable.h>
#include <HierarchyCellDataOpsReal.h>
#include <HierarchySideDataOpsReal.h>
#include <LocationIndexRobinBcCoefs.h>
#include <PatchLevel.h>
#include <PoissonSpecifications.h>
#include <ProcessorMapping.h>
#include <SAMRAIVectorReal.h>
#include <SideVariable.h>
#include <VariableDatabase.h>

#include <cmath>
#include <iomanip>
#include <memory>
#include <string>
#include <vector>

#include "../tests.h"

#include <ibamr/app_namespaces.h>

// Solve with the null space declared by setComponentsHaveNullSpace(), initialize again after replacing level 1, and
// check that a solver on level 1 alone builds no null space.
int
main(int argc, char* argv[])
{
    IBTKInit init(argc, argv, MPI_COMM_WORLD);
    Pointer<AppInitializer> app = new AppInitializer(argc, argv, "output");
    Pointer<Database> input_db = app->getInputDatabase();
    Pointer<Database> test_db = input_db->getDatabase("test");
    const auto hierarchy_data = setup_hierarchy<NDIM>(app);
    Pointer<PatchHierarchy<NDIM>> hierarchy = std::get<0>(hierarchy_data);
    Pointer<CartesianGridGeometry<NDIM>> grid_geometry = hierarchy->getGridGeometry();

    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> ctx = var_db->getContext("krylov_flags");
    Pointer<SideVariable<NDIM, double>> u_var = new SideVariable<NDIM, double>("u");
    Pointer<SideVariable<NDIM, double>> f_u_var = new SideVariable<NDIM, double>("f_u");
    Pointer<CellVariable<NDIM, double>> p_var = new CellVariable<NDIM, double>("p");
    Pointer<CellVariable<NDIM, double>> f_p_var = new CellVariable<NDIM, double>("f_p");
    const IntVector<NDIM> gcw(1);
    const int u_idx = var_db->registerVariableAndContext(u_var, ctx, gcw);
    const int f_u_idx = var_db->registerVariableAndContext(f_u_var, ctx, gcw);
    const int p_idx = var_db->registerVariableAndContext(p_var, ctx, gcw);
    const int f_p_idx = var_db->registerVariableAndContext(f_p_var, ctx, gcw);
    for (int ln = 0; ln <= 1; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (const int idx : { u_idx, f_u_idx, p_idx, f_p_idx })
        {
            level->allocatePatchData(idx);
        }
    }
    // The vectors carry the composite control volumes, which a null space on two levels requires.
    HierarchyMathOps hier_math_ops("hier_math_ops", hierarchy);
    const int wgt_sc_idx = hier_math_ops.getSideWeightPatchDescriptorIndex();
    const int wgt_cc_idx = hier_math_ops.getCellWeightPatchDescriptorIndex();
    SAMRAIVectorReal<NDIM, double> x_vec("x", hierarchy, 0, 1), f_vec("f", hierarchy, 0, 1);
    x_vec.addComponent(u_var, u_idx, wgt_sc_idx);
    x_vec.addComponent(p_var, p_idx, wgt_cc_idx);
    f_vec.addComponent(f_u_var, f_u_idx, wgt_sc_idx);
    f_vec.addComponent(f_p_var, f_p_idx, wgt_cc_idx);
    x_vec.setToScalar(0.0, /*interior_only*/ false);
    f_vec.setToScalar(0.0, /*interior_only*/ false);
    muParserCartGridFunction f_u_fcn("f_u", test_db->getDatabase("f_u"), grid_geometry);
    f_u_fcn.setDataOnPatchHierarchy(f_u_idx, f_u_var, hierarchy, 0.0);

    std::vector<std::unique_ptr<LocationIndexRobinBcCoefs<NDIM>>> bc_storage;
    std::vector<RobinBcCoefStrategy<NDIM>*> u_bc_coefs(NDIM, nullptr);
    Pointer<StaggeredStokesPhysicalBoundaryHelper> bc_helper = new StaggeredStokesPhysicalBoundaryHelper();
    const auto make_solver = [&](const std::string& name)
    {
        Pointer<StaggeredStokesSolver> new_solver = StaggeredStokesSolverManager::getManager()->allocateSolver(
            StaggeredStokesSolverManager::PETSC_KRYLOV_SOLVER,
            name,
            input_db->getDatabase("KrylovSolver"),
            "solver_",
            StaggeredStokesSolverManager::LEVEL_RELAXATION_FAC_PRECONDITIONER,
            name + "_pc",
            input_db->getDatabase("FACPreconditioner"),
            "solver_pc_");
        PoissonSpecifications poisson_spec("poisson_spec");
        poisson_spec.setCConstant(1.0);
        poisson_spec.setDConstant(-1.0);
        new_solver->setVelocityPoissonSpecifications(poisson_spec);
        new_solver->setComponentsHaveNullSpace(false, true);
        new_solver->setPhysicalBcCoefs(std::vector<RobinBcCoefStrategy<NDIM>*>(NDIM, nullptr), nullptr);
        new_solver->setPhysicalBoundaryHelper(bc_helper);
        new_solver->setTimeInterval(0.0, 1.0);
        new_solver->setSolutionTime(1.0);
        return new_solver;
    };
    Pointer<StaggeredStokesSolver> solver = make_solver("solver");

    // The helper caches the homogeneous Dirichlet conditions that the solver assumes by default.
    for (int d = 0; d < NDIM; ++d)
    {
        bc_storage.push_back(std::make_unique<LocationIndexRobinBcCoefs<NDIM>>("u_bc_coefs", nullptr));
        for (int location = 0; location < 2 * NDIM; ++location)
        {
            bc_storage.back()->setBoundaryValue(location, 0.0);
        }
        u_bc_coefs[d] = bc_storage.back().get();
    }
    bc_helper->cacheBcCoefData(u_bc_coefs, 0.0, hierarchy);

    Pointer<LinearSolver> linear_solver = solver;
    HierarchySideDataOpsReal<NDIM, double> u_ops(hierarchy, 0, 1);
    HierarchyCellDataOpsReal<NDIM, double> p_ops(hierarchy, 0, 1);
    const auto report = [&]()
    {
        const double u_l2 = u_ops.L2Norm(u_idx), p_l2 = p_ops.L2Norm(p_idx);
        if (!std::isfinite(u_l2) || !std::isfinite(p_l2))
        {
            TBOX_ERROR("main():\n  the Stokes solve produced a nonfinite solution\n");
        }
        double p_mean = p_ops.integral(p_idx, wgt_cc_idx) / hier_math_ops.getVolumeOfPhysicalDomain();
        if (std::abs(p_mean) < 1.0e-10)
        {
            p_mean = 0.0;
        }
        plog << std::defaultfloat << std::setprecision(12) << "velocity: max norm = " << u_ops.maxNorm(u_idx)
             << ", L2 norm = " << u_l2 << '\n'
             << "pressure: max norm = " << p_ops.maxNorm(p_idx) << ", L2 norm = " << p_l2 << '\n'
             << "iterations = " << linear_solver->getNumIterations() << '\n'
             << "mean pressure = " << std::fixed << std::setprecision(10) << p_mean << '\n';
    };

    solver->initializeSolverState(x_vec, f_vec);
    solver->initializeSolverState(x_vec, f_vec);
    solver->solveSystem(x_vec, f_vec);
    report();

    // Replace level 1 by a new PatchLevel object with the same boxes, as a regrid may, deallocate the solver as FAC
    // does at its next initialization, and solve again.
    {
        Pointer<PatchLevel<NDIM>> old_level = hierarchy->getPatchLevel(1);
        const BoxArray<NDIM> boxes = old_level->getBoxes();
        const ProcessorMapping mapping = old_level->getProcessorMapping();
        hierarchy->makeNewPatchLevel(1, old_level->getRatio(), boxes, mapping);
    }
    solver->deallocateSolverState();
    for (const int idx : { u_idx, f_u_idx, p_idx, f_p_idx })
    {
        hierarchy->getPatchLevel(1)->allocatePatchData(idx);
    }
    hier_math_ops.setPatchHierarchy(hierarchy);
    hier_math_ops.resetLevels(0, 1);
    bc_helper->cacheBcCoefData(u_bc_coefs, 0.0, hierarchy);
    x_vec.setToScalar(0.0, /*interior_only*/ false);
    f_vec.setToScalar(0.0, /*interior_only*/ false);
    f_u_fcn.setDataOnPatchHierarchy(f_u_idx, f_u_var, hierarchy, 0.0);
    solver->initializeSolverState(x_vec, f_vec);
    solver->solveSystem(x_vec, f_vec);
    plog << "after the replacement of level 1\n";
    report();
    solver->deallocateSolverState();

    // A solver on level 1 alone, whose level has a coarse-fine boundary, builds no null space.
    SAMRAIVectorReal<NDIM, double> x1_vec("x1", hierarchy, 1, 1), f1_vec("f1", hierarchy, 1, 1);
    x1_vec.addComponent(u_var, u_idx, wgt_sc_idx);
    x1_vec.addComponent(p_var, p_idx, wgt_cc_idx);
    f1_vec.addComponent(f_u_var, f_u_idx, wgt_sc_idx);
    f1_vec.addComponent(f_p_var, f_p_idx, wgt_cc_idx);
    Pointer<StaggeredStokesSolver> solver1 = make_solver("solver1");
    Pointer<LinearSolver> linear_solver1 = solver1;
    solver1->initializeSolverState(x1_vec, f1_vec);
    plog << "level 1 alone: null space vectors = " << linear_solver1->getNullSpaceBasisVectors().size() << '\n';
    solver1->deallocateSolverState();
    return 0;
}
