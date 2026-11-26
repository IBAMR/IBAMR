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

#include <ibamr/StaggeredStokesPETScLevelSolver.h>
#include <ibamr/StaggeredStokesPETScVecUtilities.h>
#include <ibamr/StaggeredStokesPhysicalBoundaryHelper.h>

#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_CHKERRQ.h>

#include <tbox/Database.h>

#include <CellData.h>
#include <CellVariable.h>
#include <LocationIndexRobinBcCoefs.h>
#include <PoissonSpecifications.h>
#include <SAMRAIVectorReal.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideVariable.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>

#include "../tests.h"

#include <ibamr/app_namespaces.h>

namespace
{
double
norm_inf(Vec x)
{
    PetscReal value = 0.0;
    const int ierr = VecNorm(x, NORM_INFINITY, &value);
    IBTK_CHKERRQ(ierr);
    return value;
}
} // namespace

// Solve a Stokes problem whose exact solution is a constant velocity with
// nonhomogeneous Dirichlet values on every face. The solution depends on the
// boundary data only through the boundary-adjusted right-hand side.
int
main(int argc, char* argv[])
{
    IBTKInit init(argc, argv, MPI_COMM_WORLD);
    Pointer<Logger::Appender> appender = new TestAppender();
    Logger::getInstance()->setAbortAppender(appender);
    Pointer<AppInitializer> app = new AppInitializer(argc, argv, "output");
    const auto hierarchy_data = setup_hierarchy<NDIM>(app);
    Pointer<PatchHierarchy<NDIM>> hierarchy = std::get<0>(hierarchy_data);
    VariableDatabase<NDIM>* variables = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> context = variables->getContext("boundary_rhs_test");
    Pointer<SideVariable<NDIM, double>> u = new SideVariable<NDIM, double>("u");
    Pointer<CellVariable<NDIM, double>> p = new CellVariable<NDIM, double>("p");
    Pointer<SideVariable<NDIM, double>> f = new SideVariable<NDIM, double>("f");
    Pointer<CellVariable<NDIM, double>> h = new CellVariable<NDIM, double>("h");
    Pointer<SideVariable<NDIM, int>> u_dof = new SideVariable<NDIM, int>("u_dof");
    Pointer<CellVariable<NDIM, int>> p_dof = new CellVariable<NDIM, int>("p_dof");
    const int ui = variables->registerVariableAndContext(u, context, IntVector<NDIM>(1));
    const int pi = variables->registerVariableAndContext(p, context, IntVector<NDIM>(1));
    const int fi = variables->registerVariableAndContext(f, context, IntVector<NDIM>(1));
    const int hi = variables->registerVariableAndContext(h, context, IntVector<NDIM>(1));
    const int udi = variables->registerVariableAndContext(u_dof, context, IntVector<NDIM>(1));
    const int pdi = variables->registerVariableAndContext(p_dof, context, IntVector<NDIM>(1));

    PoissonSpecifications coefficients("coefficients");
    coefficients.setCConstant(1.0);
    coefficients.setDConstant(-1.0);
    std::vector<std::unique_ptr<LocationIndexRobinBcCoefs<NDIM>>> bc_storage;
    std::vector<RobinBcCoefStrategy<NDIM>*> bcs(NDIM, nullptr);
    for (int axis = 0; axis < NDIM; ++axis)
    {
        bc_storage.push_back(std::make_unique<LocationIndexRobinBcCoefs<NDIM>>("bc", nullptr));
        for (int face = 0; face < 2 * NDIM; ++face)
        {
            bc_storage.back()->setBoundaryValue(face, axis + 1.0);
        }
        bcs[axis] = bc_storage.back().get();
    }
    Pointer<StaggeredStokesPhysicalBoundaryHelper> helper = new StaggeredStokesPhysicalBoundaryHelper();
    helper->cacheBcCoefData(bcs, 0.0, hierarchy);
    // Apply the same configuration to every solver in this program.
    auto configure = [&](StaggeredStokesPETScLevelSolver& s)
    {
        s.setVelocityPoissonSpecifications(coefficients);
        s.setComponentsHaveNullSpace(false, true);
        s.setPhysicalBcCoefs(bcs, nullptr);
        s.setPhysicalBoundaryHelper(helper);
        s.setHomogeneousBc(false);
    };
    StaggeredStokesPETScLevelSolver solver(
        "boundary_rhs_solver", app->getInputDatabase()->getDatabase("solver_db"), "boundary_rhs_");
    configure(solver);

    // PETSc counts its allocations only when it traces them (a debugging build or -malloc_debug).
    PetscBool malloc_traced = PETSC_FALSE, each_call = PETSC_FALSE, initialize_nan = PETSC_FALSE;
    const int debug_ierr = PetscMallocGetDebug(&malloc_traced, &each_call, &initialize_nan);
    IBTK_CHKERRQ(debug_ierr);
    if (!malloc_traced)
    {
        std::cout << "PETSc does not trace its allocations, so the memory checks are skipped.\n";
    }

    // Use the solver on each level of the hierarchy in turn. Each solve initializes and deallocates the solver state
    // again.
    const int n_solves = app->getInputDatabase()->getIntegerWithDefault("n_solves", 1);
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (int index : { ui, pi, fi, hi, udi, pdi })
        {
            level->allocatePatchData(index);
        }
        SAMRAIVectorReal<NDIM, double> x("x", hierarchy, ln, ln), b("b", hierarchy, ln, ln);
        x.addComponent(u, ui);
        x.addComponent(p, pi);
        b.addComponent(f, fi);
        b.addComponent(h, hi);
        x.setToScalar(0.0);
        b.setToScalar(0.0);

        // Velocity component axis is the constant axis + 1, which solves -Laplace(u) + u + grad(p) = f with p = 0 and
        // f = u.
        for (PatchLevel<NDIM>::Iterator patch_number(level); patch_number; patch_number++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(patch_number());
            Pointer<SideData<NDIM, double>> force = patch->getPatchData(fi);
            for (int axis = 0; axis < NDIM; ++axis)
            {
                const Box<NDIM> box = SideGeometry<NDIM>::toSideBox(patch->getBox(), axis);
                for (Box<NDIM>::Iterator it(box); it; it++)
                {
                    (*force)(SideIndex<NDIM>(it(), axis, SideIndex<NDIM>::Lower)) = axis + 1.0;
                }
            }
        }

        std::vector<int> dofs;
        StaggeredStokesPETScVecUtilities::constructPatchLevelDOFIndices(dofs, udi, pdi, level);
        Vec expected = nullptr, actual = nullptr;
        int ierr = VecCreateMPI(PETSC_COMM_WORLD, dofs[IBTK_MPI::getRank()], PETSC_DETERMINE, &expected);
        IBTK_CHKERRQ(ierr);
        ierr = VecDuplicate(expected, &actual);
        IBTK_CHKERRQ(ierr);
        StaggeredStokesPETScVecUtilities::copyToPatchLevelVec(expected, fi, udi, hi, pdi, level);

        // Solve once with a second solver on each level so that PETSc's one-time allocations do not count below.
        {
            StaggeredStokesPETScLevelSolver warm_up(
                "boundary_rhs_solver", app->getInputDatabase()->getDatabase("solver_db"), "boundary_rhs_");
            configure(warm_up);
            x.setToScalar(0.0);
            warm_up.initializeSolverState(x, b);
            if (!warm_up.solveSystem(x, b))
            {
                TBOX_ERROR("The solver did not converge.\n");
            }
            warm_up.deallocateSolverState();
        }

        for (int solve = 0; solve < n_solves; ++solve)
        {
            x.setToScalar(0.0);
            // Initialization, the solve, and deallocation must leave no PETSc memory allocated.
            PetscLogDouble before = 0.0, after = 0.0;
            ierr = PetscMallocGetCurrentUsage(&before);
            IBTK_CHKERRQ(ierr);
            solver.initializeSolverState(x, b);
            if (!solver.solveSystem(x, b))
            {
                TBOX_ERROR("The solver did not converge.\n");
            }
            solver.deallocateSolverState();
            ierr = PetscMallocGetCurrentUsage(&after);
            IBTK_CHKERRQ(ierr);
            if (malloc_traced && after > before)
            {
                TBOX_ERROR("deallocateSolverState() left " << after - before << " bytes allocated.\n");
            }
            StaggeredStokesPETScVecUtilities::copyToPatchLevelVec(actual, ui, udi, pi, pdi, level);
            const double solution_norm = norm_inf(actual);
            ierr = VecAXPY(actual, -1.0, expected);
            IBTK_CHKERRQ(ierr);
            const double error = norm_inf(actual);
            if (!(std::isfinite(error) && error < 1.0e-9))
            {
                TBOX_ERROR("The error in the solution is " << error << ".\n");
            }
            plog << "solution_norm = " << solution_norm << '\n';
        }
        ierr = VecDestroy(&expected);
        IBTK_CHKERRQ(ierr);
        ierr = VecDestroy(&actual);
        IBTK_CHKERRQ(ierr);
    }
    return 0;
}
