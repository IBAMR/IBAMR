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

#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <CellVariable.h>
#include <HierarchyCellDataOpsReal.h>
#include <LocationIndexRobinBcCoefs.h>
#include <PoissonSpecifications.h>
#include <SAMRAIVectorReal.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideVariable.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <cmath>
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

// Solve a Stokes problem whose exact solution is a velocity linear in x with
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

    // Velocity component 0 is 1 + outflow_velocity * x, and the fluid source -div u = h is -source_strength.
    Pointer<Database> test_db = app->getInputDatabase()->getDatabase("test");
    const double outflow_velocity = test_db->getDoubleWithDefault("outflow_velocity", 0.0);
    const double source_strength = test_db->getDoubleWithDefault("source_strength", 0.0);

    StaggeredStokesPETScLevelSolver solver(
        "boundary_rhs_solver", app->getInputDatabase()->getDatabase("solver_db"), "boundary_rhs_");
    PoissonSpecifications coefficients("coefficients");
    coefficients.setCConstant(1.0);
    coefficients.setDConstant(-1.0);
    solver.setVelocityPoissonSpecifications(coefficients);
    solver.setComponentsHaveNullSpace(false, true);
    std::vector<std::unique_ptr<LocationIndexRobinBcCoefs<NDIM>>> bc_storage;
    std::vector<RobinBcCoefStrategy<NDIM>*> bcs(NDIM, nullptr);
    for (int axis = 0; axis < NDIM; ++axis)
    {
        bc_storage.push_back(std::make_unique<LocationIndexRobinBcCoefs<NDIM>>("bc", nullptr));
        for (int face = 0; face < 2 * NDIM; ++face)
        {
            bc_storage.back()->setBoundaryValue(face, axis + 1.0 + (axis == 0 && face == 1 ? outflow_velocity : 0.0));
        }
        bcs[axis] = bc_storage.back().get();
    }
    Pointer<StaggeredStokesPhysicalBoundaryHelper> helper = new StaggeredStokesPhysicalBoundaryHelper();
    helper->cacheBcCoefData(bcs, 0.0, hierarchy);
    solver.setPhysicalBcCoefs(bcs, nullptr);
    solver.setPhysicalBoundaryHelper(helper);
    solver.setHomogeneousBc(false);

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

        // Velocity component axis is axis + 1, plus outflow_velocity * x for axis 0, which solves
        // -Laplace(u) + u + grad(p) = f with p = 0 and f = u.
        for (PatchLevel<NDIM>::Iterator patch_number(level); patch_number; patch_number++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(patch_number());
            Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            Pointer<SideData<NDIM, double>> force = patch->getPatchData(fi);
            for (int axis = 0; axis < NDIM; ++axis)
            {
                const Box<NDIM> box = SideGeometry<NDIM>::toSideBox(patch->getBox(), axis);
                for (Box<NDIM>::Iterator it(box); it; it++)
                {
                    const double x = pgeom->getXLower()[0] + (it()(0) - patch->getBox().lower(0)) * pgeom->getDx()[0];
                    (*force)(SideIndex<NDIM>(it(), axis, SideIndex<NDIM>::Lower)) =
                        axis + 1.0 + (axis == 0 ? outflow_velocity * x : 0.0);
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
        HierarchyCellDataOpsReal<NDIM, double>(hierarchy, ln, ln).setToScalar(hi, -source_strength);

        for (int solve = 0; solve < n_solves; ++solve)
        {
            x.setToScalar(0.0);
            solver.initializeSolverState(x, b);
            if (!solver.solveSystem(x, b))
            {
                TBOX_ERROR("The solver did not converge.\n");
            }
            solver.deallocateSolverState();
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
