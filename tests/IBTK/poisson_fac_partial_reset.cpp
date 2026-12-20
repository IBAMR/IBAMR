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

#include <ibtk/AppInitializer.h>
#include <ibtk/CCPoissonSolverManager.h>
#include <ibtk/FACPreconditioner.h>
#include <ibtk/HierarchyMathOps.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/KrylovLinearSolver.h>
#include <ibtk/PoissonFACPreconditionerStrategy.h>
#include <ibtk/muParserCartGridFunction.h>

#include <tbox/Database.h>

#include <CellVariable.h>
#include <PoissonSpecifications.h>
#include <SAMRAIVectorReal.h>
#include <VariableDatabase.h>

#include <string>
#include <vector>

#include "../tests.h"

#include <ibtk/app_namespaces.h>

// Solve a cell-centered Poisson problem by a Krylov solver with a FAC preconditioner, re-initialize the FAC operator on
// the levels test::reset_levels only, and solve again. The levels that are not reset keep their schedules, so the
// error norms of the two solves are identical.
int
main(int argc, char* argv[])
{
    IBTKInit init(argc, argv, MPI_COMM_WORLD);
    Pointer<AppInitializer> app = new AppInitializer(argc, argv, "output");
    Pointer<Database> input_db = app->getInputDatabase();
    const auto hierarchy_data = setup_hierarchy<NDIM>(app);
    Pointer<PatchHierarchy<NDIM>> hierarchy = std::get<0>(hierarchy_data);
    Pointer<CartesianGridGeometry<NDIM>> grid_geometry = hierarchy->getGridGeometry();
    const int finest_ln = hierarchy->getFinestLevelNumber();

    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> context = var_db->getContext("poisson_fac_partial_reset");
    Pointer<CellVariable<NDIM, double>> u_var = new CellVariable<NDIM, double>("u");
    Pointer<CellVariable<NDIM, double>> f_var = new CellVariable<NDIM, double>("f");
    Pointer<CellVariable<NDIM, double>> e_var = new CellVariable<NDIM, double>("e");
    const int u_idx = var_db->registerVariableAndContext(u_var, context, IntVector<NDIM>(1));
    const int f_idx = var_db->registerVariableAndContext(f_var, context, IntVector<NDIM>(1));
    const int e_idx = var_db->registerVariableAndContext(e_var, context, IntVector<NDIM>(1));
    for (int ln = 0; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        level->allocatePatchData(u_idx);
        level->allocatePatchData(f_idx);
        level->allocatePatchData(e_idx);
    }

    HierarchyMathOps hier_math_ops("hier_math_ops", hierarchy);
    const int wgt_idx = hier_math_ops.getCellWeightPatchDescriptorIndex();
    SAMRAIVectorReal<NDIM, double> u_vec("u", hierarchy, 0, finest_ln), f_vec("f", hierarchy, 0, finest_ln),
        e_vec("e", hierarchy, 0, finest_ln);
    u_vec.addComponent(u_var, u_idx, wgt_idx);
    f_vec.addComponent(f_var, f_idx, wgt_idx);
    e_vec.addComponent(e_var, e_idx, wgt_idx);

    // Subtract the mean of f, as poisson_01 does, with e holding the constant one.
    muParserCartGridFunction u_fcn("u", app->getComponentDatabase("u"), grid_geometry);
    muParserCartGridFunction f_fcn("f", app->getComponentDatabase("f"), grid_geometry);
    f_fcn.setDataOnPatchHierarchy(f_idx, f_var, hierarchy, 0.0);
    e_vec.setToScalar(1.0);
    f_vec.addScalar(Pointer<SAMRAIVectorReal<NDIM, double>>(&f_vec, false),
                    -f_vec.dot(Pointer<SAMRAIVectorReal<NDIM, double>>(&e_vec, false)) /
                        e_vec.dot(Pointer<SAMRAIVectorReal<NDIM, double>>(&e_vec, false)));

    PoissonSpecifications poisson_spec("poisson_spec");
    poisson_spec.setCZero();
    poisson_spec.setDConstant(-1.0);
    const std::vector<RobinBcCoefStrategy<NDIM>*> bc_coefs(1, nullptr);
    Pointer<PoissonSolver> poisson_solver =
        CCPoissonSolverManager::getManager()->allocateSolver(input_db->getString("solver_type"),
                                                             "poisson_solver",
                                                             input_db->getDatabase("solver_db"),
                                                             "",
                                                             input_db->getString("precond_type"),
                                                             "poisson_precond",
                                                             input_db->getDatabase("precond_db"),
                                                             "");
    poisson_solver->setPoissonSpecifications(poisson_spec);
    poisson_solver->setPhysicalBcCoefs(bc_coefs);
    poisson_solver->initializeSolverState(u_vec, f_vec);
    Pointer<KrylovLinearSolver> krylov_solver = poisson_solver;
    TBOX_ASSERT(krylov_solver);
    Pointer<FACPreconditioner> fac_preconditioner = krylov_solver->getPreconditioner();
    TBOX_ASSERT(fac_preconditioner);
    Pointer<PoissonFACPreconditionerStrategy> fac_strategy = fac_preconditioner->getFACPreconditionerStrategy();
    int reset_levels[2];
    input_db->getDatabase("test")->getIntegerArray("reset_levels", reset_levels, 2);

    for (int solve = 0; solve < 2; ++solve)
    {
        if (solve == 1)
        {
            fac_strategy->setResetLevels(reset_levels[0], reset_levels[1]);
            fac_strategy->initializeOperatorState(u_vec, f_vec);
            plog << "after re-initializing levels " << reset_levels[0] << " to " << reset_levels[1] << ":\n";
        }
        u_vec.setToScalar(0.0);
        poisson_solver->solveSystem(u_vec, f_vec);
        u_fcn.setDataOnPatchHierarchy(e_idx, e_var, hierarchy, 0.0);
        e_vec.subtract(Pointer<SAMRAIVectorReal<NDIM, double>>(&e_vec, false),
                       Pointer<SAMRAIVectorReal<NDIM, double>>(&u_vec, false));
        plog << "|e|_oo = " << e_vec.maxNorm() << "\n";
        plog << "|e|_2  = " << e_vec.L2Norm() << "\n";
        plog << "|e|_1  = " << e_vec.L1Norm() << "\n";
    }
    return 0;
}
