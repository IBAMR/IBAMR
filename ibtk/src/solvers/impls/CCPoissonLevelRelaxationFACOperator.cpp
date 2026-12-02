// ---------------------------------------------------------------------
//
// Copyright (c) 2015 - 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/CCPoissonLevelRelaxationFACOperator.h>
#include <ibtk/CCPoissonSolverManager.h>
#include <ibtk/CartCellRobinPhysBdryOp.h>
#include <ibtk/CellNoCornersFillPattern.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/HierarchyMathOps.h>
#include <ibtk/LinearSolver.h>
#include <ibtk/PETScKrylovLinearSolver.h>
#include <ibtk/PETScLevelSolver.h>
#include <ibtk/PoissonFACPreconditionerStrategy.h>
#include <ibtk/PoissonSolver.h>
#include <ibtk/RobinPhysBdryPatchStrategy.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/solver_utilities.h>

#include <tbox/Array.h>
#include <tbox/Database.h>
#include <tbox/MemoryDatabase.h>
#include <tbox/Pointer.h>
#include <tbox/Timer.h>
#include <tbox/Utilities.h>

#include <petscksp.h>

#include <Box.h>
#include <CellData.h>
#include <CellDataFactory.h>
#include <CellVariable.h>
#include <HierarchyDataOpsReal.h>
#include <MultiblockDataTranslator.h>
#include <Patch.h>
#include <PatchDescriptor.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <PoissonSpecifications.h>
#include <SAMRAIVectorReal.h>
#include <VariableFillPattern.h>

#include <algorithm>
#include <memory>
#include <ostream>
#include <string>
#include <string_view>
#include <vector>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Timers.
static Timer* t_smooth_error;
static Timer* t_solve_coarsest_level;
static Timer* t_compute_residual;

// Default data depth.
static const int DEFAULT_DATA_DEPTH = 1;

// Number of ghosts cells used for each variable quantity.
static const int CELLG = 1;
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

CCPoissonLevelRelaxationFACOperator::CCPoissonLevelRelaxationFACOperator(const std::string& object_name,
                                                                         const Pointer<Database> input_db,
                                                                         const std::string& default_options_prefix)
    : PoissonFACPreconditionerStrategy(
          object_name,
          new CellVariable<NDIM, double>(object_name + "::cell_scratch", DEFAULT_DATA_DEPTH),
          CELLG,
          input_db,
          default_options_prefix),
      d_level_solver_default_options_prefix(default_options_prefix + "level_")
{
    // Set some default values.
    d_prolongation_method = "LINEAR_REFINE";
    d_restriction_method = "CONSERVATIVE_COARSEN";
    d_level_solver_db = new MemoryDatabase(object_name + "::level_solver_db");
    d_coarse_solver_type = CCPoissonSolverManager::PETSC_LEVEL_SOLVER;
    d_coarse_solver_default_options_prefix = default_options_prefix + "level_0_";
    d_coarse_solver_max_iterations = 1;
    d_coarse_solver_db = new MemoryDatabase(object_name + "::coarse_solver_db");

    // Get values from the input database.
    if (input_db)
    {
        if (input_db->keyExists("prolongation_method"))
            d_prolongation_method = input_db->getString("prolongation_method");
        if (input_db->keyExists("restriction_method")) d_restriction_method = input_db->getString("restriction_method");
        if (input_db->keyExists("level_solver_type")) d_level_solver_type = input_db->getString("level_solver_type");
        if (input_db->keyExists("level_solver_rel_residual_tol"))
            d_level_solver_rel_residual_tol = input_db->getDouble("level_solver_rel_residual_tol");
        if (input_db->keyExists("level_solver_abs_residual_tol"))
            d_level_solver_abs_residual_tol = input_db->getDouble("level_solver_abs_residual_tol");
        if (input_db->keyExists("level_solver_max_iterations"))
            d_level_solver_max_iterations = input_db->getInteger("level_solver_max_iterations");
        if (input_db->isDatabase("level_solver_db"))
        {
            d_level_solver_db = input_db->getDatabase("level_solver_db");
        }
        if (input_db->keyExists("coarse_solver_type")) d_coarse_solver_type = input_db->getString("coarse_solver_type");
        if (input_db->keyExists("coarse_solver_rel_residual_tol"))
            d_coarse_solver_rel_residual_tol = input_db->getDouble("coarse_solver_rel_residual_tol");
        if (input_db->keyExists("coarse_solver_abs_residual_tol"))
            d_coarse_solver_abs_residual_tol = input_db->getDouble("coarse_solver_abs_residual_tol");
        if (input_db->keyExists("coarse_solver_max_iterations"))
            d_coarse_solver_max_iterations = input_db->getInteger("coarse_solver_max_iterations");
        if (input_db->isDatabase("coarse_solver_db"))
        {
            d_coarse_solver_db = input_db->getDatabase("coarse_solver_db");
        }
    }

    // Configure the coarse level solver.
    d_coarse_solver = CCPoissonSolverManager::getManager()->allocateSolver(d_coarse_solver_type,
                                                                           d_object_name + "::coarse_solver",
                                                                           d_coarse_solver_db,
                                                                           d_coarse_solver_default_options_prefix);
    set_fixed_iteration_ksp_defaults(d_coarse_solver.getPointer(), d_coarse_solver_db);

    d_reuse_layout = true;

    // Setup Timers.
    IBTK_DO_ONCE(t_smooth_error =
                     TimerManager::getManager()->getTimer("IBTK::CCPoissonLevelRelaxationFACOperator::smoothError()");
                 t_solve_coarsest_level = TimerManager::getManager()->getTimer(
                     "IBTK::CCPoissonLevelRelaxationFACOperator::solveCoarsestLevel()");
                 t_compute_residual = TimerManager::getManager()->getTimer(
                     "IBTK::CCPoissonLevelRelaxationFACOperator::computeResidual()"););
    return;
}

CCPoissonLevelRelaxationFACOperator::~CCPoissonLevelRelaxationFACOperator()
{
    if (d_is_initialized) deallocateOperatorState();
    return;
}

void
CCPoissonLevelRelaxationFACOperator::smoothError(SAMRAIVectorReal<NDIM, double>& error,
                                                 SAMRAIVectorReal<NDIM, double>& residual,
                                                 int level_num,
                                                 int num_sweeps,
                                                 bool performing_pre_sweeps,
                                                 bool performing_post_sweeps)
{
    if (num_sweeps == 0) return;

    IBTK_TIMER_START(t_smooth_error);

    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(level_num);
    const int error_idx = error.getComponentDescriptorIndex(0);

    Pointer<SAMRAIVectorReal<NDIM, double>> e_level = getLevelSAMRAIVectorReal(error, level_num);
    Pointer<SAMRAIVectorReal<NDIM, double>> r_level = getLevelSAMRAIVectorReal(residual, level_num);

    prepareCoarseFineValues(error_idx, level_num, performing_pre_sweeps, performing_post_sweeps);

    // Smooth the error by the specified number of sweeps.
    for (int isweep = 0; isweep < num_sweeps; ++isweep)
    {
        // The level solver applies the physical boundary conditions, so the sweep needs only the coarse-fine values.
        fillCoarseFineValues(level_num);

        // Smooth the error.
        Pointer<PoissonSolver> level_solver = d_level_solvers[level_num];
        level_solver->setSolutionTime(d_solution_time);
        level_solver->setTimeInterval(d_current_time, d_new_time);
        auto p_level_solver = dynamic_cast<LinearSolver*>(level_solver.getPointer());
        if (p_level_solver)
        {
            bool initial_guess_nonzero = true;

            auto p_petsc_solver = dynamic_cast<PETScKrylovLinearSolver*>(p_level_solver);
            auto p_petsc_level_solver = dynamic_cast<PETScLevelSolver*>(p_level_solver);

            if (p_petsc_solver || p_petsc_level_solver)
            {
                const KSP& petsc_ksp =
                    p_petsc_solver ? p_petsc_solver->getPETScKSP() : p_petsc_level_solver->getPETScKSP();
                KSPType ksp_type;
                KSPGetType(petsc_ksp, &ksp_type);
                if (std::string_view(ksp_type) == KSPPREONLY)
                {
                    // A preonly solve starts from zero and so would discard the existing correction during
                    // post-smoothing.
                    if (performing_post_sweeps)
                    {
                        TBOX_ERROR(d_object_name << "::smoothError():\n"
                                                 << "  post-smoothing with a level solver of KSP type preonly discards "
                                                    "the coarse-grid correction\n"
                                                 << "  use KSP type richardson" << std::endl);
                    }
                    initial_guess_nonzero = false;
                }
            }
            p_level_solver->setInitialGuessNonzero(initial_guess_nonzero);
        }

        level_solver->solveSystem(*e_level, *r_level);
    }
    finishCoarseFineValues();
    IBTK_TIMER_STOP(t_smooth_error);
    return;
}

bool
CCPoissonLevelRelaxationFACOperator::solveCoarsestLevel(SAMRAIVectorReal<NDIM, double>& error,
                                                        SAMRAIVectorReal<NDIM, double>& residual,
                                                        int coarsest_ln)
{
    IBTK_TIMER_START(t_solve_coarsest_level);
#if !defined(NDEBUG)
    TBOX_ASSERT(coarsest_ln == d_coarsest_ln);
    TBOX_ASSERT(d_coarse_solver);
#endif
    Pointer<SAMRAIVectorReal<NDIM, double>> e_level = getLevelSAMRAIVectorReal(error, coarsest_ln);
    Pointer<SAMRAIVectorReal<NDIM, double>> r_level = getLevelSAMRAIVectorReal(residual, coarsest_ln);
    d_coarse_solver->setSolutionTime(d_solution_time);
    d_coarse_solver->setTimeInterval(d_current_time, d_new_time);
    d_coarse_solver->setMaxIterations(d_coarse_solver_max_iterations);
    d_coarse_solver->setAbsoluteTolerance(d_coarse_solver_abs_residual_tol);
    d_coarse_solver->setRelativeTolerance(d_coarse_solver_rel_residual_tol);
    auto p_coarse_solver = dynamic_cast<LinearSolver*>(d_coarse_solver.getPointer());
    if (p_coarse_solver)
    {
        bool initial_guess_nonzero = true;
        auto p_petsc_solver = dynamic_cast<PETScKrylovLinearSolver*>(p_coarse_solver);
        auto p_petsc_level_solver = dynamic_cast<PETScLevelSolver*>(p_coarse_solver);
        if (p_petsc_solver || p_petsc_level_solver)
        {
            const KSP& petsc_ksp = p_petsc_solver ? p_petsc_solver->getPETScKSP() : p_petsc_level_solver->getPETScKSP();
            KSPType ksp_type;
            KSPGetType(petsc_ksp, &ksp_type);

            if (std::string_view(ksp_type) == KSPPREONLY) initial_guess_nonzero = false;
        }
        p_coarse_solver->setInitialGuessNonzero(initial_guess_nonzero);
    }

    d_coarse_solver->solveSystem(*e_level, *r_level);
    IBTK_TIMER_STOP(t_solve_coarsest_level);
    return true;
}

void
CCPoissonLevelRelaxationFACOperator::computeResidual(SAMRAIVectorReal<NDIM, double>& residual,
                                                     SAMRAIVectorReal<NDIM, double>& solution,
                                                     const SAMRAIVectorReal<NDIM, double>& rhs,
                                                     int coarsest_level_num,
                                                     int finest_level_num)
{
    IBTK_TIMER_START(t_compute_residual);

    const int res_idx = residual.getComponentDescriptorIndex(0);
    const int sol_idx = solution.getComponentDescriptorIndex(0);
    const int rhs_idx = rhs.getComponentDescriptorIndex(0);

    const Pointer<CellVariable<NDIM, double>> res_var = residual.getComponentVariable(0);
    const Pointer<CellVariable<NDIM, double>> sol_var = solution.getComponentVariable(0);
    const Pointer<CellVariable<NDIM, double>> rhs_var = rhs.getComponentVariable(0);

    // Fill ghost-cell values.
    using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
    InterpolationTransactionComponent transaction_comp(sol_idx,
                                                       d_data_refine_type,
                                                       d_use_cf_interpolation,
                                                       d_data_coarsen_type,
                                                       d_bdry_extrap_type,
                                                       /*consistent_type_2_bdry*/ false,
                                                       d_bc_coefs,
                                                       d_residual_fill_pattern,
                                                       enum_to_string(d_bdry_interp_type));
    if (d_level_bdry_fill_ops[finest_level_num])
    {
        d_level_bdry_fill_ops[finest_level_num]->resetTransactionComponent(transaction_comp);
    }
    else
    {
        d_level_bdry_fill_ops[finest_level_num] = new HierarchyGhostCellInterpolation();
        d_level_bdry_fill_ops[finest_level_num]->initializeOperatorState(
            transaction_comp, d_hierarchy, coarsest_level_num, finest_level_num);
    }
    d_level_bdry_fill_ops[finest_level_num]->setHomogeneousBc(ALWAYS_HOMOGENEOUS_BC);
    d_level_bdry_fill_ops[finest_level_num]->fillData(d_solution_time);
    InterpolationTransactionComponent default_transaction_comp(d_solution->getComponentDescriptorIndex(0),
                                                               d_data_refine_type,
                                                               d_use_cf_interpolation,
                                                               d_data_coarsen_type,
                                                               d_bdry_extrap_type,
                                                               /*consistent_type_2_bdry*/ false,
                                                               d_bc_coefs,
                                                               d_residual_fill_pattern,
                                                               enum_to_string(d_bdry_interp_type));
    d_level_bdry_fill_ops[finest_level_num]->resetTransactionComponent(default_transaction_comp);

    // Compute the residual, r = f - A*u.
    if (!d_level_math_ops[finest_level_num])
    {
        d_level_math_ops[finest_level_num] =
            new HierarchyMathOps(d_object_name + "::hier_math_ops_" + std::to_string(finest_level_num),
                                 d_hierarchy,
                                 coarsest_level_num,
                                 finest_level_num);
    }
    Pointer<CellDataFactory<NDIM, double>> res_pdat_fac = res_var->getPatchDataFactory();
    const int res_depth = res_pdat_fac->getDefaultDepth();
    if (d_poisson_spec.dIsConstant() && !d_poisson_spec.cIsVariable())
    {
        // Negating the coefficients and passing f as the additive source gives f - A*u.
        PoissonSpecifications negated_spec(d_object_name + "::negated_spec");
        negatePoissonSpecifications(negated_spec);
        for (int depth = 0; depth < res_depth; ++depth)
        {
            d_level_math_ops[finest_level_num]->laplace(res_idx,
                                                        res_var,
                                                        negated_spec,
                                                        sol_idx,
                                                        sol_var,
                                                        nullptr,
                                                        d_solution_time,
                                                        1.0,
                                                        rhs_idx,
                                                        rhs_var,
                                                        depth,
                                                        depth,
                                                        depth);
        }
    }
    else
    {
        for (int depth = 0; depth < res_depth; ++depth)
        {
            d_level_math_ops[finest_level_num]->laplace(res_idx,
                                                        res_var,
                                                        d_poisson_spec,
                                                        sol_idx,
                                                        sol_var,
                                                        nullptr,
                                                        d_solution_time,
                                                        0.0,
                                                        invalid_index,
                                                        nullptr,
                                                        depth,
                                                        depth,
                                                        depth);
        }
        for (int ln = coarsest_level_num; ln <= finest_level_num; ++ln)
        {
            d_level_data_ops[ln]->axpy(res_idx, -1.0, res_idx, rhs_idx, false);
        }
    }

    IBTK_TIMER_STOP(t_compute_residual);
    return;
}

/////////////////////////////// PROTECTED ////////////////////////////////////

void
CCPoissonLevelRelaxationFACOperator::initializeOperatorStateSpecialized(const SAMRAIVectorReal<NDIM, double>& solution,
                                                                        const SAMRAIVectorReal<NDIM, double>& rhs,
                                                                        const int coarsest_reset_ln,
                                                                        const int finest_reset_ln)
{
    // Rebuild only the data that depend on the coefficients and boundary conditions if the operator reuses its
    // layout.
    if (reusingLayout())
    {
        initializeLevelSolvers(d_coarsest_ln, d_finest_ln);
        initializeCoarseSolver();
        return;
    }

    // Setup solution and rhs vectors.
    Pointer<CellVariable<NDIM, double>> solution_var = solution.getComponentVariable(0);
    Pointer<CellVariable<NDIM, double>> rhs_var = rhs.getComponentVariable(0);

    Pointer<CellDataFactory<NDIM, double>> solution_pdat_fac = solution_var->getPatchDataFactory();
    Pointer<CellDataFactory<NDIM, double>> rhs_pdat_fac = rhs_var->getPatchDataFactory();

#if !defined(NDEBUG)
    TBOX_ASSERT(solution_var);
    TBOX_ASSERT(rhs_var);
    TBOX_ASSERT(solution_pdat_fac);
    TBOX_ASSERT(rhs_pdat_fac);
#endif

    if (solution_pdat_fac->getDefaultDepth() != rhs_pdat_fac->getDefaultDepth())
    {
        TBOX_ERROR(d_object_name << "::initializeOperatorState():\n"
                                 << "  solution and rhs vectors must have the same data depths\n"
                                 << "  solution data depth = " << solution_pdat_fac->getDefaultDepth() << "\n"
                                 << "  rhs      data depth = " << rhs_pdat_fac->getDefaultDepth() << std::endl);
    }

    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<CellDataFactory<NDIM, double>> scratch_pdat_fac =
        var_db->getPatchDescriptor()->getPatchDataFactory(d_scratch_idx);
    scratch_pdat_fac->setDefaultDepth(solution_pdat_fac->getDefaultDepth());

    // Initialize the level solvers that are used. The coarse solver handles the coarsest level. Deallocate the level
    // solvers on other levels, and before the resize destroys the ones above the finest level.
    for (int ln = 0; ln < static_cast<int>(d_level_solvers.size()); ++ln)
    {
        if (d_level_solvers[ln] && (ln <= d_coarsest_ln || ln > d_finest_ln))
        {
            d_level_solvers[ln]->deallocateSolverState();
        }
    }
    d_level_solvers.resize(d_finest_ln + 1);
    initializeLevelSolvers(coarsest_reset_ln, finest_reset_ln);

    // Initialize the coarse level solvers when needed.
    if (coarsest_reset_ln == d_coarsest_ln)
    {
        initializeCoarseSolver();
    }

    // Setup specialized transfer operators.
    Pointer<CartesianGridGeometry<NDIM>> geometry = d_hierarchy->getGridGeometry();
    register_ibtk_transfer_operators(*geometry);

    // Setup the physical boundary operator.
    d_bc_op =
        new CartCellRobinPhysBdryOp(d_scratch_idx, d_bc_coefs, false, enum_to_string(d_smoother_bdry_interp_type));

    // Setup fill pattern spec objects.
    if (d_poisson_spec.dIsConstant())
    {
        d_op_stencil_fill_pattern = new CellNoCornersFillPattern(CELLG, /*overwrite_interior*/ true);
    }
    else
    {
        d_op_stencil_fill_pattern = nullptr;
    }
    d_residual_fill_pattern = new CellNoCornersFillPattern(CELLG, /*overwrite_interior*/ false);
    return;
}

void
CCPoissonLevelRelaxationFACOperator::deallocateOperatorStateSpecialized(const int /*coarsest_reset_ln*/,
                                                                        const int /*finest_reset_ln*/)
{
    // The operator frees nothing if it reuses its layout.
    if (reusingLayout())
    {
        return;
    }

    if (!d_is_initialized) return;
    if (!d_in_initialize_operator_state && !d_reinitializing)
    {
        for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
        {
            if (d_level_solvers[ln]) d_level_solvers[ln]->deallocateSolverState();
        }
        if (d_coarse_solver) d_coarse_solver->deallocateSolverState();
    }
    return;
}

void
CCPoissonLevelRelaxationFACOperator::getLayoutKeySpecialized(std::vector<int>& key) const
{
    // The kind of the diffusion coefficient determines the kind of the operator stencil fill pattern.
    key.push_back(d_poisson_spec.dIsConstant());
    return;
} // getLayoutKeySpecialized

/////////////////////////////// PRIVATE //////////////////////////////////////

void
CCPoissonLevelRelaxationFACOperator::initializeLevelSolvers(const int coarsest_ln, const int finest_ln)
{
    for (int ln = std::max(d_coarsest_ln + 1, coarsest_ln); ln <= finest_ln; ++ln)
    {
        Pointer<PoissonSolver>& level_solver = d_level_solvers[ln];
        if (!level_solver)
        {
            level_solver = CCPoissonSolverManager::getManager()->allocateSolver(d_level_solver_type,
                                                                                d_object_name + "::level_solver",
                                                                                d_level_solver_db,
                                                                                d_level_solver_default_options_prefix +
                                                                                    std::to_string(ln) + "_");
            set_fixed_iteration_ksp_defaults(level_solver.getPointer(), d_level_solver_db);
        }

        level_solver->setSolutionTime(d_solution_time);
        level_solver->setTimeInterval(d_current_time, d_new_time);
        level_solver->setPoissonSpecifications(d_poisson_spec);
        level_solver->setPhysicalBcCoefs(d_bc_coefs);
        level_solver->setMaxIterations(d_level_solver_max_iterations);
        level_solver->setAbsoluteTolerance(d_level_solver_abs_residual_tol);
        level_solver->setRelativeTolerance(d_level_solver_rel_residual_tol);
        level_solver->setHomogeneousBc(ALWAYS_HOMOGENEOUS_BC);
        setSolverBdryInterpType(*level_solver, d_level_solver_db, d_smoother_bdry_interp_type);
        level_solver->initializeSolverState(*getLevelSAMRAIVectorReal(*d_solution, ln),
                                            *getLevelSAMRAIVectorReal(*d_rhs, ln));
    }
    return;
} // initializeLevelSolvers

void
CCPoissonLevelRelaxationFACOperator::initializeCoarseSolver()
{
    // Note that since the coarse level solver is solving for the error, it
    // must always employ homogeneous boundary conditions.
    d_coarse_solver->setSolutionTime(d_solution_time);
    d_coarse_solver->setTimeInterval(d_current_time, d_new_time);
    d_coarse_solver->setPoissonSpecifications(d_poisson_spec);
    d_coarse_solver->setPhysicalBcCoefs(d_bc_coefs);
    d_coarse_solver->setHomogeneousBc(ALWAYS_HOMOGENEOUS_BC);
    setSolverBdryInterpType(*d_coarse_solver, d_coarse_solver_db, d_bdry_interp_type);
    d_coarse_solver->initializeSolverState(*getLevelSAMRAIVectorReal(*d_solution, d_coarsest_ln),
                                           *getLevelSAMRAIVectorReal(*d_rhs, d_coarsest_ln));
    return;
} // initializeCoarseSolver

//////////////////////////////////////////////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
