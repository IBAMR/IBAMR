// ---------------------------------------------------------------------
//
// Copyright (c) 2014 - 2026 by the IBAMR developers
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

#include <ibtk/ExtendedRobinBcCoefStrategy.h>
#include <ibtk/FACPreconditionerStrategy.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/HierarchyMathOps.h>
#include <ibtk/PoissonFACPreconditionerStrategy.h>
#include <ibtk/PoissonSolver.h>
#include <ibtk/PoissonUtilities.h>
#include <ibtk/RefinePatchStrategySet.h>
#include <ibtk/RobinPhysBdryPatchStrategy.h>
#include <ibtk/ibtk_enums.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/CoarseFineOwnerFill.h>

#include <tbox/Database.h>
#include <tbox/Pointer.h>
#include <tbox/Schedule.h>
#include <tbox/Timer.h>
#include <tbox/TimerManager.h>
#include <tbox/Utilities.h>

#include <Box.h>
#include <CartesianGridGeometry.h>
#include <CoarsenAlgorithm.h>
#include <CoarsenOperator.h>
#include <CoarsenSchedule.h>
#include <HierarchyDataOpsManager.h>
#include <HierarchyDataOpsReal.h>
#include <LocationIndexRobinBcCoefs.h>
#include <MultiblockDataTranslator.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <PoissonSpecifications.h>
#include <RefineAlgorithm.h>
#include <RefineOperator.h>
#include <RefinePatchStrategy.h>
#include <RefineSchedule.h>
#include <RobinBcCoefStrategy.h>
#include <SAMRAIVectorReal.h>
#include <Variable.h>
#include <VariableContext.h>
#include <VariableDatabase.h>
#include <VariableFillPattern.h>

#include <algorithm>
#include <memory>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Timers.
static Timer* t_restrict_residual;
static Timer* t_prolong_error;
static Timer* t_prolong_error_and_correct;
static Timer* t_initialize_operator_state;
static Timer* t_deallocate_operator_state;

// Return the interpolation type that the input key of the database sets.
BdryInterpType
get_bdry_interp_type(const std::string& object_name, const Pointer<Database>& db, const std::string& key)
{
    const std::string type_name = db->getString(key);
    const BdryInterpType bdry_interp_type = string_to_enum<BdryInterpType>(type_name);
    if (bdry_interp_type == BdryInterpType::UNKNOWN_BDRY_INTERP_TYPE)
    {
        TBOX_ERROR(object_name << "::PoissonFACPreconditionerStrategy():\n"
                               << "  unknown " << key << " \"" << type_name << "\"\n"
                               << "  valid values are \"LINEAR\" and \"QUADRATIC\"\n");
    }
    return bdry_interp_type;
} // get_bdry_interp_type
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

PoissonFACPreconditionerStrategy::PoissonFACPreconditionerStrategy(std::string object_name,
                                                                   Pointer<Variable<NDIM>> scratch_var,
                                                                   const int ghost_cell_width,
                                                                   const Pointer<Database> input_db,
                                                                   const std::string& default_options_prefix)
    : FACPreconditionerStrategy(std::move(object_name)),
      d_poisson_spec(d_object_name + "::poisson_spec"),
      d_default_bc_coef(
          new LocationIndexRobinBcCoefs<NDIM>(d_object_name + "::default_bc_coef", Pointer<Database>(nullptr))),
      d_bc_coefs(1, d_default_bc_coef.get()),
      d_gcw(ghost_cell_width),
      d_coarse_solver_default_options_prefix(default_options_prefix + "_coarse")
{
    // Initialize the Poisson specifications.
    d_poisson_spec.setCZero();
    d_poisson_spec.setDConstant(-1.0);

    // Set up a default boundary condition object that specifies homogeneous
    // Dirichlet boundary conditions.
    auto p_default_bc_coef = dynamic_cast<LocationIndexRobinBcCoefs<NDIM>*>(d_default_bc_coef.get());
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        p_default_bc_coef->setBoundaryValue(2 * d, 0.0);
        p_default_bc_coef->setBoundaryValue(2 * d + 1, 0.0);
    }

    // Get values from the input database.
    if (input_db)
    {
        if (input_db->keyExists("smoother_type")) d_smoother_type = input_db->getString("smoother_type");
        if (input_db->keyExists("prolongation_method"))
            d_prolongation_method = input_db->getString("prolongation_method");
        if (input_db->keyExists("restriction_method")) d_restriction_method = input_db->getString("restriction_method");
        if (input_db->keyExists("coarse_solver_type")) d_coarse_solver_type = input_db->getString("coarse_solver_type");
        if (input_db->keyExists("coarse_solver_rel_residual_tol"))
            d_coarse_solver_rel_residual_tol = input_db->getDouble("coarse_solver_rel_residual_tol");
        if (input_db->keyExists("coarse_solver_abs_residual_tol"))
            d_coarse_solver_abs_residual_tol = input_db->getDouble("coarse_solver_abs_residual_tol");
        if (input_db->keyExists("coarse_solver_max_iterations"))
            d_coarse_solver_max_iterations = input_db->getInteger("coarse_solver_max_iterations");
        if (input_db->keyExists("data_refine_type"))
        {
            d_data_refine_type = input_db->getString("data_refine_type");
        }
        if (input_db->keyExists("use_cf_interpolation"))
        {
            d_use_cf_interpolation = input_db->getBool("use_cf_interpolation");
        }
        if (input_db->keyExists("data_coarsen_type"))
        {
            d_data_coarsen_type = input_db->getString("data_coarsen_type");
        }
        if (input_db->keyExists("bdry_extrap_type"))
        {
            d_bdry_extrap_type = input_db->getString("bdry_extrap_type");
        }
        if (input_db->keyExists("bdry_interp_type"))
        {
            d_bdry_interp_type = get_bdry_interp_type(d_object_name, input_db, "bdry_interp_type");
        }
        if (input_db->keyExists("smoother_bdry_interp_type"))
        {
            d_smoother_bdry_interp_type = get_bdry_interp_type(d_object_name, input_db, "smoother_bdry_interp_type");
        }
    }

    // Setup scratch variables.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    d_context = var_db->getContext(d_object_name + "::CONTEXT");
    const IntVector<NDIM> ghosts = d_gcw;
    if (var_db->checkVariableExists(scratch_var->getName()))
    {
        scratch_var = var_db->getVariable(scratch_var->getName());
        d_scratch_idx = var_db->mapVariableAndContextToIndex(scratch_var, d_context);
        var_db->removePatchDataIndex(d_scratch_idx);
    }
    d_scratch_idx = var_db->registerVariableAndContext(scratch_var, d_context, ghosts);

    // Setup Timers.
    IBTK_DO_ONCE(
        t_restrict_residual =
            TimerManager::getManager()->getTimer("IBTK::PoissonFACPreconditionerStrategy::restrictResidual()");
        t_prolong_error =
            TimerManager::getManager()->getTimer("IBTK::PoissonFACPreconditionerStrategy::prolongError()");
        t_prolong_error_and_correct =
            TimerManager::getManager()->getTimer("IBTK::PoissonFACPreconditionerStrategy::prolongErrorAndCorrect()");
        t_initialize_operator_state =
            TimerManager::getManager()->getTimer("IBTK::PoissonFACPreconditionerStrategy::initializeOperatorState()");
        t_deallocate_operator_state =
            TimerManager::getManager()->getTimer("IBTK::PoissonFACPreconditionerStrategy::deallocateOperatorState()"););
    return;
} // PoissonFACPreconditionerStrategy

PoissonFACPreconditionerStrategy::~PoissonFACPreconditionerStrategy()
{
    if (d_is_initialized)
    {
        TBOX_ERROR(d_object_name << "::~PoissonFACPreconditionerStrategy():\n"
                                 << "  subclass must call deallocateOperatorState in subclass destructor" << std::endl);
    }
    return;
} // ~PoissonFACPreconditionerStrategy

void
PoissonFACPreconditionerStrategy::setPoissonSpecifications(const PoissonSpecifications& poisson_spec)
{
    PoissonUtilities::checkCoefficientDepths(poisson_spec, d_object_name);
    d_poisson_spec = poisson_spec;
    return;
} // setPoissonSpecifications

void
PoissonFACPreconditionerStrategy::setPhysicalBcCoef(RobinBcCoefStrategy<NDIM>* const bc_coef)
{
    setPhysicalBcCoefs(std::vector<RobinBcCoefStrategy<NDIM>*>(1, bc_coef));
    return;
} // setPhysicalBcCoef

void
PoissonFACPreconditionerStrategy::setPhysicalBcCoefs(const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs)
{
    d_bc_coefs.resize(bc_coefs.size());
    for (unsigned int l = 0; l < bc_coefs.size(); ++l)
    {
        if (bc_coefs[l])
        {
            d_bc_coefs[l] = bc_coefs[l];
        }
        else
        {
            d_bc_coefs[l] = d_default_bc_coef.get();
        }
    }
    return;
} // setPhysicalBcCoefs

void
PoissonFACPreconditionerStrategy::setResetLevels(const int coarsest_ln, const int finest_ln)
{
#if !defined(NDEBUG)
    TBOX_ASSERT((coarsest_ln == invalid_level_number && finest_ln == invalid_level_number) ||
                (coarsest_ln >= 0 && finest_ln >= coarsest_ln));
#endif
    if (d_is_initialized)
    {
        d_coarsest_reset_ln = coarsest_ln;
        d_finest_reset_ln = finest_ln;
    }
    return;
} // setResetLevels

void
PoissonFACPreconditionerStrategy::setCoarseSolverMaxIterations(int coarse_solver_max_iterations)
{
    d_coarse_solver_max_iterations = coarse_solver_max_iterations;
    return;
} // setCoarseSolverMaxIterations

void
PoissonFACPreconditionerStrategy::setCoarseSolverAbsoluteTolerance(double coarse_solver_abs_residual_tol)
{
    d_coarse_solver_abs_residual_tol = coarse_solver_abs_residual_tol;
    return;
} // setCoarseSolverAbsoluteTolerance

void
PoissonFACPreconditionerStrategy::setCoarseSolverRelativeTolerance(double coarse_solver_rel_residual_tol)
{
    d_coarse_solver_rel_residual_tol = coarse_solver_rel_residual_tol;
    return;
} // setCoarseSolverRelativeTolerance

void
PoissonFACPreconditionerStrategy::setBdryInterpType(const BdryInterpType bdry_interp_type)
{
    TBOX_ASSERT(bdry_interp_type != BdryInterpType::UNKNOWN_BDRY_INTERP_TYPE);
    if (d_is_initialized)
    {
        TBOX_ERROR(d_object_name << "::setBdryInterpType():\n"
                                 << "  cannot be called while operator state is initialized" << std::endl);
    }
    d_bdry_interp_type = bdry_interp_type;
    return;
} // setBdryInterpType

void
PoissonFACPreconditionerStrategy::setSmootherBdryInterpType(const BdryInterpType smoother_bdry_interp_type)
{
    TBOX_ASSERT(smoother_bdry_interp_type != BdryInterpType::UNKNOWN_BDRY_INTERP_TYPE);
    if (d_is_initialized)
    {
        TBOX_ERROR(d_object_name << "::setSmootherBdryInterpType():\n"
                                 << "  cannot be called while operator state is initialized" << std::endl);
    }
    d_smoother_bdry_interp_type = smoother_bdry_interp_type;
    return;
} // setSmootherBdryInterpType

void
PoissonFACPreconditionerStrategy::setProlongationMethod(const std::string& prolongation_method)
{
    if (d_is_initialized)
    {
        TBOX_ERROR(d_object_name << "::setProlongationMethod():\n"
                                 << "  cannot be called while operator state is initialized" << std::endl);
    }
    d_prolongation_method = prolongation_method;
    return;
} // setProlongationMethod

void
PoissonFACPreconditionerStrategy::setRestrictionMethod(const std::string& restriction_method)
{
    if (d_is_initialized)
    {
        TBOX_ERROR(d_object_name << "::setRestrictionMethod():\n"
                                 << "  cannot be called while operator state is initialized" << std::endl);
    }
    d_restriction_method = restriction_method;
    return;
} // setRestrictionMethod

void
PoissonFACPreconditionerStrategy::setToZero(SAMRAIVectorReal<NDIM, double>& vec, int level_num)
{
    const int data_idx = vec.getComponentDescriptorIndex(0);
    d_level_data_ops[level_num]->setToScalar(data_idx, 0.0, /*interior_only*/ false);
    return;
} // setToZero

void
PoissonFACPreconditionerStrategy::restrictResidual(const SAMRAIVectorReal<NDIM, double>& src,
                                                   SAMRAIVectorReal<NDIM, double>& dst,
                                                   int dst_ln)
{
    IBTK_TIMER_START(t_restrict_residual);

    const int src_idx = src.getComponentDescriptorIndex(0);
    const int dst_idx = dst.getComponentDescriptorIndex(0);

    if (src_idx != dst_idx)
    {
        d_level_data_ops[dst_ln]->copyData(dst_idx, src_idx, /*interior_only*/ false);
    }
    xeqScheduleRestriction(dst_idx, src_idx, dst_ln);

    IBTK_TIMER_STOP(t_restrict_residual);
    return;
} // restrictResidual

void
PoissonFACPreconditionerStrategy::prolongError(const SAMRAIVectorReal<NDIM, double>& src,
                                               SAMRAIVectorReal<NDIM, double>& dst,
                                               int dst_ln)
{
    IBTK_TIMER_START(t_prolong_error);

    const int dst_idx = dst.getComponentDescriptorIndex(0);
    const int src_idx = src.getComponentDescriptorIndex(0);

    // Prolong the correction from the coarse src level data into the fine level
    // dst data.
    xeqScheduleProlongation(dst_idx, src_idx, dst_ln);

    IBTK_TIMER_STOP(t_prolong_error);
    return;
} // prolongError

void
PoissonFACPreconditionerStrategy::prolongErrorAndCorrect(const SAMRAIVectorReal<NDIM, double>& src,
                                                         SAMRAIVectorReal<NDIM, double>& dst,
                                                         int dst_ln)
{
    IBTK_TIMER_START(t_prolong_error_and_correct);

    const int dst_idx = dst.getComponentDescriptorIndex(0);
    const int src_idx = src.getComponentDescriptorIndex(0);

    // Prolong the correction from the coarse level src data into the fine level
    // scratch data and then correct the fine level dst data.
    if (src_idx != dst_idx)
    {
        d_level_data_ops[dst_ln - 1]->add(dst_idx, dst_idx, src_idx, /*interior_only*/ false);
    }
    xeqScheduleProlongation(d_scratch_idx, src_idx, dst_ln);
    if (d_coarse_fine_fill_wide)
    {
        d_coarse_fine_fill_wide->copyTangentialValues(*d_coarse_fine_fill, dst_ln);
    }

    // Correct the interior values, then refill the physical-boundary and same-level ghost cells.
    d_level_data_ops[dst_ln]->add(dst_idx, dst_idx, d_scratch_idx, /*interior_only*/ true);
    xeqScheduleGhostFillNoCoarse(dst_idx, dst_ln);

    IBTK_TIMER_STOP(t_prolong_error_and_correct);
    return;
} // prolongErrorAndCorrect

void
PoissonFACPreconditionerStrategy::initializeOperatorState(const SAMRAIVectorReal<NDIM, double>& solution,
                                                          const SAMRAIVectorReal<NDIM, double>& rhs)
{
    IBTK_TIMER_START(t_initialize_operator_state);

    // Rebuild only the data that depend on the coefficients and boundary conditions if the operator reuses its
    // layout.
    if (d_in_layout_reuse_pair)
    {
        for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            if (!level->checkAllocated(d_scratch_idx))
            {
                level->allocatePatchData(d_scratch_idx);
            }
        }
        callReusingLayout("initializeOperatorStateSpecialized()",
                          [&] { initializeOperatorStateSpecialized(solution, rhs, d_coarsest_ln, d_finest_ln); });
        IBTK_TIMER_STOP(t_initialize_operator_state);
        return;
    }

    d_in_initialize_operator_state = true;

    // Cache the level range to be reset.
    //
    // NOTE: We cannot use d_coarsest_reset_ln and d_finest_reset_ln since those
    // values are reset by deallocateOperatorState().
    const int coarsest_reset_ln =
        (d_coarsest_reset_ln != invalid_level_number && d_finest_reset_ln != invalid_level_number ?
             d_coarsest_reset_ln :
             solution.getCoarsestLevelNumber());
    const int finest_reset_ln =
        (d_coarsest_reset_ln != invalid_level_number && d_finest_reset_ln != invalid_level_number ?
             d_finest_reset_ln :
             solution.getFinestLevelNumber());

    // Deallocate the solver state if the solver is already initialized.
    if (d_is_initialized) deallocateOperatorState();

    // Setup solution and rhs vectors. The operator reuses the clones when it reinitializes.
    clone_or_reuse_vector(d_solution, solution);
    clone_or_reuse_vector(d_rhs, rhs);

    Pointer<Variable<NDIM>> sol_var = d_solution->getComponentVariable(0);
    const int sol_idx = d_solution->getComponentDescriptorIndex(0);
    const int rhs_idx = d_rhs->getComponentDescriptorIndex(0);

    // Reset the hierarchy configuration.
    d_hierarchy = solution.getPatchHierarchy();
    d_coarsest_ln = solution.getCoarsestLevelNumber();
    d_finest_ln = solution.getFinestLevelNumber();

    Pointer<PatchDescriptor<NDIM>> pd = VariableDatabase<NDIM>::getDatabase()->getPatchDescriptor();
    const IntVector<NDIM>& sol_gcw = pd->getPatchDataFactory(sol_idx)->getGhostCellWidth();
    const IntVector<NDIM>& rhs_gcw = pd->getPatchDataFactory(rhs_idx)->getGhostCellWidth();
    if (sol_gcw != rhs_gcw)
    {
        TBOX_ERROR(d_object_name << "::initializeOperatorState():\n"
                                 << "  vectors " << solution.getName() << " and " << rhs.getName()
                                 << " have different ghost cell widths, " << sol_gcw << " and " << rhs_gcw
                                 << std::endl);
    }
    if (!(sol_gcw >= d_gcw))
    {
        TBOX_ERROR(d_object_name << "::initializeOperatorState():\n"
                                 << "  vectors " << solution.getName() << " and " << rhs.getName()
                                 << " have ghost cell width " << sol_gcw
                                 << ", which is less than the required ghost cell width " << d_gcw << std::endl);
    }

    // Perform implementation-specific initialization.
    initializeOperatorStateSpecialized(solution, rhs, coarsest_reset_ln, finest_reset_ln);
#if !defined(NDEBUG)
    TBOX_ASSERT(d_bc_op);
    TBOX_ASSERT(d_residual_fill_pattern);
#endif

    // Setup level operators.
    d_level_data_ops.resize(d_finest_ln + 1);
    d_level_bdry_fill_ops.resize(d_finest_ln + 1, nullptr);
    d_level_math_ops.resize(d_finest_ln + 1, nullptr);
    HierarchyDataOpsManager<NDIM>* hier_data_ops_manager = HierarchyDataOpsManager<NDIM>::getManager();
    for (int ln = std::max(d_coarsest_ln, coarsest_reset_ln); ln <= finest_reset_ln; ++ln)
    {
        d_level_data_ops[ln] = hier_data_ops_manager->getOperationsDouble(sol_var,
                                                                          d_hierarchy,
                                                                          /*get_unique*/ true);
        d_level_data_ops[ln]->resetLevels(ln, ln);
        d_level_bdry_fill_ops[ln].setNull();
        d_level_math_ops[ln].setNull();
    }

    // Allocate scratch data.
    for (int ln = std::max(d_coarsest_ln, coarsest_reset_ln); ln <= finest_reset_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        if (!level->checkAllocated(d_scratch_idx)) level->allocatePatchData(d_scratch_idx);
    }

    // Get the transfer operators.
    Pointer<CartesianGridGeometry<NDIM>> geometry = d_hierarchy->getGridGeometry();
    d_prolongation_refine_operator = geometry->lookupRefineOperator(sol_var, d_prolongation_method);
    d_restriction_coarsen_operator = geometry->lookupCoarsenOperator(sol_var, d_restriction_method);
    d_coarse_fine_fill = std::make_unique<detail::CoarseFineOwnerFill>(
        d_hierarchy, d_coarsest_ln + 1, d_finest_ln, d_scratch_idx, d_scratch_idx, d_residual_fill_pattern);
    if (sol_gcw != d_gcw)
    {
        d_coarse_fine_fill_wide = std::make_unique<detail::CoarseFineOwnerFill>(
            d_hierarchy, d_coarsest_ln + 1, d_finest_ln, sol_idx, sol_idx, d_residual_fill_pattern);
    }

    // The smoother sends the coarse-fine values of each level through one schedule.
    detail::CoarseFineOwnerFill* smoother_coarse_fine_fill =
        d_coarse_fine_fill_wide ? d_coarse_fine_fill_wide.get() : d_coarse_fine_fill.get();
    d_coarse_fine_scheds.clear();
    d_coarse_fine_scheds.resize(d_finest_ln + 1);
    for (int ln = d_coarsest_ln + 1; ln <= d_finest_ln; ++ln)
    {
        d_coarse_fine_scheds[ln] = std::make_unique<Schedule>();
        smoother_coarse_fine_fill->appendTransactions(ln, *d_coarse_fine_scheds[ln]);
    }

    // Make space for saving communication schedules.  There is no need to
    // delete the old schedules first because we have deallocated the solver
    // state above.
    std::vector<RefinePatchStrategy<NDIM>*> prolongation_refine_patch_strategies;
    prolongation_refine_patch_strategies.push_back(d_coarse_fine_fill.get());
    prolongation_refine_patch_strategies.push_back(d_bc_op);
    d_prolongation_refine_patch_strategy = new RefinePatchStrategySet(
        prolongation_refine_patch_strategies.begin(), prolongation_refine_patch_strategies.end(), false);
    if (d_coarse_fine_fill_wide)
    {
        prolongation_refine_patch_strategies[0] = d_coarse_fine_fill_wide.get();
        d_prolongation_wide_refine_patch_strategy = new RefinePatchStrategySet(
            prolongation_refine_patch_strategies.begin(), prolongation_refine_patch_strategies.end(), false);
    }

    d_prolongation_refine_schedules.resize(d_finest_ln + 1);
    d_prolongation_wide_refine_schedules.resize(d_finest_ln + 1);
    d_restriction_coarsen_schedules.resize(d_finest_ln);
    d_restriction_scratch_coarsen_schedules.resize(d_finest_ln);
    d_ghostfill_nocoarse_refine_schedules.resize(d_finest_ln + 1);
    d_synch_refine_schedules.resize(d_finest_ln + 1);

    d_prolongation_refine_algorithm = new RefineAlgorithm<NDIM>();
    d_restriction_coarsen_algorithm = new CoarsenAlgorithm<NDIM>();
    d_ghostfill_nocoarse_refine_algorithm = new RefineAlgorithm<NDIM>();
    d_synch_refine_algorithm = new RefineAlgorithm<NDIM>();

    d_prolongation_refine_algorithm->registerRefine(
        d_scratch_idx, sol_idx, d_scratch_idx, d_prolongation_refine_operator, d_op_stencil_fill_pattern);
    d_restriction_coarsen_algorithm->registerCoarsen(rhs_idx, rhs_idx, d_restriction_coarsen_operator);
    d_prolongation_wide_refine_algorithm.setNull();
    d_restriction_scratch_coarsen_algorithm.setNull();
    if (sol_gcw != d_gcw)
    {
        d_prolongation_wide_refine_algorithm = new RefineAlgorithm<NDIM>();
        d_prolongation_wide_refine_algorithm->registerRefine(
            sol_idx, sol_idx, sol_idx, d_prolongation_refine_operator, d_op_stencil_fill_pattern);
        d_restriction_scratch_coarsen_algorithm = new CoarsenAlgorithm<NDIM>();
        d_restriction_scratch_coarsen_algorithm->registerCoarsen(
            rhs_idx, d_scratch_idx, d_restriction_coarsen_operator);
    }
    d_ghostfill_nocoarse_refine_algorithm->registerRefine(
        sol_idx, sol_idx, sol_idx, Pointer<RefineOperator<NDIM>>(), d_op_stencil_fill_pattern);
    d_synch_refine_algorithm->registerRefine(
        sol_idx, sol_idx, sol_idx, Pointer<RefineOperator<NDIM>>(), d_synch_fill_pattern);

    // Schedules are created on first use and discarded when the operator state is reset.
    //
    // TODO: Also resetting the prolongation schedules of level coarsest_reset_ln - 1 is pessimistic.
    for (int dst_ln = std::max(d_coarsest_ln + 1, coarsest_reset_ln - 1); dst_ln <= finest_reset_ln; ++dst_ln)
    {
        d_prolongation_refine_schedules[dst_ln].setNull();
        d_prolongation_wide_refine_schedules[dst_ln].setNull();
    }

    for (int dst_ln = coarsest_reset_ln; dst_ln < std::min(finest_reset_ln + 1, d_finest_ln); ++dst_ln)
    {
        d_restriction_coarsen_schedules[dst_ln].setNull();
        d_restriction_scratch_coarsen_schedules[dst_ln].setNull();
    }

    for (int ln = coarsest_reset_ln; ln <= finest_reset_ln; ++ln)
    {
        d_ghostfill_nocoarse_refine_schedules[ln].setNull();
        d_synch_refine_schedules[ln].setNull();
    }

    // Indicate that the operator is initialized.
    d_is_initialized = true;
    d_in_initialize_operator_state = false;

    if (d_reuse_layout)
    {
        recordLayout(solution, rhs);
    }

    IBTK_TIMER_STOP(t_initialize_operator_state);
    return;
} // initializeOperatorState

void
PoissonFACPreconditionerStrategy::reinitializeOperatorState(const SAMRAIVectorReal<NDIM, double>& solution,
                                                            const SAMRAIVectorReal<NDIM, double>& rhs)
{
    const bool has_reset_levels =
        d_coarsest_reset_ln != invalid_level_number && d_finest_reset_ln != invalid_level_number;
    if (!d_reuse_layout || !d_is_initialized || has_reset_levels)
    {
        FACPreconditionerStrategy::reinitializeOperatorState(solution, rhs);
        return;
    }

    if (!canReuseLayout(solution, rhs, d_coarsest_ln, d_finest_ln))
    {
        d_reinitializing = true;
        deallocateOperatorState();
        initializeOperatorState(solution, rhs);
        d_reinitializing = false;
        return;
    }

    // Deallocate and initialize through the public functions, which a subclass may override, with the layout reused.
    d_in_layout_reuse_pair = true;
    deallocateOperatorState();
    initializeOperatorState(solution, rhs);
    d_in_layout_reuse_pair = false;
    return;
} // reinitializeOperatorState

void
PoissonFACPreconditionerStrategy::deallocateOperatorState()
{
    if (!d_is_initialized) return;

    IBTK_TIMER_START(t_deallocate_operator_state);

    // Free only the data that depend on the coefficients and boundary conditions if the operator reuses its layout.
    if (d_in_layout_reuse_pair)
    {
        for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            if (level->checkAllocated(d_scratch_idx))
            {
                level->deallocatePatchData(d_scratch_idx);
            }
        }
        callReusingLayout("deallocateOperatorStateSpecialized()",
                          [&] { deallocateOperatorStateSpecialized(d_coarsest_ln, d_finest_ln); });
        IBTK_TIMER_STOP(t_deallocate_operator_state);
        return;
    }

    const int coarsest_reset_ln = (d_in_initialize_operator_state && (d_coarsest_reset_ln != invalid_level_number) &&
                                   (d_finest_reset_ln != invalid_level_number)) ?
                                      d_coarsest_reset_ln :
                                      d_coarsest_ln;
    const int finest_reset_ln = (d_in_initialize_operator_state && (d_coarsest_reset_ln != invalid_level_number) &&
                                 (d_finest_reset_ln != invalid_level_number)) ?
                                    d_finest_reset_ln :
                                    d_finest_ln;
    deallocateOperatorStateSpecialized(coarsest_reset_ln, finest_reset_ln);
    d_coarse_fine_scheds.clear();
    d_coarse_fine_fill.reset();
    d_coarse_fine_fill_wide.reset();

    // Deallocate scratch data.
    for (int ln = coarsest_reset_ln;
         ln <= std::min({ d_finest_ln, finest_reset_ln, d_hierarchy->getFinestLevelNumber() });
         ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        if (level->checkAllocated(d_scratch_idx)) level->deallocatePatchData(d_scratch_idx);
    }

    // Delete the solution and rhs vectors, unless the next initialization reuses their clones. The clones have no
    // patch data.
    if (!d_reinitializing)
    {
        free_vector_components(*d_solution);
        d_solution.setNull();

        free_vector_components(*d_rhs);
        d_rhs.setNull();
    }

    clearLayoutRecord();

    // Only fully deallocate operator data when we are not reinitializing the
    // operator.
    if (!d_in_initialize_operator_state)
    {
        d_hierarchy.setNull();
        d_coarsest_ln = invalid_level_number;
        d_finest_ln = invalid_level_number;

        d_level_data_ops.clear();
        d_level_bdry_fill_ops.clear();
        d_level_math_ops.clear();

        d_prolongation_refine_operator.setNull();
        d_prolongation_refine_patch_strategy.setNull();
        d_prolongation_wide_refine_patch_strategy.setNull();
        d_prolongation_refine_algorithm.setNull();
        d_prolongation_refine_schedules.resize(0);
        d_prolongation_wide_refine_algorithm.setNull();
        d_prolongation_wide_refine_schedules.resize(0);

        d_restriction_coarsen_operator.setNull();
        d_restriction_coarsen_algorithm.setNull();
        d_restriction_coarsen_schedules.resize(0);
        d_restriction_scratch_coarsen_algorithm.setNull();
        d_restriction_scratch_coarsen_schedules.resize(0);

        d_ghostfill_nocoarse_refine_algorithm.setNull();
        d_ghostfill_nocoarse_refine_schedules.resize(0);

        d_synch_refine_algorithm.setNull();
        d_synch_refine_schedules.resize(0);
    }

    // Clear the "reset level" range.
    d_coarsest_reset_ln = invalid_level_number;
    d_finest_reset_ln = invalid_level_number;

    // Indicate that the operator is not initialized.
    d_is_initialized = false;

    IBTK_TIMER_STOP(t_deallocate_operator_state);
    return;
} // deallocateOperatorState

/////////////////////////////// PROTECTED ////////////////////////////////////

void
PoissonFACPreconditionerStrategy::xeqScheduleProlongation(const int dst_idx, const int src_idx, const int dst_ln)
{
    const bool dst_is_wide = dst_idx != d_scratch_idx && !d_prolongation_wide_refine_algorithm.isNull();
    detail::CoarseFineOwnerFill* coarse_fine_fill =
        dst_is_wide ? d_coarse_fine_fill_wide.get() : d_coarse_fine_fill.get();
    coarse_fine_fill->resetPatchDataIndex(dst_idx);
    d_bc_op->setPatchDataIndex(dst_idx);
    d_bc_op->setPhysicalBcCoefs(d_bc_coefs);
    d_bc_op->setHomogeneousBc(ALWAYS_HOMOGENEOUS_BC);
    for (const auto& bc_coef : d_bc_coefs)
    {
        auto extended_bc_coef = dynamic_cast<ExtendedRobinBcCoefStrategy*>(bc_coef);
        if (extended_bc_coef)
        {
            extended_bc_coef->setTargetPatchDataIndex(dst_idx);
            extended_bc_coef->setHomogeneousBc(ALWAYS_HOMOGENEOUS_BC);
        }
    }

    const Pointer<RefineAlgorithm<NDIM>>& algorithm =
        dst_is_wide ? d_prolongation_wide_refine_algorithm : d_prolongation_refine_algorithm;
    Pointer<RefineSchedule<NDIM>>& schedule =
        dst_is_wide ? d_prolongation_wide_refine_schedules[dst_ln] : d_prolongation_refine_schedules[dst_ln];
    if (schedule.isNull())
    {
        schedule = algorithm->createSchedule(d_hierarchy->getPatchLevel(dst_ln),
                                             Pointer<PatchLevel<NDIM>>(),
                                             dst_ln - 1,
                                             d_hierarchy,
                                             dst_is_wide ? d_prolongation_wide_refine_patch_strategy.getPointer() :
                                                           d_prolongation_refine_patch_strategy.getPointer());
    }
    RefineAlgorithm<NDIM> refiner;
    refiner.registerRefine(dst_idx, src_idx, dst_idx, d_prolongation_refine_operator, d_op_stencil_fill_pattern);
    refiner.resetSchedule(schedule);
    schedule->fillData(d_solution_time);
    algorithm->resetSchedule(schedule);
    const int persistent_idx = dst_is_wide ? d_solution->getComponentDescriptorIndex(0) : d_scratch_idx;
    coarse_fine_fill->resetPatchDataIndex(persistent_idx);
    for (const auto& bc_coef : d_bc_coefs)
    {
        auto extended_bc_coef = dynamic_cast<ExtendedRobinBcCoefStrategy*>(bc_coef);
        if (extended_bc_coef) extended_bc_coef->clearTargetPatchDataIndex();
    }
    return;
} // xeqScheduleProlongation

void
PoissonFACPreconditionerStrategy::xeqScheduleRestriction(const int dst_idx, const int src_idx, const int dst_ln)
{
    const bool src_is_scratch = src_idx == d_scratch_idx && !d_restriction_scratch_coarsen_algorithm.isNull();
    const Pointer<CoarsenAlgorithm<NDIM>>& algorithm =
        src_is_scratch ? d_restriction_scratch_coarsen_algorithm : d_restriction_coarsen_algorithm;
    Pointer<CoarsenSchedule<NDIM>>& schedule =
        src_is_scratch ? d_restriction_scratch_coarsen_schedules[dst_ln] : d_restriction_coarsen_schedules[dst_ln];
    if (schedule.isNull())
    {
        schedule =
            algorithm->createSchedule(d_hierarchy->getPatchLevel(dst_ln), d_hierarchy->getPatchLevel(dst_ln + 1));
    }
    CoarsenAlgorithm<NDIM> coarsener;
    coarsener.registerCoarsen(dst_idx, src_idx, d_restriction_coarsen_operator);
    coarsener.resetSchedule(schedule);
    schedule->coarsenData();
    algorithm->resetSchedule(schedule);
    return;
} // xeqScheduleRestriction

void
PoissonFACPreconditionerStrategy::xeqScheduleGhostFillNoCoarse(const int dst_idx, const int dst_ln)
{
    fillGhostValuesNoCoarse(dst_idx, dst_ln, /*fill_physical_boundary*/ true);
    return;
} // xeqScheduleGhostFillNoCoarse

void
PoissonFACPreconditionerStrategy::fillSmootherGhostValues(const int error_idx,
                                                          const int level_num,
                                                          const bool first_sweep)
{
    // The first sweep finds the values from the neighboring patches in place.
    if (!first_sweep)
    {
        // Synchronize the copies of the values on shared faces, which differ after a patch sweep.
        if (!d_synch_fill_pattern.isNull())
        {
            xeqScheduleDataSynch(error_idx, level_num);
        }
        fillGhostValuesNoCoarse(error_idx, level_num, /*fill_physical_boundary*/ false);
    }
    fillCoarseFineValues(level_num);

    // As in HierarchyGhostCellInterpolation::fillData(), set the physical boundary values last, from the coarse-fine
    // values.
    setUpBcOp(error_idx);
    Pointer<RefineSchedule<NDIM>>& schedule = getGhostFillNoCoarseSchedule(level_num);
    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(level_num);
    level->setBoundaryBoxes();
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        if (patch->getPatchGeometry()->intersectsPhysicalBoundary())
        {
            d_bc_op->setPhysicalBoundaryConditions(*patch, d_solution_time, schedule->getBoundaryFillGhostWidth());
        }
    }
    clearBcOp();
    return;
} // fillSmootherGhostValues

void
PoissonFACPreconditionerStrategy::xeqScheduleDataSynch(const int dst_idx, const int dst_ln)
{
    Pointer<RefineSchedule<NDIM>>& schedule = d_synch_refine_schedules[dst_ln];
    if (schedule.isNull())
    {
        schedule = d_synch_refine_algorithm->createSchedule(d_hierarchy->getPatchLevel(dst_ln));
    }
    RefineAlgorithm<NDIM> refiner;
    refiner.registerRefine(dst_idx, dst_idx, dst_idx, Pointer<RefineOperator<NDIM>>(), d_synch_fill_pattern);
    refiner.resetSchedule(schedule);
    schedule->fillData(d_solution_time);
    d_synch_refine_algorithm->resetSchedule(schedule);
    return;
} // xeqScheduleDataSynch

void
PoissonFACPreconditionerStrategy::prepareCoarseFineValues(const int error_idx,
                                                          const int level_num,
                                                          const bool performing_pre_sweeps,
                                                          const bool performing_post_sweeps)
{
    if (level_num > d_coarsest_ln && !performing_pre_sweeps && !performing_post_sweeps)
    {
        TBOX_ERROR(d_object_name << "::smoothError():\n"
                                 << "  level " << level_num << " is above the coarsest level " << d_coarsest_ln
                                 << " and performing_pre_sweeps and performing_post_sweeps are false\n"
                                 << "  set one of them to true" << std::endl);
    }
    d_smoother_coarse_fine_fill = d_coarse_fine_fill_wide ? d_coarse_fine_fill_wide.get() : d_coarse_fine_fill.get();
    d_smoother_coarse_fine_fill->resetPatchDataIndex(error_idx);
    if (performing_pre_sweeps)
    {
        d_smoother_coarse_fine_fill->zeroTangentialValues(level_num);
    }
}

void
PoissonFACPreconditionerStrategy::fillCoarseFineValues(const int level_num)
{
    d_smoother_coarse_fine_fill->computeValues(level_num);
    if (d_coarse_fine_scheds[level_num])
    {
        d_coarse_fine_scheds[level_num]->communicate();
    }
    d_smoother_coarse_fine_fill->copyValues(level_num);
}

void
PoissonFACPreconditionerStrategy::finishCoarseFineValues()
{
    const int persistent_idx = d_coarse_fine_fill_wide ? d_solution->getComponentDescriptorIndex(0) : d_scratch_idx;
    d_smoother_coarse_fine_fill->resetPatchDataIndex(persistent_idx);
    d_smoother_coarse_fine_fill = nullptr;
}

void
PoissonFACPreconditionerStrategy::negatePoissonSpecifications(PoissonSpecifications& negated_spec) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(d_poisson_spec.dIsConstant() && !d_poisson_spec.cIsVariable());
#endif
    negated_spec.setDConstant(-d_poisson_spec.getDConstant());
    if (d_poisson_spec.cIsZero())
    {
        negated_spec.setCZero();
    }
    else
    {
        negated_spec.setCConstant(-d_poisson_spec.getCConstant());
    }
    return;
} // negatePoissonSpecifications

void
PoissonFACPreconditionerStrategy::setSolverBdryInterpType(PoissonSolver& solver,
                                                          const Pointer<Database>& solver_db,
                                                          const BdryInterpType bdry_interp_type) const
{
    // An operator that reuses its layout does not deallocate its initialized solvers when it reinitializes. The
    // interpolation type is unchanged then, and a FAC solver rejects the setter.
    if (d_reuse_layout && solver.getIsInitialized())
    {
        return;
    }
    if (!solver_db || !solver_db->keyExists("bdry_interp_type"))
    {
        solver.setBdryInterpType(bdry_interp_type);
    }
    return;
} // setSolverBdryInterpType

/////////////////////////////// PRIVATE //////////////////////////////////////

void
PoissonFACPreconditionerStrategy::setUpBcOp(const int dst_idx)
{
    d_bc_op->setPatchDataIndex(dst_idx);
    d_bc_op->setPhysicalBcCoefs(d_bc_coefs);
    d_bc_op->setHomogeneousBc(ALWAYS_HOMOGENEOUS_BC);
    for (const auto& bc_coef : d_bc_coefs)
    {
        auto extended_bc_coef = dynamic_cast<ExtendedRobinBcCoefStrategy*>(bc_coef);
        if (extended_bc_coef)
        {
            extended_bc_coef->setTargetPatchDataIndex(dst_idx);
            extended_bc_coef->setHomogeneousBc(ALWAYS_HOMOGENEOUS_BC);
        }
    }
    return;
} // setUpBcOp

void
PoissonFACPreconditionerStrategy::clearBcOp()
{
    for (const auto& bc_coef : d_bc_coefs)
    {
        auto extended_bc_coef = dynamic_cast<ExtendedRobinBcCoefStrategy*>(bc_coef);
        if (extended_bc_coef)
        {
            extended_bc_coef->clearTargetPatchDataIndex();
        }
    }
    return;
} // clearBcOp

Pointer<RefineSchedule<NDIM>>&
PoissonFACPreconditionerStrategy::getGhostFillNoCoarseSchedule(const int dst_ln)
{
    Pointer<RefineSchedule<NDIM>>& schedule = d_ghostfill_nocoarse_refine_schedules[dst_ln];
    if (schedule.isNull())
    {
        schedule = d_ghostfill_nocoarse_refine_algorithm->createSchedule(d_hierarchy->getPatchLevel(dst_ln),
                                                                         d_bc_op.getPointer());
    }
    return schedule;
} // getGhostFillNoCoarseSchedule

void
PoissonFACPreconditionerStrategy::fillGhostValuesNoCoarse(const int dst_idx,
                                                          const int dst_ln,
                                                          const bool fill_physical_boundary)
{
    setUpBcOp(dst_idx);
    Pointer<RefineSchedule<NDIM>>& schedule = getGhostFillNoCoarseSchedule(dst_ln);
    RefineAlgorithm<NDIM> refiner;
    refiner.registerRefine(dst_idx, dst_idx, dst_idx, Pointer<RefineOperator<NDIM>>(), d_op_stencil_fill_pattern);
    refiner.resetSchedule(schedule);
    schedule->fillData(d_solution_time, fill_physical_boundary);
    d_ghostfill_nocoarse_refine_algorithm->resetSchedule(schedule);
    clearBcOp();
    return;
} // fillGhostValuesNoCoarse

//////////////////////////////////////////////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
