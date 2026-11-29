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

#include <ibamr/StaggeredStokesFACPreconditionerStrategy.h>
#include <ibamr/StaggeredStokesPhysicalBoundaryHelper.h>
#include <ibamr/StaggeredStokesSolver.h>
#include <ibamr/StaggeredStokesSolverManager.h>
#include <ibamr/ibamr_utilities.h>
#include <ibamr/private/ins_staggered_traction_stencil.h>

#include <ibtk/CartCellRobinPhysBdryOp.h>
#include <ibtk/CartSideRobinPhysBdryOp.h>
#include <ibtk/CellNoCornersFillPattern.h>
#include <ibtk/FACPreconditionerStrategy.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/HierarchyMathOps.h>
#include <ibtk/LinearSolver.h>
#include <ibtk/PETScKrylovLinearSolver.h>
#include <ibtk/PETScLevelSolver.h>
#include <ibtk/RefinePatchStrategySet.h>
#include <ibtk/SideNoCornersFillPattern.h>
#include <ibtk/SideSynchCopyFillPattern.h>
#include <ibtk/ibtk_enums.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/CoarseFineOwnerFill.h>
#include <ibtk/solver_utilities.h>

#include <tbox/Database.h>
#include <tbox/Pointer.h>
#include <tbox/Schedule.h>
#include <tbox/Timer.h>
#include <tbox/TimerManager.h>
#include <tbox/Utilities.h>

#include <petscksp.h>

#include <CartesianGridGeometry.h>
#include <CellVariable.h>
#include <CoarsenAlgorithm.h>
#include <CoarsenOperator.h>
#include <CoarsenSchedule.h>
#include <HierarchyCellDataOpsReal.h>
#include <HierarchySideDataOpsReal.h>
#include <IntVector.h>
#include <LocationIndexRobinBcCoefs.h>
#include <MultiblockDataTranslator.h>
#include <PatchDescriptor.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <PoissonSpecifications.h>
#include <RefineAlgorithm.h>
#include <RefineOperator.h>
#include <RefinePatchStrategy.h>
#include <RefineSchedule.h>
#include <RobinBcCoefStrategy.h>
#include <SAMRAIVectorReal.h>
#include <SideVariable.h>
#include <Variable.h>
#include <VariableContext.h>
#include <VariableDatabase.h>
#include <VariableFillPattern.h>

#include <algorithm>
#include <memory>
#include <ostream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Types of refining and coarsening to perform prior to setting coarse-fine
// boundary and physical boundary ghost cell values.
static const std::string DATA_REFINE_TYPE = "NONE";
static const bool USE_CF_INTERPOLATION = true;
static const std::string DATA_COARSEN_TYPE = "CUBIC_COARSEN";

// Whether to enforce consistent interpolated values at Type 2 coarse-fine
// interface ghost cells; used only to evaluate composite grid residuals.
static const bool CONSISTENT_TYPE_2_BDRY = false;

// Return the interpolation type that the input key of the database sets.
IBTK::BdryInterpType
get_bdry_interp_type(const std::string& object_name, const Pointer<Database>& db, const std::string& key)
{
    const std::string type_name = db->getString(key);
    const IBTK::BdryInterpType bdry_interp_type = IBTK::string_to_enum<IBTK::BdryInterpType>(type_name);
    if (bdry_interp_type == IBTK::BdryInterpType::UNKNOWN_BDRY_INTERP_TYPE)
    {
        TBOX_ERROR(object_name << "::StaggeredStokesFACPreconditionerStrategy():\n"
                               << "  unknown " << key << " \"" << type_name << "\"\n"
                               << "  valid values are \"LINEAR\" and \"QUADRATIC\"\n");
    }
    return bdry_interp_type;
} // get_bdry_interp_type

void
check_ghost_cell_widths(const std::string& object_name,
                        const SAMRAIVectorReal<NDIM, double>& solution,
                        const SAMRAIVectorReal<NDIM, double>& rhs,
                        const std::string& component,
                        const IntVector<NDIM>& sol_gcw,
                        const IntVector<NDIM>& rhs_gcw,
                        const IntVector<NDIM>& required_gcw)
{
    if (sol_gcw != rhs_gcw)
    {
        TBOX_ERROR(object_name << "::initializeOperatorState()\n"
                               << "  the " << component << " components of vectors " << solution.getName() << " and "
                               << rhs.getName() << " have different ghost cell widths, " << sol_gcw << " and "
                               << rhs_gcw << std::endl);
    }
    if (!(sol_gcw >= required_gcw))
    {
        TBOX_ERROR(object_name << "::initializeOperatorState()\n"
                               << "  the " << component << " components of vectors " << solution.getName() << " and "
                               << rhs.getName() << " have ghost cell width " << sol_gcw
                               << ", which is less than the required ghost cell width " << required_gcw << std::endl);
    }
}

// Timers.
static Timer* t_restrict_residual;
static Timer* t_prolong_error;
static Timer* t_prolong_error_and_correct;
static Timer* t_initialize_operator_state;
static Timer* t_deallocate_operator_state;
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

StaggeredStokesFACPreconditionerStrategy::StaggeredStokesFACPreconditionerStrategy(
    const std::string& object_name,
    const int ghost_cell_width,
    const Pointer<Database> input_db,
    const std::string& default_options_prefix)
    : FACPreconditionerStrategy(object_name),
      d_U_problem_coefs(object_name + "::U_problem_coefs"),
      d_default_U_bc_coef(
          new LocationIndexRobinBcCoefs<NDIM>(d_object_name + "::default_U_bc_coef", Pointer<Database>(nullptr))),
      d_U_bc_coefs(std::vector<RobinBcCoefStrategy<NDIM>*>(NDIM, d_default_U_bc_coef)),
      d_default_P_bc_coef(
          new LocationIndexRobinBcCoefs<NDIM>(d_object_name + "::default_P_bc_coef", Pointer<Database>(nullptr))),
      d_P_bc_coef(d_default_P_bc_coef),
      d_gcw(ghost_cell_width),
      d_coarse_solver_default_options_prefix(default_options_prefix + "level_0_")
{
    // Set up a default boundary condition object that specifies homogeneous
    // Dirichlet boundary conditions for the velocity and homogeneous Neumann
    // boundary conditions for the pressure.
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        auto p_default_U_bc_coef = dynamic_cast<LocationIndexRobinBcCoefs<NDIM>*>(d_default_U_bc_coef);
        p_default_U_bc_coef->setBoundaryValue(2 * d, 0.0);
        p_default_U_bc_coef->setBoundaryValue(2 * d + 1, 0.0);
        auto p_default_P_bc_coef = dynamic_cast<LocationIndexRobinBcCoefs<NDIM>*>(d_default_P_bc_coef);
        p_default_P_bc_coef->setBoundarySlope(2 * d, 0.0);
        p_default_P_bc_coef->setBoundarySlope(2 * d + 1, 0.0);
    }

    // Get values from the input database.
    if (input_db)
    {
        if (input_db->keyExists("U_prolongation_method"))
            d_U_prolongation_method = input_db->getString("U_prolongation_method");
        if (input_db->keyExists("P_prolongation_method"))
            d_P_prolongation_method = input_db->getString("P_prolongation_method");
        if (input_db->keyExists("U_restriction_method"))
            d_U_restriction_method = input_db->getString("U_restriction_method");
        if (input_db->keyExists("P_restriction_method"))
            d_P_restriction_method = input_db->getString("P_restriction_method");
        if (input_db->keyExists("coarse_solver_type")) d_coarse_solver_type = input_db->getString("coarse_solver_type");
        if (input_db->keyExists("coarse_solver_rel_residual_tol"))
            d_coarse_solver_rel_residual_tol = input_db->getDouble("coarse_solver_rel_residual_tol");
        if (input_db->keyExists("coarse_solver_abs_residual_tol"))
            d_coarse_solver_abs_residual_tol = input_db->getDouble("coarse_solver_abs_residual_tol");
        if (input_db->keyExists("coarse_solver_max_iterations"))
            d_coarse_solver_max_iterations = input_db->getInteger("coarse_solver_max_iterations");
        if (input_db->isDatabase("coarse_solver_db")) d_coarse_solver_db = input_db->getDatabase("coarse_solver_db");
        if (input_db->keyExists("bdry_interp_type") || input_db->keyExists("bdry_extrap_type"))
        {
            BoundaryTreatment bdry_treatment = d_bdry_treatment;
            if (input_db->keyExists("bdry_interp_type"))
            {
                bdry_treatment.bdry_interp_type = get_bdry_interp_type(d_object_name, input_db, "bdry_interp_type");
            }
            bdry_treatment.bdry_extrap_type =
                input_db->getStringWithDefault("bdry_extrap_type", bdry_treatment.bdry_extrap_type);
            setBoundaryTreatment(bdry_treatment);
        }
        if (input_db->keyExists("smoother_bdry_interp_type"))
        {
            setSmootherBdryInterpType(get_bdry_interp_type(d_object_name, input_db, "smoother_bdry_interp_type"));
        }
    }

    // Setup scratch variables.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    d_context = var_db->getContext(d_object_name + "::CONTEXT");
    const IntVector<NDIM> side_ghosts = d_gcw;
    Pointer<SideVariable<NDIM, double>> side_scratch_var =
        new SideVariable<NDIM, double>(d_object_name + "::side_scratch");
    if (var_db->checkVariableExists(side_scratch_var->getName()))
    {
        side_scratch_var = var_db->getVariable(side_scratch_var->getName());
        d_side_scratch_idx = var_db->mapVariableAndContextToIndex(side_scratch_var, d_context);
        var_db->removePatchDataIndex(d_side_scratch_idx);
    }
    d_side_scratch_idx = var_db->registerVariableAndContext(side_scratch_var, d_context, side_ghosts);
    const IntVector<NDIM> cell_ghosts = d_gcw;
    Pointer<CellVariable<NDIM, double>> cell_scratch_var =
        new CellVariable<NDIM, double>(d_object_name + "::cell_scratch");
    if (var_db->checkVariableExists(cell_scratch_var->getName()))
    {
        cell_scratch_var = var_db->getVariable(cell_scratch_var->getName());
        d_cell_scratch_idx = var_db->mapVariableAndContextToIndex(cell_scratch_var, d_context);
        var_db->removePatchDataIndex(d_cell_scratch_idx);
    }
    d_cell_scratch_idx = var_db->registerVariableAndContext(cell_scratch_var, d_context, cell_ghosts);

    // Setup Timers.
    IBAMR_DO_ONCE(
        t_restrict_residual =
            TimerManager::getManager()->getTimer("StaggeredStokesFACPreconditionerStrategy::restrictResidual()");
        t_prolong_error =
            TimerManager::getManager()->getTimer("StaggeredStokesFACPreconditionerStrategy::prolongError()");
        t_prolong_error_and_correct =
            TimerManager::getManager()->getTimer("StaggeredStokesFACPreconditionerStrategy::prolongErrorAndCorrect()");
        t_initialize_operator_state =
            TimerManager::getManager()->getTimer("StaggeredStokesFACPreconditionerStrategy::initializeOperatorState("
                                                 ")");
        t_deallocate_operator_state =
            TimerManager::getManager()->getTimer("StaggeredStokesFACPreconditionerStrategy::deallocateOperatorState("
                                                 ")"););
    return;
} // StaggeredStokesFACPreconditionerStrategy

StaggeredStokesFACPreconditionerStrategy::~StaggeredStokesFACPreconditionerStrategy()
{
    if (d_is_initialized)
    {
        TBOX_ERROR(d_object_name << "::~StaggeredStokesFACPreconditionerStrategy()\n"
                                 << "  subclass must call deallocateOperatorState in subclass destructor" << std::endl);
    }
    delete d_default_U_bc_coef;
    d_default_U_bc_coef = nullptr;
    delete d_default_P_bc_coef;
    d_default_P_bc_coef = nullptr;
    return;
} // ~StaggeredStokesFACPreconditionerStrategy

void
StaggeredStokesFACPreconditionerStrategy::setVelocityPoissonSpecifications(const PoissonSpecifications& U_problem_coefs)
{
    d_U_problem_coefs = U_problem_coefs;
    return;
} // setVelocityPoissonSpecifications

void
StaggeredStokesFACPreconditionerStrategy::setComponentsHaveNullSpace(const bool has_velocity_nullspace,
                                                                     const bool has_pressure_nullspace)
{
    d_has_velocity_nullspace = has_velocity_nullspace;
    d_has_pressure_nullspace = has_pressure_nullspace;

    return;
} // setComponentsHaveNullSpace

void
StaggeredStokesFACPreconditionerStrategy::setPhysicalBcCoefs(const std::vector<RobinBcCoefStrategy<NDIM>*>& U_bc_coefs,
                                                             RobinBcCoefStrategy<NDIM>* P_bc_coef)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(U_bc_coefs.size() == NDIM);
#endif
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        if (U_bc_coefs[d])
        {
            d_U_bc_coefs[d] = U_bc_coefs[d];
        }
        else
        {
            d_U_bc_coefs[d] = d_default_U_bc_coef;
        }
    }

    if (P_bc_coef)
    {
        d_P_bc_coef = P_bc_coef;
    }
    else
    {
        d_P_bc_coef = d_default_P_bc_coef;
    }

    return;
} // setPhysicalBcCoefs

void
StaggeredStokesFACPreconditionerStrategy::setBoundaryTreatment(const BoundaryTreatment& bdry_treatment)
{
    TBOX_ASSERT(bdry_treatment.bdry_interp_type != IBTK::BdryInterpType::UNKNOWN_BDRY_INTERP_TYPE);
    if (d_is_initialized)
    {
        TBOX_ERROR(d_object_name << "::setBoundaryTreatment():\n"
                                 << "  cannot be called while operator state is initialized" << std::endl);
    }
    d_bdry_treatment = bdry_treatment;
    return;
} // setBoundaryTreatment

void
StaggeredStokesFACPreconditionerStrategy::setSmootherBdryInterpType(
    const IBTK::BdryInterpType smoother_bdry_interp_type)
{
    TBOX_ASSERT(smoother_bdry_interp_type != IBTK::BdryInterpType::UNKNOWN_BDRY_INTERP_TYPE);
    if (d_is_initialized)
    {
        TBOX_ERROR(d_object_name << "::setSmootherBdryInterpType():\n"
                                 << "  cannot be called while operator state is initialized" << std::endl);
    }
    d_smoother_bdry_interp_type = smoother_bdry_interp_type;
    return;
} // setSmootherBdryInterpType

void
StaggeredStokesFACPreconditionerStrategy::setPhysicalBoundaryHelper(
    Pointer<StaggeredStokesPhysicalBoundaryHelper> bc_helper)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(bc_helper);
#endif
    d_bc_helper = bc_helper;
    return;
} // setPhysicalBoundaryHelper

void
StaggeredStokesFACPreconditionerStrategy::setResetLevels(const int coarsest_ln, const int finest_ln)
{
#if !defined(NDEBUG)
    TBOX_ASSERT((coarsest_ln == IBTK::invalid_level_number && finest_ln == IBTK::invalid_level_number) ||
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
StaggeredStokesFACPreconditionerStrategy::setCoarseSolverMaxIterations(int coarse_solver_max_iterations)
{
    d_coarse_solver_max_iterations = coarse_solver_max_iterations;
    return;
} // setCoarseSolverMaxIterations

void
StaggeredStokesFACPreconditionerStrategy::setCoarseSolverAbsoluteTolerance(double coarse_solver_abs_residual_tol)
{
    d_coarse_solver_abs_residual_tol = coarse_solver_abs_residual_tol;
    return;
} // setCoarseSolverAbsoluteTolerance

void
StaggeredStokesFACPreconditionerStrategy::setCoarseSolverRelativeTolerance(double coarse_solver_rel_residual_tol)
{
    d_coarse_solver_rel_residual_tol = coarse_solver_rel_residual_tol;
    return;
} // setCoarseSolverRelativeTolerance

void
StaggeredStokesFACPreconditionerStrategy::setProlongationMethods(const std::string& U_prolongation_method,
                                                                 const std::string& P_prolongation_method)
{
    if (d_is_initialized)
    {
        TBOX_ERROR(d_object_name << "::setProlongationMethods()\n"
                                 << "  cannot be called while operator state is initialized" << std::endl);
    }
    d_U_prolongation_method = U_prolongation_method;
    d_P_prolongation_method = P_prolongation_method;
    return;
} // setProlongationMethods

void
StaggeredStokesFACPreconditionerStrategy::setRestrictionMethods(const std::string& U_restriction_method,
                                                                const std::string& P_restriction_method)
{
    if (d_is_initialized)
    {
        TBOX_ERROR(d_object_name << "::setRestrictionMethods()\n"
                                 << "  cannot be called while operator state is initialized" << std::endl);
    }
    d_U_restriction_method = U_restriction_method;
    d_P_restriction_method = P_restriction_method;
    return;
} // setRestrictionMethods

void
StaggeredStokesFACPreconditionerStrategy::setToZero(SAMRAIVectorReal<NDIM, double>& vec, int level_num)
{
    const int U_data_idx = vec.getComponentDescriptorIndex(0);
    const int P_data_idx = vec.getComponentDescriptorIndex(1);
    static const bool interior_only = false;
    d_level_U_data_ops[level_num]->setToScalar(U_data_idx, 0.0, interior_only);
    d_level_P_data_ops[level_num]->setToScalar(P_data_idx, 0.0, interior_only);
    return;
} // setToZero

void
StaggeredStokesFACPreconditionerStrategy::restrictResidual(const SAMRAIVectorReal<NDIM, double>& src,
                                                           SAMRAIVectorReal<NDIM, double>& dst,
                                                           int dst_ln)
{
    IBAMR_TIMER_START(t_restrict_residual);

    const int U_src_idx = src.getComponentDescriptorIndex(0);
    const int P_src_idx = src.getComponentDescriptorIndex(1);
    const std::pair<int, int> src_idxs = std::make_pair(U_src_idx, P_src_idx);

    const int U_dst_idx = dst.getComponentDescriptorIndex(0);
    const int P_dst_idx = dst.getComponentDescriptorIndex(1);
    const std::pair<int, int> dst_idxs = std::make_pair(U_dst_idx, P_dst_idx);

    // Fill the fine ghosts on a copy, because filling physical-boundary ghosts in place would overwrite the values of
    // src on boundary sides with prescribed normal velocity.
    std::pair<int, int> restriction_src_idxs = src_idxs;
    if (d_U_restriction_coarsen_operator->getStencilWidth().max() > 0 ||
        d_P_restriction_coarsen_operator->getStencilWidth().max() > 0)
    {
        d_level_U_data_ops[dst_ln + 1]->setToScalar(d_side_scratch_idx, 0.0, /*interior_only*/ false);
        d_level_U_data_ops[dst_ln + 1]->copyData(d_side_scratch_idx, U_src_idx, /*interior_only*/ true);
        d_level_P_data_ops[dst_ln + 1]->setToScalar(d_cell_scratch_idx, 0.0, /*interior_only*/ false);
        d_level_P_data_ops[dst_ln + 1]->copyData(d_cell_scratch_idx, P_src_idx, /*interior_only*/ true);
        restriction_src_idxs = std::make_pair(d_side_scratch_idx, d_cell_scratch_idx);
        xeqScheduleGhostFillNoCoarse(restriction_src_idxs, dst_ln + 1);
    }

    if (U_src_idx != U_dst_idx)
    {
        static const bool interior_only = false;
        d_level_U_data_ops[dst_ln]->copyData(U_dst_idx, U_src_idx, interior_only);
    }
    if (P_src_idx != P_dst_idx)
    {
        static const bool interior_only = false;
        d_level_P_data_ops[dst_ln]->copyData(P_dst_idx, P_src_idx, interior_only);
    }
    xeqScheduleRestriction(dst_idxs, restriction_src_idxs, dst_ln);

    IBAMR_TIMER_STOP(t_restrict_residual);
    return;
} // restrictResidual

void
StaggeredStokesFACPreconditionerStrategy::prolongError(const SAMRAIVectorReal<NDIM, double>& src,
                                                       SAMRAIVectorReal<NDIM, double>& dst,
                                                       int dst_ln)
{
    IBAMR_TIMER_START(t_prolong_error);

    const int U_src_idx = src.getComponentDescriptorIndex(0);
    const int P_src_idx = src.getComponentDescriptorIndex(1);
    const std::pair<int, int> src_idxs = std::make_pair(U_src_idx, P_src_idx);

    const int U_dst_idx = dst.getComponentDescriptorIndex(0);
    const int P_dst_idx = dst.getComponentDescriptorIndex(1);
    const std::pair<int, int> dst_idxs = std::make_pair(U_dst_idx, P_dst_idx);

    // Refine the correction from the coarse level src data directly into the
    // fine level error.
    xeqScheduleProlongation(dst_idxs, src_idxs, dst_ln);

    IBAMR_TIMER_STOP(t_prolong_error);
    return;
} // prolongError

void
StaggeredStokesFACPreconditionerStrategy::prolongErrorAndCorrect(const SAMRAIVectorReal<NDIM, double>& src,
                                                                 SAMRAIVectorReal<NDIM, double>& dst,
                                                                 int dst_ln)
{
    IBAMR_TIMER_START(t_prolong_error_and_correct);

    const int U_src_idx = src.getComponentDescriptorIndex(0);
    const int P_src_idx = src.getComponentDescriptorIndex(1);
    const std::pair<int, int> src_idxs = std::make_pair(U_src_idx, P_src_idx);

    const int U_dst_idx = dst.getComponentDescriptorIndex(0);
    const int P_dst_idx = dst.getComponentDescriptorIndex(1);

    const std::pair<int, int> scratch_idxs = std::make_pair(d_side_scratch_idx, d_cell_scratch_idx);

    // Prolong the correction from the coarse level src data into the fine level
    // scratch data and then correct the fine level dst data.
    if (U_src_idx != U_dst_idx)
    {
        d_level_U_data_ops[dst_ln - 1]->add(U_dst_idx, U_dst_idx, U_src_idx, /*interior_only*/ false);
    }
    if (P_src_idx != P_dst_idx)
    {
        d_level_P_data_ops[dst_ln - 1]->add(P_dst_idx, P_dst_idx, P_src_idx, /*interior_only*/ false);
    }
    xeqScheduleProlongation(scratch_idxs, src_idxs, dst_ln);
    if (d_U_coarse_fine_fill_wide)
    {
        d_U_coarse_fine_fill_wide->copyTangentialValues(*d_U_coarse_fine_fill, dst_ln);
        d_P_coarse_fine_fill_wide->copyTangentialValues(*d_P_coarse_fine_fill, dst_ln);
    }

    // Correct the interior values, then refill the physical-boundary and same-level ghost cells.
    d_level_U_data_ops[dst_ln]->add(U_dst_idx, U_dst_idx, d_side_scratch_idx, /*interior_only*/ true);
    d_level_P_data_ops[dst_ln]->add(P_dst_idx, P_dst_idx, d_cell_scratch_idx, /*interior_only*/ true);
    xeqScheduleGhostFillNoCoarse(std::make_pair(U_dst_idx, P_dst_idx), dst_ln);

    IBAMR_TIMER_STOP(t_prolong_error_and_correct);
    return;
} // prolongErrorAndCorrect

bool
StaggeredStokesFACPreconditionerStrategy::solveCoarsestLevel(SAMRAIVectorReal<NDIM, double>& error,
                                                             SAMRAIVectorReal<NDIM, double>& residual,
                                                             int coarsest_ln)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(coarsest_ln == d_coarsest_ln);
#endif
    if (!d_coarse_solver)
    {
#if !defined(NDEBUG)
        TBOX_ASSERT(d_coarse_solver_type == "LEVEL_SMOOTHER");
#endif
        smoothError(error, residual, coarsest_ln, d_coarse_solver_max_iterations, false, false);
    }
    else
    {
#if !defined(NDEBUG)
        TBOX_ASSERT(d_coarse_solver);
#endif
        d_coarse_solver->setSolutionTime(d_solution_time);
        d_coarse_solver->setTimeInterval(d_current_time, d_new_time);
        d_coarse_solver->setMaxIterations(d_coarse_solver_max_iterations);
        d_coarse_solver->setAbsoluteTolerance(d_coarse_solver_abs_residual_tol);
        d_coarse_solver->setRelativeTolerance(d_coarse_solver_rel_residual_tol);
        d_coarse_solver->setComponentsHaveNullSpace(d_has_velocity_nullspace, d_has_pressure_nullspace);
        auto p_coarse_solver = dynamic_cast<LinearSolver*>(d_coarse_solver.getPointer());

        if (p_coarse_solver)
        {
            bool initial_guess_nonzero = true;
            auto p_petsc_solver = dynamic_cast<PETScKrylovLinearSolver*>(p_coarse_solver);
            auto p_petsc_level_solver = dynamic_cast<PETScLevelSolver*>(p_coarse_solver);
            if (p_petsc_solver || p_petsc_level_solver)
            {
                const KSP& petsc_ksp =
                    p_petsc_solver ? p_petsc_solver->getPETScKSP() : p_petsc_level_solver->getPETScKSP();
                KSPType ksp_type;
                KSPGetType(petsc_ksp, &ksp_type);

                if (std::string_view(ksp_type) == KSPPREONLY) initial_guess_nonzero = false;
            }
            p_coarse_solver->setInitialGuessNonzero(initial_guess_nonzero);
        }

        d_coarse_solver->solveSystem(*getLevelSAMRAIVectorReal(error, d_coarsest_ln),
                                     *getLevelSAMRAIVectorReal(residual, d_coarsest_ln));
    }
    return true;
} // solveCoarsestLevel

void
StaggeredStokesFACPreconditionerStrategy::computeResidual(SAMRAIVectorReal<NDIM, double>& residual,
                                                          SAMRAIVectorReal<NDIM, double>& solution,
                                                          const SAMRAIVectorReal<NDIM, double>& rhs,
                                                          int coarsest_level_num,
                                                          int finest_level_num)
{
    const int U_res_idx = residual.getComponentDescriptorIndex(0);
    const int U_sol_idx = solution.getComponentDescriptorIndex(0);
    const int U_rhs_idx = rhs.getComponentDescriptorIndex(0);

    const Pointer<SideVariable<NDIM, double>> U_res_sc_var = residual.getComponentVariable(0);
    const Pointer<SideVariable<NDIM, double>> U_sol_sc_var = solution.getComponentVariable(0);
    const Pointer<SideVariable<NDIM, double>> U_rhs_sc_var = rhs.getComponentVariable(0);

    const int P_res_idx = residual.getComponentDescriptorIndex(1);
    const int P_sol_idx = solution.getComponentDescriptorIndex(1);
    const int P_rhs_idx = rhs.getComponentDescriptorIndex(1);

    const Pointer<CellVariable<NDIM, double>> P_res_cc_var = residual.getComponentVariable(1);
    const Pointer<CellVariable<NDIM, double>> P_sol_cc_var = solution.getComponentVariable(1);
    const Pointer<CellVariable<NDIM, double>> P_rhs_cc_var = rhs.getComponentVariable(1);

    // Fill ghost-cell values.
    using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
    InterpolationTransactionComponent U_scratch_component(U_sol_idx,
                                                          DATA_REFINE_TYPE,
                                                          USE_CF_INTERPOLATION,
                                                          DATA_COARSEN_TYPE,
                                                          d_bdry_treatment.bdry_extrap_type,
                                                          CONSISTENT_TYPE_2_BDRY,
                                                          d_U_bc_coefs,
                                                          d_U_op_stencil_fill_pattern,
                                                          IBTK::enum_to_string(d_bdry_treatment.bdry_interp_type));
    InterpolationTransactionComponent P_scratch_component(P_sol_idx,
                                                          DATA_REFINE_TYPE,
                                                          USE_CF_INTERPOLATION,
                                                          DATA_COARSEN_TYPE,
                                                          d_bdry_treatment.bdry_extrap_type,
                                                          CONSISTENT_TYPE_2_BDRY,
                                                          d_P_bc_coef,
                                                          d_P_op_stencil_fill_pattern,
                                                          IBTK::enum_to_string(d_bdry_treatment.bdry_interp_type),
                                                          /*extend_coarse_data_linearly*/ true);
    std::vector<InterpolationTransactionComponent> U_P_components(2);
    U_P_components[0] = U_scratch_component;
    U_P_components[1] = P_scratch_component;
    if (!d_level_bdry_fill_ops[finest_level_num])
    {
        d_level_bdry_fill_ops[finest_level_num] = new HierarchyGhostCellInterpolation();
        d_level_bdry_fill_ops[finest_level_num]->initializeOperatorState(
            U_P_components, d_hierarchy, coarsest_level_num, finest_level_num);
    }
    else
    {
        d_level_bdry_fill_ops[finest_level_num]->resetTransactionComponents(U_P_components);
    }
    d_level_bdry_fill_ops[finest_level_num]->setHomogeneousBc(ALWAYS_HOMOGENEOUS_BC);
    d_level_bdry_fill_ops[finest_level_num]->fillData(d_new_time);

    InterpolationTransactionComponent default_U_scratch_component(
        d_solution->getComponentDescriptorIndex(0),
        DATA_REFINE_TYPE,
        USE_CF_INTERPOLATION,
        DATA_COARSEN_TYPE,
        d_bdry_treatment.bdry_extrap_type,
        CONSISTENT_TYPE_2_BDRY,
        d_U_bc_coefs,
        d_U_op_stencil_fill_pattern,
        IBTK::enum_to_string(d_bdry_treatment.bdry_interp_type));

    InterpolationTransactionComponent default_P_scratch_component(
        d_solution->getComponentDescriptorIndex(1),
        DATA_REFINE_TYPE,
        USE_CF_INTERPOLATION,
        DATA_COARSEN_TYPE,
        d_bdry_treatment.bdry_extrap_type,
        CONSISTENT_TYPE_2_BDRY,
        d_P_bc_coef,
        d_P_op_stencil_fill_pattern,
        IBTK::enum_to_string(d_bdry_treatment.bdry_interp_type),
        /*extend_coarse_data_linearly*/ true);
    std::vector<InterpolationTransactionComponent> default_U_P_components(2);
    default_U_P_components[0] = default_U_scratch_component;
    default_U_P_components[1] = default_P_scratch_component;
    d_level_bdry_fill_ops[finest_level_num]->resetTransactionComponents(default_U_P_components);

    // Compute the residual, r = f - A*u.
    if (!d_level_math_ops[finest_level_num])
    {
        d_level_math_ops[finest_level_num] =
            new HierarchyMathOps(d_object_name + "::level_math_ops_" + std::to_string(finest_level_num),
                                 d_hierarchy,
                                 coarsest_level_num,
                                 finest_level_num);
    }

    // Negating the coefficients and passing f as the additive source gives r_U = f_U - (C*I+D*L)*U - Grad P and
    // r_P = f_P + Div U.
    PoissonSpecifications negated_U_problem_coefs(d_object_name + "::negated_U_problem_coefs");
    negated_U_problem_coefs.setDConstant(-d_U_problem_coefs.getDConstant());
    if (d_U_problem_coefs.cIsZero())
    {
        negated_U_problem_coefs.setCZero();
    }
    else
    {
        negated_U_problem_coefs.setCConstant(-d_U_problem_coefs.getCConstant());
    }
    d_level_math_ops[finest_level_num]->laplace_grad(U_res_idx,
                                                     U_res_sc_var,
                                                     negated_U_problem_coefs,
                                                     U_sol_idx,
                                                     U_sol_sc_var,
                                                     -1.0,
                                                     P_sol_idx,
                                                     P_sol_cc_var,
                                                     nullptr,
                                                     d_new_time,
                                                     1.0,
                                                     U_rhs_idx,
                                                     U_rhs_sc_var);
    // As in StaggeredStokesOperator, compute the boundary terms from the velocity before div() synchronizes it at
    // coarse-fine interfaces.
    setBoundaryMomentumResidual(U_res_idx, U_sol_idx, U_rhs_idx, coarsest_level_num, finest_level_num);
    d_level_math_ops[finest_level_num]->div(P_res_idx,
                                            P_res_cc_var,
                                            1.0,
                                            U_sol_idx,
                                            U_sol_sc_var,
                                            nullptr,
                                            d_new_time,
                                            /*cf_bdry_synch*/ true,
                                            1.0,
                                            P_rhs_idx,
                                            P_rhs_cc_var);
    return;
} // computeResidual

void
StaggeredStokesFACPreconditionerStrategy::initializeOperatorState(const SAMRAIVectorReal<NDIM, double>& solution,
                                                                  const SAMRAIVectorReal<NDIM, double>& rhs)
{
    IBAMR_TIMER_START(t_initialize_operator_state);

    // Rebuild only the data that depend on the coefficients and boundary conditions if the operator reuses its
    // layout.
    if (d_in_layout_reuse_pair)
    {
        for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            if (!level->checkAllocated(d_side_scratch_idx))
            {
                level->allocatePatchData(d_side_scratch_idx);
            }
            if (!level->checkAllocated(d_cell_scratch_idx))
            {
                level->allocatePatchData(d_cell_scratch_idx);
            }
        }

        // The boundary condition objects and coefficients may have changed. Give the physical boundary operators the
        // current boundary condition objects.
        d_has_normal_stress_term = detail::has_normal_stress_term(d_U_bc_coefs, d_smoother_bdry_interp_type);
        d_U_bc_op->setPhysicalBcCoefs(d_U_bc_coefs);
        d_P_bc_op->setPhysicalBcCoef(d_P_bc_coef);

        if (!d_coarse_solver_init_subclass && d_coarse_solver_type != "LEVEL_SMOOTHER")
        {
            initializeCoarseSolver();
        }

        callReusingLayout("initializeOperatorStateSpecialized()",
                          [&] { initializeOperatorStateSpecialized(solution, rhs, d_coarsest_ln, d_finest_ln); });
        IBAMR_TIMER_STOP(t_initialize_operator_state);
        return;
    }

    d_in_initialize_operator_state = true;

    // Cache the level range to be reset.
    //
    // NOTE: We cannot use d_coarsest_reset_ln and d_finest_reset_ln since those
    // values are reset by deallocateOperatorState().
    const int coarsest_reset_ln =
        (d_coarsest_reset_ln != IBTK::invalid_level_number && d_finest_reset_ln != IBTK::invalid_level_number ?
             d_coarsest_reset_ln :
             solution.getCoarsestLevelNumber());
    const int finest_reset_ln =
        (d_coarsest_reset_ln != IBTK::invalid_level_number && d_finest_reset_ln != IBTK::invalid_level_number ?
             d_finest_reset_ln :
             solution.getFinestLevelNumber());

    // Deallocate the solver state if the solver is already initialized.
    if (d_is_initialized) deallocateOperatorState();

    // Setup solution and rhs vectors. The operator reuses the clones when it reinitializes. If it reuses its layout,
    // the algorithms and wide fills refer to the clones, instead of the vectors that the caller passes.
    clone_or_reuse_vector(d_solution, solution);
    clone_or_reuse_vector(d_rhs, rhs);
    const SAMRAIVectorReal<NDIM, double>& registered_solution = d_reuse_layout ? *d_solution : solution;
    const SAMRAIVectorReal<NDIM, double>& registered_rhs = d_reuse_layout ? *d_rhs : rhs;

    Pointer<PatchDescriptor<NDIM>> pd = VariableDatabase<NDIM>::getDatabase()->getPatchDescriptor();
    const int U_sol_idx = registered_solution.getComponentDescriptorIndex(0);
    const int P_sol_idx = registered_solution.getComponentDescriptorIndex(1);
    const IntVector<NDIM>& U_sol_gcw = pd->getPatchDataFactory(U_sol_idx)->getGhostCellWidth();
    const IntVector<NDIM>& P_sol_gcw = pd->getPatchDataFactory(P_sol_idx)->getGhostCellWidth();
    const int U_rhs_idx = registered_rhs.getComponentDescriptorIndex(0);
    const int P_rhs_idx = registered_rhs.getComponentDescriptorIndex(1);
    const IntVector<NDIM>& U_rhs_gcw = pd->getPatchDataFactory(U_rhs_idx)->getGhostCellWidth();
    const IntVector<NDIM>& P_rhs_gcw = pd->getPatchDataFactory(P_rhs_idx)->getGhostCellWidth();
    const IntVector<NDIM> scratch_gcw(d_gcw);
    check_ghost_cell_widths(d_object_name, solution, rhs, "velocity", U_sol_gcw, U_rhs_gcw, scratch_gcw);
    check_ghost_cell_widths(d_object_name, solution, rhs, "pressure", P_sol_gcw, P_rhs_gcw, scratch_gcw);

    // Reset the hierarchy configuration.
    d_hierarchy = solution.getPatchHierarchy();
    d_coarsest_ln = solution.getCoarsestLevelNumber();
    d_finest_ln = solution.getFinestLevelNumber();

    // Determine whether the smoother adds the viscous term of TRACTION or PSEUDO_TRACTION conditions.
    d_has_normal_stress_term = detail::has_normal_stress_term(d_U_bc_coefs, d_smoother_bdry_interp_type);

    // Setup boundary condition handling objects.
    d_U_bc_op = new CartSideRobinPhysBdryOp(
        d_side_scratch_idx, d_U_bc_coefs, false, IBTK::enum_to_string(d_smoother_bdry_interp_type));
    d_P_bc_op = new CartCellRobinPhysBdryOp(
        d_cell_scratch_idx, d_P_bc_coef, false, IBTK::enum_to_string(d_smoother_bdry_interp_type));
    d_U_op_stencil_fill_pattern = new SideNoCornersFillPattern(d_gcw, /*overwrite_interior*/ false);
    d_P_op_stencil_fill_pattern = new CellNoCornersFillPattern(d_gcw, /*overwrite_interior*/ false);
    d_U_synch_fill_pattern = new SideSynchCopyFillPattern();

    // Initialize the coarse level solvers when needed.
    if (!d_coarse_solver_init_subclass && coarsest_reset_ln == d_coarsest_ln &&
        d_coarse_solver_type != "LEVEL_SMOOTHER")
    {
        initializeCoarseSolver();
    }

    // Perform implementation-specific initialization.
    initializeOperatorStateSpecialized(solution, rhs, coarsest_reset_ln, finest_reset_ln);

    // Setup level operators.
    d_level_U_data_ops.resize(d_finest_ln + 1);
    d_level_P_data_ops.resize(d_finest_ln + 1);
    d_level_bdry_fill_ops.resize(d_finest_ln + 1, nullptr);
    d_level_math_ops.resize(d_finest_ln + 1, nullptr);
    for (int ln = std::max(d_coarsest_ln, coarsest_reset_ln); ln <= finest_reset_ln; ++ln)
    {
        d_level_U_data_ops[ln] = new HierarchySideDataOpsReal<NDIM, double>(d_hierarchy, ln, ln);
        d_level_P_data_ops[ln] = new HierarchyCellDataOpsReal<NDIM, double>(d_hierarchy, ln, ln);
        d_level_bdry_fill_ops[ln].setNull();
        d_level_math_ops[ln].setNull();
    }

    // Allocate scratch data.
    for (int ln = std::max(d_coarsest_ln, coarsest_reset_ln); ln <= finest_reset_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        if (!level->checkAllocated(d_side_scratch_idx)) level->allocatePatchData(d_side_scratch_idx);
        if (!level->checkAllocated(d_cell_scratch_idx)) level->allocatePatchData(d_cell_scratch_idx);
    }

    // Get the transfer operators.
    Pointer<CartesianGridGeometry<NDIM>> geometry = d_hierarchy->getGridGeometry();
    register_ibtk_transfer_operators(*geometry);
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<Variable<NDIM>> var;

    var_db->mapIndexToVariable(d_side_scratch_idx, var);
    d_U_prolongation_refine_operator = geometry->lookupRefineOperator(var, d_U_prolongation_method);

    d_U_coarse_fine_fill = std::make_unique<IBTK::detail::CoarseFineOwnerFill>(d_hierarchy,
                                                                               d_coarsest_ln + 1,
                                                                               d_finest_ln,
                                                                               d_side_scratch_idx,
                                                                               d_side_scratch_idx,
                                                                               d_U_op_stencil_fill_pattern);

    var_db->mapIndexToVariable(d_cell_scratch_idx, var);
    d_P_prolongation_refine_operator = geometry->lookupRefineOperator(var, d_P_prolongation_method);

    d_P_coarse_fine_fill = std::make_unique<IBTK::detail::CoarseFineOwnerFill>(d_hierarchy,
                                                                               d_coarsest_ln + 1,
                                                                               d_finest_ln,
                                                                               d_cell_scratch_idx,
                                                                               d_cell_scratch_idx,
                                                                               d_P_op_stencil_fill_pattern);
    if (U_sol_gcw != scratch_gcw || P_sol_gcw != scratch_gcw)
    {
        d_U_coarse_fine_fill_wide = std::make_unique<IBTK::detail::CoarseFineOwnerFill>(
            d_hierarchy, d_coarsest_ln + 1, d_finest_ln, U_sol_idx, U_sol_idx, d_U_op_stencil_fill_pattern);
        d_P_coarse_fine_fill_wide = std::make_unique<IBTK::detail::CoarseFineOwnerFill>(
            d_hierarchy, d_coarsest_ln + 1, d_finest_ln, P_sol_idx, P_sol_idx, d_P_op_stencil_fill_pattern);
    }

    // The smoother sends the coarse-fine values of U and P on each level through one schedule.
    IBTK::detail::CoarseFineOwnerFill* smoother_U_coarse_fine_fill =
        d_U_coarse_fine_fill_wide ? d_U_coarse_fine_fill_wide.get() : d_U_coarse_fine_fill.get();
    IBTK::detail::CoarseFineOwnerFill* smoother_P_coarse_fine_fill =
        d_P_coarse_fine_fill_wide ? d_P_coarse_fine_fill_wide.get() : d_P_coarse_fine_fill.get();
    d_coarse_fine_scheds.clear();
    d_coarse_fine_scheds.resize(d_finest_ln + 1);
    for (int ln = d_coarsest_ln + 1; ln <= d_finest_ln; ++ln)
    {
        d_coarse_fine_scheds[ln] = std::make_unique<Schedule>();
        smoother_U_coarse_fine_fill->appendTransactions(ln, *d_coarse_fine_scheds[ln]);
        smoother_P_coarse_fine_fill->appendTransactions(ln, *d_coarse_fine_scheds[ln]);
    }

    var_db->mapIndexToVariable(d_side_scratch_idx, var);
    d_U_restriction_coarsen_operator = geometry->lookupCoarsenOperator(var, d_U_restriction_method);

    var_db->mapIndexToVariable(d_cell_scratch_idx, var);
    d_P_restriction_coarsen_operator = geometry->lookupCoarsenOperator(var, d_P_restriction_method);

    // Make space for saving communication schedules.  There is no need to
    // delete the old schedules first because we have deallocated the solver
    // state above.
    std::vector<RefinePatchStrategy<NDIM>*> prolongation_refine_patch_strategies;
    prolongation_refine_patch_strategies.push_back(d_U_coarse_fine_fill.get());
    prolongation_refine_patch_strategies.push_back(d_P_coarse_fine_fill.get());
    prolongation_refine_patch_strategies.push_back(d_U_bc_op);
    prolongation_refine_patch_strategies.push_back(d_P_bc_op);
    d_prolongation_refine_patch_strategy = new RefinePatchStrategySet(
        prolongation_refine_patch_strategies.begin(), prolongation_refine_patch_strategies.end(), false);
    if (d_U_coarse_fine_fill_wide)
    {
        prolongation_refine_patch_strategies[0] = d_U_coarse_fine_fill_wide.get();
        prolongation_refine_patch_strategies[1] = d_P_coarse_fine_fill_wide.get();
        d_prolongation_wide_refine_patch_strategy = new RefinePatchStrategySet(
            prolongation_refine_patch_strategies.begin(), prolongation_refine_patch_strategies.end(), false);
    }

    d_prolongation_refine_schedules.resize(d_finest_ln + 1);
    d_prolongation_wide_refine_schedules.resize(d_finest_ln + 1);
    d_restriction_coarsen_schedules.resize(d_finest_ln + 1);
    d_restriction_scratch_coarsen_schedules.resize(d_finest_ln + 1);
    d_ghostfill_nocoarse_refine_schedules.resize(d_finest_ln + 1);
    d_ghostfill_nocoarse_scratch_refine_schedules.resize(d_finest_ln + 1);
    d_synch_refine_schedules.resize(d_finest_ln + 1);

    d_prolongation_refine_algorithm = new RefineAlgorithm<NDIM>();
    d_restriction_coarsen_algorithm = new CoarsenAlgorithm<NDIM>();
    d_ghostfill_nocoarse_refine_algorithm = new RefineAlgorithm<NDIM>();
    d_synch_refine_algorithm = new RefineAlgorithm<NDIM>();

    d_prolongation_refine_algorithm->registerRefine(d_side_scratch_idx,
                                                    U_sol_idx,
                                                    d_side_scratch_idx,
                                                    d_U_prolongation_refine_operator,
                                                    d_U_op_stencil_fill_pattern);
    d_prolongation_refine_algorithm->registerRefine(d_cell_scratch_idx,
                                                    P_sol_idx,
                                                    d_cell_scratch_idx,
                                                    d_P_prolongation_refine_operator,
                                                    d_P_op_stencil_fill_pattern);
    d_prolongation_wide_refine_algorithm.setNull();
    d_restriction_scratch_coarsen_algorithm.setNull();
    d_ghostfill_nocoarse_scratch_refine_algorithm.setNull();
    if (U_sol_gcw != scratch_gcw || P_sol_gcw != scratch_gcw)
    {
        d_prolongation_wide_refine_algorithm = new RefineAlgorithm<NDIM>();
        d_prolongation_wide_refine_algorithm->registerRefine(
            U_sol_idx, U_sol_idx, U_sol_idx, d_U_prolongation_refine_operator, d_U_op_stencil_fill_pattern);
        d_prolongation_wide_refine_algorithm->registerRefine(
            P_sol_idx, P_sol_idx, P_sol_idx, d_P_prolongation_refine_operator, d_P_op_stencil_fill_pattern);

        d_restriction_scratch_coarsen_algorithm = new CoarsenAlgorithm<NDIM>();
        d_restriction_scratch_coarsen_algorithm->registerCoarsen(
            U_rhs_idx, d_side_scratch_idx, d_U_restriction_coarsen_operator);
        d_restriction_scratch_coarsen_algorithm->registerCoarsen(
            P_rhs_idx, d_cell_scratch_idx, d_P_restriction_coarsen_operator);

        d_ghostfill_nocoarse_scratch_refine_algorithm = new RefineAlgorithm<NDIM>();
        d_ghostfill_nocoarse_scratch_refine_algorithm->registerRefine(d_side_scratch_idx,
                                                                      d_side_scratch_idx,
                                                                      d_side_scratch_idx,
                                                                      Pointer<RefineOperator<NDIM>>(),
                                                                      d_U_op_stencil_fill_pattern);
        d_ghostfill_nocoarse_scratch_refine_algorithm->registerRefine(d_cell_scratch_idx,
                                                                      d_cell_scratch_idx,
                                                                      d_cell_scratch_idx,
                                                                      Pointer<RefineOperator<NDIM>>(),
                                                                      d_P_op_stencil_fill_pattern);
    }

    d_restriction_coarsen_algorithm->registerCoarsen(U_rhs_idx, U_rhs_idx, d_U_restriction_coarsen_operator);
    d_restriction_coarsen_algorithm->registerCoarsen(P_rhs_idx, P_rhs_idx, d_P_restriction_coarsen_operator);

    d_ghostfill_nocoarse_refine_algorithm->registerRefine(
        U_sol_idx, U_sol_idx, U_sol_idx, Pointer<RefineOperator<NDIM>>(), d_U_op_stencil_fill_pattern);
    d_ghostfill_nocoarse_refine_algorithm->registerRefine(
        P_sol_idx, P_sol_idx, P_sol_idx, Pointer<RefineOperator<NDIM>>(), d_P_op_stencil_fill_pattern);

    d_synch_refine_algorithm->registerRefine(
        U_sol_idx, U_sol_idx, U_sol_idx, Pointer<RefineOperator<NDIM>>(), d_U_synch_fill_pattern);

    std::vector<RefinePatchStrategy<NDIM>*> bc_op_ptrs(2);
    bc_op_ptrs[0] = d_U_bc_op;
    bc_op_ptrs[1] = d_P_bc_op;
    d_U_P_bc_op = new RefinePatchStrategySet(bc_op_ptrs.begin(), bc_op_ptrs.end(), false);

    // Schedules are created on first use and discarded when the operator state is reset.
    for (int dst_ln = d_coarsest_ln + 1; dst_ln <= d_finest_ln; ++dst_ln)
    {
        d_prolongation_refine_schedules[dst_ln].setNull();
        d_prolongation_wide_refine_schedules[dst_ln].setNull();
        d_ghostfill_nocoarse_refine_schedules[dst_ln].setNull();
        d_ghostfill_nocoarse_scratch_refine_schedules[dst_ln].setNull();
        d_synch_refine_schedules[dst_ln].setNull();
    }

    d_ghostfill_nocoarse_refine_schedules[d_coarsest_ln].setNull();
    d_ghostfill_nocoarse_scratch_refine_schedules[d_coarsest_ln].setNull();
    d_synch_refine_schedules[d_coarsest_ln].setNull();

    for (int dst_ln = d_coarsest_ln; dst_ln < d_finest_ln; ++dst_ln)
    {
        d_restriction_coarsen_schedules[dst_ln].setNull();
        d_restriction_scratch_coarsen_schedules[dst_ln].setNull();
    }

    // Indicate that the operator is initialized.
    d_is_initialized = true;
    d_in_initialize_operator_state = false;

    if (d_reuse_layout)
    {
        recordLayout(solution, rhs);
    }

    IBAMR_TIMER_STOP(t_initialize_operator_state);
    return;
} // initializeOperatorState

void
StaggeredStokesFACPreconditionerStrategy::reinitializeOperatorState(const SAMRAIVectorReal<NDIM, double>& solution,
                                                                    const SAMRAIVectorReal<NDIM, double>& rhs)
{
    const bool has_reset_levels =
        d_coarsest_reset_ln != IBTK::invalid_level_number && d_finest_reset_ln != IBTK::invalid_level_number;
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
StaggeredStokesFACPreconditionerStrategy::deallocateOperatorState()
{
    if (!d_is_initialized) return;

    IBAMR_TIMER_START(t_deallocate_operator_state);

    // Free only the data that depend on the coefficients and boundary conditions if the operator reuses its layout.
    if (d_in_layout_reuse_pair)
    {
        for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            if (level->checkAllocated(d_side_scratch_idx))
            {
                level->deallocatePatchData(d_side_scratch_idx);
            }
            if (level->checkAllocated(d_cell_scratch_idx))
            {
                level->deallocatePatchData(d_cell_scratch_idx);
            }
        }
        callReusingLayout("deallocateOperatorStateSpecialized()",
                          [&] { deallocateOperatorStateSpecialized(d_coarsest_ln, d_finest_ln); });
        IBAMR_TIMER_STOP(t_deallocate_operator_state);
        return;
    }

    const int coarsest_reset_ln =
        (d_in_initialize_operator_state && (d_coarsest_reset_ln != IBTK::invalid_level_number) &&
         (d_finest_reset_ln != IBTK::invalid_level_number)) ?
            d_coarsest_reset_ln :
            d_coarsest_ln;
    const int finest_reset_ln =
        (d_in_initialize_operator_state && (d_coarsest_reset_ln != IBTK::invalid_level_number) &&
         (d_finest_reset_ln != IBTK::invalid_level_number)) ?
            d_finest_reset_ln :
            d_finest_ln;
    deallocateOperatorStateSpecialized(coarsest_reset_ln, finest_reset_ln);
    d_coarse_fine_scheds.clear();
    d_U_coarse_fine_fill.reset();
    d_P_coarse_fine_fill.reset();
    d_U_coarse_fine_fill_wide.reset();
    d_P_coarse_fine_fill_wide.reset();

    // Deallocate scratch data.
    for (int ln = coarsest_reset_ln;
         ln <= std::min({ d_finest_ln, finest_reset_ln, d_hierarchy->getFinestLevelNumber() });
         ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        if (level->checkAllocated(d_side_scratch_idx)) level->deallocatePatchData(d_side_scratch_idx);
        if (level->checkAllocated(d_cell_scratch_idx)) level->deallocatePatchData(d_cell_scratch_idx);
    }

    // Delete the solution and rhs vectors, unless the next initialization reuses their clones. The clones have no
    // patch data.
    if (!d_reinitializing)
    {
        d_solution->resetLevels(d_solution->getCoarsestLevelNumber(),
                                std::min(d_solution->getFinestLevelNumber(), d_hierarchy->getFinestLevelNumber()));
        free_vector_components(*d_solution);
        d_solution.setNull();

        d_rhs->resetLevels(d_rhs->getCoarsestLevelNumber(),
                           std::min(d_rhs->getFinestLevelNumber(), d_hierarchy->getFinestLevelNumber()));
        free_vector_components(*d_rhs);
        d_rhs.setNull();
    }

    clearLayoutRecord();

    // Only fully deallocate operator data when we are not reinitializing the
    // operator.
    if (!d_in_initialize_operator_state)
    {
        d_hierarchy.setNull();
        d_coarsest_ln = IBTK::invalid_level_number;
        d_finest_ln = IBTK::invalid_level_number;

        d_level_U_data_ops.clear();
        d_level_P_data_ops.clear();
        d_level_bdry_fill_ops.clear();
        d_level_math_ops.clear();

        if (d_coarse_solver && !d_reinitializing)
        {
            d_coarse_solver->deallocateSolverState();
        }

        d_U_prolongation_refine_operator.setNull();
        d_P_prolongation_refine_operator.setNull();
        d_prolongation_refine_patch_strategy.setNull();
        d_prolongation_wide_refine_patch_strategy.setNull();
        d_prolongation_refine_algorithm.setNull();
        d_prolongation_refine_schedules.resize(0);
        d_prolongation_wide_refine_algorithm.setNull();
        d_prolongation_wide_refine_schedules.resize(0);

        d_U_restriction_coarsen_operator.setNull();
        d_P_restriction_coarsen_operator.setNull();
        d_restriction_coarsen_algorithm.setNull();
        d_restriction_coarsen_schedules.resize(0);
        d_restriction_scratch_coarsen_algorithm.setNull();
        d_restriction_scratch_coarsen_schedules.resize(0);

        d_ghostfill_nocoarse_refine_algorithm.setNull();
        d_ghostfill_nocoarse_refine_schedules.resize(0);
        d_ghostfill_nocoarse_scratch_refine_algorithm.setNull();
        d_ghostfill_nocoarse_scratch_refine_schedules.resize(0);

        d_synch_refine_algorithm.setNull();
        d_synch_refine_schedules.resize(0);
    }

    delete d_U_P_bc_op;

    // Clear the "reset level" range.
    d_coarsest_reset_ln = IBTK::invalid_level_number;
    d_finest_reset_ln = IBTK::invalid_level_number;

    // Indicate that the operator is not initialized.
    d_is_initialized = false;

    IBAMR_TIMER_STOP(t_deallocate_operator_state);
    return;
} // deallocateOperatorState

/////////////////////////////// PROTECTED ////////////////////////////////////

void
StaggeredStokesFACPreconditionerStrategy::xeqScheduleProlongation(const std::pair<int, int>& dst_idxs,
                                                                  const std::pair<int, int>& src_idxs,
                                                                  const int dst_ln)
{
    const int U_dst_idx = dst_idxs.first;
    const int U_src_idx = src_idxs.first;
    d_U_bc_op->setPatchDataIndex(U_dst_idx);
    d_U_bc_op->setHomogeneousBc(ALWAYS_HOMOGENEOUS_BC);
    const bool dst_is_wide = U_dst_idx != d_side_scratch_idx && !d_prolongation_wide_refine_algorithm.isNull();
    IBTK::detail::CoarseFineOwnerFill* U_coarse_fine_fill =
        dst_is_wide ? d_U_coarse_fine_fill_wide.get() : d_U_coarse_fine_fill.get();
    IBTK::detail::CoarseFineOwnerFill* P_coarse_fine_fill =
        dst_is_wide ? d_P_coarse_fine_fill_wide.get() : d_P_coarse_fine_fill.get();
    U_coarse_fine_fill->resetPatchDataIndex(U_dst_idx);

    const int P_dst_idx = dst_idxs.second;
    const int P_src_idx = src_idxs.second;
    d_P_bc_op->setPatchDataIndex(P_dst_idx);
    d_P_bc_op->setHomogeneousBc(ALWAYS_HOMOGENEOUS_BC);
    P_coarse_fine_fill->resetPatchDataIndex(P_dst_idx);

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
    RefineAlgorithm<NDIM> refine_alg;
    refine_alg.registerRefine(
        U_dst_idx, U_src_idx, U_dst_idx, d_U_prolongation_refine_operator, d_U_op_stencil_fill_pattern);
    refine_alg.registerRefine(
        P_dst_idx, P_src_idx, P_dst_idx, d_P_prolongation_refine_operator, d_P_op_stencil_fill_pattern);
    refine_alg.resetSchedule(schedule);
    schedule->fillData(d_new_time);
    algorithm->resetSchedule(schedule);
    U_coarse_fine_fill->resetPatchDataIndex(dst_is_wide ? d_solution->getComponentDescriptorIndex(0) :
                                                          d_side_scratch_idx);
    P_coarse_fine_fill->resetPatchDataIndex(dst_is_wide ? d_solution->getComponentDescriptorIndex(1) :
                                                          d_cell_scratch_idx);
    return;
} // xeqScheduleProlongation

void
StaggeredStokesFACPreconditionerStrategy::xeqScheduleRestriction(const std::pair<int, int>& dst_idxs,
                                                                 const std::pair<int, int>& src_idxs,
                                                                 const int dst_ln)
{
    const int U_dst_idx = dst_idxs.first;
    const int U_src_idx = src_idxs.first;

    const int P_dst_idx = dst_idxs.second;
    const int P_src_idx = src_idxs.second;

    const bool src_is_scratch = U_src_idx == d_side_scratch_idx && !d_restriction_scratch_coarsen_algorithm.isNull();
    const Pointer<CoarsenAlgorithm<NDIM>>& algorithm =
        src_is_scratch ? d_restriction_scratch_coarsen_algorithm : d_restriction_coarsen_algorithm;
    Pointer<CoarsenSchedule<NDIM>>& schedule =
        src_is_scratch ? d_restriction_scratch_coarsen_schedules[dst_ln] : d_restriction_coarsen_schedules[dst_ln];
    if (schedule.isNull())
    {
        schedule =
            algorithm->createSchedule(d_hierarchy->getPatchLevel(dst_ln), d_hierarchy->getPatchLevel(dst_ln + 1));
    }
    CoarsenAlgorithm<NDIM> coarsen_alg;
    coarsen_alg.registerCoarsen(U_dst_idx, U_src_idx, d_U_restriction_coarsen_operator);
    coarsen_alg.registerCoarsen(P_dst_idx, P_src_idx, d_P_restriction_coarsen_operator);
    coarsen_alg.resetSchedule(schedule);
    schedule->coarsenData();
    algorithm->resetSchedule(schedule);
    return;
} // xeqScheduleRestriction

void
StaggeredStokesFACPreconditionerStrategy::xeqScheduleGhostFillNoCoarse(const std::pair<int, int>& dst_idxs,
                                                                       const int dst_ln)
{
    fillGhostValuesNoCoarse(dst_idxs, dst_ln, /*fill_physical_boundary*/ true);
    return;
} // xeqScheduleGhostFillNoCoarse

void
StaggeredStokesFACPreconditionerStrategy::fillSmootherGhostValues(const std::pair<int, int>& error_idxs,
                                                                  const int level_num,
                                                                  const bool first_sweep)
{
    // The first sweep finds the values from the neighboring patches in place.
    if (!first_sweep)
    {
        // Synchronize the copies of the velocity values on shared faces, which differ after a patch sweep.
        xeqScheduleDataSynch(error_idxs.first, level_num);
        fillGhostValuesNoCoarse(error_idxs, level_num, /*fill_physical_boundary*/ false);
    }
    fillCoarseFineValues(level_num);

    // As in HierarchyGhostCellInterpolation::fillData(), set the physical boundary values last, from the coarse-fine
    // values.
    setUpBcOps(error_idxs);
    Pointer<RefineSchedule<NDIM>>& schedule = getGhostFillNoCoarseSchedule(error_idxs.first, level_num);
    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(level_num);
    level->setBoundaryBoxes();
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        if (patch->getPatchGeometry()->intersectsPhysicalBoundary())
        {
            d_U_P_bc_op->setPhysicalBoundaryConditions(*patch, d_new_time, schedule->getBoundaryFillGhostWidth());
        }
    }
    return;
} // fillSmootherGhostValues

void
StaggeredStokesFACPreconditionerStrategy::xeqScheduleDataSynch(const int U_dst_idx, const int dst_ln)
{
    Pointer<RefineSchedule<NDIM>>& schedule = d_synch_refine_schedules[dst_ln];
    if (schedule.isNull())
    {
        schedule = d_synch_refine_algorithm->createSchedule(d_hierarchy->getPatchLevel(dst_ln));
    }
    RefineAlgorithm<NDIM> refine_alg;
    refine_alg.registerRefine(U_dst_idx, U_dst_idx, U_dst_idx, Pointer<RefineOperator<NDIM>>(), d_U_synch_fill_pattern);
    refine_alg.resetSchedule(schedule);
    schedule->fillData(d_new_time);
    d_synch_refine_algorithm->resetSchedule(schedule);
    return;
} // xeqScheduleDataSynch

void
StaggeredStokesFACPreconditionerStrategy::prepareCoarseFineValues(const int U_error_idx,
                                                                  const int P_error_idx,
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
    d_smoother_U_coarse_fine_fill =
        d_U_coarse_fine_fill_wide ? d_U_coarse_fine_fill_wide.get() : d_U_coarse_fine_fill.get();
    d_smoother_P_coarse_fine_fill =
        d_P_coarse_fine_fill_wide ? d_P_coarse_fine_fill_wide.get() : d_P_coarse_fine_fill.get();
    d_smoother_U_coarse_fine_fill->resetPatchDataIndex(U_error_idx);
    d_smoother_P_coarse_fine_fill->resetPatchDataIndex(P_error_idx);
    if (performing_pre_sweeps)
    {
        d_smoother_U_coarse_fine_fill->zeroTangentialValues(level_num);
        d_smoother_P_coarse_fine_fill->zeroTangentialValues(level_num);
    }
}

void
StaggeredStokesFACPreconditionerStrategy::fillCoarseFineValues(const int level_num)
{
    d_smoother_U_coarse_fine_fill->computeValues(level_num);
    d_smoother_P_coarse_fine_fill->computeValues(level_num);
    if (d_coarse_fine_scheds[level_num])
    {
        d_coarse_fine_scheds[level_num]->communicate();
    }
    d_smoother_U_coarse_fine_fill->copyValues(level_num);
    d_smoother_P_coarse_fine_fill->copyValues(level_num);
}

void
StaggeredStokesFACPreconditionerStrategy::finishCoarseFineValues()
{
    const bool wide = d_U_coarse_fine_fill_wide != nullptr;
    const int U_idx = wide ? d_solution->getComponentDescriptorIndex(0) : d_side_scratch_idx;
    const int P_idx = wide ? d_solution->getComponentDescriptorIndex(1) : d_cell_scratch_idx;
    d_smoother_U_coarse_fine_fill->resetPatchDataIndex(U_idx);
    d_smoother_P_coarse_fine_fill->resetPatchDataIndex(P_idx);
    d_smoother_U_coarse_fine_fill = nullptr;
    d_smoother_P_coarse_fine_fill = nullptr;
}

void
StaggeredStokesFACPreconditionerStrategy::setSolverBoundaryTreatment(StaggeredStokesSolver& solver,
                                                                     const Pointer<Database>& solver_db,
                                                                     const IBTK::BdryInterpType bdry_interp_type) const
{
    TBOX_ASSERT(bdry_interp_type != IBTK::BdryInterpType::UNKNOWN_BDRY_INTERP_TYPE);
    // An operator that reuses its layout does not deallocate its initialized solvers when it reinitializes. The
    // boundary treatment is unchanged then, and a FAC solver rejects the setter.
    if (d_reuse_layout && solver.getIsInitialized())
    {
        return;
    }
    if (solver_db && solver_db->keyExists("bdry_interp_type"))
    {
        return;
    }
    BoundaryTreatment bdry_treatment = d_bdry_treatment;
    bdry_treatment.bdry_interp_type = bdry_interp_type;
    solver.setBoundaryTreatment(bdry_treatment);
    return;
} // setSolverBoundaryTreatment

/////////////////////////////// PRIVATE //////////////////////////////////////

void
StaggeredStokesFACPreconditionerStrategy::setUpBcOps(const std::pair<int, int>& dst_idxs)
{
    d_U_bc_op->setPatchDataIndex(dst_idxs.first);
    d_U_bc_op->setHomogeneousBc(ALWAYS_HOMOGENEOUS_BC);
    d_P_bc_op->setPatchDataIndex(dst_idxs.second);
    d_P_bc_op->setHomogeneousBc(ALWAYS_HOMOGENEOUS_BC);
    return;
} // setUpBcOps

Pointer<RefineSchedule<NDIM>>&
StaggeredStokesFACPreconditionerStrategy::getGhostFillNoCoarseSchedule(const int U_dst_idx, const int dst_ln)
{
    const bool dst_is_scratch =
        U_dst_idx == d_side_scratch_idx && !d_ghostfill_nocoarse_scratch_refine_algorithm.isNull();
    const Pointer<RefineAlgorithm<NDIM>>& algorithm =
        dst_is_scratch ? d_ghostfill_nocoarse_scratch_refine_algorithm : d_ghostfill_nocoarse_refine_algorithm;
    Pointer<RefineSchedule<NDIM>>& schedule = dst_is_scratch ? d_ghostfill_nocoarse_scratch_refine_schedules[dst_ln] :
                                                               d_ghostfill_nocoarse_refine_schedules[dst_ln];
    if (schedule.isNull())
    {
        schedule = algorithm->createSchedule(d_hierarchy->getPatchLevel(dst_ln), d_U_P_bc_op);
    }
    return schedule;
} // getGhostFillNoCoarseSchedule

void
StaggeredStokesFACPreconditionerStrategy::fillGhostValuesNoCoarse(const std::pair<int, int>& dst_idxs,
                                                                  const int dst_ln,
                                                                  const bool fill_physical_boundary)
{
    const int U_dst_idx = dst_idxs.first;
    const int P_dst_idx = dst_idxs.second;
    setUpBcOps(dst_idxs);
    const bool dst_is_scratch =
        U_dst_idx == d_side_scratch_idx && !d_ghostfill_nocoarse_scratch_refine_algorithm.isNull();
    const Pointer<RefineAlgorithm<NDIM>>& algorithm =
        dst_is_scratch ? d_ghostfill_nocoarse_scratch_refine_algorithm : d_ghostfill_nocoarse_refine_algorithm;
    Pointer<RefineSchedule<NDIM>>& schedule = getGhostFillNoCoarseSchedule(U_dst_idx, dst_ln);
    RefineAlgorithm<NDIM> refine_alg;
    refine_alg.registerRefine(
        U_dst_idx, U_dst_idx, U_dst_idx, Pointer<RefineOperator<NDIM>>(), d_U_op_stencil_fill_pattern);
    refine_alg.registerRefine(
        P_dst_idx, P_dst_idx, P_dst_idx, Pointer<RefineOperator<NDIM>>(), d_P_op_stencil_fill_pattern);
    refine_alg.resetSchedule(schedule);
    schedule->fillData(d_new_time, fill_physical_boundary);
    algorithm->resetSchedule(schedule);
    return;
} // fillGhostValuesNoCoarse

void
StaggeredStokesFACPreconditionerStrategy::initializeCoarseSolver()
{
    if (!d_coarse_solver)
    {
        d_coarse_solver =
            StaggeredStokesSolverManager::getManager()->allocateSolver(d_coarse_solver_type,
                                                                       d_object_name + "::coarse_solver",
                                                                       d_coarse_solver_db,
                                                                       d_coarse_solver_default_options_prefix);
        set_fixed_iteration_ksp_defaults(d_coarse_solver.getPointer(), d_coarse_solver_db);
    }
#if !defined(NDEBUG)
    TBOX_ASSERT(d_coarse_solver);
#endif
    // Note that since the coarse level solver is solving for the error, it
    // must always employ homogeneous boundary conditions.
    d_coarse_solver->setSolutionTime(d_solution_time);
    d_coarse_solver->setTimeInterval(d_current_time, d_new_time);
    d_coarse_solver->setVelocityPoissonSpecifications(d_U_problem_coefs);
    d_coarse_solver->setPhysicalBcCoefs(d_U_bc_coefs, d_P_bc_coef);
    if (d_bc_helper)
    {
        d_coarse_solver->setPhysicalBoundaryHelper(d_bc_helper);
    }
    setSolverBoundaryTreatment(*d_coarse_solver, d_coarse_solver_db, d_bdry_treatment.bdry_interp_type);
    d_coarse_solver->setHomogeneousBc(ALWAYS_HOMOGENEOUS_BC);
    d_coarse_solver->setComponentsHaveNullSpace(d_has_velocity_nullspace, d_has_pressure_nullspace);
    d_coarse_solver->initializeSolverState(*getLevelSAMRAIVectorReal(*d_solution, d_coarsest_ln),
                                           *getLevelSAMRAIVectorReal(*d_rhs, d_coarsest_ln));
    return;
} // initializeCoarseSolver

void
StaggeredStokesFACPreconditionerStrategy::setBoundaryMomentumResidual(const int U_res_idx,
                                                                      const int U_sol_idx,
                                                                      const int U_rhs_idx,
                                                                      const int coarsest_ln,
                                                                      const int finest_ln)
{
    if (!d_bc_helper || !detail::has_normal_stress_term(d_U_bc_coefs, d_bdry_treatment.bdry_interp_type))
    {
        return;
    }

    // Where the normal velocity is not prescribed, the helper subtracts from the residual the viscous term that
    // StaggeredStokesOperator adds for the TRACTION or PSEUDO_TRACTION condition. Where it is prescribed, the row is an
    // identity row.
    d_bc_helper->addNormalTractionViscousTerm(U_res_idx,
                                              U_sol_idx,
                                              -d_U_problem_coefs.getDConstant(),
                                              d_U_bc_coefs,
                                              d_bdry_treatment.bdry_interp_type,
                                              coarsest_ln,
                                              finest_ln);
    // As StaggeredStokesOperator does, restrict the fine residual with the term to the coarse faces at coarse-fine
    // interfaces before setting the residual at the faces at which the normal velocity is prescribed.
    d_level_math_ops[finest_ln]->synchronizeCoarseFineBoundary({ U_res_idx });
    d_bc_helper->setResidualAtDirichletBoundaries(U_res_idx, U_rhs_idx, U_sol_idx, coarsest_ln, finest_ln);
    return;
} // setBoundaryMomentumResidual

//////////////////////////////////////////////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
