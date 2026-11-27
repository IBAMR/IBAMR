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

#include <ibamr/BoundaryTreatment.h>
#include <ibamr/StaggeredStokesOperator.h>
#include <ibamr/StaggeredStokesPhysicalBoundaryHelper.h>
#include <ibamr/ibamr_utilities.h>
#include <ibamr/private/ins_staggered_traction_stencil.h>

#include <ibtk/CellNoCornersFillPattern.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/HierarchyMathOps.h>
#include <ibtk/LinearOperator.h>
#include <ibtk/SideNoCornersFillPattern.h>
#include <ibtk/ibtk_enums.h>

#include <tbox/Database.h>
#include <tbox/Pointer.h>
#include <tbox/Timer.h>
#include <tbox/TimerManager.h>

#include <CartesianGridGeometry.h>
#include <CellVariable.h>
#include <IntVector.h>
#include <LocationIndexRobinBcCoefs.h>
#include <MultiblockDataTranslator.h>
#include <PatchHierarchy.h>
#include <PoissonSpecifications.h>
#include <RobinBcCoefStrategy.h>
#include <SAMRAIVectorReal.h>
#include <SideVariable.h>
#include <VariableFillPattern.h>

#include <algorithm>
#include <string>
#include <vector>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Number of ghosts cells used for each variable quantity.
static const int CELLG = 1;
static const int SIDEG = 1;

// Timers.
static Timer* t_apply;
static Timer* t_initialize_operator_state;
static Timer* t_deallocate_operator_state;
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

StaggeredStokesOperator::StaggeredStokesOperator(const std::string& object_name,
                                                 bool homogeneous_bc,
                                                 Pointer<Database> input_db)
    : LinearOperator(object_name, homogeneous_bc),
      d_U_problem_coefs(d_object_name + "::U_problem_coefs"),
      d_default_U_bc_coef(
          new LocationIndexRobinBcCoefs<NDIM>(d_object_name + "::default_U_bc_coef", Pointer<Database>(nullptr))),
      d_U_bc_coefs(std::vector<RobinBcCoefStrategy<NDIM>*>(NDIM, d_default_U_bc_coef)),
      d_default_P_bc_coef(
          new LocationIndexRobinBcCoefs<NDIM>(d_object_name + "::default_P_bc_coef", Pointer<Database>(nullptr))),
      d_P_bc_coef(d_default_P_bc_coef)
{
    // Setup a default boundary condition object that specifies homogeneous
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

    // Initialize the boundary conditions objects.
    setPhysicalBcCoefs(std::vector<RobinBcCoefStrategy<NDIM>*>(NDIM, d_default_U_bc_coef), d_default_P_bc_coef);

    if (input_db)
    {
        d_refine_type = input_db->getStringWithDefault("refine_type", d_refine_type);
        d_coarsen_type = input_db->getStringWithDefault("coarsen_type", d_coarsen_type);
        // Leave the database unchanged, so that its owner can tell whether it sets these keys.
        if (input_db->isString("bdry_extrap_type"))
        {
            d_bdry_extrap_type = input_db->getString("bdry_extrap_type");
        }
        if (input_db->isString("bdry_interp_type"))
        {
            const std::string bdry_interp_type = input_db->getString("bdry_interp_type");
            d_bdry_interp_type = IBTK::string_to_enum<BdryInterpType>(bdry_interp_type);
            if (d_bdry_interp_type == BdryInterpType::UNKNOWN_BDRY_INTERP_TYPE)
            {
                TBOX_ERROR(d_object_name << "::StaggeredStokesOperator():\n"
                                         << "  unknown bdry_interp_type \"" << bdry_interp_type << "\"\n"
                                         << "  valid values are \"LINEAR\" and \"QUADRATIC\"\n");
            }
        }
        d_use_cf_interpolation = input_db->getBoolWithDefault("use_cf_interpolation", d_use_cf_interpolation);
        if (input_db->getBoolWithDefault("consistent_type_2_bdry", false))
        {
            TBOX_ERROR(d_object_name << "::StaggeredStokesOperator():\n"
                                     << "  the input key consistent_type_2_bdry was removed and has no effect\n"
                                     << "  set it to FALSE or remove it\n");
        }
    }

    // Setup Timers.
    IBAMR_DO_ONCE(t_apply = TimerManager::getManager()->getTimer("IBAMR::StaggeredStokesOperator::apply()");
                  t_initialize_operator_state =
                      TimerManager::getManager()->getTimer("IBAMR::StaggeredStokesOperator::initializeOperatorState()");
                  t_deallocate_operator_state = TimerManager::getManager()->getTimer(
                      "IBAMR::StaggeredStokesOperator::deallocateOperatorState()"););
    return;
} // StaggeredStokesOperator

StaggeredStokesOperator::~StaggeredStokesOperator()
{
    deallocateOperatorState();
    delete d_default_U_bc_coef;
    d_default_U_bc_coef = nullptr;
    delete d_default_P_bc_coef;
    d_default_P_bc_coef = nullptr;
    return;
} // ~StaggeredStokesOperator

void
StaggeredStokesOperator::setVelocityPoissonSpecifications(const PoissonSpecifications& U_problem_coefs)
{
    d_U_problem_coefs = U_problem_coefs;
    return;
} // setVelocityPoissonSpecifications

const PoissonSpecifications&
StaggeredStokesOperator::getVelocityPoissonSpecifications() const
{
    return d_U_problem_coefs;
} // getVelocityPoissonSpecifications

void
StaggeredStokesOperator::setPhysicalBcCoefs(const std::vector<RobinBcCoefStrategy<NDIM>*>& U_bc_coefs,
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
StaggeredStokesOperator::setPhysicalBoundaryHelper(Pointer<StaggeredStokesPhysicalBoundaryHelper> bc_helper)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(bc_helper);
#endif
    d_bc_helper = bc_helper;
    return;
} // setPhysicalBoundaryHelper

void
StaggeredStokesOperator::setBoundaryTreatment(const BoundaryTreatment& bdry_treatment)
{
    d_bdry_interp_type = bdry_treatment.bdry_interp_type;
    d_bdry_extrap_type = bdry_treatment.bdry_extrap_type;
    return;
} // setBoundaryTreatment

void
StaggeredStokesOperator::apply(SAMRAIVectorReal<NDIM, double>& x, SAMRAIVectorReal<NDIM, double>& y)
{
    IBAMR_TIMER_START(t_apply);

    // Get the vector components.
    const int U_idx = x.getComponentDescriptorIndex(0);
    const int P_idx = x.getComponentDescriptorIndex(1);
    const int A_U_idx = y.getComponentDescriptorIndex(0);
    const int A_P_idx = y.getComponentDescriptorIndex(1);

    Pointer<SideVariable<NDIM, double>> U_sc_var = x.getComponentVariable(0);
    Pointer<CellVariable<NDIM, double>> P_cc_var = x.getComponentVariable(1);
    Pointer<SideVariable<NDIM, double>> A_U_sc_var = y.getComponentVariable(0);
    Pointer<CellVariable<NDIM, double>> A_P_cc_var = y.getComponentVariable(1);

    // Simultaneously fill ghost cell values for all components.
    using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
    std::vector<InterpolationTransactionComponent> transaction_comps(2);
    transaction_comps[0] = InterpolationTransactionComponent(U_idx,
                                                             d_refine_type,
                                                             d_use_cf_interpolation,
                                                             d_coarsen_type,
                                                             d_bdry_extrap_type,
                                                             /*consistent_type_2_bdry*/ false,
                                                             d_U_bc_coefs,
                                                             d_U_fill_pattern,
                                                             IBTK::enum_to_string(d_bdry_interp_type));
    transaction_comps[1] = InterpolationTransactionComponent(P_idx,
                                                             d_refine_type,
                                                             d_use_cf_interpolation,
                                                             d_coarsen_type,
                                                             d_bdry_extrap_type,
                                                             /*consistent_type_2_bdry*/ false,
                                                             d_P_bc_coef,
                                                             d_P_fill_pattern,
                                                             IBTK::enum_to_string(d_bdry_interp_type),
                                                             /*extend_coarse_data_linearly*/ true);
    d_hier_bdry_fill->resetTransactionComponents(transaction_comps);
    d_hier_bdry_fill->setHomogeneousBc(d_homogeneous_bc);
    StaggeredStokesPhysicalBoundaryHelper::setupBcCoefObjects(
        d_U_bc_coefs, d_P_bc_coef, U_idx, P_idx, d_homogeneous_bc);
    d_hier_bdry_fill->fillData(d_solution_time);
    StaggeredStokesPhysicalBoundaryHelper::resetBcCoefObjects(d_U_bc_coefs, d_P_bc_coef);
    d_hier_bdry_fill->resetTransactionComponents(d_transaction_comps);

    // Compute the action of the operator:
    //
    // A*[U;P] := [A_U;A_P] = [(C*I+D*L)*U + Grad P; -Div U]
    d_hier_math_ops->grad(A_U_idx,
                          A_U_sc_var,
                          /*cf_bdry_synch*/ false,
                          1.0,
                          P_idx,
                          P_cc_var,
                          d_no_fill,
                          d_new_time);
    d_hier_math_ops->laplace(A_U_idx,
                             A_U_sc_var,
                             d_U_problem_coefs,
                             U_idx,
                             U_sc_var,
                             d_no_fill,
                             d_new_time,
                             1.0,
                             A_U_idx,
                             A_U_sc_var,
                             /*dst_cf_bdry_synch*/ false);

    // Add the traction term before the coarse-fine synchronization, which restricts the complete fine value.
    if (d_bc_helper)
    {
        d_bc_helper->addNormalTractionViscousTerm(A_U_idx,
                                                  U_idx,
                                                  d_U_problem_coefs.getDConstant(),
                                                  d_U_bc_coefs,
                                                  d_bdry_interp_type,
                                                  x.getCoarsestLevelNumber(),
                                                  x.getFinestLevelNumber());
    }

    // Synchronize A_U and U across coarse-fine interfaces together.
    d_hier_math_ops->synchronizeCoarseFineBoundary({ A_U_idx, U_idx });
    d_hier_math_ops->div(A_P_idx,
                         A_P_cc_var,
                         -1.0,
                         U_idx,
                         U_sc_var,
                         d_no_fill,
                         d_new_time,
                         /*cf_bdry_synch*/ false);
    if (d_bc_helper) d_bc_helper->copyDataAtDirichletBoundaries(A_U_idx, U_idx);

    IBAMR_TIMER_STOP(t_apply);
    return;
} // apply

void
StaggeredStokesOperator::initializeOperatorState(const SAMRAIVectorReal<NDIM, double>& in,
                                                 const SAMRAIVectorReal<NDIM, double>& /*out*/)
{
    IBAMR_TIMER_START(t_initialize_operator_state);

    // Deallocate through the virtual function, which a subclass may extend; the library deallocation then frees
    // only the data that the initialization does not reuse.
    if (d_is_initialized)
    {
        d_reinitializing = true;
        deallocateOperatorState();
        d_reinitializing = false;
    }

    if (!d_bc_helper && detail::has_normal_stress_term(d_U_bc_coefs, d_bdry_interp_type) &&
        in.getPatchHierarchy()->getGridGeometry()->getPeriodicShift().min() == 0)
    {
        TBOX_ERROR(d_object_name << "::initializeOperatorState():\n"
                                 << "  the TRACTION velocity boundary conditions require a "
                                    "StaggeredStokesPhysicalBoundaryHelper in a domain that is not periodic in every "
                                    "direction\n"
                                 << "  call setPhysicalBoundaryHelper() to provide one\n");
    }

    // Setup the interpolation transaction information.
    d_U_fill_pattern = new SideNoCornersFillPattern(SIDEG, /*overwrite_interior*/ false);
    d_P_fill_pattern = new CellNoCornersFillPattern(CELLG, /*overwrite_interior*/ false);
    using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
    d_transaction_comps.resize(2);
    d_transaction_comps[0] = InterpolationTransactionComponent(in.getComponentDescriptorIndex(0),
                                                               d_refine_type,
                                                               d_use_cf_interpolation,
                                                               d_coarsen_type,
                                                               d_bdry_extrap_type,
                                                               /*consistent_type_2_bdry*/ false,
                                                               d_U_bc_coefs,
                                                               d_U_fill_pattern,
                                                               IBTK::enum_to_string(d_bdry_interp_type));
    d_transaction_comps[1] = InterpolationTransactionComponent(in.getComponentDescriptorIndex(1),
                                                               d_refine_type,
                                                               d_use_cf_interpolation,
                                                               d_coarsen_type,
                                                               d_bdry_extrap_type,
                                                               /*consistent_type_2_bdry*/ false,
                                                               d_P_bc_coef,
                                                               d_P_fill_pattern,
                                                               IBTK::enum_to_string(d_bdry_interp_type),
                                                               /*extend_coarse_data_linearly*/ true);

    // Reuse the interpolation operators while the levels and components are unchanged.
    d_hier_bdry_fill_cache.clearIfIndicesDiffer(d_transaction_comps);
    d_hier_bdry_fill = Pointer<HierarchyGhostCellInterpolation>(&d_hier_bdry_fill_cache.get(d_transaction_comps,
                                                                                            in.getPatchHierarchy(),
                                                                                            IBTK::invalid_level_number,
                                                                                            IBTK::invalid_level_number,
                                                                                            d_homogeneous_bc),
                                                                /*managed*/ false);

    // Reuse the HierarchyMathOps object unless a level was replaced.
    if (!d_hier_math_ops_external)
    {
        const bool levels_changed = d_own_hier_math_ops_levels.changed(
            *in.getPatchHierarchy(), in.getCoarsestLevelNumber(), in.getFinestLevelNumber());
        if (!d_own_hier_math_ops || levels_changed)
        {
            d_own_hier_math_ops = new HierarchyMathOps(d_object_name + "::HierarchyMathOps",
                                                       in.getPatchHierarchy(),
                                                       in.getCoarsestLevelNumber(),
                                                       in.getFinestLevelNumber());
        }
        d_hier_math_ops = d_own_hier_math_ops;
    }
#if !defined(NDEBUG)
    else
    {
        TBOX_ASSERT(d_hier_math_ops);
    }
#endif

    // Indicate the operator is initialized.
    d_is_initialized = true;

    IBAMR_TIMER_STOP(t_initialize_operator_state);
    return;
} // initializeOperatorState

void
StaggeredStokesOperator::deallocateOperatorState()
{
    if (!d_is_initialized) return;

    // A reinitialization reuses or rebuilds the state.
    if (d_reinitializing)
    {
        d_is_initialized = false;
        return;
    }

    IBAMR_TIMER_START(t_deallocate_operator_state);

    // Deallocate hierarchy math operations object.
    d_own_hier_math_ops.setNull();
    d_own_hier_math_ops_levels = IBTK::detail::HierarchyLevelsIdentity();
    if (!d_hier_math_ops_external) d_hier_math_ops.setNull();

    // Deallocate the interpolation operators.
    d_hier_bdry_fill.setNull();
    d_hier_bdry_fill_cache.clear();
    d_transaction_comps.clear();
    d_U_fill_pattern.setNull();
    d_P_fill_pattern.setNull();

    // Indicate that the operator is NOT initialized.
    d_is_initialized = false;

    IBAMR_TIMER_STOP(t_deallocate_operator_state);
    return;
} // deallocateOperatorState

void
StaggeredStokesOperator::modifyRhsForBcs(SAMRAIVectorReal<NDIM, double>& y)
{
    const bool fully_periodic = y.getPatchHierarchy()->getGridGeometry()->getPeriodicShift().min() > 0;
    if (!d_homogeneous_bc && !fully_periodic)
    {
        // Set y := y - A*0, i.e., shift the right-hand-side vector to account for
        // inhomogeneous boundary conditions.
        Pointer<SAMRAIVectorReal<NDIM, double>> x = y.cloneVector("");
        Pointer<SAMRAIVectorReal<NDIM, double>> b = y.cloneVector("");
        x->allocateVectorData();
        b->allocateVectorData();
        x->setToScalar(0.0);
        if (d_bc_helper)
        {
            const int U_idx = x->getComponentDescriptorIndex(0);
            const int P_idx = x->getComponentDescriptorIndex(1);
            StaggeredStokesPhysicalBoundaryHelper::setupBcCoefObjects(
                d_U_bc_coefs, d_P_bc_coef, U_idx, P_idx, d_homogeneous_bc);
            d_bc_helper->enforceNormalVelocityBoundaryConditions(
                U_idx, P_idx, d_U_bc_coefs, d_new_time, d_homogeneous_bc);
        }
        StaggeredStokesPhysicalBoundaryHelper::resetBcCoefObjects(d_U_bc_coefs, d_P_bc_coef);
        apply(*x, *b);
        y.subtract(Pointer<SAMRAIVectorReal<NDIM, double>>(&y, false), b);
        free_vector_components(*x);
        free_vector_components(*b);
    }
    const bool homogeneous_bc = true;
    if (d_bc_helper)
    {
        const int U_idx = y.getComponentDescriptorIndex(0);
        const int P_idx = y.getComponentDescriptorIndex(1);
        StaggeredStokesPhysicalBoundaryHelper::setupBcCoefObjects(
            d_U_bc_coefs, d_P_bc_coef, U_idx, P_idx, homogeneous_bc);
        d_bc_helper->enforceNormalVelocityBoundaryConditions(U_idx, P_idx, d_U_bc_coefs, d_new_time, homogeneous_bc);
        StaggeredStokesPhysicalBoundaryHelper::resetBcCoefObjects(d_U_bc_coefs, d_P_bc_coef);
    }
    return;
} // modifyRhsForBcs

void
StaggeredStokesOperator::imposeSolBcs(SAMRAIVectorReal<NDIM, double>& u)
{
    if (d_bc_helper)
    {
        const int U_idx = u.getComponentDescriptorIndex(0);
        const int P_idx = u.getComponentDescriptorIndex(1);
        StaggeredStokesPhysicalBoundaryHelper::setupBcCoefObjects(
            d_U_bc_coefs, d_P_bc_coef, U_idx, P_idx, d_homogeneous_bc);
        d_bc_helper->enforceNormalVelocityBoundaryConditions(U_idx, P_idx, d_U_bc_coefs, d_new_time, d_homogeneous_bc);
        StaggeredStokesPhysicalBoundaryHelper::resetBcCoefObjects(d_U_bc_coefs, d_P_bc_coef);
    }
    return;
} // imposeSolBcs

/////////////////////////////// PROTECTED ////////////////////////////////////

bool
StaggeredStokesOperator::reinitializingOperatorState() const
{
    return d_reinitializing;
} // reinitializingOperatorState

/////////////////////////////// PRIVATE //////////////////////////////////////

//////////////////////////////////////////////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
