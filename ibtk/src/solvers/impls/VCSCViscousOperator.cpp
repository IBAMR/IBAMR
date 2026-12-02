// ---------------------------------------------------------------------
//
// Copyright (c) 2017 - 2026 by the IBAMR developers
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

#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/HierarchyMathOps.h>
#include <ibtk/SCLaplaceOperator.h>
#include <ibtk/StaggeredPhysicalBoundaryHelper.h>
#include <ibtk/VCSCViscousOperator.h>
#include <ibtk/ibtk_enums.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/Database.h>
#include <tbox/Pointer.h>
#include <tbox/Timer.h>

#include <Box.h>
#include <EdgeVariable.h>
#include <MultiblockDataTranslator.h>
#include <NodeVariable.h>
#include <PatchHierarchy.h>
#include <SAMRAIVectorReal.h>
#include <SideVariable.h>
#include <VariableFillPattern.h>

#include <algorithm>
#include <string>
#include <utility>

#include <ibtk/namespaces.h> // IWYU pragma: keep

namespace SAMRAI
{
namespace solv
{
template <int DIM>
class RobinBcCoefStrategy;
} // namespace solv
} // namespace SAMRAI

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Timers.
static Timer* t_apply;
static Timer* t_initialize_operator_state;
static Timer* t_deallocate_operator_state;
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

VCSCViscousOperator::VCSCViscousOperator(std::string object_name, const bool homogeneous_bc)
    : VCSCViscousOperator(std::move(object_name), nullptr, homogeneous_bc)
{
    return;
} // VCSCViscousOperator()

VCSCViscousOperator::VCSCViscousOperator(std::string object_name, Pointer<Database> input_db, const bool homogeneous_bc)
    : SCLaplaceOperator(std::move(object_name), input_db, homogeneous_bc)
{
    // Setup the operator to use default vector-valued boundary conditions.
    setPhysicalBcCoefs(std::vector<RobinBcCoefStrategy<NDIM>*>(NDIM, nullptr));

    // Setup Timers.
    IBTK_DO_ONCE(t_apply = TimerManager::getManager()->getTimer("IBTK::VCSCViscousOperator::apply()");
                 t_initialize_operator_state =
                     TimerManager::getManager()->getTimer("IBTK::VCSCViscousOperator::initializeOperatorState()");
                 t_deallocate_operator_state =
                     TimerManager::getManager()->getTimer("IBTK::VCSCViscousOperator::deallocateOperatorState()"););

    // Set a default interpolation type.
    d_D_interp_type = IBTK::VC_HARMONIC_INTERP;
    return;
} // VCSCViscousOperator()

VCSCViscousOperator::~VCSCViscousOperator()
{
    if (d_is_initialized) deallocateOperatorState();
    return;
} // ~VCSCViscousOperator()

void
VCSCViscousOperator::apply(SAMRAIVectorReal<NDIM, double>& x, SAMRAIVectorReal<NDIM, double>& y)
{
    IBTK_TIMER_START(t_apply);

#if !defined(NDEBUG)
    TBOX_ASSERT(d_is_initialized);
    TBOX_ASSERT(d_bc_coefs.size() == NDIM);
    for (int comp = 0; comp < d_ncomp; ++comp)
    {
        Pointer<SideVariable<NDIM, double>> x_sc_var = x.getComponentVariable(comp);
        Pointer<SideVariable<NDIM, double>> y_sc_var = y.getComponentVariable(comp);
        if (!x_sc_var || !y_sc_var)
        {
            TBOX_ERROR(d_object_name << "::apply()\n"
                                     << "  encountered non-side centered vector components" << std::endl);
        }
        Pointer<SideDataFactory<NDIM, double>> x_factory = x_sc_var->getPatchDataFactory();
        Pointer<SideDataFactory<NDIM, double>> y_factory = y_sc_var->getPatchDataFactory();
        TBOX_ASSERT(x_factory);
        TBOX_ASSERT(y_factory);
        const unsigned int x_depth = x_factory->getDefaultDepth();
        const unsigned int y_depth = y_factory->getDefaultDepth();
        TBOX_ASSERT(x_depth == y_depth);
        if (x_depth != 1 || y_depth != 1)
        {
            TBOX_ERROR(d_object_name << "::apply()\n"
                                     << "  each vector component must have data depth == 1" << std::endl);
        }
    }
#endif

    // Simultaneously fill ghost cell values for all components.
    using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
    std::vector<InterpolationTransactionComponent> transaction_comps;
    for (int comp = 0; comp < d_ncomp; ++comp)
    {
        InterpolationTransactionComponent x_component(x.getComponentDescriptorIndex(comp),
                                                      d_data_refine_type,
                                                      d_use_cf_interpolation,
                                                      d_data_coarsen_type,
                                                      d_bdry_extrap_type,
                                                      /*consistent_type_2_bdry*/ false,
                                                      d_bc_coefs,
                                                      d_fill_pattern,
                                                      enum_to_string(d_bdry_interp_type));
        transaction_comps.push_back(x_component);
    }
    d_hier_bdry_fill->resetTransactionComponents(transaction_comps);
    d_hier_bdry_fill->setHomogeneousBc(d_homogeneous_bc);
    d_hier_bdry_fill->fillData(d_solution_time);
    d_hier_bdry_fill->resetTransactionComponents(d_transaction_comps);

    double alpha = 1.0;
    double beta = 1.0;
    if (d_poisson_spec.cIsZero() || d_poisson_spec.cIsConstant())
    {
        beta = d_poisson_spec.cIsZero() ? 0.0 : d_poisson_spec.getCConstant();
    }

    // Compute the action of the operator.
    for (int comp = 0; comp < d_ncomp; ++comp)
    {
        Pointer<SideVariable<NDIM, double>> x_sc_var = x.getComponentVariable(comp);
        Pointer<SideVariable<NDIM, double>> y_sc_var = y.getComponentVariable(comp);
        const int x_idx = x.getComponentDescriptorIndex(comp);
        const int y_idx = y.getComponentDescriptorIndex(comp);
        d_hier_math_ops->vc_laplace(y_idx,
                                    y_sc_var,
                                    alpha,
                                    beta,
                                    d_poisson_spec.getDPatchDataId(),
#if (NDIM == 2)
                                    Pointer<NodeVariable<NDIM, double>>(nullptr),
#elif (NDIM == 3)
                                    Pointer<EdgeVariable<NDIM, double>>(nullptr),
#endif
                                    x_idx,
                                    x_sc_var,
                                    Pointer<HierarchyGhostCellInterpolation>(nullptr),
                                    d_solution_time,
                                    d_D_interp_type,
                                    d_poisson_spec.cIsVariable() ? d_poisson_spec.getCPatchDataId() : -1);
        d_bc_helpers[comp]->copyDataAtDirichletBoundaries(y_idx, x_idx);
    }

    IBTK_TIMER_STOP(t_apply);
    return;
} // apply

void
VCSCViscousOperator::initializeOperatorState(const SAMRAIVectorReal<NDIM, double>& in,
                                             const SAMRAIVectorReal<NDIM, double>& out)
{
    IBTK_TIMER_START(t_initialize_operator_state);

    // Deallocate through the virtual function, which a subclass may extend; the library deallocation then frees
    // only the data that the initialization does not reuse.
    if (d_is_initialized)
    {
        d_reinitializing = true;
        deallocateOperatorState();
        d_reinitializing = false;
    }

    // Setup operator state.
    d_hierarchy = in.getPatchHierarchy();
    d_coarsest_ln = in.getCoarsestLevelNumber();
    d_finest_ln = in.getFinestLevelNumber();

    d_ncomp = in.getNumberOfComponents();

#if !defined(NDEBUG)
    TBOX_ASSERT(d_hierarchy == out.getPatchHierarchy());
    TBOX_ASSERT(d_coarsest_ln == out.getCoarsestLevelNumber());
    TBOX_ASSERT(d_finest_ln == out.getFinestLevelNumber());
    TBOX_ASSERT(d_ncomp == out.getNumberOfComponents());
#else
    NULL_USE(out);
#endif

    // Reuse the HierarchyMathOps object unless a level was replaced.
    if (!d_hier_math_ops_external)
    {
        const bool levels_changed = d_own_hier_math_ops_levels.changed(*d_hierarchy, d_coarsest_ln, d_finest_ln);
        if (!d_own_hier_math_ops || levels_changed)
        {
            d_own_hier_math_ops =
                new HierarchyMathOps(d_object_name + "::HierarchyMathOps", d_hierarchy, d_coarsest_ln, d_finest_ln);
        }
        d_hier_math_ops = d_own_hier_math_ops;
    }
    else
    {
#if !defined(NDEBUG)
        TBOX_ASSERT(d_hier_math_ops);
#endif
    }

    // Setup cached BC data.
    d_bc_helpers.resize(d_ncomp);
    for (int comp = 0; comp < d_ncomp; ++comp)
    {
        d_bc_helpers[comp] = new StaggeredPhysicalBoundaryHelper();
        d_bc_helpers[comp]->cacheBcCoefData(d_bc_coefs, d_solution_time, d_hierarchy);
    }

    // Setup the interpolation transaction information.
    d_fill_pattern = nullptr;
    using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
    d_transaction_comps.clear();
    for (int comp = 0; comp < d_ncomp; ++comp)
    {
        InterpolationTransactionComponent component(in.getComponentDescriptorIndex(comp),
                                                    d_data_refine_type,
                                                    d_use_cf_interpolation,
                                                    d_data_coarsen_type,
                                                    d_bdry_extrap_type,
                                                    /*consistent_type_2_bdry*/ false,
                                                    d_bc_coefs,
                                                    d_fill_pattern,
                                                    enum_to_string(d_bdry_interp_type));
        d_transaction_comps.push_back(component);
    }

    // Reuse the interpolation operators while the levels and components are unchanged.
    d_hier_bdry_fill_cache.clearIfIndicesDiffer(d_transaction_comps);
    d_hier_bdry_fill = Pointer<HierarchyGhostCellInterpolation>(
        &d_hier_bdry_fill_cache.get(d_transaction_comps, d_hierarchy, d_coarsest_ln, d_finest_ln, d_homogeneous_bc),
        /*managed*/ false);

    // Indicate the operator is initialized.
    d_is_initialized = true;

    IBTK_TIMER_STOP(t_initialize_operator_state);
    return;
} // initializeOperatorState

void
VCSCViscousOperator::deallocateOperatorState()
{
    if (!d_is_initialized) return;

    // A reinitialization reuses or rebuilds the state.
    if (d_reinitializing)
    {
        d_is_initialized = false;
        return;
    }

    IBTK_TIMER_START(t_deallocate_operator_state);

    // Deallocate the interpolation operators.
    d_hier_bdry_fill.setNull();
    d_hier_bdry_fill_cache.clear();
    d_transaction_comps.clear();
    d_fill_pattern.setNull();

    // Deallocate hierarchy math operations object.
    d_own_hier_math_ops.setNull();
    d_own_hier_math_ops_levels = detail::HierarchyLevelsIdentity();
    if (!d_hier_math_ops_external) d_hier_math_ops.setNull();

    // Indicate that the operator is NOT initialized.
    d_is_initialized = false;

    IBTK_TIMER_STOP(t_deallocate_operator_state);
    return;
} // deallocateOperatorState

void
VCSCViscousOperator::setDPatchDataInterpolationType(const IBTK::VCInterpType D_interp_type)
{
    d_D_interp_type = D_interp_type;
    return;
} // setDPatchDataInterpolationType

/////////////////////////////// PRIVATE //////////////////////////////////////

//////////////////////////////////////////////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
