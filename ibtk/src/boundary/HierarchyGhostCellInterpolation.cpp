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

#include <ibtk/CartCellRobinPhysBdryOp.h>
#include <ibtk/CartExtrapPhysBdryOp.h>
#include <ibtk/CartSideRobinPhysBdryOp.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/RefinePatchStrategySet.h>
#include <ibtk/RobinPhysBdryPatchStrategy.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/CoarseBoundaryDataExtension.h>
#include <ibtk/private/CoarseFineOwnerFill.h>
#include <ibtk/private/InterfaceFaceGhostCopy.h>
#include <ibtk/private/centering_and_depth.h>

#include <tbox/Pointer.h>
#include <tbox/Schedule.h>
#include <tbox/Timer.h>
#include <tbox/TimerManager.h>
#include <tbox/Utilities.h>

#include <Box.h>
#include <CartesianGridGeometry.h>
#include <CellData.h>
#include <CoarsenAlgorithm.h>
#include <CoarsenOperator.h>
#include <CoarsenPatchStrategy.h>
#include <CoarsenSchedule.h>
#include <EdgeVariable.h>
#include <NodeVariable.h>
#include <Patch.h>
#include <PatchData.h>
#include <PatchDataFactory.h>
#include <PatchDescriptor.h>
#include <PatchGeometry.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <RefineAlgorithm.h>
#include <RefineOperator.h>
#include <RefinePatchStrategy.h>
#include <RefineSchedule.h>
#include <SideVariable.h>
#include <Variable.h>
#include <VariableDatabase.h>
#include <VariableFillPattern.h>

#include <algorithm>
#include <iterator>
#include <limits>
#include <memory>
#include <numeric>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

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
static Timer* t_initialize_operator_state;
static Timer* t_reset_transaction_component;
static Timer* t_reset_transaction_components;
static Timer* t_reinitialize_operator_state;
static Timer* t_deallocate_operator_state;
static Timer* t_fill_data;
static Timer* t_fill_data_coarsen;
static Timer* t_fill_data_refine;
static Timer* t_fill_data_set_physical_bcs;

// Works around IBAMR/IBSAMRAI2#67: in an in-place refine fill, the side values of a fine patch on the coarse-fine
// interface are overwritten with refined coarse values. Remove once IBAMR requires an IBSAMRAI2 release that fixes #67.
bool
preserves_interface_faces(const HierarchyGhostCellInterpolation::InterpolationTransactionComponent& comp)
{
    return comp.d_dst_data_idx == comp.d_src_data_idx && comp.d_refine_op_name != "NONE";
} // preserves_interface_faces

// In an in-place refine fill, IBAMR/IBSAMRAI2#67 also overwrites the values of node, edge, and face data on the patch
// boundary, and only side data are restored. Remove this check once IBAMR requires an IBSAMRAI2 release that fixes #67.
void
check_in_place_fill_of_patch_boundary_data(
    const HierarchyGhostCellInterpolation::InterpolationTransactionComponent& comp,
    const Pointer<Variable<NDIM>>& var,
    const int finest_ln)
{
    if (finest_ln < 1 || !preserves_interface_faces(comp))
    {
        return;
    }
    Pointer<SideVariable<NDIM, double>> sc_var = var;
    if (sc_var || !var->getPatchDataFactory()->dataLivesOnPatchBorder())
    {
        return;
    }
    TBOX_ERROR("HierarchyGhostCellInterpolation::check_in_place_fill_of_patch_boundary_data():\n"
               << "  variable " << var->getName() << " is filled in place with refine type " << comp.d_refine_op_name
               << " on a level with a coarser level, which overwrites its values on the patch boundary\n"
               << "  fill it from a separate source patch data index\n");
} // check_in_place_fill_of_patch_boundary_data

// The refine strategies of the fill, which also restore the faces along the coarse-fine interface of a patch right
// after the refine operator fills it, before the schedule copies the values to other patches and sets the physical
// boundary values.
class RefineStrategies : public RefinePatchStrategySet
{
public:
    template <typename InputIterator>
    RefineStrategies(InputIterator first, InputIterator last, std::vector<detail::InterfaceFaceGhostCopy*> ghost_copies)
        : RefinePatchStrategySet(first, last, false), d_ghost_copies(std::move(ghost_copies))
    {
    }

    void postprocessRefineBoxes(Patch<NDIM>& fine,
                                const Patch<NDIM>& coarse,
                                const BoxList<NDIM>& fine_boxes,
                                const IntVector<NDIM>& ratio) override
    {
        // The schedule also uses this object for temporary coarser levels, whose patches are not in the hierarchy.
        if (fine.inHierarchy())
        {
            for (detail::InterfaceFaceGhostCopy* const ghost_copy : d_ghost_copies)
            {
                ghost_copy->restore(fine);
            }
        }
        RefinePatchStrategySet::postprocessRefineBoxes(fine, coarse, fine_boxes, ratio);
    }

private:
    // The face ghost copies of the components of the schedule.
    std::vector<detail::InterfaceFaceGhostCopy*> d_ghost_copies;
};

// Whether the component has Robin coefficients that its coarse data can be extended with.
bool
uses_robin_coefs(const HierarchyGhostCellInterpolation::InterpolationTransactionComponent& comp)
{
    return !comp.d_sc_phys_bdry_op &&
           std::any_of(comp.d_robin_bc_coefs.begin(),
                       comp.d_robin_bc_coefs.end(),
                       [](const RobinBcCoefStrategy<NDIM>* coef) { return coef != nullptr; });
} // uses_robin_coefs

// The ghost width of the destination data of a component.
IntVector<NDIM>
destination_ghost_width(const HierarchyGhostCellInterpolation::InterpolationTransactionComponent& comp)
{
    return VariableDatabase<NDIM>::getDatabase()
        ->getPatchDescriptor()
        ->getPatchDataFactory(comp.d_dst_data_idx)
        ->getGhostCellWidth();
} // destination_ghost_width

// The stencil width that the refine schedule of a component must fill on its temporary coarse patches: the width of its
// physical boundary extrapolation, at most its ghost width, and for a coarse-fine interpolation 1, or 2 if its coarse
// data are extended quadratically (no Robin coefficients and two ghost layers).
int
required_stencil_width(const HierarchyGhostCellInterpolation::InterpolationTransactionComponent& comp)
{
    const int ghost_width = destination_ghost_width(comp).min();
    int width = 0;
    if (comp.d_phys_bdry_extrap_type != "NONE")
    {
        width = std::min(CartExtrapPhysBdryOp::getStencilWidth(comp.d_phys_bdry_extrap_type), ghost_width);
    }
    if (comp.d_use_cf_bdry_interpolation)
    {
        width = std::max(width, !uses_robin_coefs(comp) && ghost_width >= 2 ? 2 : 1);
    }
    return width;
} // required_stencil_width

// Group the components into refine schedules. A refine schedule fills the temporary coarse patches of all of its
// components with the largest stencil width of its strategies, and SAMRAI requires every component to have at least
// that many ghost cells. If every component has as many ghost cells as any component requires, all components share
// one schedule. Otherwise the components are grouped by the ghost width of their destination data, in the order of
// their first components.
std::vector<std::vector<unsigned int>>
group_components(const std::vector<HierarchyGhostCellInterpolation::InterpolationTransactionComponent>& comps)
{
    int required_width = 0;
    int smallest_ghost_width = std::numeric_limits<int>::max();
    for (const auto& comp : comps)
    {
        required_width = std::max(required_width, required_stencil_width(comp));
        smallest_ghost_width = std::min(smallest_ghost_width, destination_ghost_width(comp).min());
    }
    std::vector<std::vector<unsigned int>> groups;
    if (required_width <= smallest_ghost_width)
    {
        groups.emplace_back(comps.size());
        std::iota(groups.back().begin(), groups.back().end(), 0U);
        return groups;
    }
    std::vector<IntVector<NDIM>> group_ghost_widths;
    for (unsigned int comp_idx = 0; comp_idx < comps.size(); ++comp_idx)
    {
        const IntVector<NDIM> ghost_width = destination_ghost_width(comps[comp_idx]);
        const auto group = std::distance(group_ghost_widths.begin(),
                                         std::find(group_ghost_widths.begin(), group_ghost_widths.end(), ghost_width));
        if (group == static_cast<std::ptrdiff_t>(groups.size()))
        {
            group_ghost_widths.push_back(ghost_width);
            groups.emplace_back();
        }
        groups[group].push_back(comp_idx);
    }
    return groups;
} // group_components

// Determine whether the coarse data of the components comp_idxs of a schedule are extended by quadratic extrapolation,
// and the stencil width that getRefineOpStencilWidth() returns.
void
determine_extension(const std::vector<HierarchyGhostCellInterpolation::InterpolationTransactionComponent>& comps,
                    const std::vector<unsigned int>& comp_idxs,
                    bool& extrapolate_quadratically,
                    int& stencil_width)
{
    // Quadratic extrapolation uses three layers next to a boundary and requires stencil width 2, which the schedule
    // supports only if all destination data of the schedule have that many ghost cells.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    bool has_extrapolated_component = false;
    bool wide_data = true;
    for (const unsigned int comp_idx : comp_idxs)
    {
        const auto& comp = comps[comp_idx];
        has_extrapolated_component =
            has_extrapolated_component || (comp.d_use_cf_bdry_interpolation && !uses_robin_coefs(comp));
        wide_data =
            wide_data &&
            var_db->getPatchDescriptor()->getPatchDataFactory(comp.d_dst_data_idx)->getGhostCellWidth().min() >= 2;
    }
    extrapolate_quadratically = has_extrapolated_component && wide_data;
    stencil_width = extrapolate_quadratically ? 2 : 1;
    return;
} // determine_extension
} // namespace

// Extends the temporary coarse data of the coarse-fine interpolation beyond physical boundaries with the Robin ghost
// value, or with linear or quadratic extrapolation, as each component requires.
class HierarchyGhostCellInterpolation::CoarseDataExtension : public RefinePatchStrategy<NDIM>
{
public:
    CoarseDataExtension(const HierarchyGhostCellInterpolation& ghost_fill, std::vector<unsigned int> comp_idxs);

    void setFillTime(const double fill_time)
    {
        d_fill_time = fill_time;
        for (const auto& op : d_comp_ops)
        {
            if (op) op->setHomogeneousBc(d_ghost_fill.d_homogeneous_bc);
        }
    }

    void setPhysicalBoundaryConditions(Patch<NDIM>& patch,
                                       double fill_time,
                                       const IntVector<NDIM>& ghost_width_to_fill) override;

    IntVector<NDIM> getRefineOpStencilWidth() const override;

    void preprocessRefine(Patch<NDIM>& fine,
                          const Patch<NDIM>& coarse,
                          const Box<NDIM>& fine_box,
                          const IntVector<NDIM>& ratio) override;

    void postprocessRefine(Patch<NDIM>& fine,
                           const Patch<NDIM>& coarse,
                           const Box<NDIM>& fine_box,
                           const IntVector<NDIM>& ratio) override;

    // Stop if the extension that the components determine differs from the one made at set-up. Otherwise, make the
    // operators of the extension for the new components.
    void checkReset(const std::vector<InterpolationTransactionComponent>& comps);

private:
    void makeOperators(const std::vector<InterpolationTransactionComponent>& comps);

    const HierarchyGhostCellInterpolation& d_ghost_fill;
    // The components of the schedule that uses this object.
    std::vector<unsigned int> d_comp_idxs;
    // The operator that extends the coarse data of each component with Robin coefficients; null for the others.
    std::vector<std::unique_ptr<detail::CoarseDataExtensionOp>> d_comp_ops;
    CartExtrapPhysBdryOp d_extrap_op;
    int d_stencil_width = 1;
    bool d_extrapolate_quadratically = false;
    double d_fill_time = 0.0;
};

HierarchyGhostCellInterpolation::CoarseDataExtension::CoarseDataExtension(
    const HierarchyGhostCellInterpolation& ghost_fill,
    std::vector<unsigned int> comp_idxs)
    : d_ghost_fill(ghost_fill), d_comp_idxs(std::move(comp_idxs))
{
    d_extrap_op.setExtrapolationType("QUADRATIC");
    determine_extension(d_ghost_fill.d_transaction_comps, d_comp_idxs, d_extrapolate_quadratically, d_stencil_width);
    makeOperators(d_ghost_fill.d_transaction_comps);
    return;
} // CoarseDataExtension

void
HierarchyGhostCellInterpolation::CoarseDataExtension::makeOperators(
    const std::vector<InterpolationTransactionComponent>& comps)
{
    d_comp_ops.clear();
    d_comp_ops.resize(comps.size());
    for (const unsigned int comp_idx : d_comp_idxs)
    {
        const InterpolationTransactionComponent& comp = comps[comp_idx];
        if (!uses_robin_coefs(comp)) continue;
        d_comp_ops[comp_idx] = std::make_unique<detail::CoarseDataExtensionOp>(comp.d_dst_data_idx,
                                                                               comp.d_robin_bc_coefs,
                                                                               d_ghost_fill.d_homogeneous_bc,
                                                                               comp.d_extend_coarse_data_linearly);
    }
    return;
} // makeOperators

void
HierarchyGhostCellInterpolation::CoarseDataExtension::checkReset(
    const std::vector<InterpolationTransactionComponent>& comps)
{
    bool extrapolate_quadratically = false;
    int stencil_width = 1;
    determine_extension(comps, d_comp_idxs, extrapolate_quadratically, stencil_width);
    if (extrapolate_quadratically != d_extrapolate_quadratically || stencil_width != d_stencil_width)
    {
        TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                   << "  the new transaction components require a different extension of the coarse data beyond "
                      "physical boundaries\n"
                   << "  call initializeOperatorState() with the new transaction components instead\n");
    }
    makeOperators(comps);
    return;
} // checkReset

void
HierarchyGhostCellInterpolation::CoarseDataExtension::setPhysicalBoundaryConditions(
    Patch<NDIM>& /*patch*/,
    const double /*fill_time*/,
    const IntVector<NDIM>& /*ghost_width_to_fill*/)
{
    // intentionally blank
    return;
} // setPhysicalBoundaryConditions

IntVector<NDIM>
HierarchyGhostCellInterpolation::CoarseDataExtension::getRefineOpStencilWidth() const
{
    return d_stencil_width;
} // getRefineOpStencilWidth

void
HierarchyGhostCellInterpolation::CoarseDataExtension::preprocessRefine(Patch<NDIM>& /*fine*/,
                                                                       const Patch<NDIM>& /*coarse*/,
                                                                       const Box<NDIM>& /*fine_box*/,
                                                                       const IntVector<NDIM>& /*ratio*/)
{
    // intentionally blank
    return;
} // preprocessRefine

void
HierarchyGhostCellInterpolation::CoarseDataExtension::postprocessRefine(Patch<NDIM>& fine,
                                                                        const Patch<NDIM>& coarse,
                                                                        const Box<NDIM>& /*fine_box*/,
                                                                        const IntVector<NDIM>& /*ratio*/)
{
    // Interpolation from coarse data occurs only on patches of the hierarchy.
    if (!fine.inHierarchy())
    {
        return;
    }

    Pointer<PatchGeometry<NDIM>> pgeom = coarse.getPatchGeometry();
    if (!pgeom->getTouchesRegularBoundary())
    {
        return;
    }

    // The data of the temporary coarse patch, which SAMRAI passes as const, are scratch data of the schedule.
    Patch<NDIM>& coarse_patch = const_cast<Patch<NDIM>&>(coarse);
    for (const unsigned int comp_idx : d_comp_idxs)
    {
        if (!d_ghost_fill.d_coarse_fine_fills[comp_idx])
        {
            continue;
        }
        const InterpolationTransactionComponent& comp = d_ghost_fill.d_transaction_comps[comp_idx];
        const int dst_data_idx = comp.d_dst_data_idx;
        Pointer<PatchData<NDIM>> coarse_data = coarse.getPatchData(dst_data_idx);
        if (d_comp_ops[comp_idx])
        {
            d_comp_ops[comp_idx]->extend(coarse_patch, d_fill_time);
        }
        else if (d_extrapolate_quadratically)
        {
            d_extrap_op.setPatchDataIndex(dst_data_idx);
            d_extrap_op.setPhysicalBoundaryConditions(coarse_patch, 0.0, coarse_data->getGhostCellWidth());
        }
    }
    return;
} // postprocessRefine

/////////////////////////////// PUBLIC ///////////////////////////////////////

HierarchyGhostCellInterpolation::HierarchyGhostCellInterpolation()
{
    // Setup Timers.
    IBTK_DO_ONCE(
        t_initialize_operator_state =
            TimerManager::getManager()->getTimer("IBTK::HierarchyGhostCellInterpolation::initializeOperatorState()");
        t_reset_transaction_component =
            TimerManager::getManager()->getTimer("IBTK::HierarchyGhostCellInterpolation::resetTransactionComponent()");
        t_reset_transaction_components =
            TimerManager::getManager()->getTimer("IBTK::HierarchyGhostCellInterpolation::resetTransactionComponents()");
        t_reinitialize_operator_state =
            TimerManager::getManager()->getTimer("IBTK::HierarchyGhostCellInterpolation::reinitializeOperatorState()");
        t_deallocate_operator_state =
            TimerManager::getManager()->getTimer("IBTK::HierarchyGhostCellInterpolation::deallocateOperatorState()");
        t_fill_data = TimerManager::getManager()->getTimer("IBTK::HierarchyGhostCellInterpolation::fillData()");
        t_fill_data_coarsen =
            TimerManager::getManager()->getTimer("IBTK::HierarchyGhostCellInterpolation::fillData()[coarsen]");
        t_fill_data_refine =
            TimerManager::getManager()->getTimer("IBTK::HierarchyGhostCellInterpolation::fillData()[refine]");
        t_fill_data_set_physical_bcs = TimerManager::getManager()->getTimer(
            "IBTK::HierarchyGhostCellInterpolation::fillData()[set_physical_bcs]"););
    return;
} // HierarchyGhostCellInterpolation

HierarchyGhostCellInterpolation::~HierarchyGhostCellInterpolation()
{
    if (d_is_initialized) deallocateOperatorState();
    return;
} // ~HierarchyGhostCellInterpolation

void
HierarchyGhostCellInterpolation::setHomogeneousBc(const bool homogeneous_bc)
{
    d_homogeneous_bc = homogeneous_bc;
    return;
} // setHomogeneousBc

void
HierarchyGhostCellInterpolation::initializeOperatorState(const InterpolationTransactionComponent transaction_comp,
                                                         const Pointer<PatchHierarchy<NDIM>> hierarchy,
                                                         const int coarsest_ln,
                                                         const int finest_ln)
{
    IBTK_TIMER_START(t_initialize_operator_state);

    initializeOperatorState(
        std::vector<InterpolationTransactionComponent>(1, transaction_comp), hierarchy, coarsest_ln, finest_ln);

    IBTK_TIMER_STOP(t_initialize_operator_state);
    return;
} // initializeOperatorState

void
HierarchyGhostCellInterpolation::initializeOperatorState(
    const std::vector<InterpolationTransactionComponent>& transaction_comps,
    const Pointer<PatchHierarchy<NDIM>> hierarchy,
    const int coarsest_ln,
    const int finest_ln)
{
    IBTK_TIMER_START(t_initialize_operator_state);

    // Deallocate the operator state if the operator is already initialized.
    if (d_is_initialized) deallocateOperatorState();

    // Reset the transaction components.
    d_transaction_comps = transaction_comps;

    // Cache hierarchy data.
    d_hierarchy = hierarchy;
    d_grid_geom = d_hierarchy->getGridGeometry();
    d_coarsest_ln = coarsest_ln == invalid_level_number ? 0 : coarsest_ln;
    d_finest_ln = finest_ln == invalid_level_number ? d_hierarchy->getFinestLevelNumber() : finest_ln;

    // Register the IBTK transfer operators with the grid geometry object.
    register_ibtk_transfer_operators(*d_grid_geom);

    // Setup cached coarsen algorithms and schedules.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    bool registered_coarsen_op = false;
    d_coarsen_alg = new CoarsenAlgorithm<NDIM>();
    for (const auto& transaction_comp : d_transaction_comps)
    {
        const std::string& coarsen_op_name = transaction_comp.d_coarsen_op_name;
        if (coarsen_op_name != "NONE")
        {
            const int src_data_idx = transaction_comp.d_src_data_idx;
            Pointer<Variable<NDIM>> var;
            var_db->mapIndexToVariable(src_data_idx, var);
#if !defined(NDEBUG)
            TBOX_ASSERT(var);
#endif
            Pointer<CoarsenOperator<NDIM>> coarsen_op = d_grid_geom->lookupCoarsenOperator(var, coarsen_op_name);
#if !defined(NDEBUG)
            TBOX_ASSERT(coarsen_op);
#endif
            d_coarsen_alg->registerCoarsen(src_data_idx, src_data_idx, coarsen_op);
            registered_coarsen_op = true;
        }
    }

    d_coarsen_strategy = nullptr;

    d_coarsen_scheds.resize(d_finest_ln + 1);
    if (registered_coarsen_op)
    {
        for (int src_ln = std::max(1, d_coarsest_ln); src_ln <= d_finest_ln; ++src_ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(src_ln);
            Pointer<PatchLevel<NDIM>> coarser_level = d_hierarchy->getPatchLevel(src_ln - 1);
            d_coarsen_scheds[src_ln] = d_coarsen_alg->createSchedule(coarser_level, level, d_coarsen_strategy.get());
        }
    }

    // Setup cached refine algorithms and schedules.
    d_centering_and_depth.clear();
    d_centering_and_depth.resize(d_transaction_comps.size());
    d_coarse_fine_fills.clear();
    d_coarse_fine_fills.resize(d_transaction_comps.size());
    d_face_ghost_copies.clear();
    d_face_ghost_copies.resize(d_transaction_comps.size());
    d_extrap_bc_ops.resize(d_transaction_comps.size());
    d_cc_robin_bc_ops.resize(d_transaction_comps.size());
    d_sc_robin_bc_ops.resize(d_transaction_comps.size());
    d_refine_scheds_built_in_place.resize(d_transaction_comps.size());
    std::vector<Pointer<RefineOperator<NDIM>>> refine_ops(d_transaction_comps.size());
    std::vector<std::vector<RefinePatchStrategy<NDIM>*>> comp_strategies(d_transaction_comps.size());
    for (unsigned int comp_idx = 0; comp_idx < d_transaction_comps.size(); ++comp_idx)
    {
        const int dst_data_idx = d_transaction_comps[comp_idx].d_dst_data_idx;
        const int src_data_idx = d_transaction_comps[comp_idx].d_src_data_idx;
        if (d_transaction_comps[comp_idx].d_consistent_type_2_bdry)
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::initializeOperatorState():\n"
                       << "  transaction component " << comp_idx << " sets consistent_type_2_bdry to true, but the "
                       << "coarse-fine interpolation no longer treats type 2 ghost cells separately\n"
                       << "  set consistent_type_2_bdry to false\n");
        }
        d_centering_and_depth[comp_idx] = { detail::get_centering_and_depth(dst_data_idx),
                                            detail::get_centering_and_depth(src_data_idx) };
        d_refine_scheds_built_in_place[comp_idx] = src_data_idx == dst_data_idx;
        const std::string& phys_bdry_type = d_transaction_comps[comp_idx].d_phys_bdry_type;
        Pointer<Variable<NDIM>> var;
        var_db->mapIndexToVariable(src_data_idx, var);
        Pointer<CellVariable<NDIM, double>> cc_var = var;
        Pointer<NodeVariable<NDIM, double>> nc_var = var;
        Pointer<SideVariable<NDIM, double>> sc_var = var;
        Pointer<EdgeVariable<NDIM, double>> ec_var = var;
        Pointer<FaceVariable<NDIM, double>> fc_var = var;
        if (d_transaction_comps[comp_idx].d_extend_coarse_data_linearly && !cc_var)
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::initializeOperatorState():\n"
                       << "  d_extend_coarse_data_linearly is true for transaction component " << comp_idx
                       << ", whose data are not cell-centered\n"
                       << "  set d_extend_coarse_data_linearly only for cell-centered data\n");
        }
        Pointer<RefineOperator<NDIM>> refine_op = nullptr;
        Pointer<VariableFillPattern<NDIM>> fill_pattern = d_transaction_comps[comp_idx].d_fill_pattern;
        check_in_place_fill_of_patch_boundary_data(d_transaction_comps[comp_idx], var, d_finest_ln);
        if (cc_var)
        {
            if (d_transaction_comps[comp_idx].d_refine_op_name != "NONE")
            {
                refine_op = d_grid_geom->lookupRefineOperator(var, d_transaction_comps[comp_idx].d_refine_op_name);
            }
            if (d_transaction_comps[comp_idx].d_use_cf_bdry_interpolation)
            {
                d_coarse_fine_fills[comp_idx] = std::make_unique<detail::CoarseFineOwnerFill>(
                    d_hierarchy,
                    d_coarsest_ln,
                    d_finest_ln,
                    dst_data_idx,
                    src_data_idx,
                    fill_pattern,
                    d_transaction_comps[comp_idx].d_refine_op_name != "NONE",
                    !uses_robin_coefs(d_transaction_comps[comp_idx]));
                comp_strategies[comp_idx].push_back(d_coarse_fine_fills[comp_idx].get());
            }
        }
        else if (nc_var)
        {
            if (d_transaction_comps[comp_idx].d_refine_op_name != "NONE")
            {
                refine_op = d_grid_geom->lookupRefineOperator(var, d_transaction_comps[comp_idx].d_refine_op_name);
            }
            if (d_transaction_comps[comp_idx].d_use_cf_bdry_interpolation)
            {
                TBOX_ERROR("not supported yet.\n");
            }
        }
        else if (sc_var)
        {
            if (d_transaction_comps[comp_idx].d_refine_op_name != "NONE")
            {
                refine_op = d_grid_geom->lookupRefineOperator(var, d_transaction_comps[comp_idx].d_refine_op_name);
            }
            // Every side-centered component gets the faces of the fine patches along the coarse-fine interface in the
            // ghost cells of the other patches, whatever the refine operator.
            d_face_ghost_copies[comp_idx] = std::make_unique<detail::InterfaceFaceGhostCopy>(
                d_hierarchy,
                d_coarsest_ln,
                d_finest_ln,
                dst_data_idx,
                src_data_idx,
                fill_pattern,
                preserves_interface_faces(d_transaction_comps[comp_idx]));
            if (d_transaction_comps[comp_idx].d_use_cf_bdry_interpolation)
            {
                d_coarse_fine_fills[comp_idx] = std::make_unique<detail::CoarseFineOwnerFill>(
                    d_hierarchy,
                    d_coarsest_ln,
                    d_finest_ln,
                    dst_data_idx,
                    src_data_idx,
                    fill_pattern,
                    d_transaction_comps[comp_idx].d_refine_op_name != "NONE",
                    !uses_robin_coefs(d_transaction_comps[comp_idx]));
                comp_strategies[comp_idx].push_back(d_coarse_fine_fills[comp_idx].get());
            }
        }
        else if (ec_var)
        {
            if (d_transaction_comps[comp_idx].d_refine_op_name != "NONE")
            {
                refine_op = d_grid_geom->lookupRefineOperator(var, d_transaction_comps[comp_idx].d_refine_op_name);
            }
            if (d_transaction_comps[comp_idx].d_use_cf_bdry_interpolation)
            {
                TBOX_ERROR("not supported yet.\n");
            }
        }
        else if (fc_var)
        {
            if (d_transaction_comps[comp_idx].d_refine_op_name != "NONE")
            {
                refine_op = d_grid_geom->lookupRefineOperator(var, d_transaction_comps[comp_idx].d_refine_op_name);
            }
            if (d_transaction_comps[comp_idx].d_use_cf_bdry_interpolation)
            {
                TBOX_ERROR("not supported yet.\n");
            }
        }
        else
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::initializeOperatorState():\n"
                       << "  only double-precision cell-, node-, side-, or edge-centered data is "
                          "presently supported."
                       << std::endl);
        }

        refine_ops[comp_idx] = refine_op;

        const std::string& phys_bdry_extrap_type = d_transaction_comps[comp_idx].d_phys_bdry_extrap_type;
        if (phys_bdry_extrap_type != "NONE")
        {
            d_extrap_bc_ops[comp_idx] = new CartExtrapPhysBdryOp(dst_data_idx, phys_bdry_extrap_type);
            comp_strategies[comp_idx].push_back(d_extrap_bc_ops[comp_idx]);
        }

        const std::vector<RobinBcCoefStrategy<NDIM>*>& robin_bc_coefs = d_transaction_comps[comp_idx].d_robin_bc_coefs;
        bool null_bc_coefs = true;
        for (const auto& robin_bc_coef : robin_bc_coefs)
        {
            if (robin_bc_coef) null_bc_coefs = false;
        }
        if (!null_bc_coefs && cc_var)
        {
            d_cc_robin_bc_ops[comp_idx] =
                new CartCellRobinPhysBdryOp(dst_data_idx, robin_bc_coefs, d_homogeneous_bc, phys_bdry_type);
        }
        if (!null_bc_coefs && sc_var && !d_transaction_comps[comp_idx].d_sc_phys_bdry_op)
        {
#if !defined(NDEBUG)
            TBOX_ASSERT(robin_bc_coefs.size() % NDIM == 0);
#endif
            d_sc_robin_bc_ops[comp_idx] =
                new CartSideRobinPhysBdryOp(dst_data_idx, robin_bc_coefs, d_homogeneous_bc, phys_bdry_type);
        }
    }

    d_schedule_groups.clear();
    for (std::vector<unsigned int>& comp_idxs : group_components(d_transaction_comps))
    {
        ScheduleGroup& group = d_schedule_groups.emplace_back();
        group.comp_idxs = std::move(comp_idxs);
        group.refine_alg = new RefineAlgorithm<NDIM>();
        std::vector<RefinePatchStrategy<NDIM>*> refine_patch_strategies;
        std::vector<detail::InterfaceFaceGhostCopy*> ghost_copies;
        bool has_coarse_fine_fill = false;
        for (const unsigned int comp_idx : group.comp_idxs)
        {
            const InterpolationTransactionComponent& comp = d_transaction_comps[comp_idx];
            group.refine_alg->registerRefine(comp.d_dst_data_idx,
                                             comp.d_src_data_idx,
                                             comp.d_dst_data_idx,
                                             refine_ops[comp_idx],
                                             comp.d_fill_pattern);
            refine_patch_strategies.insert(
                refine_patch_strategies.end(), comp_strategies[comp_idx].begin(), comp_strategies[comp_idx].end());
            if (d_face_ghost_copies[comp_idx]) ghost_copies.push_back(d_face_ghost_copies[comp_idx].get());
            has_coarse_fine_fill = has_coarse_fine_fill || d_coarse_fine_fills[comp_idx];
        }

        // Extend the coarse data before the coarse-fine interpolations use them.
        if (has_coarse_fine_fill)
        {
            group.coarse_extension = std::make_unique<CoarseDataExtension>(*this, group.comp_idxs);
            refine_patch_strategies.insert(refine_patch_strategies.begin(), group.coarse_extension.get());
        }
        group.refine_strategy = std::make_unique<RefineStrategies>(
            refine_patch_strategies.begin(), refine_patch_strategies.end(), std::move(ghost_copies));
        group.refine_scheds.resize(d_finest_ln + 1);
        for (int dst_ln = d_coarsest_ln; dst_ln <= d_finest_ln; ++dst_ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(dst_ln);
            group.refine_scheds[dst_ln] =
                group.refine_alg->createSchedule(level, dst_ln - 1, d_hierarchy, group.refine_strategy.get());
        }
    }

    // One schedule for each level sends the faces along the coarse-fine interface and the coarse-fine values of all
    // components.
    d_interface_scheds.clear();
    d_interface_scheds.resize(d_finest_ln + 1);
    const bool has_interface_data =
        std::any_of(
            d_face_ghost_copies.begin(), d_face_ghost_copies.end(), [](const auto& c) { return c != nullptr; }) ||
        std::any_of(d_coarse_fine_fills.begin(), d_coarse_fine_fills.end(), [](const auto& f) { return f != nullptr; });
    for (int dst_ln = std::max(1, d_coarsest_ln); has_interface_data && dst_ln <= d_finest_ln; ++dst_ln)
    {
        d_interface_scheds[dst_ln] = std::make_unique<Schedule>();
        for (unsigned int comp_idx = 0; comp_idx < d_transaction_comps.size(); ++comp_idx)
        {
            if (d_face_ghost_copies[comp_idx])
            {
                d_face_ghost_copies[comp_idx]->appendTransactions(dst_ln, *d_interface_scheds[dst_ln]);
            }
            if (d_coarse_fine_fills[comp_idx])
            {
                d_coarse_fine_fills[comp_idx]->appendTransactions(dst_ln, *d_interface_scheds[dst_ln]);
            }
        }
    }

    // Setup physical BC type.
    setHomogeneousBc(d_homogeneous_bc);

    // Indicate the operator is initialized.
    d_is_initialized = true;

    IBTK_TIMER_STOP(t_initialize_operator_state);
    return;
} // initializeOperatorState

void
HierarchyGhostCellInterpolation::resetTransactionComponent(const InterpolationTransactionComponent& transaction_comp)
{
    IBTK_TIMER_START(t_reset_transaction_component);

#if !defined(NDEBUG)
    TBOX_ASSERT(d_is_initialized);
#endif
    if (d_transaction_comps.size() != 1)
    {
        TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponent():"
                   << "  invalid reset operation.  attempting to change the number of registered "
                      "interpolation transaction components.\n");
    }
    resetTransactionComponents(std::vector<InterpolationTransactionComponent>(1, transaction_comp));

    IBTK_TIMER_STOP(t_reset_transaction_component);
    return;
} // resetTransactionComponent

void
HierarchyGhostCellInterpolation::resetTransactionComponents(
    const std::vector<InterpolationTransactionComponent>& transaction_comps)
{
    IBTK_TIMER_START(t_reset_transaction_components);

#if !defined(NDEBUG)
    TBOX_ASSERT(d_is_initialized);
#endif
    if (d_transaction_comps.size() != transaction_comps.size())
    {
        TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():"
                   << "  invalid reset operation.  attempting to change the number of registered "
                      "interpolation transaction components.\n");
    }

    // The data and the coarse-fine fills are set up once, in initializeOperatorState(). A reset that changes Robin
    // coefficients that the fill does not use keeps its choice of one-sided stencils, which stays valid: only the order
    // of the values at the ends of the interface differs.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    for (unsigned int comp_idx = 0; comp_idx < transaction_comps.size(); ++comp_idx)
    {
        if (transaction_comps[comp_idx].d_consistent_type_2_bdry)
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                       << "  new transaction component " << comp_idx << " sets consistent_type_2_bdry to true, but the "
                       << "coarse-fine interpolation no longer treats type 2 ghost cells separately\n"
                       << "  set consistent_type_2_bdry to false\n");
        }
        const std::array<detail::CenteringAndDepth, 2> centering_and_depth = {
            detail::get_centering_and_depth(transaction_comps[comp_idx].d_dst_data_idx),
            detail::get_centering_and_depth(transaction_comps[comp_idx].d_src_data_idx)
        };
        for (unsigned int k = 0; k < 2; ++k)
        {
            if (centering_and_depth[k] != d_centering_and_depth[comp_idx][k])
            {
                TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                           << "  new transaction component " << comp_idx << " has "
                           << (k == 0 ? "destination" : "source") << " " << detail::to_string(centering_and_depth[k])
                           << ", but initializeOperatorState() set up "
                           << detail::to_string(d_centering_and_depth[comp_idx][k]) << "\n"
                           << "  call initializeOperatorState() with the new transaction components instead\n");
            }
        }
        const bool use_coarse_fine_interpolation = transaction_comps[comp_idx].d_use_cf_bdry_interpolation;
        if (use_coarse_fine_interpolation != d_transaction_comps[comp_idx].d_use_cf_bdry_interpolation)
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                       << "  new transaction component " << comp_idx << " sets use_cf_bdry_interpolation to "
                       << std::boolalpha << use_coarse_fine_interpolation
                       << ", but initializeOperatorState() set it to " << !use_coarse_fine_interpolation << "\n"
                       << "  call initializeOperatorState() with the new transaction components instead\n");
        }

        // A reset must not remove the operator: initializeOperatorState() sets up the Robin fill of a side-centered
        // component only if the component has no physical boundary operator.
        if (d_transaction_comps[comp_idx].d_sc_phys_bdry_op && !transaction_comps[comp_idx].d_sc_phys_bdry_op)
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                       << "  new transaction component " << comp_idx
                       << " has no physical boundary operator, unlike the current one\n"
                       << "  call initializeOperatorState() with the new transaction components instead\n");
        }

        // A reset reuses the extrapolation and Robin operators that initializeOperatorState() created for each
        // component. Only cell- and side-centered data have a Robin fill, and a side-centered component with a
        // physical boundary operator does not use one.
        const InterpolationTransactionComponent& transaction_comp = transaction_comps[comp_idx];
        const bool needs_extrap_fill = transaction_comp.d_phys_bdry_extrap_type != "NONE";
        if (needs_extrap_fill != static_cast<bool>(d_extrap_bc_ops[comp_idx]))
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                       << "  new transaction component " << comp_idx
                       << " changes the physical boundary extrapolation type between NONE and "
                       << (needs_extrap_fill ? transaction_comp.d_phys_bdry_extrap_type :
                                               d_transaction_comps[comp_idx].d_phys_bdry_extrap_type)
                       << "\n"
                       << "  call initializeOperatorState() with the new transaction components instead\n");
        }
        Pointer<Variable<NDIM>> var;
        var_db->mapIndexToVariable(transaction_comp.d_src_data_idx, var);
        Pointer<CellVariable<NDIM, double>> cc_var = var;
        Pointer<SideVariable<NDIM, double>> sc_var = var;
        const bool has_robin_bc_coefs =
            std::any_of(transaction_comp.d_robin_bc_coefs.begin(),
                        transaction_comp.d_robin_bc_coefs.end(),
                        [](const RobinBcCoefStrategy<NDIM>* const bc_coef) { return bc_coef != nullptr; });
        const bool needs_cc_robin_fill = has_robin_bc_coefs && cc_var;
        const bool needs_sc_robin_fill = has_robin_bc_coefs && sc_var && !transaction_comp.d_sc_phys_bdry_op;
        const bool uses_sc_robin_fill =
            static_cast<bool>(d_sc_robin_bc_ops[comp_idx]) && !transaction_comp.d_sc_phys_bdry_op;
        if (needs_cc_robin_fill != static_cast<bool>(d_cc_robin_bc_ops[comp_idx]) ||
            needs_sc_robin_fill != uses_sc_robin_fill)
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                       << "  new transaction component " << comp_idx
                       << " adds or removes non-null Robin coefficients that the fill uses\n"
                       << "  call initializeOperatorState() with the new transaction components instead\n");
        }
    }
    const std::vector<std::vector<unsigned int>> groups = group_components(transaction_comps);
    if (!std::equal(groups.begin(),
                    groups.end(),
                    d_schedule_groups.begin(),
                    d_schedule_groups.end(),
                    [](const std::vector<unsigned int>& comp_idxs, const ScheduleGroup& group)
                    { return comp_idxs == group.comp_idxs; }))
    {
        TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                   << "  the new transaction components require a different grouping into refine schedules\n"
                   << "  call initializeOperatorState() with the new transaction components instead\n");
    }

    // SAMRAI leaves out the copy within each patch from a refine schedule built with the source as the destination.
    for (unsigned int comp_idx = 0; comp_idx < transaction_comps.size(); ++comp_idx)
    {
        const int dst_data_idx = transaction_comps[comp_idx].d_dst_data_idx;
        const int src_data_idx = transaction_comps[comp_idx].d_src_data_idx;
        if (d_refine_scheds_built_in_place[comp_idx] && src_data_idx != dst_data_idx)
        {
            TBOX_ERROR(
                "HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                << "  new transaction component " << comp_idx << " has source data index " << src_data_idx
                << " and destination data index " << dst_data_idx << "\n"
                << "  the schedules of this component were built with equal source and destination data indices\n"
                << "  call initializeOperatorState() with the new transaction components instead\n");
        }
    }

    // The extension of the coarse data is set up once, in initializeOperatorState().
    for (const ScheduleGroup& group : d_schedule_groups)
    {
        if (group.coarse_extension)
        {
            group.coarse_extension->checkReset(transaction_comps);
        }
    }

    // Reset the transaction components.
    d_transaction_comps = transaction_comps;

    // Reset cached coarsen algorithms and schedules.
    bool registered_coarsen_op = false;
    d_coarsen_alg = new CoarsenAlgorithm<NDIM>();
    for (const auto& transaction_comp : d_transaction_comps)
    {
        const std::string& coarsen_op_name = transaction_comp.d_coarsen_op_name;
        if (coarsen_op_name != "NONE")
        {
            const int src_data_idx = transaction_comp.d_src_data_idx;
            Pointer<Variable<NDIM>> var;
            var_db->mapIndexToVariable(src_data_idx, var);
#if !defined(NDEBUG)
            TBOX_ASSERT(var);
#endif
            Pointer<CoarsenOperator<NDIM>> coarsen_op = d_grid_geom->lookupCoarsenOperator(var, coarsen_op_name);
#if !defined(NDEBUG)
            TBOX_ASSERT(coarsen_op);
#endif
            d_coarsen_alg->registerCoarsen(src_data_idx, src_data_idx, coarsen_op);
            registered_coarsen_op = true;
        }
    }

    if (registered_coarsen_op)
    {
        for (int src_ln = std::max(1, d_coarsest_ln); src_ln <= d_finest_ln; ++src_ln)
        {
            d_coarsen_alg->resetSchedule(d_coarsen_scheds[src_ln]);
        }
    }

    // Reset cached refine algorithms and schedules.
    std::vector<Pointer<RefineOperator<NDIM>>> refine_ops(d_transaction_comps.size());
    for (unsigned int comp_idx = 0; comp_idx < d_transaction_comps.size(); ++comp_idx)
    {
        const int dst_data_idx = d_transaction_comps[comp_idx].d_dst_data_idx;
        const int src_data_idx = d_transaction_comps[comp_idx].d_src_data_idx;
        Pointer<Variable<NDIM>> var;
        var_db->mapIndexToVariable(src_data_idx, var);
        Pointer<CellVariable<NDIM, double>> cc_var = var;
        Pointer<NodeVariable<NDIM, double>> nc_var = var;
        Pointer<SideVariable<NDIM, double>> sc_var = var;
        Pointer<EdgeVariable<NDIM, double>> ec_var = var;
        if (d_transaction_comps[comp_idx].d_extend_coarse_data_linearly && !cc_var)
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                       << "  d_extend_coarse_data_linearly is true for transaction component " << comp_idx
                       << ", whose data are not cell-centered\n"
                       << "  set d_extend_coarse_data_linearly only for cell-centered data\n");
        }
        Pointer<RefineOperator<NDIM>> refine_op = nullptr;
        Pointer<VariableFillPattern<NDIM>> fill_pattern = d_transaction_comps[comp_idx].d_fill_pattern;
        check_in_place_fill_of_patch_boundary_data(d_transaction_comps[comp_idx], var, d_finest_ln);
        if (sc_var)
        {
            const bool protect = preserves_interface_faces(d_transaction_comps[comp_idx]);
            if (protect != d_face_ghost_copies[comp_idx]->protectsFaces())
            {
                TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                           << "  new transaction component " << comp_idx
                           << " changes whether it fills in place with a refine operator\n"
                           << "  call initializeOperatorState() with the new transaction components instead\n");
            }
            else
            {
                d_face_ghost_copies[comp_idx]->resetPatchDataIndices(dst_data_idx, src_data_idx, fill_pattern);
            }
        }
        if (d_coarse_fine_fills[comp_idx])
        {
            d_coarse_fine_fills[comp_idx]->resetPatchDataIndices(dst_data_idx,
                                                                 src_data_idx,
                                                                 d_transaction_comps[comp_idx].d_fill_pattern,
                                                                 d_transaction_comps[comp_idx].d_refine_op_name !=
                                                                     "NONE");
        }
        if (cc_var)
        {
            if (d_transaction_comps[comp_idx].d_refine_op_name != "NONE")
            {
                refine_op = d_grid_geom->lookupRefineOperator(var, d_transaction_comps[comp_idx].d_refine_op_name);
            }
        }
        else if (nc_var)
        {
            if (d_transaction_comps[comp_idx].d_refine_op_name != "NONE")
            {
                refine_op = d_grid_geom->lookupRefineOperator(var, d_transaction_comps[comp_idx].d_refine_op_name);
            }
        }
        else if (sc_var)
        {
            if (d_transaction_comps[comp_idx].d_refine_op_name != "NONE")
            {
                refine_op = d_grid_geom->lookupRefineOperator(var, d_transaction_comps[comp_idx].d_refine_op_name);
            }
        }
        else if (ec_var)
        {
            if (d_transaction_comps[comp_idx].d_refine_op_name != "NONE")
            {
                refine_op = d_grid_geom->lookupRefineOperator(var, d_transaction_comps[comp_idx].d_refine_op_name);
            }
        }
        else
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                       << "  only double-precision cell-, node-, side-, or edge-centered data is "
                          "presently supported."
                       << std::endl);
        }

        refine_ops[comp_idx] = refine_op;

        const std::string& phys_bdry_extrap_type = d_transaction_comps[comp_idx].d_phys_bdry_extrap_type;
        if (d_extrap_bc_ops[comp_idx])
        {
            d_extrap_bc_ops[comp_idx]->setPatchDataIndex(dst_data_idx);
            d_extrap_bc_ops[comp_idx]->setExtrapolationType(phys_bdry_extrap_type);
        }
        const std::vector<RobinBcCoefStrategy<NDIM>*>& robin_bc_coefs = d_transaction_comps[comp_idx].d_robin_bc_coefs;
        if (d_cc_robin_bc_ops[comp_idx])
        {
            d_cc_robin_bc_ops[comp_idx]->setPhysicalBcCoefs(robin_bc_coefs);
            d_cc_robin_bc_ops[comp_idx]->setPatchDataIndex(dst_data_idx);
        }
        if (d_sc_robin_bc_ops[comp_idx])
        {
#if !defined(NDEBUG)
            TBOX_ASSERT(robin_bc_coefs.size() % NDIM == 0);
#endif
            d_sc_robin_bc_ops[comp_idx]->setPhysicalBcCoefs(robin_bc_coefs);
            d_sc_robin_bc_ops[comp_idx]->setPatchDataIndex(dst_data_idx);
        }
    }

    for (ScheduleGroup& group : d_schedule_groups)
    {
        group.refine_alg = new RefineAlgorithm<NDIM>();
        for (const unsigned int comp_idx : group.comp_idxs)
        {
            const InterpolationTransactionComponent& comp = d_transaction_comps[comp_idx];
            group.refine_alg->registerRefine(comp.d_dst_data_idx,
                                             comp.d_src_data_idx,
                                             comp.d_dst_data_idx,
                                             refine_ops[comp_idx],
                                             comp.d_fill_pattern);
        }
        for (int dst_ln = d_coarsest_ln; dst_ln <= d_finest_ln; ++dst_ln)
        {
            group.refine_alg->resetSchedule(group.refine_scheds[dst_ln]);
        }
    }

    IBTK_TIMER_STOP(t_reset_transaction_components);
    return;
} // resetTransactionComponents

void
HierarchyGhostCellInterpolation::reinitializeOperatorState(Pointer<PatchHierarchy<NDIM>> hierarchy)
{
    if (!d_is_initialized) return;

    IBTK_TIMER_START(t_reinitialize_operator_state);

    initializeOperatorState(d_transaction_comps, hierarchy);

    IBTK_TIMER_STOP(t_reinitialize_operator_state);
    return;
} // reinitializeOperatorState

void
HierarchyGhostCellInterpolation::deallocateOperatorState()
{
    if (!d_is_initialized) return;

    IBTK_TIMER_START(t_deallocate_operator_state);

    // Clear cached refinement operators. The schedules refer to the coarse-fine fills.
    d_interface_scheds.clear();
    d_centering_and_depth.clear();
    d_coarse_fine_fills.clear();
    d_face_ghost_copies.clear();
    d_extrap_bc_ops.clear();
    d_cc_robin_bc_ops.clear();
    d_sc_robin_bc_ops.clear();
    d_refine_scheds_built_in_place.clear();

    // Clear cached communication schedules.
    d_coarsen_alg.setNull();
    d_coarsen_strategy = nullptr;
    d_coarsen_scheds.clear();

    d_schedule_groups.clear();

    // Indicate that the operator is NOT initialized.
    d_is_initialized = false;

    IBTK_TIMER_STOP(t_deallocate_operator_state);
    return;
} // deallocateOperatorState

void
HierarchyGhostCellInterpolation::fillData(double fill_time)
{
    for (const ScheduleGroup& group : d_schedule_groups)
    {
        if (group.coarse_extension)
        {
            group.coarse_extension->setFillTime(fill_time);
        }
    }
    IBTK_TIMER_START(t_fill_data);

#if !defined(NDEBUG)
    TBOX_ASSERT(d_is_initialized);
#endif
    // Ensure the boundary condition objects are in the correct state.
    for (unsigned int comp_idx = 0; comp_idx < d_transaction_comps.size(); ++comp_idx)
    {
        if (d_cc_robin_bc_ops[comp_idx]) d_cc_robin_bc_ops[comp_idx]->setHomogeneousBc(d_homogeneous_bc);
        if (d_sc_robin_bc_ops[comp_idx]) d_sc_robin_bc_ops[comp_idx]->setHomogeneousBc(d_homogeneous_bc);
    }

    // Set the side-centered destination data at Dirichlet boundaries before the coarsening and the coarse-fine
    // interpolation use them. A fill of level 0 alone uses none of them.
    if (d_finest_ln > 0)
    {
        for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                if (!patch->getPatchGeometry()->getTouchesRegularBoundary())
                {
                    continue;
                }
                for (unsigned int comp_idx = 0; comp_idx < d_transaction_comps.size(); ++comp_idx)
                {
                    if (d_sc_robin_bc_ops[comp_idx] && !d_transaction_comps[comp_idx].d_sc_phys_bdry_op)
                    {
                        d_sc_robin_bc_ops[comp_idx]->setDataAtDirichletBoundaries(*patch, fill_time);
                    }
                }
            }
        }
    }

    // Synchronize data on the patch hierarchy prior to filling ghost cell
    // values.
    IBTK_TIMER_START(t_fill_data_coarsen);
    for (int src_ln = d_finest_ln; src_ln >= std::max(1, d_coarsest_ln); --src_ln)
    {
        if (d_coarsen_scheds[src_ln]) d_coarsen_scheds[src_ln]->coarsenData();
    }
    IBTK_TIMER_STOP(t_fill_data_coarsen);

    // Perform the initial data fill, using extrapolation to determine ghost
    // cell values at physical boundaries.
    IBTK_TIMER_START(t_fill_data_refine);
    for (int dst_ln = d_coarsest_ln; dst_ln <= d_finest_ln; ++dst_ln)
    {
        // A refine operator overwrites the faces of the patch boundaries along the coarse-fine interface. Restore their
        // values, which the coarse-fine fill also uses.
        for (unsigned int comp_idx = 0; comp_idx < d_transaction_comps.size(); ++comp_idx)
        {
            if (d_face_ghost_copies[comp_idx])
            {
                d_face_ghost_copies[comp_idx]->save(dst_ln);
            }
        }
        // The refine schedules call the coarse-fine fills to compute the tangential values.
        for (const ScheduleGroup& group : d_schedule_groups)
        {
            if (group.refine_scheds[dst_ln])
            {
                group.refine_scheds[dst_ln]->fillData(fill_time);
            }
        }
        if (d_interface_scheds[dst_ln])
        {
            for (const auto& coarse_fine_fill : d_coarse_fine_fills)
            {
                if (coarse_fine_fill)
                {
                    coarse_fine_fill->computeValues(dst_ln);
                }
            }
            d_interface_scheds[dst_ln]->communicate();
            for (const auto& coarse_fine_fill : d_coarse_fine_fills)
            {
                if (coarse_fine_fill)
                {
                    coarse_fine_fill->copyValues(dst_ln);
                }
            }
        }
    }
    IBTK_TIMER_STOP(t_fill_data_refine);

    // Set Robin boundary conditions at physical boundaries.
    IBTK_TIMER_START(t_fill_data_set_physical_bcs);
    for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            if (patch->getPatchGeometry()->getTouchesRegularBoundary())
            {
                for (unsigned int comp_idx = 0; comp_idx < d_transaction_comps.size(); ++comp_idx)
                {
                    if (d_cc_robin_bc_ops[comp_idx])
                    {
                        const int dst_data_idx = d_transaction_comps[comp_idx].d_dst_data_idx;
                        const IntVector<NDIM>& ghost_width_to_fill =
                            patch->getPatchData(dst_data_idx)->getGhostCellWidth();
                        d_cc_robin_bc_ops[comp_idx]->setPhysicalBoundaryConditions(
                            *patch, fill_time, ghost_width_to_fill);
                    }
                    RobinPhysBdryPatchStrategy* const sc_phys_bdry_op = d_transaction_comps[comp_idx].d_sc_phys_bdry_op;
                    if (sc_phys_bdry_op)
                    {
                        const int dst_data_idx = d_transaction_comps[comp_idx].d_dst_data_idx;
                        const IntVector<NDIM>& ghost_width_to_fill =
                            patch->getPatchData(dst_data_idx)->getGhostCellWidth();
                        sc_phys_bdry_op->setPatchDataIndex(dst_data_idx);
                        sc_phys_bdry_op->setHomogeneousBc(d_homogeneous_bc);
                        sc_phys_bdry_op->setPhysicalBoundaryConditions(*patch, fill_time, ghost_width_to_fill);
                    }
                    else if (d_sc_robin_bc_ops[comp_idx])
                    {
                        const int dst_data_idx = d_transaction_comps[comp_idx].d_dst_data_idx;
                        const IntVector<NDIM>& ghost_width_to_fill =
                            patch->getPatchData(dst_data_idx)->getGhostCellWidth();
                        d_sc_robin_bc_ops[comp_idx]->setPhysicalBoundaryConditions(
                            *patch, fill_time, ghost_width_to_fill);
                    }
                }
            }
        }
    }
    IBTK_TIMER_STOP(t_fill_data_set_physical_bcs);

    IBTK_TIMER_STOP(t_fill_data);
    return;
} // fillData

/////////////////////////////// PROTECTED ////////////////////////////////////

/////////////////////////////// PRIVATE //////////////////////////////////////

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
