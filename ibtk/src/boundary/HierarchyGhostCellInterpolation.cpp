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
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/RefinePatchStrategySet.h>
#include <ibtk/RobinPhysBdryPatchStrategy.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/CoarseFineGhostFill.h>
#include <ibtk/private/PhysicalBoundaryGhostFill.h>
#include <ibtk/private/physical_boundary_geometry.h>
#include <ibtk/private/transfer_operator_registration.h>

#include <tbox/Pointer.h>
#include <tbox/Timer.h>
#include <tbox/TimerManager.h>
#include <tbox/Utilities.h>

#include <Box.h>
#include <BoxArray.h>
#include <CartesianGridGeometry.h>
#include <CoarsenAlgorithm.h>
#include <CoarsenOperator.h>
#include <CoarsenPatchStrategy.h>
#include <CoarsenSchedule.h>
#include <ComponentSelector.h>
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
#include <optional>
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

// Whether the destination data of a component are side-centered.
bool
is_side_centered(const int data_idx)
{
    Pointer<Variable<NDIM>> var;
    VariableDatabase<NDIM>::getDatabase()->mapIndexToVariable(data_idx, var);
    return Pointer<SideVariable<NDIM, double>>(var);
} // is_side_centered

// Whether the destination data of a component are cell-centered.
bool
is_cell_centered(const int data_idx)
{
    Pointer<Variable<NDIM>> var;
    VariableDatabase<NDIM>::getDatabase()->mapIndexToVariable(data_idx, var);
    return Pointer<CellVariable<NDIM, double>>(var);
} // is_cell_centered

// Whether the coarse data of a component must be extended two layers beyond the physical boundaries, on all processes.
// They are if the fill interpolates from a coarser level, the component interpolates from the coarse level, its
// destination data are side-centered with Robin coefficients, and a coefficient object requires two ghost layers on a
// physical boundary box of a patch of the coarse levels of the fill, as the normal stress term of TRACTION conditions
// does. The test reads the coefficients, not patch data.
bool
two_layer_boundary(const HierarchyGhostCellInterpolation::InterpolationTransactionComponent& comp,
                   const PatchHierarchy<NDIM>& hierarchy,
                   const int coarsest_ln,
                   const int finest_ln)
{
    if (!(finest_ln >= 1 && comp.d_use_cf_bdry_interpolation && uses_robin_coefs(comp) &&
          is_side_centered(comp.d_dst_data_idx)))
    {
        return false;
    }
    // The refine schedules fill the levels max(1, coarsest_ln) to finest_ln from the next coarser levels.
    int two_layers = 0;
    for (int ln = std::max(0, coarsest_ln - 1); ln < finest_ln && !two_layers; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy.getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Array<BoundaryBox<NDIM>>& bdry_boxes = patch->getPatchGeometry()->getCodimensionBoundaries(1);
            for (int k = 0; k < bdry_boxes.size(); ++k)
            {
                for (const RobinBcCoefStrategy<NDIM>* coef : comp.d_robin_bc_coefs)
                {
                    const auto extended_coef = dynamic_cast<const ExtendedRobinBcCoefStrategy*>(coef);
                    if (extended_coef && extended_coef->requiresTwoGhostLayers(*patch, bdry_boxes[k])) two_layers = 1;
                }
            }
        }
    }
    // The decision selects the strategies and the grouping of the collective schedule construction, so all processes
    // must agree on it even if only some own a boundary box.
    return IBTK_MPI::maxReduction(two_layers) == 1;
} // two_layer_boundary

// The extension of the coarse data of a component with a coarse-fine fill beyond physical boundaries: the quadratic
// Robin ghost value for components with Robin coefficients, in two layers on TRACTION boundaries, linear extrapolation
// for cell-centered components that ask for it, and quadratic extrapolation for components without Robin coefficients
// whose data have two ghost cells. Stops with an error if the extension needs two ghost layers that the destination
// data do not have. Called when the operator state is set up and when the components are reset, not for every fill.
detail::CoarseDataExtension
coarse_data_extension(const HierarchyGhostCellInterpolation::InterpolationTransactionComponent& comp,
                      const unsigned int comp_idx,
                      const PatchHierarchy<NDIM>& hierarchy,
                      const int coarsest_ln,
                      const int finest_ln,
                      const std::string& caller)
{
    using Kind = detail::CoarseDataExtension::Kind;
    detail::CoarseDataExtension extension;
    const int ghost_width = destination_ghost_width(comp).min();
    if (!uses_robin_coefs(comp))
    {
        if (ghost_width >= 2) extension.kind = Kind::QUADRATIC_EXTRAPOLATION;
        return extension;
    }
    if (comp.d_extend_coarse_data_linearly)
    {
        extension.kind = Kind::LINEAR_EXTRAPOLATION;
        return extension;
    }
    extension.kind = Kind::QUADRATIC_ROBIN;
    if (!two_layer_boundary(comp, hierarchy, coarsest_ln, finest_ln)) return extension;
    if (ghost_width < 2)
    {
        Pointer<Variable<NDIM>> var;
        VariableDatabase<NDIM>::getDatabase()->mapIndexToVariable(comp.d_dst_data_idx, var);
        TBOX_ERROR(caller << ":\n"
                          << "  the coarse-fine interpolation of transaction component " << comp_idx << " (variable "
                          << var->getName() << ") reads two layers beyond the physical boundaries, as TRACTION "
                          << "conditions need, but the variable has ghost width " << ghost_width << "\n"
                          << "  register these data with two ghost cells before the grid is built\n");
    }
    extension.ghost_layers = 2;
    return extension;
} // coarse_data_extension

// The stencil width that the refine schedule of a component must fill on its temporary coarse patches: the width of its
// physical boundary extrapolation, at most its ghost width, and the stencil width of its coarse-fine fill, which is
// zero if it has none.
int
required_stencil_width(const HierarchyGhostCellInterpolation::InterpolationTransactionComponent& comp,
                       const int cf_stencil_width)
{
    int width = 0;
    if (comp.d_phys_bdry_extrap_type != "NONE")
    {
        const IntVector<NDIM> ghost_width = destination_ghost_width(comp);
        width = detail::make_extrapolation_physical_boundary_scheme(comp.d_phys_bdry_extrap_type)
                    .widths(ghost_width.min(), ghost_width.max())
                    .refine_op_stencil_width;
    }
    width = std::max(width, cf_stencil_width);
    return width;
} // required_stencil_width

// The stencil width that a group of components requires.
int
group_stencil_width(const std::vector<HierarchyGhostCellInterpolation::InterpolationTransactionComponent>& comps,
                    const std::vector<int>& cf_stencil_widths,
                    const std::vector<unsigned int>& comp_idxs)
{
    int width = 0;
    for (const unsigned int comp_idx : comp_idxs)
    {
        width = std::max(width, required_stencil_width(comps[comp_idx], cf_stencil_widths[comp_idx]));
    }
    return width;
} // group_stencil_width

// Group the components into refine schedules. A refine schedule fills the temporary coarse patches of all of its
// components with the largest stencil width of its strategies, and SAMRAI requires every component to have at least
// that many ghost cells. If every component has as many ghost cells as any component requires, all components share
// one schedule. Otherwise the components are grouped by the ghost width of their destination data, in the order of
// their first components.
std::vector<std::vector<unsigned int>>
group_components(const std::vector<HierarchyGhostCellInterpolation::InterpolationTransactionComponent>& comps,
                 const std::vector<int>& cf_stencil_widths)
{
    int required_width = 0;
    int smallest_ghost_width = std::numeric_limits<int>::max();
    for (unsigned int comp_idx = 0; comp_idx < comps.size(); ++comp_idx)
    {
        required_width = std::max(required_width, required_stencil_width(comps[comp_idx], cf_stencil_widths[comp_idx]));
        smallest_ghost_width = std::min(smallest_ghost_width, destination_ghost_width(comps[comp_idx]).min());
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

// Stop with an error if the transaction component has a physical boundary operator but its destination is not
// side-centered double precision data, to which the operator applies.
void
check_phys_bdry_op_destination(const HierarchyGhostCellInterpolation::InterpolationTransactionComponent& comp,
                               const unsigned int comp_idx,
                               const std::string& function_name)
{
    if (!comp.d_sc_phys_bdry_op) return;
    Pointer<Variable<NDIM>> var;
    VariableDatabase<NDIM>::getDatabase()->mapIndexToVariable(comp.d_dst_data_idx, var);
    if (!Pointer<SideVariable<NDIM, double>>(var))
    {
        TBOX_ERROR("HierarchyGhostCellInterpolation::" << function_name << "():\n"
                                                       << "  transaction component " << comp_idx
                                                       << " has a physical boundary operator, but its destination is "
                                                          "not side-centered double precision data\n"
                                                       << "  the operator applies to side-centered data only\n");
    }
    return;
} // check_phys_bdry_op_destination

// Stop with an error if the component fills its destination out of place but cannot be filled by copying its source
// data to its destination and filling the destination in place: the fill must not read coarser levels, which it does
// not copy.
void
check_out_of_place_fill(const HierarchyGhostCellInterpolation::InterpolationTransactionComponent& comp,
                        const unsigned int comp_idx,
                        const int coarsest_ln,
                        const std::string& function_name)
{
    if (comp.d_dst_data_idx == comp.d_src_data_idx) return;
    if (coarsest_ln > 0)
    {
        TBOX_ERROR("HierarchyGhostCellInterpolation::"
                   << function_name << "():\n"
                   << "  transaction component " << comp_idx << " fills its destination out of place on levels "
                   << coarsest_ln << " and finer, which read the destination data on coarser levels\n"
                   << "  fill out of place from level 0, or fill in place\n");
    }
    return;
} // check_out_of_place_fill

// Whether a patch of the levels coarsest_ln to finest_ln has faces of a physical boundary that is not periodic in the
// ghost box of the side-centered data data_idx along a direction in which the patch does not touch that boundary. The
// final Robin fill does not set such faces, which come from the patch that touches the boundary.
bool
ghost_box_holds_boundary_faces(PatchHierarchy<NDIM>& hierarchy,
                               const CartesianGridGeometry<NDIM>& grid_geom,
                               const int coarsest_ln,
                               const int finest_ln,
                               const int data_idx)
{
    const IntVector<NDIM>& ghost_width =
        VariableDatabase<NDIM>::getDatabase()->getPatchDescriptor()->getPatchDataFactory(data_idx)->getGhostCellWidth();
    const IntVector<NDIM> periodic_shift = grid_geom.getPeriodicShift(IntVector<NDIM>(1));
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy.getPatchLevel(ln);
        const Box<NDIM> domain = level->getPhysicalDomain().getBoundingBox();
        const BoxArray<NDIM>& boxes = level->getBoxes();
        for (int k = 0; k < boxes.size(); ++k)
        {
            const Box<NDIM>& box = boxes[k];
            for (int d = 0; d < NDIM; ++d)
            {
                if (periodic_shift(d) != 0) continue;
                if ((box.lower(d) > domain.lower(d) && box.lower(d) - ghost_width(d) <= domain.lower(d)) ||
                    (box.upper(d) < domain.upper(d) && box.upper(d) + ghost_width(d) >= domain.upper(d)))
                {
                    return true;
                }
            }
        }
    }
    return false;
} // ghost_box_holds_boundary_faces
} // namespace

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
    for (const auto& transaction_comp : d_transaction_comps)
    {
        if (transaction_comp.d_consistent_type_2_bdry)
        {
            IBTK_DO_ONCE(
                TBOX_WARNING("HierarchyGhostCellInterpolation::initializeOperatorState():\n"
                             << "  a transaction component sets consistent_type_2_bdry to TRUE, which has no effect\n"
                             << "  set it to FALSE\n"));
        }
    }

    // Cache hierarchy data.
    d_hierarchy = hierarchy;
    d_grid_geom = d_hierarchy->getGridGeometry();
    d_coarsest_ln = coarsest_ln == invalid_level_number ? 0 : coarsest_ln;
    d_finest_ln = finest_ln == invalid_level_number ? d_hierarchy->getFinestLevelNumber() : finest_ln;

    // Register the IBTK transfer operators with the grid geometry object.
    detail::register_ibtk_transfer_operators(*d_grid_geom);

    // Setup cached coarsen algorithms and schedules.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    bool registered_coarsen_op = false;
    d_coarsen_alg = new CoarsenAlgorithm<NDIM>();
    for (const auto& transaction_comp : d_transaction_comps)
    {
        const std::string& coarsen_op_name = transaction_comp.d_coarsen_op_name;
        if (coarsen_op_name != "NONE")
        {
            const int dst_data_idx = transaction_comp.d_dst_data_idx;
            Pointer<Variable<NDIM>> var;
            var_db->mapIndexToVariable(dst_data_idx, var);
#if !defined(NDEBUG)
            TBOX_ASSERT(var);
#endif
            Pointer<CoarsenOperator<NDIM>> coarsen_op = d_grid_geom->lookupCoarsenOperator(var, coarsen_op_name);
#if !defined(NDEBUG)
            TBOX_ASSERT(coarsen_op);
#endif
            d_coarsen_alg->registerCoarsen(dst_data_idx, dst_data_idx, coarsen_op);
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
    std::vector<std::optional<detail::CoarseFineGhostFill::ComponentSettings>> cf_components(
        d_transaction_comps.size());
    d_cf_stencil_widths.assign(d_transaction_comps.size(), 0);
    d_cf_coarse_data_extensions.assign(d_transaction_comps.size(), std::nullopt);
    d_extrap_fills.resize(d_transaction_comps.size());
    d_robin_fills.resize(d_transaction_comps.size());
    std::vector<Pointer<RefineOperator<NDIM>>> refine_ops(d_transaction_comps.size());
    std::vector<std::vector<RefinePatchStrategy<NDIM>*>> comp_strategies(d_transaction_comps.size());
    for (unsigned int comp_idx = 0; comp_idx < d_transaction_comps.size(); ++comp_idx)
    {
        const int dst_data_idx = d_transaction_comps[comp_idx].d_dst_data_idx;
        const int src_data_idx = d_transaction_comps[comp_idx].d_src_data_idx;
        check_phys_bdry_op_destination(d_transaction_comps[comp_idx], comp_idx, "initializeOperatorState");
        check_out_of_place_fill(d_transaction_comps[comp_idx], comp_idx, d_coarsest_ln, "initializeOperatorState");
        if (d_transaction_comps[comp_idx].d_extend_coarse_data_linearly && !is_cell_centered(dst_data_idx))
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::initializeOperatorState():\n"
                       << "  d_extend_coarse_data_linearly is true for transaction component " << comp_idx
                       << ", whose data are not cell-centered\n"
                       << "  set d_extend_coarse_data_linearly only for cell-centered data\n");
        }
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
        if (cc_var)
        {
            if (d_transaction_comps[comp_idx].d_refine_op_name != "NONE")
            {
                refine_op = d_grid_geom->lookupRefineOperator(var, d_transaction_comps[comp_idx].d_refine_op_name);
            }
            const CoarseFineInterpolationScheme& cf_scheme =
                d_transaction_comps[comp_idx].d_coarse_fine_interpolation_scheme;
            // A scheme that fills no ghost values leaves them to the refine operator.
            if (cf_scheme.widths(*cc_var).max_layers > 0)
            {
                const detail::CoarseDataExtension extension =
                    coarse_data_extension(d_transaction_comps[comp_idx],
                                          comp_idx,
                                          *d_hierarchy,
                                          d_coarsest_ln,
                                          d_finest_ln,
                                          "HierarchyGhostCellInterpolation::initializeOperatorState()");
                cf_components[comp_idx] = detail::CoarseFineGhostFill::ComponentSettings{
                    dst_data_idx,
                    cf_scheme,
                    fill_pattern,
                    d_transaction_comps[comp_idx].d_refine_op_name != "NONE",
                    d_transaction_comps[comp_idx].d_coarse_fine_ghost_layers_needed,
                    extension,
                    d_transaction_comps[comp_idx].d_robin_bc_coefs
                };
                d_cf_coarse_data_extensions[comp_idx] = extension;
                d_cf_stencil_widths[comp_idx] =
                    detail::coarse_fine_ghost_fill_stencil_width(cf_scheme.widths(*cc_var), extension);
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
            const CoarseFineInterpolationScheme& cf_scheme =
                d_transaction_comps[comp_idx].d_coarse_fine_interpolation_scheme;
            // A scheme that fills no ghost values leaves them to the refine operator.
            if (cf_scheme.widths(*sc_var).max_layers > 0)
            {
                const detail::CoarseDataExtension extension =
                    coarse_data_extension(d_transaction_comps[comp_idx],
                                          comp_idx,
                                          *d_hierarchy,
                                          d_coarsest_ln,
                                          d_finest_ln,
                                          "HierarchyGhostCellInterpolation::initializeOperatorState()");
                cf_components[comp_idx] = detail::CoarseFineGhostFill::ComponentSettings{
                    dst_data_idx,
                    cf_scheme,
                    fill_pattern,
                    d_transaction_comps[comp_idx].d_refine_op_name != "NONE",
                    d_transaction_comps[comp_idx].d_coarse_fine_ghost_layers_needed,
                    extension,
                    d_transaction_comps[comp_idx].d_robin_bc_coefs
                };
                d_cf_coarse_data_extensions[comp_idx] = extension;
                d_cf_stencil_widths[comp_idx] =
                    detail::coarse_fine_ghost_fill_stencil_width(cf_scheme.widths(*sc_var), extension);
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
            d_extrap_fills[comp_idx] = std::make_unique<detail::PhysicalBoundaryGhostFill>(
                "HierarchyGhostCellInterpolation",
                detail::make_extrapolation_physical_boundary_scheme(phys_bdry_extrap_type));
            d_extrap_fills[comp_idx]->setPatchDataIndex(dst_data_idx);
            d_extrap_fills[comp_idx]->setBoundGhostValuesBelowByHalfReference(
                d_transaction_comps[comp_idx].d_bound_ghost_values_below_by_half_reference);
            comp_strategies[comp_idx].push_back(d_extrap_fills[comp_idx].get());
        }

        const std::vector<RobinBcCoefStrategy<NDIM>*>& robin_bc_coefs = d_transaction_comps[comp_idx].d_robin_bc_coefs;
        bool null_bc_coefs = true;
        for (const auto& robin_bc_coef : robin_bc_coefs)
        {
            if (robin_bc_coef) null_bc_coefs = false;
        }
        if (!null_bc_coefs && (cc_var || (sc_var && !d_transaction_comps[comp_idx].d_sc_phys_bdry_op)))
        {
#if !defined(NDEBUG)
            TBOX_ASSERT(!sc_var || robin_bc_coefs.size() % NDIM == 0);
#endif
            d_robin_fills[comp_idx] = std::make_unique<detail::PhysicalBoundaryGhostFill>(
                "HierarchyGhostCellInterpolation", detail::make_robin_physical_boundary_scheme(phys_bdry_type));
            d_robin_fills[comp_idx]->setPatchDataIndex(dst_data_idx);
            d_robin_fills[comp_idx]->setPhysicalBcCoefs(robin_bc_coefs);
            d_robin_fills[comp_idx]->setHomogeneousBc(d_homogeneous_bc);
            d_robin_fills[comp_idx]->setBoundGhostValuesBelowByHalfReference(
                d_transaction_comps[comp_idx].d_bound_ghost_values_below_by_half_reference);
        }
    }

    d_schedule_groups.clear();
    for (std::vector<unsigned int>& comp_idxs : group_components(d_transaction_comps, d_cf_stencil_widths))
    {
        ScheduleGroup& group = d_schedule_groups.emplace_back();
        group.comp_idxs = std::move(comp_idxs);
        group.stencil_width = group_stencil_width(d_transaction_comps, d_cf_stencil_widths, group.comp_idxs);
        group.refine_alg = new RefineAlgorithm<NDIM>();
        std::vector<RefinePatchStrategy<NDIM>*> refine_patch_strategies;
        std::vector<detail::CoarseFineGhostFill::ComponentSettings> group_cf_components;
        for (const unsigned int comp_idx : group.comp_idxs)
        {
            const InterpolationTransactionComponent& comp = d_transaction_comps[comp_idx];
            group.refine_alg->registerRefine(comp.d_dst_data_idx,
                                             comp.d_dst_data_idx,
                                             comp.d_dst_data_idx,
                                             refine_ops[comp_idx],
                                             comp.d_fill_pattern);
            refine_patch_strategies.insert(
                refine_patch_strategies.end(), comp_strategies[comp_idx].begin(), comp_strategies[comp_idx].end());
            if (cf_components[comp_idx])
            {
                group_cf_components.push_back(*cf_components[comp_idx]);
                group.cf_comp_idxs.push_back(comp_idx);
                group.cf_data_idxs.push_back(comp.d_dst_data_idx);
            }
        }
        group.cf_fill =
            std::make_unique<detail::CoarseFineGhostFill>(d_hierarchy, d_coarsest_ln, d_finest_ln, group_cf_components);
        refine_patch_strategies.push_back(group.cf_fill.get());
        group.refine_strategy = std::make_unique<RefinePatchStrategySet>(
            refine_patch_strategies.begin(), refine_patch_strategies.end(), false);
        group.refine_scheds.resize(d_finest_ln + 1);
        for (int dst_ln = d_coarsest_ln; dst_ln <= d_finest_ln; ++dst_ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(dst_ln);
            group.refine_scheds[dst_ln] =
                group.refine_alg->createSchedule(level, dst_ln - 1, d_hierarchy, group.refine_strategy.get());
        }
    }

    setPrefillOneLevel();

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

    // The coarse-fine fills are set up once, in initializeOperatorState(). The new components must be compatible with
    // them.
    for (unsigned int comp_idx = 0; comp_idx < transaction_comps.size(); ++comp_idx)
    {
        const InterpolationTransactionComponent& new_comp = transaction_comps[comp_idx];
        const InterpolationTransactionComponent& old_comp = d_transaction_comps[comp_idx];
        if (new_comp.d_use_cf_bdry_interpolation != old_comp.d_use_cf_bdry_interpolation)
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                       << "  new transaction component " << comp_idx << " sets use_cf_bdry_interpolation to "
                       << std::boolalpha << new_comp.d_use_cf_bdry_interpolation
                       << ", but initializeOperatorState() set it to " << old_comp.d_use_cf_bdry_interpolation << "\n"
                       << "  call initializeOperatorState() with the new transaction components instead\n");
        }

        check_phys_bdry_op_destination(new_comp, comp_idx, "resetTransactionComponents");
        check_out_of_place_fill(new_comp, comp_idx, d_coarsest_ln, "resetTransactionComponents");

        // The extension of the coarse data is set up once, in initializeOperatorState(), with the coarse-fine fills.
        // The check runs once per reset, not per fill.
        if (d_cf_coarse_data_extensions[comp_idx] &&
            !(coarse_data_extension(new_comp,
                                    comp_idx,
                                    *d_hierarchy,
                                    d_coarsest_ln,
                                    d_finest_ln,
                                    "HierarchyGhostCellInterpolation::resetTransactionComponents()") ==
              *d_cf_coarse_data_extensions[comp_idx]))
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                       << "  new transaction component " << comp_idx
                       << " requires a different extension of the coarse data beyond physical boundaries\n"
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
    }

    // The grouping of the components into refine schedules and the stencil width of each group are set up once, in
    // initializeOperatorState(), with the coarse-fine fills and the refine schedules. The new components must require
    // the same ones. The check runs once per reset, not per smoother sweep, because the new components exist only at
    // reset.
    const std::vector<std::vector<unsigned int>> groups = group_components(transaction_comps, d_cf_stencil_widths);
    if (!std::equal(groups.begin(),
                    groups.end(),
                    d_schedule_groups.begin(),
                    d_schedule_groups.end(),
                    [&](const std::vector<unsigned int>& comp_idxs, const ScheduleGroup& group)
                    {
                        return comp_idxs == group.comp_idxs &&
                               group_stencil_width(transaction_comps, d_cf_stencil_widths, comp_idxs) ==
                                   group.stencil_width;
                    }))
    {
        TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                   << "  the new transaction components require a different grouping into refine schedules or a "
                      "different stencil width of a group\n"
                   << "  call initializeOperatorState() with the new transaction components instead\n");
    }

    // Reset the transaction components.
    d_transaction_comps = transaction_comps;

    // Reset cached coarsen algorithms and schedules.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    bool registered_coarsen_op = false;
    d_coarsen_alg = new CoarsenAlgorithm<NDIM>();
    for (const auto& transaction_comp : d_transaction_comps)
    {
        const std::string& coarsen_op_name = transaction_comp.d_coarsen_op_name;
        if (coarsen_op_name != "NONE")
        {
            const int dst_data_idx = transaction_comp.d_dst_data_idx;
            Pointer<Variable<NDIM>> var;
            var_db->mapIndexToVariable(dst_data_idx, var);
#if !defined(NDEBUG)
            TBOX_ASSERT(var);
#endif
            Pointer<CoarsenOperator<NDIM>> coarsen_op = d_grid_geom->lookupCoarsenOperator(var, coarsen_op_name);
#if !defined(NDEBUG)
            TBOX_ASSERT(coarsen_op);
#endif
            d_coarsen_alg->registerCoarsen(dst_data_idx, dst_data_idx, coarsen_op);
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
        Pointer<RefineOperator<NDIM>> refine_op = nullptr;
        Pointer<VariableFillPattern<NDIM>> fill_pattern = d_transaction_comps[comp_idx].d_fill_pattern;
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
        if (d_extrap_fills[comp_idx])
        {
#if !defined(NDEBUG)
            TBOX_ASSERT(phys_bdry_extrap_type != "NONE");
#endif
            d_extrap_fills[comp_idx]->setPatchDataIndex(dst_data_idx);
            d_extrap_fills[comp_idx]->setScheme(
                detail::make_extrapolation_physical_boundary_scheme(phys_bdry_extrap_type));
            d_extrap_fills[comp_idx]->setBoundGhostValuesBelowByHalfReference(
                d_transaction_comps[comp_idx].d_bound_ghost_values_below_by_half_reference);
        }
#if !defined(NDEBUG)
        else
        {
            TBOX_ASSERT(phys_bdry_extrap_type == "NONE");
        }

#endif
        const std::vector<RobinBcCoefStrategy<NDIM>*>& robin_bc_coefs = d_transaction_comps[comp_idx].d_robin_bc_coefs;
#if !defined(NDEBUG)
        bool null_bc_coefs = true;
        for (const auto& robin_bc_coef : robin_bc_coefs)
        {
            if (robin_bc_coef) null_bc_coefs = false;
        }
#endif
        if (d_robin_fills[comp_idx])
        {
#if !defined(NDEBUG)
            TBOX_ASSERT(!null_bc_coefs);
            TBOX_ASSERT(cc_var || sc_var);
            TBOX_ASSERT(!sc_var || robin_bc_coefs.size() % NDIM == 0);
#endif
            d_robin_fills[comp_idx]->setPhysicalBcCoefs(robin_bc_coefs);
            d_robin_fills[comp_idx]->setPatchDataIndex(dst_data_idx);
            d_robin_fills[comp_idx]->setBoundGhostValuesBelowByHalfReference(
                d_transaction_comps[comp_idx].d_bound_ghost_values_below_by_half_reference);
        }
    }

    for (ScheduleGroup& group : d_schedule_groups)
    {
        group.refine_alg = new RefineAlgorithm<NDIM>();
        for (const unsigned int comp_idx : group.comp_idxs)
        {
            const InterpolationTransactionComponent& comp = d_transaction_comps[comp_idx];
            group.refine_alg->registerRefine(comp.d_dst_data_idx,
                                             comp.d_dst_data_idx,
                                             comp.d_dst_data_idx,
                                             refine_ops[comp_idx],
                                             comp.d_fill_pattern);
        }
        for (std::size_t k = 0; k < group.cf_comp_idxs.size(); ++k)
        {
            const InterpolationTransactionComponent& comp = d_transaction_comps[group.cf_comp_idxs[k]];
            group.cf_data_idxs[k] = comp.d_dst_data_idx;
        }
        for (int dst_ln = d_coarsest_ln; dst_ln <= d_finest_ln; ++dst_ln)
        {
            group.refine_alg->resetSchedule(group.refine_scheds[dst_ln]);
        }
    }
    setPrefillOneLevel();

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

    // Clear cached communication schedules. Their transactions refer to the coarse-fine fills.
    d_coarsen_alg.setNull();
    d_coarsen_strategy = nullptr;
    d_coarsen_scheds.clear();

    // The schedules of a group refer to its coarse-fine fill, which the group clears after them.
    d_schedule_groups.clear();

    // Clear cached refinement operators.
    d_cf_stencil_widths.clear();
    d_cf_coarse_data_extensions.clear();
    d_extrap_fills.clear();
    d_robin_fills.clear();

    // Indicate that the operator is NOT initialized.
    d_is_initialized = false;

    IBTK_TIMER_STOP(t_deallocate_operator_state);
    return;
} // deallocateOperatorState

void
HierarchyGhostCellInterpolation::fillData(double fill_time)
{
    IBTK_TIMER_START(t_fill_data);

#if !defined(NDEBUG)
    TBOX_ASSERT(d_is_initialized);
#endif
    // Ensure the boundary condition objects are in the correct state.
    for (unsigned int comp_idx = 0; comp_idx < d_transaction_comps.size(); ++comp_idx)
    {
        if (d_robin_fills[comp_idx]) d_robin_fills[comp_idx]->setHomogeneousBc(d_homogeneous_bc);
    }
    for (ScheduleGroup& group : d_schedule_groups)
    {
        group.cf_fill->setHomogeneousBc(d_homogeneous_bc);
    }

    // Allocate each out-of-place destination that is not allocated on a level for the duration of the fill, as the
    // refine schedules do for their scratch data.
    const bool out_of_place = std::any_of(d_transaction_comps.begin(),
                                          d_transaction_comps.end(),
                                          [](const InterpolationTransactionComponent& comp)
                                          { return comp.d_dst_data_idx != comp.d_src_data_idx; });
    std::vector<ComponentSelector> unallocated_dst_data(out_of_place ? d_finest_ln + 1 : 0);
    for (int ln = d_coarsest_ln; out_of_place && ln <= d_finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (const InterpolationTransactionComponent& comp : d_transaction_comps)
        {
            if (comp.d_dst_data_idx != comp.d_src_data_idx && !level->checkAllocated(comp.d_dst_data_idx))
            {
                unallocated_dst_data[ln].setFlag(comp.d_dst_data_idx);
            }
        }
        level->allocatePatchData(unallocated_dst_data[ln], fill_time);
    }

    // Copy the source data of each out-of-place component to its destination, which the fill then fills in place.
    for (int ln = d_coarsest_ln; out_of_place && ln <= d_finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            for (const InterpolationTransactionComponent& comp : d_transaction_comps)
            {
                if (comp.d_dst_data_idx != comp.d_src_data_idx)
                {
                    patch->getPatchData(comp.d_dst_data_idx)->copy(*patch->getPatchData(comp.d_src_data_idx));
                }
            }
        }
    }

    // Set the side-centered data at Dirichlet boundaries before the coarsening, the coarse-fine interpolation, and the
    // copies into the ghost boxes of patches that do not touch the boundary use them. A fill of level 0 alone uses
    // them only in such copies.
    if (d_finest_ln > 0 || d_prefill_one_level)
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
                    if (d_robin_fills[comp_idx])
                    {
                        d_robin_fills[comp_idx]->setDataAtDirichletBoundaries(*patch, fill_time);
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
        for (ScheduleGroup& group : d_schedule_groups)
        {
            group.cf_fill->fill(group.cf_data_idxs, dst_ln, *group.refine_scheds[dst_ln], fill_time);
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
                    if (d_robin_fills[comp_idx])
                    {
                        const int dst_data_idx = d_transaction_comps[comp_idx].d_dst_data_idx;
                        const IntVector<NDIM>& ghost_width_to_fill =
                            patch->getPatchData(dst_data_idx)->getGhostCellWidth();
                        d_robin_fills[comp_idx]->setPhysicalBoundaryConditions(*patch, fill_time, ghost_width_to_fill);
                    }
                    else if (RobinPhysBdryPatchStrategy* const sc_phys_bdry_op =
                                 d_transaction_comps[comp_idx].d_sc_phys_bdry_op)
                    {
                        const int dst_data_idx = d_transaction_comps[comp_idx].d_dst_data_idx;
                        const IntVector<NDIM>& ghost_width_to_fill =
                            patch->getPatchData(dst_data_idx)->getGhostCellWidth();
                        sc_phys_bdry_op->setPatchDataIndex(dst_data_idx);
                        sc_phys_bdry_op->setHomogeneousBc(d_homogeneous_bc);
                        sc_phys_bdry_op->setPhysicalBoundaryConditions(*patch, fill_time, ghost_width_to_fill);
                    }
                }
            }
        }
    }
    IBTK_TIMER_STOP(t_fill_data_set_physical_bcs);

    for (int ln = d_coarsest_ln; out_of_place && ln <= d_finest_ln; ++ln)
    {
        d_hierarchy->getPatchLevel(ln)->deallocatePatchData(unallocated_dst_data[ln]);
    }

    IBTK_TIMER_STOP(t_fill_data);
    return;
} // fillData

/////////////////////////////// PROTECTED ////////////////////////////////////

/////////////////////////////// PRIVATE //////////////////////////////////////

void
HierarchyGhostCellInterpolation::setPrefillOneLevel()
{
    d_prefill_one_level = false;
    for (unsigned int comp_idx = 0; comp_idx < d_transaction_comps.size(); ++comp_idx)
    {
        const int dst_data_idx = d_transaction_comps[comp_idx].d_dst_data_idx;
        if (d_robin_fills[comp_idx] && is_side_centered(dst_data_idx) &&
            ghost_box_holds_boundary_faces(*d_hierarchy, *d_grid_geom, d_coarsest_ln, d_finest_ln, dst_data_idx))
        {
            d_prefill_one_level = true;
            return;
        }
    }
    return;
} // setPrefillOneLevel

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
