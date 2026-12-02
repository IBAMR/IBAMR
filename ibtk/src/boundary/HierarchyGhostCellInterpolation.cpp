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
#include <ibtk/private/CoarseFineGhostFill.h>
#include <ibtk/private/PhysicalBoundaryScheme.h>
#include <ibtk/private/fill_physical_boundary_values.h>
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
#include <limits>
#include <memory>
#include <ostream>
#include <string>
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

// The extension of the coarse data of a component with a coarse-fine fill beyond physical boundaries, in as many layers
// as smallest_ghost_width, the smallest ghost width of the destination data of all components of the fill, at most
// two: the quadratic Robin ghost value for components with Robin coefficients that allow it, and quadratic
// extrapolation for components without Robin coefficients if that width is at least two, since it reads two cells
// beyond the first and SAMRAI requires as many ghost cells as the stencil width. Components with d_extend_coarse_data
// false, and those whose Robin coefficients do not allow the quadratic extension, get none: their coarse data keep the
// values of their physical boundary fill. Called when the operator state is set up and when the components are reset,
// not for every fill.
detail::CoarseDataExtension
coarse_data_extension(const HierarchyGhostCellInterpolation::InterpolationTransactionComponent& comp,
                      const int smallest_ghost_width)
{
    using Kind = detail::CoarseDataExtension::Kind;
    detail::CoarseDataExtension extension;
    if (!comp.d_extend_coarse_data) return extension;
    extension.ghost_layers = std::min(2, smallest_ghost_width);
    if (!uses_robin_coefs(comp))
    {
        if (smallest_ghost_width >= 2) extension.kind = Kind::QUADRATIC_EXTRAPOLATION;
        return extension;
    }
    if (detail::allows_quadratic_coarse_data_extension(comp.d_robin_bc_coefs)) extension.kind = Kind::QUADRATIC_ROBIN;
    return extension;
} // coarse_data_extension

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

// Whether a fill of level 0 alone sets the side-centered data at Dirichlet boundaries first: whether a side-centered
// component with a Robin fill has a patch that holds boundary faces in its ghost box without touching the boundary.
bool
prefills_one_level(
    const std::vector<HierarchyGhostCellInterpolation::InterpolationTransactionComponent>& transaction_comps,
    const std::vector<Pointer<CartSideRobinPhysBdryOp>>& sc_robin_bc_ops,
    PatchHierarchy<NDIM>& hierarchy,
    const CartesianGridGeometry<NDIM>& grid_geom,
    const int coarsest_ln,
    const int finest_ln)
{
    for (unsigned int comp_idx = 0; comp_idx < transaction_comps.size(); ++comp_idx)
    {
        const int dst_data_idx = transaction_comps[comp_idx].d_dst_data_idx;
        if (sc_robin_bc_ops[comp_idx] &&
            ghost_box_holds_boundary_faces(hierarchy, grid_geom, coarsest_ln, finest_ln, dst_data_idx))
        {
            return true;
        }
    }
    return false;
} // prefills_one_level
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
    std::vector<detail::CoarseFineGhostFill::ComponentSettings> cf_components;
    d_cf_data_idxs.clear();
    d_cf_coarse_data_extensions.assign(d_transaction_comps.size(), std::nullopt);
    d_extrap_bc_ops.resize(d_transaction_comps.size());
    d_cc_robin_bc_ops.resize(d_transaction_comps.size());
    d_sc_robin_bc_ops.resize(d_transaction_comps.size());
    d_refine_alg = new RefineAlgorithm<NDIM>();
    std::vector<RefinePatchStrategy<NDIM>*> refine_patch_strategies;
    // SAMRAI requires the scratch data of a refine schedule to have at least as many ghost cells as its stencil
    // width, so the smallest ghost width of all components limits the extrapolation and the coarse data extension of
    // each.
    d_smallest_ghost_width = std::numeric_limits<int>::max();
    for (const auto& transaction_comp : d_transaction_comps)
    {
        d_smallest_ghost_width = std::min(d_smallest_ghost_width, destination_ghost_width(transaction_comp).min());
    }
    for (unsigned int comp_idx = 0; comp_idx < d_transaction_comps.size(); ++comp_idx)
    {
        const int dst_data_idx = d_transaction_comps[comp_idx].d_dst_data_idx;
        const int src_data_idx = d_transaction_comps[comp_idx].d_src_data_idx;
        if (d_transaction_comps[comp_idx].d_sc_phys_bdry_op)
        {
            Pointer<Variable<NDIM>> dst_var;
            var_db->mapIndexToVariable(dst_data_idx, dst_var);
            if (!Pointer<SideVariable<NDIM, double>>(dst_var))
            {
                TBOX_ERROR("HierarchyGhostCellInterpolation::initializeOperatorState():\n"
                           << "  transaction component " << comp_idx
                           << " has a physical boundary operator, but its destination is not side-centered double "
                              "precision data\n"
                           << "  the operator applies to side-centered data only\n");
            }
        }
        // An out-of-place fill copies the source data to the destination before it fills the destination. It must not
        // read coarser levels, which it does not copy.
        if (dst_data_idx != src_data_idx && d_coarsest_ln > 0)
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::initializeOperatorState():\n"
                       << "  transaction component " << comp_idx << " fills its destination out of place on levels "
                       << d_coarsest_ln << " and finer, which read the destination data on coarser levels\n"
                       << "  fill out of place from level 0, or fill in place\n");
        }
        const std::string& phys_bdry_type = d_transaction_comps[comp_idx].d_phys_bdry_type;
        Pointer<Variable<NDIM>> var;
        var_db->mapIndexToVariable(src_data_idx, var);
        Pointer<CellVariable<NDIM, double>> cc_var = var;
        Pointer<NodeVariable<NDIM, double>> nc_var = var;
        Pointer<SideVariable<NDIM, double>> sc_var = var;
        Pointer<EdgeVariable<NDIM, double>> ec_var = var;
        Pointer<FaceVariable<NDIM, double>> fc_var = var;
        Pointer<RefineOperator<NDIM>> refine_op = nullptr;
        Pointer<VariableFillPattern<NDIM>> fill_pattern = d_transaction_comps[comp_idx].d_fill_pattern;
        if (cc_var)
        {
            if (d_transaction_comps[comp_idx].d_refine_op_name != "NONE")
            {
                refine_op = d_grid_geom->lookupRefineOperator(var, d_transaction_comps[comp_idx].d_refine_op_name);
            }
            if (d_transaction_comps[comp_idx].d_use_cf_bdry_interpolation)
            {
                const detail::CoarseDataExtension extension =
                    coarse_data_extension(d_transaction_comps[comp_idx], d_smallest_ghost_width);
                cf_components.push_back({ dst_data_idx,
                                          fill_pattern,
                                          d_transaction_comps[comp_idx].d_refine_op_name != "NONE",
                                          extension,
                                          d_transaction_comps[comp_idx].d_robin_bc_coefs });
                d_cf_coarse_data_extensions[comp_idx] = extension;
                d_cf_data_idxs.push_back(dst_data_idx);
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
            if (d_transaction_comps[comp_idx].d_use_cf_bdry_interpolation)
            {
                const detail::CoarseDataExtension extension =
                    coarse_data_extension(d_transaction_comps[comp_idx], d_smallest_ghost_width);
                cf_components.push_back({ dst_data_idx,
                                          fill_pattern,
                                          d_transaction_comps[comp_idx].d_refine_op_name != "NONE",
                                          extension,
                                          d_transaction_comps[comp_idx].d_robin_bc_coefs });
                d_cf_coarse_data_extensions[comp_idx] = extension;
                d_cf_data_idxs.push_back(dst_data_idx);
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

        d_refine_alg->registerRefine(dst_data_idx, dst_data_idx, dst_data_idx, refine_op, fill_pattern);

        const std::string& phys_bdry_extrap_type = d_transaction_comps[comp_idx].d_phys_bdry_extrap_type;
        if (phys_bdry_extrap_type != "NONE")
        {
            d_extrap_bc_ops[comp_idx] = new CartExtrapPhysBdryOp(dst_data_idx, phys_bdry_extrap_type);
            d_extrap_bc_ops[comp_idx]->setMaximumStencilWidth(d_smallest_ghost_width);
            refine_patch_strategies.push_back(d_extrap_bc_ops[comp_idx]);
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

    d_cf_fill = std::make_unique<detail::CoarseFineGhostFill>(d_hierarchy, d_coarsest_ln, d_finest_ln, cf_components);
    refine_patch_strategies.push_back(d_cf_fill.get());
    d_refine_strategy =
        std::make_unique<RefinePatchStrategySet>(refine_patch_strategies.begin(), refine_patch_strategies.end(), false);

    d_refine_scheds.resize(d_finest_ln + 1);
    for (int dst_ln = d_coarsest_ln; dst_ln <= d_finest_ln; ++dst_ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(dst_ln);
        d_refine_scheds[dst_ln] = d_refine_alg->createSchedule(level, dst_ln - 1, d_hierarchy, d_refine_strategy.get());
    }

    d_prefill_one_level = prefills_one_level(
        d_transaction_comps, d_sc_robin_bc_ops, *d_hierarchy, *d_grid_geom, d_coarsest_ln, d_finest_ln);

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
        if (new_comp.d_sc_phys_bdry_op)
        {
            Pointer<Variable<NDIM>> dst_var;
            VariableDatabase<NDIM>::getDatabase()->mapIndexToVariable(new_comp.d_dst_data_idx, dst_var);
            if (!Pointer<SideVariable<NDIM, double>>(dst_var))
            {
                TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                           << "  transaction component " << comp_idx
                           << " has a physical boundary operator, but its destination is not side-centered double "
                              "precision data\n"
                           << "  the operator applies to side-centered data only\n");
            }
        }
        // An out-of-place fill copies the source data to the destination before it fills the destination. It must not
        // read coarser levels, which it does not copy.
        if (new_comp.d_dst_data_idx != new_comp.d_src_data_idx && d_coarsest_ln > 0)
        {
            TBOX_ERROR("HierarchyGhostCellInterpolation::resetTransactionComponents():\n"
                       << "  transaction component " << comp_idx << " fills its destination out of place on levels "
                       << d_coarsest_ln << " and finer, which read the destination data on coarser levels\n"
                       << "  fill out of place from level 0, or fill in place\n");
        }

        // The extension of the coarse data is set up once, in initializeOperatorState(), with the coarse-fine fills.
        // The check runs once per reset, not per fill.
        if (d_cf_coarse_data_extensions[comp_idx] &&
            !(coarse_data_extension(new_comp, d_smallest_ghost_width) == *d_cf_coarse_data_extensions[comp_idx]))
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
    d_refine_alg = new RefineAlgorithm<NDIM>();
    d_cf_data_idxs.clear();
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
        if (d_transaction_comps[comp_idx].d_use_cf_bdry_interpolation)
        {
            d_cf_data_idxs.push_back(dst_data_idx);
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

        d_refine_alg->registerRefine(dst_data_idx, dst_data_idx, dst_data_idx, refine_op, fill_pattern);

        const std::string& phys_bdry_extrap_type = d_transaction_comps[comp_idx].d_phys_bdry_extrap_type;
        if (d_extrap_bc_ops[comp_idx])
        {
#if !defined(NDEBUG)
            TBOX_ASSERT(phys_bdry_extrap_type != "NONE");
#endif
            d_extrap_bc_ops[comp_idx]->setPatchDataIndex(dst_data_idx);
            d_extrap_bc_ops[comp_idx]->setExtrapolationType(phys_bdry_extrap_type);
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
        if (d_cc_robin_bc_ops[comp_idx])
        {
#if !defined(NDEBUG)
            TBOX_ASSERT(!null_bc_coefs);
            TBOX_ASSERT(cc_var);
#endif
            d_cc_robin_bc_ops[comp_idx]->setPhysicalBcCoefs(robin_bc_coefs);
            d_cc_robin_bc_ops[comp_idx]->setPatchDataIndex(dst_data_idx);
        }
        if (d_sc_robin_bc_ops[comp_idx])
        {
#if !defined(NDEBUG)
            TBOX_ASSERT(!null_bc_coefs);
            TBOX_ASSERT(sc_var);
            TBOX_ASSERT(robin_bc_coefs.size() % NDIM == 0);
#endif
            d_sc_robin_bc_ops[comp_idx]->setPhysicalBcCoefs(robin_bc_coefs);
            d_sc_robin_bc_ops[comp_idx]->setPatchDataIndex(dst_data_idx);
        }
    }

    for (int dst_ln = d_coarsest_ln; dst_ln <= d_finest_ln; ++dst_ln)
    {
        d_refine_alg->resetSchedule(d_refine_scheds[dst_ln]);
    }
    d_prefill_one_level = prefills_one_level(
        d_transaction_comps, d_sc_robin_bc_ops, *d_hierarchy, *d_grid_geom, d_coarsest_ln, d_finest_ln);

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

    d_coarsen_alg.setNull();
    d_coarsen_strategy = nullptr;
    d_coarsen_scheds.clear();

    d_refine_alg.setNull();
    d_refine_strategy = nullptr;
    d_refine_scheds.clear();

    // Clear cached refinement operators.
    d_cf_fill.reset();
    d_cf_data_idxs.clear();
    d_cf_coarse_data_extensions.clear();
    d_extrap_bc_ops.clear();
    d_cc_robin_bc_ops.clear();
    d_sc_robin_bc_ops.clear();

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
        if (d_cc_robin_bc_ops[comp_idx]) d_cc_robin_bc_ops[comp_idx]->setHomogeneousBc(d_homogeneous_bc);
        if (d_sc_robin_bc_ops[comp_idx]) d_sc_robin_bc_ops[comp_idx]->setHomogeneousBc(d_homogeneous_bc);
    }
    d_cf_fill->setHomogeneousBc(d_homogeneous_bc);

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
                    const InterpolationTransactionComponent& comp = d_transaction_comps[comp_idx];
                    if (d_sc_robin_bc_ops[comp_idx])
                    {
                        detail::set_side_data_at_dirichlet_boundaries(
                            *patch, comp.d_dst_data_idx, comp.d_robin_bc_coefs, d_homogeneous_bc, fill_time);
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
        d_cf_fill->fill(d_cf_data_idxs, dst_ln, *d_refine_scheds[dst_ln], fill_time);
    }
    IBTK_TIMER_STOP(t_fill_data_refine);

    // Set Robin boundary conditions at physical boundaries.
    IBTK_TIMER_START(t_fill_data_set_physical_bcs);
    for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (unsigned int comp_idx = 0; comp_idx < d_transaction_comps.size(); ++comp_idx)
        {
            const int dst_data_idx = d_transaction_comps[comp_idx].d_dst_data_idx;
            const IntVector<NDIM>& ghost_width_to_fill =
                level->getPatchDescriptor()->getPatchDataFactory(dst_data_idx)->getGhostCellWidth();
            if (d_cc_robin_bc_ops[comp_idx])
            {
                detail::fill_physical_boundary_values(
                    *level, *d_cc_robin_bc_ops[comp_idx], fill_time, ghost_width_to_fill);
            }
            if (d_sc_robin_bc_ops[comp_idx])
            {
                detail::fill_physical_boundary_values(
                    *level, *d_sc_robin_bc_ops[comp_idx], fill_time, ghost_width_to_fill);
            }
            else if (RobinPhysBdryPatchStrategy* const sc_phys_bdry_op =
                         d_transaction_comps[comp_idx].d_sc_phys_bdry_op)
            {
                sc_phys_bdry_op->setPatchDataIndex(dst_data_idx);
                sc_phys_bdry_op->setHomogeneousBc(d_homogeneous_bc);
                detail::fill_physical_boundary_values(*level, *sc_phys_bdry_op, fill_time, ghost_width_to_fill);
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

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
