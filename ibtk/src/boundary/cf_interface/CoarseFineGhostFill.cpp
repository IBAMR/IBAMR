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

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/CoarseFineGhostFill.h>
#include <ibtk/private/CoarseFineGhostFillPatch.h>

#include <tbox/Array.h>
#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <Box.h>
#include <BoxList.h>
#include <CartesianCellDoubleLinearRefine.h>
#include <CartesianSideDoubleConservativeLinearRefine.h>
#include <CellData.h>
#include <CellVariable.h>
#include <CoarseFineBoundary.h>
#include <IntVector.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <ProcessorMapping.h>
#include <RefineOperator.h>
#include <RefineSchedule.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideVariable.h>
#include <Variable.h>
#include <VariableDatabase.h>

#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include <ibtk/app_namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
struct CellPolicy
{
    using Data = CellData<NDIM, double>;
    using Variable = CellVariable<NDIM, double>;
    static constexpr bool IS_SIDE_DATA = false;

    static Pointer<RefineOperator<NDIM>> make_temporary_level_refine_op()
    {
        return new CartesianCellDoubleLinearRefine<NDIM>();
    }
};

struct SidePolicy
{
    using Data = SideData<NDIM, double>;
    using Variable = SideVariable<NDIM, double>;
    static constexpr bool IS_SIDE_DATA = true;

    static Pointer<RefineOperator<NDIM>> make_temporary_level_refine_op()
    {
        return new CartesianSideDoubleConservativeLinearRefine<NDIM>();
    }
};
} // namespace

/////////////////////////////// BACKEND //////////////////////////////////////

// The calls that depend on the data layout and on the scheme.
class CoarseFineGhostFill::Backend
{
public:
    virtual ~Backend() = default;

    virtual void setPatchDataIndex(int data_idx) = 0;

    virtual IntVector<NDIM> getRefineOpStencilWidth() const = 0;

    virtual void postprocessRefine(Patch<NDIM>& fine,
                                   const Patch<NDIM>& coarse,
                                   const Box<NDIM>& fine_box,
                                   const IntVector<NDIM>& ratio) = 0;

    virtual void computeValues(Pointer<PatchLevel<NDIM>> level, const IntVector<NDIM>& ratio) = 0;

    virtual std::vector<std::vector<StoredCoarseFineBoundaryValues>>
    buildStoredCoarseFineBoundaryValues(Pointer<PatchLevel<NDIM>> level, int ln) const = 0;

    virtual ArrayData<NDIM, double>& arrayData(Patch<NDIM>& patch, int data_idx, unsigned int axis) const = 0;
};

// A scheme that fills no ghost values makes the object build nothing and leave every hook empty.
template <class Policy>
class CoarseFineGhostFill::BackendImpl final : public CoarseFineGhostFill::Backend
{
public:
    BackendImpl(Pointer<PatchHierarchy<NDIM>> hierarchy,
                const int data_idx,
                CoarseFineInterpolationScheme scheme,
                const typename Policy::Variable& var)
        : d_hierarchy(hierarchy), d_scheme(scheme), d_widths(d_scheme.widths(var))
    {
        if (d_widths.max_layers == 0)
        {
            return;
        }

        if constexpr (Policy::IS_SIDE_DATA)
        {
            d_fine_face_indicator_idx = detail::register_fine_face_indicator();
        }
        d_refine_op = Policy::make_temporary_level_refine_op();
        setPatchDataIndex(data_idx);
        d_cf_boundary.resize(d_hierarchy->getFinestLevelNumber() + 1);
        for (int ln = 0; ln <= d_hierarchy->getFinestLevelNumber(); ++ln)
        {
            d_cf_boundary[ln] =
                CoarseFineBoundary<NDIM>(*d_hierarchy, ln, IntVector<NDIM>(d_widths.coarse_stencil_width));
        }
        if constexpr (Policy::IS_SIDE_DATA)
        {
            detail::fill_fine_face_indicator(d_hierarchy, d_fine_face_indicator_idx);
        }
    }

    void setPatchDataIndex(const int data_idx) override
    {
        if (d_widths.max_layers == 0)
        {
            return;
        }
        if (!detail::has_uniform_ghost_cell_width(data_idx))
        {
            TBOX_ERROR("CoarseFineGhostFill::setPatchDataIndex():\n"
                       << "   patch data does not have uniform ghost cell widths" << std::endl);
        }
        d_patch_data_indices.clear();
        d_patch_data_indices.insert(data_idx);
    }

    IntVector<NDIM> getRefineOpStencilWidth() const override
    {
#if !defined(NDEBUG)
        if (d_refine_op)
        {
            TBOX_ASSERT(d_refine_op->getStencilWidth().max() <= d_widths.coarse_stencil_width);
        }
#endif
        return IntVector<NDIM>(d_widths.coarse_stencil_width);
    }

    void postprocessRefine(Patch<NDIM>& fine,
                           const Patch<NDIM>& coarse,
                           const Box<NDIM>& fine_box,
                           const IntVector<NDIM>& ratio) override
    {
        if (d_widths.max_layers == 0)
        {
            return;
        }
#if !defined(NDEBUG)
        TBOX_ASSERT(d_hierarchy);
#endif
        // The coarse-fine interface boundary boxes are known only for a fine patch on the
        // expected destination level.
        if (!fine.inHierarchy())
        {
            detail::refine_on_temporary_level(*d_refine_op, fine, coarse, d_patch_data_indices, fine_box, ratio);
            return;
        }
#if !defined(NDEBUG)
        else
        {
            // Ensure the fine patch corresponds to the expected patch in the cached
            // patch hierarchy.
            Pointer<PatchLevel<NDIM>> fine_level = d_hierarchy->getPatchLevel(fine.getPatchLevelNumber());
            TBOX_ASSERT(&fine == fine_level->getPatch(fine.getPatchNumber()).getPointer());
        }
#endif
        detail::compute_coarse_part_on_patch<typename Policy::Data>(
            d_scheme,
            fine,
            coarse,
            d_patch_data_indices,
            d_cf_boundary[fine.getPatchLevelNumber()].getBoundaries(fine.getPatchNumber(), 1),
            ratio,
            d_widths.max_layers,
            d_fine_face_indicator_idx);
    }

    void computeValues(Pointer<PatchLevel<NDIM>> level, const IntVector<NDIM>& ratio) override
    {
        if (d_widths.max_layers == 0)
        {
            return;
        }
#if !defined(NDEBUG)
        TBOX_ASSERT(d_hierarchy);
#endif
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            // Ensure that the patch is located on the expected level.
            if (!patch->inHierarchy()) continue;
            detail::complete_on_patch<typename Policy::Data>(
                d_scheme,
                *patch,
                d_patch_data_indices,
                d_cf_boundary[patch->getPatchLevelNumber()].getBoundaries(patch->getPatchNumber(), 1),
                ratio,
                d_widths.max_layers,
                d_fine_face_indicator_idx);
        }
    }

    std::vector<std::vector<StoredCoarseFineBoundaryValues>>
    buildStoredCoarseFineBoundaryValues(Pointer<PatchLevel<NDIM>> level, const int ln) const override
    {
        std::vector<std::vector<StoredCoarseFineBoundaryValues>> stored_values(
            level->getProcessorMapping().getLocalIndices().getSize());
        if (d_widths.max_layers == 0)
        {
            return stored_values;
        }
        int patch_counter = 0;
        for (PatchLevel<NDIM>::Iterator p(level); p; p++, ++patch_counter)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            const tbox::Array<BoundaryBox<NDIM>>& cf_bdry_codim1_boxes =
                d_cf_boundary[ln].getBoundaries(patch->getPatchNumber(), /*boundary type*/ 1);
            for (int k = 0; k < cf_bdry_codim1_boxes.size(); ++k)
            {
                const BoundaryBox<NDIM>& bdry_box = cf_bdry_codim1_boxes[k];

                // Remove from the boundary box the corner cells, which are not part of the interface. The location
                // index is 2 * (axis normal to the face) + side.
                const int bdry_axis = bdry_box.getLocationIndex() / 2;
                Box<NDIM> face_box = patch_box;
                face_box.grow(bdry_axis, d_widths.max_layers);
                const Box<NDIM> cf_box = bdry_box.getBox() * face_box;
                if constexpr (!Policy::IS_SIDE_DATA)
                {
                    stored_values[patch_counter].push_back({ 0, cf_box, nullptr });
                }
                else
                {
                    for (unsigned int axis = 0; axis < NDIM; ++axis)
                    {
                        // Only the sides outside the patch box are ghost sides: the sides on the patch boundary
                        // belong to the patch.
                        BoxList<NDIM> ghost_sides(SideGeometry<NDIM>::toSideBox(cf_box, axis));
                        ghost_sides.removeIntersections(SideGeometry<NDIM>::toSideBox(patch_box, axis));
                        for (BoxList<NDIM>::Iterator b(ghost_sides); b; b++)
                        {
                            stored_values[patch_counter].push_back({ axis, b(), nullptr });
                        }
                    }
                }
            }
        }
        return stored_values;
    }

    ArrayData<NDIM, double>& arrayData(Patch<NDIM>& patch, const int data_idx, const unsigned int axis) const override
    {
        Pointer<typename Policy::Data> data = patch.getPatchData(data_idx);
        if constexpr (Policy::IS_SIDE_DATA)
        {
            return data->getArrayData(axis);
        }
        else
        {
            return data->getArrayData();
        }
    }

private:
    Pointer<PatchHierarchy<NDIM>> d_hierarchy;
    CoarseFineInterpolationScheme d_scheme;
    CoarseFineStencilWidths d_widths;
    std::vector<CoarseFineBoundary<NDIM>> d_cf_boundary;
    std::set<int> d_patch_data_indices;
    int d_fine_face_indicator_idx = invalid_index;
    Pointer<RefineOperator<NDIM>> d_refine_op;
};

/////////////////////////////// PUBLIC ///////////////////////////////////////

void
check_coarse_fine_scheme_has_refine_operator(
    const std::string& object_name,
    const std::vector<HierarchyGhostCellInterpolation::InterpolationTransactionComponent>& transaction_comps)
{
    for (const auto& component : transaction_comps)
    {
        if (!component.d_use_cf_bdry_interpolation || component.d_refine_op_name != "NONE") continue;
        Pointer<Variable<NDIM>> var;
        VariableDatabase<NDIM>::getDatabase()->mapIndexToVariable(component.d_src_data_idx, var);
        Pointer<CellVariable<NDIM, double>> cc_var = var;
        Pointer<SideVariable<NDIM, double>> sc_var = var;
        const CoarseFineInterpolationScheme& scheme = component.d_coarse_fine_interpolation_scheme;
        const int max_layers = cc_var ? scheme.widths(*cc_var).max_layers :
                               sc_var ? scheme.widths(*sc_var).max_layers :
                                        1;
        if (max_layers == 0)
        {
            TBOX_ERROR(object_name << "::initializeOperatorState():\n"
                                   << "  the coarse-fine interpolation scheme fills no ghost values and the refine "
                                      "operator is \"NONE\", so nothing fills the coarse-fine ghost values."
                                   << std::endl);
        }
    }
    return;
} // check_coarse_fine_scheme_has_refine_operator

CoarseFineGhostFill::CoarseFineGhostFill(Pointer<PatchHierarchy<NDIM>> hierarchy,
                                         const int coarsest_ln,
                                         const int finest_ln,
                                         const std::vector<ComponentSettings>& components)
    : d_hierarchy(hierarchy), d_coarsest_ln(coarsest_ln)
{
    d_components.reserve(components.size());
    for (const ComponentSettings& settings : components)
    {
        const int data_idx = settings.data_idx;
        Pointer<Variable<NDIM>> var;
        VariableDatabase<NDIM>::getDatabase()->mapIndexToVariable(data_idx, var);
        Pointer<CellVariable<NDIM, double>> cc_var = var;
        Pointer<SideVariable<NDIM, double>> sc_var = var;
        if (!cc_var && !sc_var)
        {
            TBOX_ERROR("CoarseFineGhostFill::CoarseFineGhostFill():\n"
                       << "  patch data index " << data_idx
                       << " does not belong to a CellVariable<double> or a SideVariable<double>" << std::endl);
        }
        if (!settings.scheme.supports(*var))
        {
            TBOX_ERROR("CoarseFineGhostFill::CoarseFineGhostFill():\n"
                       << "  the coarse-fine interpolation scheme does not fill the data of patch data index "
                       << data_idx << std::endl);
        }
        Component comp;
        if (cc_var)
        {
            comp.backend = std::make_unique<BackendImpl<CellPolicy>>(d_hierarchy, data_idx, settings.scheme, *cc_var);
        }
        else
        {
            comp.backend = std::make_unique<BackendImpl<SidePolicy>>(d_hierarchy, data_idx, settings.scheme, *sc_var);
        }
        comp.bound_idx = data_idx;
        comp.stored_cf_boundary_values.resize(finest_ln + 1);
        d_components.push_back(std::move(comp));
    }
    return;
} // CoarseFineGhostFill

CoarseFineGhostFill::~CoarseFineGhostFill() = default;

void
CoarseFineGhostFill::fill(const std::vector<int>& data_idxs,
                          const int ln,
                          RefineSchedule<NDIM>& schedule,
                          const double time)
{
    TBOX_ASSERT(data_idxs.size() == d_components.size());
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        bind(d_components[k], data_idxs[k]);
    }
    schedule.fillData(time);
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        computeValues(d_components[k], data_idxs[k], ln);
    }
    return;
} // fill

void
CoarseFineGhostFill::prolong(const std::vector<int>& data_idxs,
                             const int ln,
                             RefineSchedule<NDIM>& schedule,
                             const double time)
{
    TBOX_ASSERT(data_idxs.size() == d_components.size());
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        bind(d_components[k], data_idxs[k]);
    }
    schedule.fillData(time);
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        store(d_components[k], data_idxs[k], ln);
    }
    return;
} // prolong

void
CoarseFineGhostFill::refill(const std::vector<int>& data_idxs,
                            const int ln,
                            RefineSchedule<NDIM>& schedule,
                            const double time)
{
    TBOX_ASSERT(data_idxs.size() == d_components.size());
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        restore(d_components[k], data_idxs[k], ln);
    }
    schedule.fillData(time);
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        computeValues(d_components[k], data_idxs[k], ln);
    }
    return;
} // refill

void
CoarseFineGhostFill::zero(const std::vector<int>& data_idxs, const int ln)
{
    TBOX_ASSERT(data_idxs.size() == d_components.size());
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        zero(d_components[k], data_idxs[k], ln);
    }
    return;
} // zero

void
CoarseFineGhostFill::computeValues(const std::vector<int>& data_idxs, const int ln)
{
    TBOX_ASSERT(data_idxs.size() == d_components.size());
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        computeValues(d_components[k], data_idxs[k], ln);
    }
    return;
} // computeValues

void
CoarseFineGhostFill::computeLocalValues(const std::vector<int>& data_idxs, const int ln)
{
    TBOX_ASSERT(data_idxs.size() == d_components.size());
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        restore(d_components[k], data_idxs[k], ln);
        computeValues(d_components[k], data_idxs[k], ln);
    }
    return;
} // computeLocalValues

void
CoarseFineGhostFill::setPhysicalBoundaryConditions(Patch<NDIM>& /*patch*/,
                                                   const double /*fill_time*/,
                                                   const IntVector<NDIM>& /*ghost_width_to_fill*/)
{
    // intentionally blank
    return;
} // setPhysicalBoundaryConditions

IntVector<NDIM>
CoarseFineGhostFill::getRefineOpStencilWidth() const
{
    IntVector<NDIM> stencil_width(0);
    for (const Component& comp : d_components)
    {
        stencil_width = IntVector<NDIM>::max(stencil_width, comp.backend->getRefineOpStencilWidth());
    }
    return stencil_width;
} // getRefineOpStencilWidth

void
CoarseFineGhostFill::preprocessRefine(Patch<NDIM>& /*fine*/,
                                      const Patch<NDIM>& /*coarse*/,
                                      const Box<NDIM>& /*fine_box*/,
                                      const IntVector<NDIM>& /*ratio*/)
{
    // intentionally blank
    return;
} // preprocessRefine

void
CoarseFineGhostFill::postprocessRefine(Patch<NDIM>& fine,
                                       const Patch<NDIM>& coarse,
                                       const Box<NDIM>& fine_box,
                                       const IntVector<NDIM>& ratio)
{
    for (Component& comp : d_components)
    {
        comp.backend->postprocessRefine(fine, coarse, fine_box, ratio);
    }
    return;
} // postprocessRefine

/////////////////////////////// PRIVATE //////////////////////////////////////

void
CoarseFineGhostFill::bind(Component& comp, const int data_idx)
{
    if (data_idx != comp.bound_idx)
    {
        comp.backend->setPatchDataIndex(data_idx);
        comp.bound_idx = data_idx;
    }
    return;
} // bind

void
CoarseFineGhostFill::buildStoredCoarseFineBoundaryValues(Component& comp, const int ln)
{
    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
    const int num_local_patches = level->getProcessorMapping().getLocalIndices().getSize();
    if (static_cast<int>(comp.stored_cf_boundary_values[ln].size()) == num_local_patches) return;

    comp.stored_cf_boundary_values[ln] = comp.backend->buildStoredCoarseFineBoundaryValues(level, ln);
    return;
} // buildStoredCoarseFineBoundaryValues

void
CoarseFineGhostFill::zero(Component& comp, const int data_idx, const int ln)
{
    if (ln <= d_coarsest_ln) return;
    buildStoredCoarseFineBoundaryValues(comp, ln);
    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
    int patch_counter = 0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++, ++patch_counter)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const int depth = comp.backend->arrayData(*patch, data_idx, 0).getDepth();
        for (StoredCoarseFineBoundaryValues& stored : comp.stored_cf_boundary_values[ln][patch_counter])
        {
            if (!stored.data)
            {
                stored.data = std::make_unique<ArrayData<NDIM, double>>(stored.box, depth);
            }
            else if (stored.data->getDepth() != depth)
            {
                stored.data->initializeArray(stored.box, depth);
            }
            stored.data->fillAll(0.0);
        }
    }
    return;
} // zero

void
CoarseFineGhostFill::computeValues(Component& comp, const int data_idx, const int ln)
{
    bind(comp, data_idx);
    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
    const IntVector<NDIM>& ratio = level->getRatioToCoarserLevel();
    comp.backend->computeValues(level, ratio);
    return;
} // computeValues

void
CoarseFineGhostFill::store(Component& comp, const int data_idx, const int ln)
{
    if (ln <= d_coarsest_ln) return;
    buildStoredCoarseFineBoundaryValues(comp, ln);
    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
    int patch_counter = 0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++, ++patch_counter)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        for (StoredCoarseFineBoundaryValues& stored : comp.stored_cf_boundary_values[ln][patch_counter])
        {
            const ArrayData<NDIM, double>& src = comp.backend->arrayData(*patch, data_idx, stored.axis);
            if (!stored.data)
            {
                stored.data = std::make_unique<ArrayData<NDIM, double>>(stored.box, src.getDepth());
            }
            else if (stored.data->getDepth() != src.getDepth())
            {
                stored.data->initializeArray(stored.box, src.getDepth());
            }
            stored.data->copy(src, stored.box);
        }
    }
    return;
} // store

void
CoarseFineGhostFill::restore(Component& comp, const int data_idx, const int ln)
{
    if (ln <= d_coarsest_ln) return;
    buildStoredCoarseFineBoundaryValues(comp, ln);
    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
    int patch_counter = 0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++, ++patch_counter)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        for (StoredCoarseFineBoundaryValues& stored : comp.stored_cf_boundary_values[ln][patch_counter])
        {
            ArrayData<NDIM, double>& dst = comp.backend->arrayData(*patch, data_idx, stored.axis);
            TBOX_ASSERT(stored.data && stored.data->getDepth() == dst.getDepth());
            dst.copy(*stored.data, stored.box);
        }
    }
    return;
} // restore

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
