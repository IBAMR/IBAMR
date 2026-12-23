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

#include <ibtk/CellNoCornersFillPattern.h>
#include <ibtk/SideNoCornersFillPattern.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/ArrayDataTransaction.h>
#include <ibtk/private/CoarseFineGhostFill.h>
#include <ibtk/private/PhysicalBoundaryGhostFill.h>
#include <ibtk/private/periodic_image_offsets.h>
#include <ibtk/private/physical_boundary_geometry.h>

#include <tbox/Array.h>
#include <tbox/Pointer.h>
#include <tbox/SAMRAI_MPI.h>
#include <tbox/Schedule.h>
#include <tbox/Utilities.h>

#include <ArrayData.h>
#include <Box.h>
#include <BoxArray.h>
#include <BoxGeometryFillPattern.h>
#include <BoxList.h>
#include <BoxOverlap.h>
#include <BoxTree.h>
#include <CellData.h>
#include <CellDataFactory.h>
#include <CellOverlap.h>
#include <CellVariable.h>
#include <IntVector.h>
#include <Patch.h>
#include <PatchDataFactory.h>
#include <PatchDescriptor.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <ProcessorMapping.h>
#include <RefineSchedule.h>
#include <SideData.h>
#include <SideDataFactory.h>
#include <SideOverlap.h>
#include <SideVariable.h>
#include <Variable.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <array>
#include <limits>
#include <map>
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
// The cells (comp = -1) or the faces normal to axis comp that belong to a box of cells.
Box<NDIM>
index_box(const Box<NDIM>& cell_box, const int comp)
{
    Box<NDIM> box = cell_box;
    if (comp >= 0)
    {
        box.upper(comp) += 1;
    }
    return box;
} // index_box

int
get_location_index(const int d, const int s)
{
    return 2 * d + (s > 0 ? 0 : 1);
} // get_location_index

// The fill box of the kernels for a coarse-fine value along (d, s) on the cells (faces) phi of component comp, which a
// patch with the box patch_box computes. The faces that the kernels fill are all faces of the patch.
Box<NDIM>
kernel_box(const Box<NDIM>& phi, const int comp, const int d, const int s, const Box<NDIM>& patch_box)
{
    Box<NDIM> box = phi;
    if (comp < 0)
    {
        return box;
    }
    if (comp == d)
    {
        // The normal component sits on the face of the ghost cell that is away from the fine level.
        if (s < 0)
        {
            box.shift(d, -1);
        }
    }
    else if (phi.upper(comp) > phi.lower(comp))
    {
        // The tangential components fill one more face than the fill box has cells.
        box.upper(comp) = phi.upper(comp) - 1;
    }
    else
    {
        box.lower(comp) = box.upper(comp) =
            (phi.lower(comp) <= patch_box.upper(comp) ? phi.lower(comp) : phi.lower(comp) - 1);
    }
    return box;
} // kernel_box

// The cells or faces of component comp that the kernels fill on the fill box kernel.
Box<NDIM>
filled_index_box(const Box<NDIM>& kernel, const int comp, const int d, const int s)
{
    Box<NDIM> box = kernel;
    if (comp < 0)
    {
        return box;
    }
    if (comp == d)
    {
        if (s < 0)
        {
            box.shift(d, +1);
        }
    }
    else
    {
        box.upper(comp) += 1;
    }
    return box;
} // filled_index_box

// Copy on the part of box that lies in both arrays.
void
copy_on(ArrayData<NDIM, double>& dst, const ArrayData<NDIM, double>& src, const Box<NDIM>& box)
{
    const Box<NDIM> overlap = box * dst.getBox() * src.getBox();
    if (!overlap.empty())
    {
        dst.copy(src, overlap);
    }
} // copy_on

// The cells (faces) of component comp that the fine level covers, in the box window, including the periodic images of
// the level. A face is covered if the cell above it or the cell below it is.
BoxList<NDIM>
fine_indices(const Pointer<BoxTree<NDIM>>& tree,
             const std::vector<IntVector<NDIM>>& offsets,
             const int comp,
             const Box<NDIM>& window)
{
    BoxList<NDIM> list;
    for (const auto& offset : offsets)
    {
        Box<NDIM> query = window;
        if (comp >= 0)
        {
            query.lower(comp) -= 1;
        }
        query.shift(-offset);
        BoxList<NDIM> overlap;
        tree->findOverlapBoxes(overlap, query);
        for (typename BoxList<NDIM>::Iterator it(overlap); it; it++)
        {
            Box<NDIM> box = index_box(*it, comp);
            box.shift(offset);
            box = box * window;
            if (!box.empty())
            {
                list.appendItem(box);
            }
        }
    }
    return list;
} // fine_indices

// Remove from the list the cells (faces) of component comp that the fine level covers, including its periodic images.
void
remove_fine(BoxList<NDIM>& list,
            const Pointer<BoxTree<NDIM>>& tree,
            const std::vector<IntVector<NDIM>>& offsets,
            const int comp)
{
    for (const auto& offset : offsets)
    {
        for (int pass = 0; pass < (comp < 0 ? 1 : 2); ++pass)
        {
            // A face is covered if the cell above it or the cell below it is.
            IntVector<NDIM> shift = offset;
            if (pass == 1)
            {
                shift(comp) += 1;
            }
            list.shift(-shift);
            BoxList<NDIM> remaining;
            for (typename BoxList<NDIM>::Iterator it(list); it; it++)
            {
                BoxList<NDIM> overlap;
                tree->findOverlapBoxes(overlap, *it);
                BoxList<NDIM> uncovered_boxes(*it);
                uncovered_boxes.removeIntersections(overlap);
                remaining.catenateItems(uncovered_boxes);
            }
            list = remaining;
            list.shift(shift);
        }
    }
} // remove_fine

// The same cells (faces) as disjoint boxes.
BoxList<NDIM>
disjoint_blocks(const BoxList<NDIM>& blocks)
{
    BoxList<NDIM> disjoint;
    for (typename BoxList<NDIM>::Iterator it(blocks); it; it++)
    {
        BoxList<NDIM> fresh(*it);
        fresh.removeIntersections(disjoint);
        disjoint.unionBoxes(fresh);
    }
    return disjoint;
} // disjoint_blocks

// A box of the cells (faces) that another patch holds: the number of that patch and the box in the index space
// of the patch that uses it, with the periodic offset from the box of the other patch to that space.
struct InputBox
{
    int src_patch;
    Box<NDIM> box;
    IntVector<NDIM> offset;
};

// The cells (faces) of component comp in the box window that belong to patches other than the patch dst_patch,
// including periodic images of the patches. A face on the boundary of two patches belongs to the patch with priority
// under the rule of IBSAMRAI2, which contains the touching cell with the larger index, so a patch contains the faces of
// its box that are not on its upper side. A face on the upper side of a patch that no patch contains belongs to that
// patch.
std::vector<InputBox>
input_boxes(const Pointer<BoxTree<NDIM>>& tree,
            const BoxArray<NDIM>& boxes,
            const std::vector<IntVector<NDIM>>& offsets,
            const int dst_patch,
            const int comp,
            const Box<NDIM>& window)
{
    std::vector<InputBox> input_boxes;
    BoxList<NDIM> contained;
    for (const auto& offset : offsets)
    {
        Box<NDIM> query = window;
        query.shift(-offset);
        tbox::Array<int> overlap;
        tree->findOverlapIndices(overlap, query);
        for (int k = 0; k < overlap.size(); ++k)
        {
            Box<NDIM> overlap_box = boxes[overlap[k]] * query;
            overlap_box.shift(offset);
            contained.unionBoxes(BoxList<NDIM>(overlap_box));
            if (offset == IntVector<NDIM>(0) && overlap[k] == dst_patch)
            {
                continue;
            }
            input_boxes.push_back({ overlap[k], overlap_box, offset });
        }
    }
    if (comp >= 0)
    {
        for (const auto& offset : offsets)
        {
            Box<NDIM> query = window;
            query.shift(-offset);
            Box<NDIM> grown = query;
            grown.lower(comp) -= 1;
            tbox::Array<int> near;
            tree->findOverlapIndices(near, grown);
            for (int k = 0; k < near.size(); ++k)
            {
                Box<NDIM> upper_faces = boxes[near[k]];
                upper_faces.lower(comp) = upper_faces.upper(comp) + 1;
                upper_faces.upper(comp) += 1;
                Box<NDIM> overlap_box = upper_faces * query;
                if (overlap_box.empty() || (offset == IntVector<NDIM>(0) && near[k] == dst_patch))
                {
                    continue;
                }
                overlap_box.shift(offset);
                BoxList<NDIM> rest(overlap_box);
                rest.removeIntersections(contained);
                for (typename BoxList<NDIM>::Iterator rit(rest); rit; rit++)
                {
                    input_boxes.push_back({ near[k], *rit, offset });
                }
            }
        }
    }
    return input_boxes;
} // input_boxes

// The cells (faces) of the input boxes.
BoxList<NDIM>
other_patch_indices(const Pointer<BoxTree<NDIM>>& tree,
                    const BoxArray<NDIM>& boxes,
                    const std::vector<IntVector<NDIM>>& offsets,
                    const int dst_patch,
                    const int comp,
                    const Box<NDIM>& window)
{
    BoxList<NDIM> list;
    for (const InputBox& input : input_boxes(tree, boxes, offsets, dst_patch, comp, window))
    {
        list.unionBoxes(BoxList<NDIM>(input.box));
    }
    return list;
} // other_patch_indices

// The fill ghost width of the fill pattern fill_pattern (null for the default pattern) for data with the ghost width
// ghost_width. The fill ghost width of a NoCorners pattern is limited by its stencil width. Other patterns do not limit
// it.
IntVector<NDIM>
fill_pattern_width(Pointer<SAMRAI::xfer::VariableFillPattern<NDIM>> fill_pattern, const IntVector<NDIM>& ghost_width)
{
    if (!fill_pattern)
    {
        return ghost_width;
    }
    static const std::string cell_no_corners_name = CellNoCornersFillPattern(1, false).getPatternName();
    static const std::string side_no_corners_name = SideNoCornersFillPattern(1, false).getPatternName();
    const std::string& pattern_name = fill_pattern->getPatternName();
    IntVector<NDIM> stencil_width;
    if (pattern_name == cell_no_corners_name)
    {
        stencil_width = Pointer<CellNoCornersFillPattern>(fill_pattern)->getStencilWidth();
    }
    else if (pattern_name == side_no_corners_name)
    {
        stencil_width = Pointer<SideNoCornersFillPattern>(fill_pattern)->getStencilWidth();
    }
    else
    {
        return ghost_width;
    }
    IntVector<NDIM> width;
    for (int d = 0; d < NDIM; ++d)
    {
        width(d) = std::min(ghost_width(d), stencil_width(d));
    }
    return width;
} // fill_pattern_width

// The indices of each array of the data with the factory factory (one for cell data, NDIM for side data) that a refine
// schedule to level ln with the fill pattern fill_pattern (null for the default pattern) can set on a patch with the
// box patch_box, including the interior.
std::vector<BoxList<NDIM>>
fill_pattern_indices(Pointer<PatchDataFactory<NDIM>> factory,
                     Pointer<SAMRAI::xfer::VariableFillPattern<NDIM>> fill_pattern,
                     const Box<NDIM>& patch_box,
                     const int ln)
{
    Pointer<SAMRAI::xfer::VariableFillPattern<NDIM>> pattern = fill_pattern;
    if (!pattern)
    {
        pattern = new SAMRAI::xfer::BoxGeometryFillPattern<NDIM>();
    }
    // A source that covers the ghost box, as a refine schedule to level ln computes the overlap.
    const Box<NDIM> ghost_box = Box<NDIM>::grow(patch_box, factory->getGhostCellWidth());
    pattern->setTargetPatchLevelNumber(ln);
    Pointer<BoxOverlap<NDIM>> overlap = pattern->calculateOverlapOnLevel(*factory->getBoxGeometry(patch_box),
                                                                         *factory->getBoxGeometry(ghost_box),
                                                                         patch_box,
                                                                         ghost_box,
                                                                         /*overwrite_interior*/ true,
                                                                         IntVector<NDIM>(0),
                                                                         ln,
                                                                         ln);
    pattern->setTargetPatchLevelNumber(-1);
    if (Pointer<CellOverlap<NDIM>> cell_overlap = overlap)
    {
        return { cell_overlap->getDestinationBoxList() };
    }
    Pointer<SideOverlap<NDIM>> side_overlap = overlap;
    TBOX_ASSERT(side_overlap);
    std::vector<BoxList<NDIM>> indices(NDIM);
    for (int axis = 0; axis < NDIM; ++axis)
    {
        indices[axis] = side_overlap->getDestinationBoxList(axis);
    }
    return indices;
} // fill_pattern_indices
// The index of the component comp in the list of components.
int
component_index(const int comp)
{
    return comp < 0 ? 0 : comp;
} // component_index

struct CellPolicy
{
    using Data = CellData<NDIM, double>;
    using Variable = CellVariable<NDIM, double>;
    using Factory = CellDataFactory<NDIM, double>;
    static constexpr bool IS_SIDE_DATA = false;
};

struct SidePolicy
{
    using Data = SideData<NDIM, double>;
    using Variable = SideVariable<NDIM, double>;
    using Factory = SideDataFactory<NDIM, double>;
    static constexpr bool IS_SIDE_DATA = true;
};
} // namespace

/////////////////////////////// BACKEND //////////////////////////////////////

// The calls that depend on the data layout and on the scheme.
class CoarseFineGhostFill::Backend
{
public:
    virtual ~Backend() = default;

    virtual void bind(int data_idx, int input_data_idx) = 0;

    virtual void setFillTime(double time) = 0;

    virtual void setCoarseDataExtension(PhysicalBoundaryGhostFill* extension_fill,
                                        const CoarseDataExtension& extension) = 0;

    virtual IntVector<NDIM> getRefineOpStencilWidth() const = 0;

    virtual void postprocessRefine(Patch<NDIM>& fine,
                                   const Patch<NDIM>& coarse,
                                   const Box<NDIM>& fine_box,
                                   const IntVector<NDIM>& ratio) = 0;

    virtual void beginInputs(int ln) = 0;

    virtual void finishInputs(int ln) = 0;

    virtual void setInputsCurrent(int ln, bool current) = 0;

    virtual void resetLevels(int finest_ln, int coarsest_reset_ln, int finest_reset_ln) = 0;

    virtual void zero(int ln) = 0;

    virtual void computeValues(int ln) = 0;

    virtual void computeLocalValues(int ln) = 0;
};

// A scheme that fills no ghost values makes the object build nothing and leave every hook empty.
template <class Policy>
class CoarseFineGhostFill::BackendImpl final : public CoarseFineGhostFill::Backend
{
public:
    BackendImpl(Pointer<PatchHierarchy<NDIM>> hierarchy,
                const int coarsest_ln,
                const int finest_ln,
                const int data_idx,
                CoarseFineInterpolationScheme scheme,
                const typename Policy::Variable& var,
                Pointer<VariableFillPattern<NDIM>> fill_pattern,
                const bool has_refine_op,
                const int coarse_fine_ghost_layers_needed)
        : d_hierarchy(hierarchy),
          d_coarsest_ln(coarsest_ln),
          d_finest_ln(finest_ln),
          d_scheme(scheme),
          d_widths(d_scheme.widths(var)),
          d_fill_pattern(fill_pattern),
          d_has_refine_op(has_refine_op),
          d_layers_needed(coarse_fine_ghost_layers_needed)
    {
        if (d_widths.max_layers == 0)
        {
            return;
        }
        if (!detail::has_uniform_ghost_cell_width(data_idx))
        {
            TBOX_ERROR("CoarseFineGhostFill::CoarseFineGhostFill():\n"
                       << "   patch data does not have uniform ghost cell widths" << std::endl);
        }
        d_factory = VariableDatabase<NDIM>::getDatabase()->getPatchDescriptor()->getPatchDataFactory(data_idx);
        d_depth = Pointer<typename Policy::Factory>(d_factory)->getDefaultDepth();
        d_dst_idx = d_src_idx = data_idx;
        setGhostWidth();
        d_input_gcw = computeInputGhostWidth();
        d_levels = std::vector<LevelFillData>(d_finest_ln + 1);
        for (int ln = std::max(1, d_coarsest_ln + 1); ln <= d_finest_ln; ++ln)
        {
            setUpLevel(ln);
        }
    }

    void bind(const int data_idx, const int input_data_idx) override
    {
        if (d_widths.max_layers == 0)
        {
            return;
        }
#if !defined(NDEBUG)
        if (data_idx != d_dst_idx || input_data_idx != d_src_idx)
        {
            TBOX_ASSERT(detail::has_uniform_ghost_cell_width(data_idx));
            Pointer<PatchDataFactory<NDIM>> factory =
                VariableDatabase<NDIM>::getDatabase()->getPatchDescriptor()->getPatchDataFactory(data_idx);
            TBOX_ASSERT(factory->getGhostCellWidth() >= d_fill_ghost_width);
        }
#endif
        d_dst_idx = data_idx;
        d_src_idx = input_data_idx;
        if (d_extension_fill && d_extension_data_idx != data_idx)
        {
            d_extension_fill->setPatchDataIndex(data_idx);
            d_extension_data_idx = data_idx;
        }
    }

    void setFillTime(const double time) override
    {
        d_fill_time = time;
    }

    void setCoarseDataExtension(PhysicalBoundaryGhostFill* const extension_fill,
                                const CoarseDataExtension& extension) override
    {
        d_extension_fill = d_widths.max_layers > 0 ? extension_fill : nullptr;
        d_extension = extension;
        d_extension_data_idx = d_dst_idx;
        if (d_extension_fill) d_extension_fill->setPatchDataIndex(d_dst_idx);
    }

    IntVector<NDIM> getRefineOpStencilWidth() const override
    {
        // The extension is not applied if the scheme fills no ghost values.
        return IntVector<NDIM>(
            coarse_fine_ghost_fill_stencil_width(d_widths, d_extension_fill ? d_extension : CoarseDataExtension()));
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
        // The schedule also uses this object for temporary coarser levels, whose patches are not in the hierarchy.
        // The refine operator sets their ghost values.
        if (!fine.inHierarchy())
        {
            return;
        }
        const int ln = fine.getPatchLevelNumber();
        if (!hasValues(ln))
        {
            return;
        }
        LevelFillData& L = d_levels[ln];
        auto it = L.patches.find(fine.getPatchNumber());
        if (it == L.patches.end())
        {
            return;
        }
#if !defined(NDEBUG)
        TBOX_ASSERT(&fine == L.level->getPatch(fine.getPatchNumber()).getPointer());
#endif
        // The data of the temporary coarse patch, which SAMRAI passes as const, are scratch data of the schedule.
        extendCoarseData(const_cast<Patch<NDIM>&>(coarse));
        computeTangential(it->second, coarse, fine_box, ratio);
    }

    // The input messages and local copies of a level. Every input value is taken before the refine schedule runs:
    // beginCommunication() packs the values of the remote sources, and the local copies are executed completely here
    // too (communicate() of a schedule with local transactions only sends nothing). Only the receives of the remote
    // values complete in finishInputs().
    void beginInputs(const int ln) override
    {
        if (hasInputs(ln))
        {
            d_levels[ln].local_input_schedule->communicate();
            d_levels[ln].input_schedule->beginCommunication();
        }
    }

    void finishInputs(const int ln) override
    {
        if (hasInputs(ln))
        {
            d_levels[ln].input_schedule->finalizeCommunication();
        }
    }

    void setInputsCurrent(const int ln, const bool current) override
    {
        if (hasValues(ln))
        {
            d_levels[ln].inputs_current = current;
        }
    }

    void resetLevels(const int finest_ln, const int coarsest_reset_ln, const int finest_reset_ln) override
    {
        if (d_widths.max_layers == 0)
        {
            return;
        }
        d_finest_ln = finest_ln;
        std::vector<LevelFillData> levels(d_finest_ln + 1);
        for (std::size_t ln = 0; ln < std::min(levels.size(), d_levels.size()); ++ln)
        {
            levels[ln] = std::move(d_levels[ln]);
        }
        d_levels = std::move(levels);
        // The input width is the same for all levels. If it changes, every level changes.
        const int input_gcw = computeInputGhostWidth();
        const bool all_levels = input_gcw != d_input_gcw;
        d_input_gcw = input_gcw;
        for (int ln = std::max(1, d_coarsest_ln + 1); ln <= d_finest_ln; ++ln)
        {
            const bool in_reset_range = ln >= coarsest_reset_ln && ln <= finest_reset_ln;
            if (all_levels || in_reset_range ||
                d_hierarchy->getPatchLevel(ln).getPointer() != d_levels[ln].level.getPointer())
            {
                setUpLevel(ln);
            }
        }
    }

    void zero(const int ln) override
    {
        if (!hasValues(ln))
        {
            return;
        }
        d_levels[ln].inputs_current = true;
        // The normal formula uses the coarse parts on the filled boxes of the tasks only.
        for (auto& entry : d_levels[ln].patches)
        {
            PatchTasks& pw = entry.second;
            for (const auto& task : pw.tasks)
            {
                const Box<NDIM> filled = filled_index_box(task.kernel_box, task.comp, task.d, task.s);
                array_of(*pw.tangential[get_location_index(task.d, task.s)], task.comp).fillAll(0.0, filled);
            }
            for (const auto& blocks : pw.input_blocks)
            {
                for (const auto& block : blocks)
                {
                    block->data.fillAll(0.0);
                }
            }
        }
    }

    void computeValues(const int ln) override
    {
        if (!hasValues(ln))
        {
            return;
        }
        LevelFillData& L = d_levels[ln];
        if (!L.inputs_current)
        {
            // Only the ghost values that need no inputs can be computed.
            computeLocalValues(ln);
            return;
        }
        const IntVector<NDIM>& ratio = L.level->getRatioToCoarserLevel();
        for (auto& entry : L.patches)
        {
            PatchTasks& pw = entry.second;
            Pointer<Patch<NDIM>> patch = L.level->getPatch(entry.first);
            for (const auto& task : pw.tasks)
            {
                computeNormal(pw, *patch, ratio, task, /*use_inputs*/ true);
            }

            // The value of a ghost cell (face) is the average of the values of its directions, summed in the order of
            // the directions.
            Pointer<typename Policy::Data> dst_data = patch->getPatchData(d_dst_idx);
            for (std::size_t ci = 0; ci < NUM_COMPS; ++ci)
            {
                ArrayData<NDIM, double>& result = array_of(*dst_data, comp_of(ci));
                for (const auto& average_box : pw.average_boxes[ci])
                {
                    int count = 0;
                    std::array<const ArrayData<NDIM, double>*, 2 * NDIM> values{};
                    for (int location_index = 0; location_index < 2 * NDIM; ++location_index)
                    {
                        if (average_box.directions[location_index])
                        {
                            values[count++] = pw.values[ci][location_index].get();
                        }
                    }
                    const double n = static_cast<double>(count);
                    for (BoxIterator<NDIM> bi(average_box.box); bi; bi++)
                    {
                        const hier::Index<NDIM>& i = bi();
                        for (int depth = 0; depth < d_depth; ++depth)
                        {
                            double sum = 0.0;
                            for (int k = 0; k < count; ++k)
                            {
                                sum += (*values[k])(i, depth);
                            }
                            result(i, depth) = sum / n;
                        }
                    }
                }
            }
        }
    }

    void computeLocalValues(const int ln) override
    {
        if (!hasValues(ln))
        {
            return;
        }
        LevelFillData& L = d_levels[ln];
        const IntVector<NDIM>& ratio = L.level->getRatioToCoarserLevel();
        for (auto& entry : L.patches)
        {
            PatchTasks& pw = entry.second;
            Pointer<Patch<NDIM>> patch = L.level->getPatch(entry.first);
            for (const auto& task : pw.tasks)
            {
                if (task.local)
                {
                    computeNormal(pw, *patch, ratio, task, /*use_inputs*/ false);
                }
            }
            Pointer<typename Policy::Data> dst_data = patch->getPatchData(d_dst_idx);
            for (std::size_t ci = 0; ci < NUM_COMPS; ++ci)
            {
                ArrayData<NDIM, double>& result = array_of(*dst_data, comp_of(ci));
                for (const auto& average_box : pw.average_boxes[ci])
                {
                    for (const auto& refresh : average_box.refresh)
                    {
                        for (typename BoxList<NDIM>::Iterator it(refresh.second); it; it++)
                        {
                            copy_on(result, *pw.values[ci][refresh.first], *it);
                        }
                    }
                }
            }
        }
    }

private:
    static constexpr std::size_t NUM_COMPS = Policy::IS_SIDE_DATA ? NDIM : 1;

    // The component of the index ci in the list of components: -1 for cell data, else the axis of the faces.
    static int comp_of(const std::size_t ci)
    {
        return Policy::IS_SIDE_DATA ? static_cast<int>(ci) : -1;
    }

    static ArrayData<NDIM, double>& array_of(typename Policy::Data& data, const int comp)
    {
        if constexpr (Policy::IS_SIDE_DATA)
        {
            return data.getArrayData(comp);
        }
        else
        {
            return data.getArrayData();
        }
    }

    // The values along the direction (d, s) on the cells (faces) of the box index_box of component comp, in the ghost
    // cells of a patch.
    struct Task
    {
        // The component: -1 for cell data, else the axis of the faces.
        int comp = -1;
        // The direction (d, s): the axis d and the sign s of the step toward the fine level.
        int d = 0;
        int s = 0;
        // Whether the fine layers that the task reads all lie in the data of the patch.
        bool local = false;
        // The cells (faces) of the column box that the kernels fill and the cells (faces) of it that get values.
        Box<NDIM> kernel_box;
        BoxList<NDIM> value_indices;
        // The cells (faces) that the kernels read in the fine layers next to the column box.
        Box<NDIM> stencil;
    };

    // The tasks and work data of a local patch.
    struct PatchTasks
    {
        std::vector<Task> tasks;
        // The coarse parts of each direction, indexed by the SAMRAI location index of the side of the fine patch, on
        // the kernel boxes of its tasks and the layers next to them.
        std::array<Pointer<typename Policy::Data>, 2 * NDIM> tangential;
        // The data that the normal kernels read and write, indexed by the location index.
        std::array<Pointer<typename Policy::Data>, 2 * NDIM> work, result;
        // The side-centered indicator that the kernels use, indexed by the location index.
        std::array<Pointer<SideData<NDIM, int>>, 2 * NDIM> indicator;
        // The values of each component and direction, indexed by the location index.
        std::vector<std::array<std::unique_ptr<ArrayData<NDIM, double>>, 2 * NDIM>> values;
        // The cells (faces) of each component that the values of the direction cover, and the directions of each box
        // whose cells (faces) have the same set of directions. The refresh boxes are the parts of the box with one
        // direction whose values computeLocalValues() computes, by location index of the direction.
        struct AverageBox
        {
            Box<NDIM> box;
            std::array<bool, 2 * NDIM> directions = {};
            std::vector<std::pair<int, BoxList<NDIM>>> refresh;
        };
        std::vector<std::vector<AverageBox>> average_boxes;
        // The cells (faces) of each component that come from other patches, in disjoint blocks with their values.
        struct InputBlock
        {
            InputBlock(const Box<NDIM>& box, const int depth) : box(box), data(box, depth)
            {
            }
            Box<NDIM> box;
            ArrayData<NDIM, double> data;
        };
        std::vector<std::vector<std::unique_ptr<InputBlock>>> input_blocks;
    };

    // The data of the fill on one level.
    struct LevelFillData
    {
        bool active = false;
        Pointer<PatchLevel<NDIM>> level;
        Pointer<BoxTree<NDIM>> box_tree;
        std::vector<IntVector<NDIM>> offsets;
        // For each component, the cells (faces) that are in the domain or have a periodic image in it.
        std::vector<BoxList<NDIM>> image_domain;
        // The local patches, by patch number.
        std::map<int, PatchTasks> patches;
        // The messages and copies that bring the fine values that lie on other patches into the input blocks.
        Pointer<SAMRAI::tbox::Schedule> input_schedule;
        // The transactions of the input schedule between patches of the same process. They run in beginInputs(), before
        // the refine schedule, so every input value is read before the refine schedule changes the data (the physical
        // boundary operators of the schedule write faces of the interior), whichever process owns its source patch.
        // They send no messages.
        Pointer<SAMRAI::tbox::Schedule> local_input_schedule;
        // Whether the input blocks hold the fine values that the last fill, zero() or prolong() set. If not, the ghost
        // values that need them keep the values of the refine operator.
        bool inputs_current = true;
    };

    bool hasInputs(const int ln) const
    {
        return d_widths.max_layers > 0 && ln >= 0 && ln < static_cast<int>(d_levels.size()) &&
               !d_levels[ln].input_schedule.isNull();
    }

    bool hasValues(const int ln) const
    {
        return d_widths.max_layers > 0 && ln >= 0 && ln < static_cast<int>(d_levels.size()) && d_levels[ln].active;
    }

    void setGhostWidth()
    {
        d_ghost_width = d_factory->getGhostCellWidth();
        // The fill pattern can restrict the width of the fill to less than the ghost width of the data.
        d_fill_ghost_width = fill_pattern_width(d_fill_pattern, d_ghost_width);
        d_work_gcw = std::max(d_widths.fine_layers_read,
                              std::min({ d_fill_ghost_width.max(), d_layers_needed, d_widths.max_layers }) + 1);
    }

    int computeInputGhostWidth() const
    {
        // The input data of a value extend to the fine layers that follow the ghost cell, at most the ratio and the
        // fill ghost width away from the ghost cell, and as many layers deep as the scheme reads.
        int input_fill_layers = 0;
        for (int ln = std::max(1, d_coarsest_ln + 1); ln <= d_finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            const IntVector<NDIM> ratio = level->getRatioToCoarserLevel();
            for (int d = 0; d < NDIM; ++d)
            {
                input_fill_layers =
                    std::max(input_fill_layers,
                             std::min({ d_fill_ghost_width(d), d_layers_needed, ratio(d), d_widths.max_layers }));
            }
        }
        return d_fill_ghost_width.max() + input_fill_layers + d_widths.fine_layers_read - 1;
    }

    void checkFillGhostWidth(const int ln) const
    {
        // The coarse-fine ghost fill sets at most ratio layers along each axis, so without a refine operator the deeper
        // coarse-fine ghost layers stay unset. Lagrangian structures never read those layers, because grid generation
        // keeps them away from coarse-fine interfaces, and a component whose consumers read fewer layers than the fill
        // width declares so (InterpolationTransactionComponent::d_coarse_fine_ghost_layers_needed). The check still
        // stops any fill whose consumers would read the unset layers.

        // The refine operator sets the layers that the fill leaves unset.
        if (d_has_refine_op)
        {
            return;
        }
        const IntVector<NDIM> ratio = d_levels[ln].level->getRatioToCoarserLevel();
        int axis = -1;
        for (int d = 0; d < NDIM && axis < 0; ++d)
        {
            if (std::min(d_fill_ghost_width(d), d_layers_needed) > ratio(d))
            {
                axis = d;
            }
        }
        if (axis < 0)
        {
            return;
        }
        Pointer<Variable<NDIM>> var;
        VariableDatabase<NDIM>::getDatabase()->mapIndexToVariable(d_dst_idx, var);
        TBOX_ERROR("CoarseFineGhostFill::checkFillGhostWidth():\n"
                   << "  the quadratic coarse-fine interpolation of variable " << var->getName() << " fills "
                   << std::min(d_fill_ghost_width(axis), d_layers_needed) << " ghost cell layers along axis " << axis
                   << ", but the refinement ratio of level " << ln << " is " << ratio(axis) << "\n"
                   << "  use a ghost width or a fill pattern width of at most the refinement ratio, or set a smaller "
                   << "coarse_fine_ghost_layers_needed\n");
    }

    void setUpLevel(const int ln)
    {
        LevelFillData& L = d_levels[ln];
        L = LevelFillData();
        L.level = d_hierarchy->getPatchLevel(ln);
        checkFillGhostWidth(ln);
        const IntVector<NDIM> ratio = L.level->getRatioToCoarserLevel();
        for (int d = 0; d < NDIM; ++d)
        {
            if (ratio(d) < 2)
            {
                TBOX_ERROR("CoarseFineGhostFill::setUpLevel():\n"
                           << "  the coarse-fine interpolation requires a refinement ratio of at least 2 but the ratio "
                              "of level "
                           << ln << " is " << ratio(d) << " along axis " << d << "\n");
            }
        }
        const BoxArray<NDIM>& level_boxes = L.level->getBoxes();
        for (int b = 0; b < level_boxes.getNumberOfBoxes(); ++b)
        {
            for (int d = 0; d < NDIM; ++d)
            {
                if (level_boxes[b].numberCells(d) < d_widths.fine_layers_read)
                {
                    TBOX_ERROR("CoarseFineGhostFill::setUpLevel():\n"
                               << "  patch box " << level_boxes[b] << " of level " << ln << " is "
                               << level_boxes[b].numberCells(d) << " cells wide along axis " << d
                               << ", but the coarse-fine interpolation requires at least " << d_widths.fine_layers_read
                               << "\n");
                }
            }
        }

        // A tree of the boxes of the level without periodic images; the periodic offsets shift the queries.
        L.box_tree = new BoxTree<NDIM>(level_boxes);
        L.offsets = periodic_image_offsets(d_hierarchy->getGridGeometry()->getPeriodicShift(L.level->getRatio()));
        const Box<NDIM> domain_box = L.level->getPhysicalDomain().getBoundingBox();
        for (std::size_t ci = 0; ci < NUM_COMPS; ++ci)
        {
            // The cells (faces) of the domain include the faces on a periodic boundary, which are in the domain and in
            // an image of it, and the boundary normal faces of the physical domain. In the coarse-fine ghost layers,
            // the physical boundary fill, which runs after this fill, also sets them and determines the Dirichlet
            // values.
            const BoxList<NDIM> domain_list(index_box(domain_box, comp_of(ci)));
            BoxList<NDIM> image_domain = domain_list;
            for (const auto& offset : L.offsets)
            {
                BoxList<NDIM> image = domain_list;
                image.shift(-offset);
                image.removeIntersections(image_domain);
                image_domain.unionBoxes(image);
            }
            L.image_domain.push_back(image_domain);
        }

        // The tasks of the local patches.
        for (PatchLevel<NDIM>::Iterator p(L.level); p; p++)
        {
            std::vector<BoxList<NDIM>> input_blocks;
            std::vector<Task> tasks = computeTasks(ln, p(), input_blocks);
            if (tasks.empty())
            {
                continue;
            }
            PatchTasks& pw = L.patches[p()];
            pw.tasks = std::move(tasks);
            pw.input_blocks.resize(NUM_COMPS);
            for (std::size_t ci = 0; ci < NUM_COMPS; ++ci)
            {
                const BoxList<NDIM> disjoint = disjoint_blocks(input_blocks[ci]);
                for (typename BoxList<NDIM>::Iterator it(disjoint); it; it++)
                {
                    pw.input_blocks[ci].push_back(std::make_unique<typename PatchTasks::InputBlock>(*it, d_depth));
                    pw.input_blocks[ci].back()->data.fillAll(std::numeric_limits<double>::quiet_NaN());
                }
            }

            // The cells (faces) of each component and direction that get values, and the average boxes: the boxes
            // whose cells (faces) have the same set of directions.
            pw.values.resize(NUM_COMPS);
            pw.average_boxes.resize(NUM_COMPS);
            std::vector<std::array<BoxList<NDIM>, 2 * NDIM>> regions(NUM_COMPS);
            std::vector<std::array<BoxList<NDIM>, 2 * NDIM>> local_regions(NUM_COMPS);
            for (const Task& task : pw.tasks)
            {
                const std::size_t ci = component_index(task.comp);
                const int location_index = get_location_index(task.d, task.s);
                regions[ci][location_index].unionBoxes(task.value_indices);
                if (task.local)
                {
                    local_regions[ci][location_index].unionBoxes(task.value_indices);
                }
            }
            for (std::size_t ci = 0; ci < NUM_COMPS; ++ci)
            {
                std::vector<typename PatchTasks::AverageBox> average_boxes;
                for (int location_index = 0; location_index < 2 * NDIM; ++location_index)
                {
                    const BoxList<NDIM>& region = regions[ci][location_index];
                    if (region.isEmpty())
                    {
                        continue;
                    }
                    pw.values[ci][location_index] =
                        std::make_unique<ArrayData<NDIM, double>>(region.getBoundingBox(), d_depth);
                    pw.values[ci][location_index]->fillAll(std::numeric_limits<double>::quiet_NaN());
                    std::array<bool, 2 * NDIM> only_direction = {};
                    only_direction[location_index] = true;
                    std::vector<typename PatchTasks::AverageBox> next;
                    BoxList<NDIM> fresh = region;
                    for (const auto& average_box : average_boxes)
                    {
                        BoxList<NDIM> inside(average_box.box);
                        inside.intersectBoxes(region);
                        BoxList<NDIM> outside(average_box.box);
                        outside.removeIntersections(region);
                        std::array<bool, 2 * NDIM> with_direction = average_box.directions;
                        with_direction[location_index] = true;
                        for (typename BoxList<NDIM>::Iterator it(inside); it; it++)
                        {
                            next.push_back({ *it, with_direction, {} });
                        }
                        for (typename BoxList<NDIM>::Iterator it(outside); it; it++)
                        {
                            next.push_back({ *it, average_box.directions, {} });
                        }
                        fresh.removeIntersections(average_box.box);
                    }
                    for (typename BoxList<NDIM>::Iterator it(fresh); it; it++)
                    {
                        next.push_back({ *it, only_direction, {} });
                    }
                    average_boxes = next;
                }

                // The later sweeps of the level smoothers recompute the values of the ghosts that have one direction,
                // when the fine layers of that direction lie on the patch. A ghost with several directions (at a
                // reentrant corner or edge of the fine level) keeps the value that it has after the first computation
                // of the smoothing call (the average of its directions), or, after a prolongation without inputs, the
                // value of the refine operator for the whole call. Its other directions use fine values of other
                // patches, which only a schedule brings, and an average with a stale part would depend on the patch
                // layout. The lag is confined to these ghosts, and it is the same for every layout.
                for (auto& average_box : average_boxes)
                {
                    const int num_directions = static_cast<int>(
                        std::count(average_box.directions.begin(), average_box.directions.end(), true));
                    if (num_directions != 1)
                    {
                        continue;
                    }
                    for (int location_index = 0; location_index < 2 * NDIM; ++location_index)
                    {
                        if (!average_box.directions[location_index]) continue;
                        BoxList<NDIM> refresh = local_regions[ci][location_index];
                        refresh.intersectBoxes(average_box.box);
                        if (!refresh.isEmpty())
                        {
                            average_box.refresh.emplace_back(location_index, refresh);
                        }
                    }
                }
                pw.average_boxes[ci] = average_boxes;
            }
        }
        L.active = !L.patches.empty();
        setUpWork(ln);
        // A rank with local patches builds the schedule even if no local patch has a task, because it can own source
        // patches whose values another rank waits for.
        L.input_schedule.setNull();
        L.local_input_schedule.setNull();
        if (PatchLevel<NDIM>::Iterator first_patch(L.level); first_patch)
        {
            buildInputSchedule(ln);
        }
    }

    std::vector<Task> computeTasks(const int ln, const int patch_number, std::vector<BoxList<NDIM>>& input_blocks) const
    {
        const LevelFillData& L = d_levels[ln];
        const Box<NDIM>& patch_box = L.level->getBoxes()[patch_number];
        const IntVector<NDIM> ratio = L.level->getRatioToCoarserLevel();
        const std::vector<BoxList<NDIM>> fill_region = fill_pattern_indices(d_factory, d_fill_pattern, patch_box, ln);
        input_blocks.assign(NUM_COMPS, BoxList<NDIM>());
        std::vector<Task> tasks;
        for (std::size_t ci = 0; ci < NUM_COMPS; ++ci)
        {
            const int comp = comp_of(ci);
            const Box<NDIM> region_box = fill_region[ci].getBoundingBox();
            for (int d = 0; d < NDIM; ++d)
            {
                const int max_fill_layers =
                    std::min({ d_fill_ghost_width(d), d_layers_needed, ratio(d), d_widths.max_layers });
                for (const int s : { +1, -1 })
                {
                    IntVector<NDIM> toward(0);
                    toward(d) = -s;

                    // The first layer of the fine level in front of the fill region, with the layers after it that the
                    // scheme reads: the cells (faces) c + k s e_d of the first layer with a cell (face) c of the fill
                    // region at the distance k, at most max_fill_layers.
                    Box<NDIM> window = region_box;
                    window.lower(d) -= max_fill_layers + d_widths.fine_layers_read;
                    window.upper(d) += max_fill_layers + d_widths.fine_layers_read;
                    const BoxList<NDIM> fine = fine_indices(L.box_tree, L.offsets, comp, window);
                    BoxList<NDIM> behind = fine;
                    behind.shift(-toward);
                    BoxList<NDIM> layer = fine;
                    layer.removeIntersections(behind);
                    // The cells of fine layers 1 to max_fill_layers in front of the fill region that the fill reads.
                    Box<NDIM> fine_read_box = region_box;
                    if (s > 0)
                    {
                        fine_read_box.lower(d) += 1;
                        fine_read_box.upper(d) += max_fill_layers;
                    }
                    else
                    {
                        fine_read_box.lower(d) -= max_fill_layers;
                        fine_read_box.upper(d) -= 1;
                    }
                    layer.intersectBoxes(fine_read_box);
                    if (layer.isEmpty())
                    {
                        continue;
                    }
                    // The cells (faces) of the first layer that the following fine layers read by the scheme also
                    // cover.
                    BoxList<NDIM> read_layer = layer;
                    for (int k = 1; k < d_widths.fine_layers_read; ++k)
                    {
                        BoxList<NDIM> ahead = fine;
                        IntVector<NDIM> shift(0);
                        shift(d) = -s * k;
                        ahead.shift(shift);
                        read_layer.intersectBoxes(ahead);
                    }
                    // The cells (faces) c at distances 1 to max_fill_layers in front of the first layer, each with no
                    // cell (face) of the fine level between it and the layer.
                    std::vector<BoxList<NDIM>> layer_boxes(1);
                    {
                        BoxList<NDIM> chain = read_layer;
                        for (int k = 1; k <= max_fill_layers; ++k)
                        {
                            chain.shift(toward);
                            remove_fine(chain, L.box_tree, L.offsets, comp);
                            chain.intersectBoxes(L.image_domain[ci]);
                            if (chain.isEmpty())
                            {
                                break;
                            }
                            layer_boxes.push_back(chain);
                        }
                    }
                    const int num_layers = static_cast<int>(layer_boxes.size()) - 1;

                    // The boxes of cells (faces) that the kernels fill: the columns exactly m layers deep, for each m.
                    for (int m = 1; m <= num_layers; ++m)
                    {
                        IntVector<NDIM> to_first(0), to_next(0);
                        to_first(d) = (m - 1) * s;
                        to_next(d) = m * s;
                        BoxList<NDIM> columns = layer_boxes[m];
                        columns.shift(to_first);
                        if (m < num_layers)
                        {
                            BoxList<NDIM> deeper = layer_boxes[m + 1];
                            deeper.shift(to_next);
                            columns.removeIntersections(deeper);
                        }
                        for (typename BoxList<NDIM>::Iterator it(columns); it; it++)
                        {
                            Box<NDIM> column_box = *it;
                            if (s > 0)
                            {
                                column_box.lower(d) -= (m - 1);
                            }
                            else
                            {
                                column_box.upper(d) += (m - 1);
                            }

                            // Cut the column box at the tangential bounds of the patch, so that the fine layers that a
                            // box reads either all lie in the data of the patch or none does along the tangential axes.
                            // Then whether a ghost value is computed from the data of the patch alone does not depend
                            // on where the column box ends.
                            std::vector<Box<NDIM>> column_boxes(1, column_box);
                            for (int t = 0; t < NDIM; ++t)
                            {
                                if (t == d) continue;
                                const int lower = patch_box.lower(t);
                                const int upper = patch_box.upper(t) + (comp == t ? 1 : 0);
                                std::vector<Box<NDIM>> cut;
                                for (const Box<NDIM>& box : column_boxes)
                                {
                                    Box<NDIM> below = box, middle = box, above = box;
                                    below.upper(t) = std::min(box.upper(t), lower - 1);
                                    middle.lower(t) = std::max(box.lower(t), lower);
                                    middle.upper(t) = std::min(box.upper(t), upper);
                                    above.lower(t) = std::max(box.lower(t), upper + 1);
                                    for (const Box<NDIM>* part : { &below, &middle, &above })
                                    {
                                        if (!part->empty()) cut.push_back(*part);
                                    }
                                }
                                column_boxes = cut;
                            }

                            for (const Box<NDIM>& box : column_boxes)
                            {
                                Task task;
                                task.comp = comp;
                                task.d = d;
                                task.s = s;
                                task.kernel_box = kernel_box(box, comp, d, s, patch_box);
                                for (int k = 1; k <= num_layers; ++k)
                                {
                                    BoxList<NDIM> fill_layer_box = layer_boxes[k];
                                    fill_layer_box.intersectBoxes(box);
                                    fill_layer_box.intersectBoxes(fill_region[ci]);
                                    for (typename BoxList<NDIM>::Iterator pit(fill_layer_box); pit; pit++)
                                    {
                                        task.value_indices.addItem(*pit);
                                    }
                                }
                                if (task.value_indices.isEmpty())
                                {
                                    continue;
                                }

                                // The kernels read the first layers of the fine level next to the column box.
                                Box<NDIM> first = task.kernel_box;
                                if (s > 0)
                                {
                                    first.lower(d) = first.upper(d);
                                }
                                else
                                {
                                    first.upper(d) = first.lower(d);
                                }
                                Box<NDIM> fine_layer = filled_index_box(first, comp, d, s);
                                fine_layer.shift(d, s);
                                task.stencil = fine_layer;
                                for (int k = 1; k < d_widths.fine_layers_read; ++k)
                                {
                                    fine_layer.shift(d, s);
                                    task.stencil += fine_layer;
                                }
                                TBOX_ASSERT(index_box(Box<NDIM>::grow(patch_box, IntVector<NDIM>(d_input_gcw)), comp)
                                                .contains(task.stencil));
                                task.local = index_box(patch_box, comp).contains(task.stencil);
                                input_blocks[ci].unionBoxes(other_patch_indices(
                                    L.box_tree, L.level->getBoxes(), L.offsets, patch_number, comp, task.stencil));
                                tasks.push_back(std::move(task));
                            }
                        }
                    }
                }
            }
        }
        return tasks;
    }

    // Build the schedule that brings the fine values of other patches that the ghost values of level ln use into the
    // input blocks. Its transactions read the data that the object is bound to when the schedule begins to
    // communicate.
    void buildInputSchedule(const int ln)
    {
        LevelFillData& L = d_levels[ln];
        L.input_schedule = new SAMRAI::tbox::Schedule();
        L.local_input_schedule = new SAMRAI::tbox::Schedule();
        const BoxArray<NDIM>& boxes = L.level->getBoxes();
        const ProcessorMapping& mapping = L.level->getProcessorMapping();
        const int my_rank = SAMRAI_MPI::getRank();

        // The local patches and the patches that can send input values to them or receive input values from them: the
        // patches within the input width and the extra layer of faces of input_boxes(). A patch is near another patch
        // exactly if the second is near the first, so the senders and the receivers of a transaction agree on it.
        std::set<int> patches;
        for (PatchLevel<NDIM>::Iterator p(L.level); p; p++)
        {
            patches.insert(p());
            for (const auto& offset : L.offsets)
            {
                Box<NDIM> query = Box<NDIM>::grow(boxes[p()], IntVector<NDIM>(d_input_gcw + 1));
                query.shift(offset);
                tbox::Array<int> near;
                L.box_tree->findOverlapIndices(near, query);
                for (int k = 0; k < near.size(); ++k)
                {
                    patches.insert(near[k]);
                }
            }
        }

        for (const int dst_patch : patches)
        {
            const bool dst_is_local = mapping.getProcessorAssignment(dst_patch) == my_rank;
            std::vector<BoxList<NDIM>> blocks;
            computeTasks(ln, dst_patch, blocks);
            for (std::size_t ci = 0; ci < NUM_COMPS; ++ci)
            {
                const int comp = Policy::IS_SIDE_DATA ? static_cast<int>(ci) : -1;
                const BoxList<NDIM> disjoint = disjoint_blocks(blocks[ci]);
                int block_number = 0;
                for (typename BoxList<NDIM>::Iterator bit(disjoint); bit; bit++, ++block_number)
                {
                    ArrayData<NDIM, double>* dst_data = nullptr;
                    if (dst_is_local)
                    {
                        typename PatchTasks::InputBlock& block =
                            *L.patches.at(dst_patch).input_blocks[ci][block_number];
                        TBOX_ASSERT(block.box == *bit);
                        dst_data = &block.data;
                    }
                    BoxList<NDIM> claimed;
                    for (const InputBox& input : input_boxes(L.box_tree, boxes, L.offsets, dst_patch, comp, *bit))
                    {
                        const int src_patch = input.src_patch;
                        BoxList<NDIM> fresh(input.box);
                        fresh.removeIntersections(claimed);
                        claimed.unionBoxes(fresh);
                        const int src_rank = mapping.getProcessorAssignment(src_patch);
                        const int dst_rank = mapping.getProcessorAssignment(dst_patch);
                        if (src_rank != my_rank && dst_rank != my_rank)
                        {
                            continue;
                        }
                        for (typename BoxList<NDIM>::Iterator fit(fresh); fit; fit++)
                        {
                            Pointer<PatchLevel<NDIM>> level = L.level;
                            auto src = [this, level, src_patch, ci]() -> ArrayData<NDIM, double>&
                            {
                                Pointer<typename Policy::Data> data =
                                    level->getPatch(src_patch)->getPatchData(d_src_idx);
                                return array_of(*data, comp_of(ci));
                            };
                            auto dst = [dst_data]() -> ArrayData<NDIM, double>& { return *dst_data; };
                            (src_rank == dst_rank ? L.local_input_schedule : L.input_schedule)
                                ->appendTransaction(new ArrayDataTransaction(
                                    src_rank, dst_rank, *fit, input.offset, d_depth, src, dst));
                        }
                    }
                }
            }
        }
    }

    void setUpWork(const int ln)
    {
        LevelFillData& L = d_levels[ln];
        for (auto& entry : L.patches)
        {
            PatchTasks& pw = entry.second;

            // The data of a direction cover the kernel boxes of its tasks and the fine layers of the patch next to
            // them.
            std::array<Box<NDIM>, 2 * NDIM> frames;
            for (const auto& task : pw.tasks)
            {
                const int location_index = get_location_index(task.d, task.s);
                Box<NDIM> frame = task.kernel_box;
                Box<NDIM> inside = task.kernel_box;
                inside.shift(task.d, d_widths.fine_layers_read * task.s);
                frame += inside;
                if (frames[location_index].empty())
                {
                    frames[location_index] = frame;
                }
                else
                {
                    frames[location_index] += frame;
                }
            }
            for (int location_index = 0; location_index < 2 * NDIM; ++location_index)
            {
                if (frames[location_index].empty())
                {
                    continue;
                }
                const IntVector<NDIM> gcw(d_work_gcw);
                pw.tangential[location_index] = new typename Policy::Data(frames[location_index], d_depth, gcw);
                pw.work[location_index] = new typename Policy::Data(frames[location_index], d_depth, gcw);
                pw.work[location_index]->fillAll(0.0);
                if constexpr (Policy::IS_SIDE_DATA)
                {
                    pw.result[location_index] = new typename Policy::Data(frames[location_index], d_depth, gcw);
                    pw.result[location_index]->fillAll(0.0);
                    pw.indicator[location_index] = new SideData<NDIM, int>(frames[location_index], 1, gcw);
                    pw.indicator[location_index]->fillAll(0);
                }
            }
        }
    }

    void computeTangential(PatchTasks& pw,
                           const Patch<NDIM>& coarse,
                           const Box<NDIM>& fine_box,
                           const IntVector<NDIM>& ratio)
    {
        Pointer<typename Policy::Data> cdata = coarse.getPatchData(d_dst_idx);
        for (const auto& task : pw.tasks)
        {
            // The coarse patch covers the cells of the fine box only.
            const Box<NDIM> kernel = task.kernel_box * fine_box;
            if (kernel.empty())
            {
                continue;
            }
            const int location_index = get_location_index(task.d, task.s);
            const CoarseFineBoundaryFillBox boundary_fill_box{ kernel, location_index, ratio };
            if constexpr (Policy::IS_SIDE_DATA)
            {
                d_scheme.coarsePart(
                    *cdata, *pw.tangential[location_index], *pw.indicator[location_index], boundary_fill_box);
            }
            else
            {
                d_scheme.coarsePart(*cdata, *pw.tangential[location_index], boundary_fill_box);
            }
        }
    }

    // Compute the values of the task from the coarse parts, the fine values of the patch, and, if use_inputs, the fine
    // values of other patches.
    void computeNormal(PatchTasks& pw,
                       Patch<NDIM>& patch,
                       const IntVector<NDIM>& ratio,
                       const Task& task,
                       const bool use_inputs) const
    {
        Pointer<typename Policy::Data> source = patch.getPatchData(d_src_idx);
        const int location_index = get_location_index(task.d, task.s);
        const std::size_t ci = component_index(task.comp);
        const Box<NDIM> filled = filled_index_box(task.kernel_box, task.comp, task.d, task.s);
        typename Policy::Data& W = *pw.work[location_index];

        // The coarse parts and the fine values that the formula uses, where the kernel uses them. The fine values of
        // the patch come from its source data, and those of other patches from the input blocks.
        ArrayData<NDIM, double>& W_array = array_of(W, task.comp);
        copy_on(W_array, array_of(*pw.tangential[location_index], task.comp), filled);
        copy_on(W_array, array_of(*source, task.comp), task.stencil);
        if (use_inputs)
        {
            for (const auto& block : pw.input_blocks[ci])
            {
                copy_on(W_array, block->data, block->box * task.stencil);
            }
        }
        const CoarseFineBoundaryFillBox boundary_fill_box{ task.kernel_box, location_index, ratio };
        if constexpr (Policy::IS_SIDE_DATA)
        {
            d_scheme.complete(W, W, *pw.result[location_index], *pw.indicator[location_index], boundary_fill_box);
        }
        else
        {
            d_scheme.complete(W, W, W, boundary_fill_box);
        }
        // The values go to the arrays of the direction.
        const ArrayData<NDIM, double>& computed =
            Policy::IS_SIDE_DATA ? array_of(*pw.result[location_index], task.comp) : W_array;
        for (typename BoxList<NDIM>::Iterator it(task.value_indices); it; it++)
        {
            copy_on(*pw.values[ci][location_index], computed, *it);
        }
    }

    // Extend the data of a temporary coarse patch beyond the physical boundaries that it touches before the coarse
    // parts of the patch are computed from them.
    void extendCoarseData(Patch<NDIM>& coarse)
    {
        if (!d_extension_fill || !coarse.getPatchGeometry()->getTouchesRegularBoundary())
        {
            return;
        }
        const IntVector<NDIM>& ghost_width = coarse.getPatchData(d_dst_idx)->getGhostCellWidth();
        if (d_extension.kind == CoarseDataExtension::Kind::QUADRATIC_EXTRAPOLATION)
        {
            d_extension_fill->setPhysicalBoundaryConditions(coarse, d_fill_time, ghost_width);
            return;
        }
        // The values on the Dirichlet faces of side-centered data come first: if the source of the fill differs from
        // the destination, the fill sets them only in the destination data. The call does nothing for cell-centered
        // data.
        if (d_extension.kind == CoarseDataExtension::Kind::QUADRATIC_ROBIN)
        {
            d_extension_fill->setDataAtDirichletBoundaries(coarse, d_fill_time);
        }
        d_extension_fill->setPhysicalBoundaryConditions(
            coarse, d_fill_time, IntVector<NDIM>::min(ghost_width, IntVector<NDIM>(d_extension.ghost_layers)));
    }

    Pointer<PatchHierarchy<NDIM>> d_hierarchy;
    int d_coarsest_ln, d_finest_ln;
    CoarseFineInterpolationScheme d_scheme;
    CoarseFineStencilWidths d_widths;
    int d_depth = 1;
    Pointer<VariableFillPattern<NDIM>> d_fill_pattern;
    bool d_has_refine_op;
    int d_layers_needed;
    Pointer<PatchDataFactory<NDIM>> d_factory;

    // The patch data indices that the calls in progress write and read: the data with the ghost values and the data
    // with the fine values.
    int d_dst_idx = invalid_index, d_src_idx = invalid_index;

    // The ghost width of the data, the width of the fill, the ghost width of the work data, and the width around a
    // patch within which the fine layers that its values use lie.
    IntVector<NDIM> d_ghost_width = IntVector<NDIM>(0);
    IntVector<NDIM> d_fill_ghost_width = IntVector<NDIM>(0);
    int d_work_gcw = 2;
    int d_input_gcw = 0;

    std::vector<LevelFillData> d_levels;

    // The extension of the coarse data, the fill that applies it, the patch data index that the fill is set to, and
    // the time of the fill or prolongation in progress.
    PhysicalBoundaryGhostFill* d_extension_fill = nullptr;
    CoarseDataExtension d_extension;
    int d_extension_data_idx = invalid_index;
    double d_fill_time = 0.0;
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

int
coarse_fine_ghost_fill_stencil_width(const CoarseFineStencilWidths& widths, const CoarseDataExtension& extension)
{
    int extension_width = 0;
    switch (extension.kind)
    {
    case CoarseDataExtension::Kind::NONE:
        break;
    case CoarseDataExtension::Kind::QUADRATIC_EXTRAPOLATION:
        extension_width = 2;
        break;
    case CoarseDataExtension::Kind::QUADRATIC_ROBIN:
    case CoarseDataExtension::Kind::LINEAR_EXTRAPOLATION:
        extension_width = extension.ghost_layers;
        break;
    }
    return std::max(widths.coarse_stencil_width, extension_width);
} // coarse_fine_ghost_fill_stencil_width

CoarseFineGhostFill::CoarseFineGhostFill(Pointer<PatchHierarchy<NDIM>> hierarchy,
                                         const int coarsest_ln,
                                         const int finest_ln,
                                         const std::vector<ComponentSettings>& components)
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
            comp.backend = std::make_unique<BackendImpl<CellPolicy>>(hierarchy,
                                                                     coarsest_ln,
                                                                     finest_ln,
                                                                     data_idx,
                                                                     settings.scheme,
                                                                     *cc_var,
                                                                     settings.fill_pattern,
                                                                     settings.has_refine_op,
                                                                     settings.coarse_fine_ghost_layers_needed);
        }
        else
        {
            comp.backend = std::make_unique<BackendImpl<SidePolicy>>(hierarchy,
                                                                     coarsest_ln,
                                                                     finest_ln,
                                                                     data_idx,
                                                                     settings.scheme,
                                                                     *sc_var,
                                                                     settings.fill_pattern,
                                                                     settings.has_refine_op,
                                                                     settings.coarse_fine_ghost_layers_needed);
        }
        setCoarseDataExtension(comp, settings.coarse_data_extension, settings.bc_coefs);
        d_components.push_back(std::move(comp));
    }
    return;
} // CoarseFineGhostFill

CoarseFineGhostFill::~CoarseFineGhostFill() = default;

void
CoarseFineGhostFill::setPhysicalBcCoefs(const unsigned int comp,
                                        const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs)
{
    TBOX_ASSERT(comp < d_components.size());
    if (d_components[comp].coarse_data_extension.kind == CoarseDataExtension::Kind::QUADRATIC_ROBIN)
    {
        d_components[comp].coarse_data_extension_fill->setPhysicalBcCoefs(bc_coefs);
    }
    return;
} // setPhysicalBcCoefs

void
CoarseFineGhostFill::setHomogeneousBc(const bool homogeneous_bc)
{
    for (Component& comp : d_components)
    {
        if (comp.coarse_data_extension_fill) comp.coarse_data_extension_fill->setHomogeneousBc(homogeneous_bc);
    }
    return;
} // setHomogeneousBc

void
CoarseFineGhostFill::fill(const std::vector<int>& data_idxs,
                          const int ln,
                          RefineSchedule<NDIM>& schedule,
                          const double time,
                          const std::vector<int>& input_data_idxs)
{
    TBOX_ASSERT(data_idxs.size() == d_components.size());
    TBOX_ASSERT(input_data_idxs.empty() || input_data_idxs.size() == d_components.size());
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        d_components[k].backend->bind(data_idxs[k], input_data_idxs.empty() ? data_idxs[k] : input_data_idxs[k]);
        d_components[k].backend->setFillTime(time);
    }
    // The input messages travel while the schedule runs.
    for (Component& comp : d_components)
    {
        comp.backend->beginInputs(ln);
    }
    schedule.fillData(time);
    for (Component& comp : d_components)
    {
        comp.backend->finishInputs(ln);
        comp.backend->setInputsCurrent(ln, true);
    }
    for (Component& comp : d_components)
    {
        comp.backend->computeValues(ln);
    }
    return;
} // fill

void
CoarseFineGhostFill::prolong(const std::vector<int>& data_idxs,
                             const int ln,
                             RefineSchedule<NDIM>& schedule,
                             const double time,
                             const bool with_inputs)
{
    TBOX_ASSERT(data_idxs.size() == d_components.size());
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        d_components[k].backend->bind(data_idxs[k], data_idxs[k]);
        d_components[k].backend->setFillTime(time);
    }
    schedule.fillData(time);
    for (Component& comp : d_components)
    {
        comp.backend->setInputsCurrent(ln, with_inputs);
    }
    if (with_inputs)
    {
        // The prolongation sets the fine values, so the inputs follow it.
        for (Component& comp : d_components)
        {
            comp.backend->beginInputs(ln);
        }
        for (Component& comp : d_components)
        {
            comp.backend->finishInputs(ln);
        }
    }
    return;
} // prolong

void
CoarseFineGhostFill::refill(const std::vector<int>& data_idxs,
                            const int ln,
                            RefineSchedule<NDIM>& schedule,
                            const double time)
{
    fill(data_idxs, ln, schedule, time);
    return;
} // refill

void
CoarseFineGhostFill::resetLevels(const int finest_ln, const int coarsest_reset_ln, const int finest_reset_ln)
{
    for (Component& comp : d_components)
    {
        comp.backend->resetLevels(finest_ln, coarsest_reset_ln, finest_reset_ln);
    }
    return;
} // resetLevels

void
CoarseFineGhostFill::zero(const std::vector<int>& data_idxs, const int ln)
{
    TBOX_ASSERT(data_idxs.size() == d_components.size());
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        d_components[k].backend->bind(data_idxs[k], data_idxs[k]);
        d_components[k].backend->zero(ln);
    }
    return;
} // zero

void
CoarseFineGhostFill::computeValues(const std::vector<int>& data_idxs, const int ln)
{
    TBOX_ASSERT(data_idxs.size() == d_components.size());
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        d_components[k].backend->bind(data_idxs[k], data_idxs[k]);
        d_components[k].backend->computeValues(ln);
    }
    return;
} // computeValues

void
CoarseFineGhostFill::computeLocalValues(const std::vector<int>& data_idxs, const int ln)
{
    TBOX_ASSERT(data_idxs.size() == d_components.size());
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        d_components[k].backend->bind(data_idxs[k], data_idxs[k]);
        d_components[k].backend->computeLocalValues(ln);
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
CoarseFineGhostFill::setCoarseDataExtension(Component& comp,
                                            const CoarseDataExtension& extension,
                                            const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs)
{
    comp.coarse_data_extension = extension;
    comp.coarse_data_extension_fill.reset();
    switch (extension.kind)
    {
    case CoarseDataExtension::Kind::NONE:
        break;
    case CoarseDataExtension::Kind::QUADRATIC_ROBIN:
        comp.coarse_data_extension_fill = std::make_unique<PhysicalBoundaryGhostFill>(
            "CoarseFineGhostFill", make_robin_physical_boundary_scheme("QUADRATIC"));
        comp.coarse_data_extension_fill->setPhysicalBcCoefs(bc_coefs);
        break;
    case CoarseDataExtension::Kind::LINEAR_EXTRAPOLATION:
        comp.coarse_data_extension_fill = std::make_unique<PhysicalBoundaryGhostFill>(
            "CoarseFineGhostFill", make_extrapolation_physical_boundary_scheme("LINEAR"));
        break;
    case CoarseDataExtension::Kind::QUADRATIC_EXTRAPOLATION:
        comp.coarse_data_extension_fill = std::make_unique<PhysicalBoundaryGhostFill>(
            "CoarseFineGhostFill", make_extrapolation_physical_boundary_scheme("QUADRATIC"));
        break;
    }
    comp.backend->setCoarseDataExtension(comp.coarse_data_extension_fill.get(), extension);
    return;
} // setCoarseDataExtension

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
