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

#include <ibtk/CartCellRobinPhysBdryOp.h>
#include <ibtk/CartExtrapPhysBdryOp.h>
#include <ibtk/CartSideRobinPhysBdryOp.h>
#include <ibtk/CellNoCornersFillPattern.h>
#include <ibtk/ExtendedRobinBcCoefStrategy.h>
#include <ibtk/RobinPhysBdryPatchStrategy.h>
#include <ibtk/SideNoCornersFillPattern.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/ArrayDataTransaction.h>
#include <ibtk/private/CoarseFineGhostFill.h>
#include <ibtk/private/CoarseFineInterpolationSchemeQuadraticCell.h>
#include <ibtk/private/CoarseFineInterpolationSchemeQuadraticSide.h>
#include <ibtk/private/PhysicalBoundaryScheme.h>
#include <ibtk/private/depends_on_target_patch_data.h>
#include <ibtk/private/periodic_image_offsets.h>

#include <tbox/Array.h>
#include <tbox/Pointer.h>
#include <tbox/SAMRAI_MPI.h>
#include <tbox/Schedule.h>
#include <tbox/Utilities.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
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
#include <optional>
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
// The cells (no face_axis) or the faces normal to face_axis that belong to a box of cells.
Box<NDIM>
index_box(const Box<NDIM>& cell_box, const std::optional<int> face_axis)
{
    Box<NDIM> box = cell_box;
    if (face_axis)
    {
        box.upper(*face_axis) += 1;
    }
    return box;
} // index_box

int
get_location_index(const int d, const int s)
{
    return 2 * d + (s > 0 ? 0 : 1);
} // get_location_index

// The fill box of the kernels for a coarse-fine value along (d, s) on the cells (faces normal to face_axis) phi, which
// a patch with the box patch_box computes. The faces that the kernels fill are all faces of the patch.
Box<NDIM>
kernel_box(const Box<NDIM>& phi,
           const std::optional<int> face_axis,
           const int d,
           const int s,
           const Box<NDIM>& patch_box)
{
    Box<NDIM> box = phi;
    if (!face_axis)
    {
        return box;
    }
    if (face_axis == d)
    {
        // The normal component sits on the face of the ghost cell that is away from the fine level.
        if (s < 0)
        {
            box.shift(d, -1);
        }
    }
    else if (phi.upper(*face_axis) > phi.lower(*face_axis))
    {
        // The tangential components fill one more face than the fill box has cells.
        box.upper(*face_axis) = phi.upper(*face_axis) - 1;
    }
    else
    {
        box.lower(*face_axis) = box.upper(*face_axis) =
            (phi.lower(*face_axis) <= patch_box.upper(*face_axis) ? phi.lower(*face_axis) : phi.lower(*face_axis) - 1);
    }
    return box;
} // kernel_box

// The cells (faces normal to face_axis) that the kernels fill on the fill box kernel.
Box<NDIM>
filled_index_box(const Box<NDIM>& kernel, const std::optional<int> face_axis, const int d, const int s)
{
    Box<NDIM> box = kernel;
    if (!face_axis)
    {
        return box;
    }
    if (face_axis == d)
    {
        if (s < 0)
        {
            box.shift(d, +1);
        }
    }
    else
    {
        box.upper(*face_axis) += 1;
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

// The cells (faces normal to face_axis) that the fine level covers, in the box window, including the periodic images of
// the level. A face is covered if the cell above it or the cell below it is.
BoxList<NDIM>
fine_indices(const Pointer<BoxTree<NDIM>>& tree,
             const std::vector<IntVector<NDIM>>& offsets,
             const std::optional<int> face_axis,
             const Box<NDIM>& window)
{
    BoxList<NDIM> list;
    for (const auto& offset : offsets)
    {
        Box<NDIM> query = window;
        if (face_axis)
        {
            query.lower(*face_axis) -= 1;
        }
        query.shift(-offset);
        BoxList<NDIM> overlap;
        tree->findOverlapBoxes(overlap, query);
        for (BoxList<NDIM>::Iterator it(overlap); it; it++)
        {
            Box<NDIM> box = index_box(*it, face_axis);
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

// Remove from the list the cells (faces normal to face_axis) that the fine level covers, including its periodic images.
void
remove_fine(BoxList<NDIM>& list,
            const Pointer<BoxTree<NDIM>>& tree,
            const std::vector<IntVector<NDIM>>& offsets,
            const std::optional<int> face_axis)
{
    for (const auto& offset : offsets)
    {
        for (int pass = 0; pass < (face_axis ? 2 : 1); ++pass)
        {
            // A face is covered if the cell above it or the cell below it is.
            IntVector<NDIM> shift = offset;
            if (pass == 1)
            {
                shift(*face_axis) += 1;
            }
            list.shift(-shift);
            BoxList<NDIM> remaining;
            for (BoxList<NDIM>::Iterator it(list); it; it++)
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
    for (BoxList<NDIM>::Iterator it(blocks); it; it++)
    {
        BoxList<NDIM> fresh(*it);
        fresh.removeIntersections(disjoint);
        disjoint.unionBoxes(fresh);
    }
    return disjoint;
} // disjoint_blocks

// The boxes into which the regions of the directions, given by location index, split, each with the directions whose
// regions contain it.
std::vector<std::pair<Box<NDIM>, std::array<bool, 2 * NDIM>>>
split_by_directions(const std::array<BoxList<NDIM>, 2 * NDIM>& regions)
{
    std::vector<std::pair<Box<NDIM>, std::array<bool, 2 * NDIM>>> boxes;
    for (int location_index = 0; location_index < 2 * NDIM; ++location_index)
    {
        const BoxList<NDIM>& region = regions[location_index];
        if (region.isEmpty()) continue;
        std::vector<std::pair<Box<NDIM>, std::array<bool, 2 * NDIM>>> next;
        BoxList<NDIM> fresh = region;
        for (const auto& [box, directions] : boxes)
        {
            BoxList<NDIM> inside(box);
            inside.intersectBoxes(region);
            BoxList<NDIM> outside(box);
            outside.removeIntersections(region);
            std::array<bool, 2 * NDIM> with_direction = directions;
            with_direction[location_index] = true;
            for (BoxList<NDIM>::Iterator it(inside); it; it++)
            {
                next.emplace_back(*it, with_direction);
            }
            for (BoxList<NDIM>::Iterator it(outside); it; it++)
            {
                next.emplace_back(*it, directions);
            }
            fresh.removeIntersections(box);
        }
        std::array<bool, 2 * NDIM> only_direction = {};
        only_direction[location_index] = true;
        for (BoxList<NDIM>::Iterator it(fresh); it; it++)
        {
            next.emplace_back(*it, only_direction);
        }
        boxes = std::move(next);
    }
    return boxes;
} // split_by_directions

// A box of the cells (faces) that another patch holds: the number of that patch and the box in the index space
// of the patch that uses it, with the periodic offset from the box of the other patch to that space.
struct InputBox
{
    int src_patch;
    Box<NDIM> box;
    IntVector<NDIM> offset;
};

// The cells (faces normal to face_axis) in the box window that belong to patches other than the patch dst_patch,
// including periodic images of the patches. A face on the boundary of two patches belongs to the patch with priority
// under the rule of IBSAMRAI2, which contains the touching cell with the larger index, so a patch contains the faces of
// its box that are not on its upper side. A face on the upper side of a patch that no patch contains belongs to that
// patch.
std::vector<InputBox>
input_boxes(const Pointer<BoxTree<NDIM>>& tree,
            const BoxArray<NDIM>& boxes,
            const std::vector<IntVector<NDIM>>& offsets,
            const int dst_patch,
            const std::optional<int> face_axis,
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
    if (face_axis)
    {
        for (const auto& offset : offsets)
        {
            Box<NDIM> query = window;
            query.shift(-offset);
            Box<NDIM> grown = query;
            grown.lower(*face_axis) -= 1;
            tbox::Array<int> near;
            tree->findOverlapIndices(near, grown);
            for (int k = 0; k < near.size(); ++k)
            {
                Box<NDIM> upper_faces = boxes[near[k]];
                upper_faces.lower(*face_axis) = upper_faces.upper(*face_axis) + 1;
                upper_faces.upper(*face_axis) += 1;
                Box<NDIM> overlap_box = upper_faces * query;
                if (overlap_box.empty() || (offset == IntVector<NDIM>(0) && near[k] == dst_patch))
                {
                    continue;
                }
                overlap_box.shift(offset);
                BoxList<NDIM> rest(overlap_box);
                rest.removeIntersections(contained);
                for (BoxList<NDIM>::Iterator rit(rest); rit; rit++)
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
                    const std::optional<int> face_axis,
                    const Box<NDIM>& window)
{
    BoxList<NDIM> list;
    for (const InputBox& input : input_boxes(tree, boxes, offsets, dst_patch, face_axis, window))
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
// The index of the array of face_axis in the list of arrays of the data.
int
array_index(const std::optional<int> face_axis)
{
    return face_axis.value_or(0);
} // array_index

// The coarse-fine interpolation scheme of the data centering.
std::unique_ptr<const CoarseFineInterpolationScheme>
make_coarse_fine_interpolation_scheme(const bool is_side_data)
{
    if (is_side_data) return std::make_unique<CoarseFineInterpolationSchemeQuadraticSide>();
    return std::make_unique<CoarseFineInterpolationSchemeQuadraticCell>();
} // make_coarse_fine_interpolation_scheme

// The operator that applies a QUADRATIC_ROBIN extension of the coarse data beyond physical boundaries to the data
// data_idx with the boundary conditions bc_coefs, or null for other extensions.
std::unique_ptr<RobinPhysBdryPatchStrategy>
make_robin_extension_op(const CoarseDataExtension& extension,
                        const bool is_side_data,
                        const int data_idx,
                        const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs)
{
    if (extension.kind != CoarseDataExtension::Kind::QUADRATIC_ROBIN) return nullptr;
    if (is_side_data)
    {
        return std::make_unique<CartSideRobinPhysBdryOp>(data_idx, bc_coefs, /*homogeneous_bc*/ false, "QUADRATIC");
    }
    return std::make_unique<CartCellRobinPhysBdryOp>(data_idx, bc_coefs, /*homogeneous_bc*/ false, "QUADRATIC");
} // make_robin_extension_op

} // namespace

/////////////////////////////// COMPONENT FILL ///////////////////////////////

// The fill of one component of CoarseFineGhostFill, and the extension of its coarse data beyond physical boundaries.
// The calls that read or write patch data use the data of the most recent setDataIndices(). CoarseFineGhostFill calls
// the functions in this order:
// - fill(): setDataIndices(), beginInputs(), the refine schedule (which calls extendCoarseData() and
//   postprocessRefine()), finishInputs(), setInputsCurrent(), computeValues();
// - prolong(): setDataIndices(), the refine schedule, setInputsCurrent();
// - zero(), computeValues() and computeLocalValues(): setDataIndices(), then the call.
class CoarseFineGhostFill::ComponentFill
{
public:
    // Set up the levels above coarsest_ln for the data of settings.data_idx.
    ComponentFill(Pointer<PatchHierarchy<NDIM>> hierarchy,
                  int coarsest_ln,
                  int finest_ln,
                  const ComponentSettings& settings,
                  bool is_side_data);

    // Set the data whose ghost values the following calls set (data_idx) and the data from which they read the fine
    // values, on the patch and on other patches (input_data_idx).
    void setDataIndices(int data_idx, int input_data_idx);

    // Set the boundary conditions of a QUADRATIC_ROBIN extension of the coarse data.
    void setPhysicalBcCoefs(const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs);

    // Set whether the extension of the coarse data uses homogeneous boundary conditions.
    void setHomogeneousBc(bool homogeneous_bc);

    // The width of the coarse values that the scheme and the extension of the coarse data read, which the refine
    // schedule sets on coarse patches.
    IntVector<NDIM> getRefineOpStencilWidth() const;

    // Extend the data of a temporary coarse patch beyond the physical boundaries that it touches, at fill_time. The
    // refine schedule calls this before the refine operator and postprocessRefine() read the data.
    void extendCoarseData(Patch<NDIM>& coarse, double fill_time);

    // Store the interpolated coarse values of a fine patch of the hierarchy. The refine schedule calls this.
    void postprocessRefine(Patch<NDIM>& fine,
                           const Patch<NDIM>& coarse,
                           const Box<NDIM>& fine_box,
                           const IntVector<NDIM>& ratio);

    // Take every input value of level ln before the refine schedule runs: start the input messages, and execute the
    // copies between patches of this process.
    void beginInputs(int ln);

    // Complete the input messages of level ln.
    void finishInputs(int ln);

    // Record whether the input values of level ln are those of the current fine data.
    void setInputsCurrent(int ln, bool current);

    // Set the finest level and set up the levels again, as CoarseFineGhostFill::resetLevels() describes.
    void resetLevels(int finest_ln, int coarsest_reset_ln, int finest_reset_ln);

    // Set the interpolated coarse values and the input values of level ln to zero.
    void zero(int ln);

    // Compute the ghost values of level ln. If the input values are not current, compute only the values that
    // computeLocalValues() computes.
    void computeValues(int ln);

    // Compute again the ghost values of level ln that have one direction and whose fine layers lie on the patch.
    void computeLocalValues(int ln);

private:
    // One kernel call: the direction (axis, sign), the box that the kernels fill, and the cells (faces) of it whose
    // values are used.
    struct KernelCall
    {
        // The axis of the faces, or none for cell data.
        std::optional<int> face_axis;
        // The direction: the axis and the sign of the step toward the fine level.
        int axis = 0;
        int sign = 0;
        // Whether the fine layers that the call reads all lie in the data of the patch.
        bool local = false;
        // The fill box of the kernels, and the cells (faces) of it whose values are used, by layer: element k - 1 holds
        // those in layer k.
        Box<NDIM> kernel_box;
        std::vector<BoxList<NDIM>> layer_value_indices;
        // The cells (faces) that the kernels read in the fine layers next to the kernel box.
        Box<NDIM> stencil;
    };

    // A box of ghost cells (faces) of an array whose values have the same set of directions.
    struct DirectionsBox
    {
        Box<NDIM> box;
        // The directions, by location index.
        std::array<bool, 2 * NDIM> directions = {};
        // If the box has one direction, the parts of it whose values computeLocalValues() computes, with the location
        // index of the direction.
        std::vector<std::pair<int, BoxList<NDIM>>> local_boxes;
    };

    // A box of the cells (faces) of an array whose fine values lie on other patches, and the input values on it.
    struct InputBlock
    {
        InputBlock(const Box<NDIM>& box, const int depth) : box(box), data(box, depth)
        {
        }
        Box<NDIM> box;
        ArrayData<NDIM, double> data;
    };

    // The kernel calls and work data of a local patch. The arrays are indexed by array number (the face axis for side
    // data, zero for cell data) and by the location index of the direction.
    struct PatchFillData
    {
        std::vector<KernelCall> calls;
        // The interpolated coarse values of each direction and array, on the kernel boxes of its calls and the layers
        // next to them.
        std::array<std::vector<std::unique_ptr<ArrayData<NDIM, double>>>, 2 * NDIM> interpolated_coarse_values;
        // The arrays in which the scheme computes the values.
        std::array<std::vector<std::unique_ptr<ArrayData<NDIM, double>>>, 2 * NDIM> work;
        // The ghost values of each array and direction.
        std::vector<std::array<std::unique_ptr<ArrayData<NDIM, double>>, 2 * NDIM>> values;
        // The ghost cells (faces) of each array, split into boxes with the same set of directions.
        std::vector<std::vector<DirectionsBox>> directions_boxes;
        // The input blocks of each array, disjoint.
        std::vector<std::vector<std::unique_ptr<InputBlock>>> input_blocks;
    };

    // The data of the fill on one level.
    struct LevelFillData
    {
        bool active = false;
        Pointer<PatchLevel<NDIM>> level;
        Pointer<BoxTree<NDIM>> box_tree;
        std::vector<IntVector<NDIM>> offsets;
        // For each array, the cells (faces) that are in the domain or have a periodic image in it.
        std::vector<BoxList<NDIM>> image_domain;
        // The local patches, by patch number.
        std::map<int, PatchFillData> patches;
        // The messages and copies that bring the fine values that lie on other patches into the input blocks.
        Pointer<SAMRAI::tbox::Schedule> input_schedule;
        // The transactions of the input schedule between patches of the same process. They run in beginInputs(), before
        // the refine schedule, so every input value is read before the refine schedule changes the data (the physical
        // boundary operators of the schedule write faces of the interior), whichever process owns its source patch.
        // They send no messages.
        Pointer<SAMRAI::tbox::Schedule> local_input_schedule;
        // Whether the input blocks hold the fine values that the last fill or zero() set. If not, as after a prolong(),
        // the ghost values that need them keep the values of the refine operator.
        bool inputs_current = true;
    };

    // The number of arrays of the data: one per axis for side-centered data, else one.
    std::size_t numArrays() const;

    // The face axis of the array array_number: none for cell data, else the axis of the faces.
    std::optional<int> getFaceAxis(std::size_t array_number) const;

    // The array of the cells (faces normal to face_axis) of patch data of the layout of the data.
    static ArrayData<NDIM, double>& getArray(PatchData<NDIM>& data, std::optional<int> face_axis);

    // Whether level ln has input schedules.
    bool hasInputSchedule(int ln) const;

    // Whether a local patch of level ln has ghost values to compute.
    bool isActive(int ln) const;

    // The number of layers that the scheme sets along an axis with the refinement ratio ratio.
    int getMaxSetLayers(int ratio) const;

    // Set the ghost width and the fill ghost width of the data and the ghost width of the work data.
    void setGhostWidths();

    // The width around a patch within which the fine layers that its ghost values read lie.
    int computeInputGhostWidth() const;

    // Check level ln and set up its kernel calls, ghost values, input blocks, work data and input schedules.
    void setUpLevel(int ln);

    // The kernel calls of the patch patch_number of level ln. Sets input_blocks to the cells (faces) of each array
    // that the calls read on other patches.
    std::vector<KernelCall>
    computeKernelCalls(int ln, int patch_number, std::vector<BoxList<NDIM>>& input_blocks) const;

    // Build the schedules that bring the fine values of other patches that the ghost values of level ln use into the
    // input blocks. Their transactions read the data of the most recent setDataIndices() when they run.
    void buildInputSchedules(int ln);

    // Allocate the interpolated coarse values and the work arrays of the local patches of level ln.
    void allocateWorkData(int ln);

    // Interpolate the coarse values of the kernel calls of a fine patch on the part of each kernel box in fine_box.
    void interpolateCoarseValues(PatchFillData& patch_data,
                                 const Patch<NDIM>& coarse,
                                 const Box<NDIM>& fine_box,
                                 const IntVector<NDIM>& ratio);

    // Compute the ghost values of the kernel call from the interpolated coarse values, the fine values of the patch,
    // and, if use_inputs, the input values.
    void computeKernelCallValues(PatchFillData& patch_data,
                                 Patch<NDIM>& patch,
                                 const IntVector<NDIM>& ratio,
                                 const KernelCall& call,
                                 bool use_inputs) const;

    Pointer<PatchHierarchy<NDIM>> d_hierarchy;
    int d_coarsest_ln, d_finest_ln;
    std::unique_ptr<const CoarseFineInterpolationScheme> d_scheme;
    // Whether the data are side-centered, with one array per axis, or cell-centered, with one array.
    bool d_is_side_data;
    int d_depth = 1;
    Pointer<VariableFillPattern<NDIM>> d_fill_pattern;
    bool d_has_refine_op;
    Pointer<PatchDataFactory<NDIM>> d_factory;

    // The patch data indices that the calls in progress use: the data whose ghost values they set and the data from
    // which they read the fine values.
    int d_data_idx = invalid_index, d_input_data_idx = invalid_index;

    // The ghost width of the data, the width of the fill, the ghost width of the work data, and the width around a
    // patch within which the fine layers that its values use lie.
    IntVector<NDIM> d_ghost_width = IntVector<NDIM>(0);
    IntVector<NDIM> d_fill_ghost_width = IntVector<NDIM>(0);
    int d_work_gcw = 2;
    int d_input_gcw = 0;

    std::vector<LevelFillData> d_levels;

    // The extension of the coarse data, its boundary conditions, and the operators that apply it, set to the
    // destination patch data index: at most one of them is non-null, and neither for no extension.
    CoarseDataExtension d_extension;
    std::vector<RobinBcCoefStrategy<NDIM>*> d_bc_coefs;
    bool d_homogeneous_bc = false;
    std::unique_ptr<RobinPhysBdryPatchStrategy> d_robin_extension_op;
    std::unique_ptr<CartExtrapPhysBdryOp> d_extrap_extension_op;
};

CoarseFineGhostFill::ComponentFill::ComponentFill(Pointer<PatchHierarchy<NDIM>> hierarchy,
                                                  const int coarsest_ln,
                                                  const int finest_ln,
                                                  const ComponentSettings& settings,
                                                  const bool is_side_data)
    : d_hierarchy(hierarchy),
      d_coarsest_ln(coarsest_ln),
      d_finest_ln(finest_ln),
      d_scheme(make_coarse_fine_interpolation_scheme(is_side_data)),
      d_is_side_data(is_side_data),
      d_fill_pattern(settings.fill_pattern),
      d_has_refine_op(settings.has_refine_op),
      d_extension(settings.coarse_data_extension),
      d_bc_coefs(settings.bc_coefs),
      d_robin_extension_op(
          make_robin_extension_op(settings.coarse_data_extension, is_side_data, settings.data_idx, settings.bc_coefs))
{
    const int data_idx = settings.data_idx;
    if (!detail::has_uniform_ghost_cell_width(data_idx))
    {
        TBOX_ERROR("CoarseFineGhostFill::CoarseFineGhostFill():\n"
                   << "   patch data does not have uniform ghost cell widths" << std::endl);
    }
    d_factory = VariableDatabase<NDIM>::getDatabase()->getPatchDescriptor()->getPatchDataFactory(data_idx);
    d_depth = d_is_side_data ? Pointer<SideDataFactory<NDIM, double>>(d_factory)->getDefaultDepth() :
                               Pointer<CellDataFactory<NDIM, double>>(d_factory)->getDefaultDepth();
    d_data_idx = d_input_data_idx = data_idx;
    if (d_extension.kind == CoarseDataExtension::Kind::LINEAR_EXTRAPOLATION)
    {
        d_extrap_extension_op = std::make_unique<CartExtrapPhysBdryOp>(data_idx, "LINEAR");
    }
    else if (d_extension.kind == CoarseDataExtension::Kind::QUADRATIC_EXTRAPOLATION)
    {
        d_extrap_extension_op = std::make_unique<CartExtrapPhysBdryOp>(data_idx, "QUADRATIC");
    }
    setGhostWidths();
    d_input_gcw = computeInputGhostWidth();
    d_levels = std::vector<LevelFillData>(d_finest_ln + 1);
    for (int ln = std::max(1, d_coarsest_ln + 1); ln <= d_finest_ln; ++ln)
    {
        setUpLevel(ln);
    }
} // ComponentFill

void
CoarseFineGhostFill::ComponentFill::setDataIndices(const int data_idx, const int input_data_idx)
{
#if !defined(NDEBUG)
    if (data_idx != d_data_idx || input_data_idx != d_input_data_idx)
    {
        TBOX_ASSERT(detail::has_uniform_ghost_cell_width(data_idx));
        Pointer<PatchDataFactory<NDIM>> factory =
            VariableDatabase<NDIM>::getDatabase()->getPatchDescriptor()->getPatchDataFactory(data_idx);
        TBOX_ASSERT(factory->getGhostCellWidth() >= d_fill_ghost_width);
    }
#endif
    if (data_idx != d_data_idx)
    {
        if (d_robin_extension_op) d_robin_extension_op->setPatchDataIndex(data_idx);
        if (d_extrap_extension_op) d_extrap_extension_op->setPatchDataIndex(data_idx);
    }
    d_data_idx = data_idx;
    d_input_data_idx = input_data_idx;
} // setDataIndices

void
CoarseFineGhostFill::ComponentFill::setPhysicalBcCoefs(const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs)
{
    if (d_extension.kind == CoarseDataExtension::Kind::QUADRATIC_ROBIN)
    {
        d_bc_coefs = bc_coefs;
        d_robin_extension_op->setPhysicalBcCoefs(bc_coefs);
    }
} // setPhysicalBcCoefs

void
CoarseFineGhostFill::ComponentFill::setHomogeneousBc(const bool homogeneous_bc)
{
    d_homogeneous_bc = homogeneous_bc;
    if (d_robin_extension_op) d_robin_extension_op->setHomogeneousBc(homogeneous_bc);
} // setHomogeneousBc

IntVector<NDIM>
CoarseFineGhostFill::ComponentFill::getRefineOpStencilWidth() const
{
    return IntVector<NDIM>(coarse_fine_ghost_fill_stencil_width(*d_scheme, d_extension));
} // getRefineOpStencilWidth

void
CoarseFineGhostFill::ComponentFill::postprocessRefine(Patch<NDIM>& fine,
                                                      const Patch<NDIM>& coarse,
                                                      const Box<NDIM>& fine_box,
                                                      const IntVector<NDIM>& ratio)
{
    // The schedule also uses this object for temporary coarser levels, whose patches are not in the hierarchy.
    // The refine operator sets their ghost values.
    if (!fine.inHierarchy())
    {
        return;
    }
    const int ln = fine.getPatchLevelNumber();
    if (!isActive(ln))
    {
        return;
    }
    LevelFillData& level_data = d_levels[ln];
    auto it = level_data.patches.find(fine.getPatchNumber());
    if (it == level_data.patches.end())
    {
        return;
    }
#if !defined(NDEBUG)
    TBOX_ASSERT(&fine == level_data.level->getPatch(fine.getPatchNumber()).getPointer());
#endif
    interpolateCoarseValues(it->second, coarse, fine_box, ratio);
} // postprocessRefine

void
CoarseFineGhostFill::ComponentFill::beginInputs(const int ln)
{
    // beginCommunication() packs the values of the remote sources. communicate() of a schedule with local
    // transactions only sends nothing, so the local copies complete here too.
    if (hasInputSchedule(ln))
    {
        d_levels[ln].local_input_schedule->communicate();
        d_levels[ln].input_schedule->beginCommunication();
    }
} // beginInputs

void
CoarseFineGhostFill::ComponentFill::finishInputs(const int ln)
{
    if (hasInputSchedule(ln))
    {
        d_levels[ln].input_schedule->finalizeCommunication();
    }
} // finishInputs

void
CoarseFineGhostFill::ComponentFill::setInputsCurrent(const int ln, const bool current)
{
    if (isActive(ln))
    {
        d_levels[ln].inputs_current = current;
    }
} // setInputsCurrent

void
CoarseFineGhostFill::ComponentFill::resetLevels(const int finest_ln,
                                                const int coarsest_reset_ln,
                                                const int finest_reset_ln)
{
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
} // resetLevels

void
CoarseFineGhostFill::ComponentFill::zero(const int ln)
{
    if (!isActive(ln))
    {
        return;
    }
    d_levels[ln].inputs_current = true;
    // The normal formula uses the interpolated coarse values on the filled boxes of the kernel calls only.
    for (auto& entry : d_levels[ln].patches)
    {
        PatchFillData& patch_data = entry.second;
        for (const auto& call : patch_data.calls)
        {
            const Box<NDIM> filled = filled_index_box(call.kernel_box, call.face_axis, call.axis, call.sign);
            patch_data
                .interpolated_coarse_values[get_location_index(call.axis, call.sign)][array_index(call.face_axis)]
                ->fillAll(0.0, filled);
        }
        for (const auto& blocks : patch_data.input_blocks)
        {
            for (const auto& block : blocks)
            {
                block->data.fillAll(0.0);
            }
        }
    }
} // zero

void
CoarseFineGhostFill::ComponentFill::computeValues(const int ln)
{
    if (!isActive(ln))
    {
        return;
    }
    LevelFillData& level_data = d_levels[ln];
    if (!level_data.inputs_current)
    {
        computeLocalValues(ln);
        return;
    }
    const IntVector<NDIM>& ratio = level_data.level->getRatioToCoarserLevel();
    for (auto& entry : level_data.patches)
    {
        PatchFillData& patch_data = entry.second;
        Pointer<Patch<NDIM>> patch = level_data.level->getPatch(entry.first);
        for (const auto& call : patch_data.calls)
        {
            computeKernelCallValues(patch_data, *patch, ratio, call, /*use_inputs*/ true);
        }

        // The value of a ghost cell (face) is the average of the values of its directions, summed in the order of
        // the directions.
        Pointer<PatchData<NDIM>> data = patch->getPatchData(d_data_idx);
        for (std::size_t array_number = 0; array_number < numArrays(); ++array_number)
        {
            ArrayData<NDIM, double>& result = getArray(*data, getFaceAxis(array_number));
            for (const auto& directions_box : patch_data.directions_boxes[array_number])
            {
                int count = 0;
                std::array<const ArrayData<NDIM, double>*, 2 * NDIM> values{};
                for (int location_index = 0; location_index < 2 * NDIM; ++location_index)
                {
                    if (directions_box.directions[location_index])
                    {
                        values[count++] = patch_data.values[array_number][location_index].get();
                    }
                }
                const double n = static_cast<double>(count);
                for (BoxIterator<NDIM> bi(directions_box.box); bi; bi++)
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
} // computeValues

void
CoarseFineGhostFill::ComponentFill::computeLocalValues(const int ln)
{
    if (!isActive(ln))
    {
        return;
    }
    LevelFillData& level_data = d_levels[ln];
    const IntVector<NDIM>& ratio = level_data.level->getRatioToCoarserLevel();
    for (auto& entry : level_data.patches)
    {
        PatchFillData& patch_data = entry.second;
        Pointer<Patch<NDIM>> patch = level_data.level->getPatch(entry.first);
        for (const auto& call : patch_data.calls)
        {
            if (call.local)
            {
                computeKernelCallValues(patch_data, *patch, ratio, call, /*use_inputs*/ false);
            }
        }
        Pointer<PatchData<NDIM>> data = patch->getPatchData(d_data_idx);
        for (std::size_t array_number = 0; array_number < numArrays(); ++array_number)
        {
            ArrayData<NDIM, double>& result = getArray(*data, getFaceAxis(array_number));
            for (const auto& directions_box : patch_data.directions_boxes[array_number])
            {
                for (const auto& [location_index, boxes] : directions_box.local_boxes)
                {
                    for (BoxList<NDIM>::Iterator it(boxes); it; it++)
                    {
                        copy_on(result, *patch_data.values[array_number][location_index], *it);
                    }
                }
            }
        }
    }
} // computeLocalValues

std::size_t
CoarseFineGhostFill::ComponentFill::numArrays() const
{
    return d_is_side_data ? NDIM : 1;
} // numArrays

std::optional<int>
CoarseFineGhostFill::ComponentFill::getFaceAxis(const std::size_t array_number) const
{
    return d_is_side_data ? std::optional<int>(static_cast<int>(array_number)) : std::nullopt;
} // getFaceAxis

ArrayData<NDIM, double>&
CoarseFineGhostFill::ComponentFill::getArray(PatchData<NDIM>& data, const std::optional<int> face_axis)
{
    if (face_axis)
    {
        return static_cast<SideData<NDIM, double>&>(data).getArrayData(*face_axis);
    }
    return static_cast<CellData<NDIM, double>&>(data).getArrayData();
} // getArray

bool
CoarseFineGhostFill::ComponentFill::hasInputSchedule(const int ln) const
{
    return ln >= 0 && ln < static_cast<int>(d_levels.size()) && !d_levels[ln].input_schedule.isNull();
} // hasInputSchedule

bool
CoarseFineGhostFill::ComponentFill::isActive(const int ln) const
{
    return ln >= 0 && ln < static_cast<int>(d_levels.size()) && d_levels[ln].active;
} // isActive

int
CoarseFineGhostFill::ComponentFill::getMaxSetLayers(const int ratio) const
{
    return std::min(ratio, d_scheme->getMaxGhostWidth());
} // getMaxSetLayers

void
CoarseFineGhostFill::ComponentFill::setGhostWidths()
{
    d_ghost_width = d_factory->getGhostCellWidth();
    // The fill pattern can restrict the width of the fill to less than the ghost width of the data.
    d_fill_ghost_width = fill_pattern_width(d_fill_pattern, d_ghost_width);
    d_work_gcw =
        std::max(d_scheme->getFineStencilWidth(), std::min(d_fill_ghost_width.max(), d_scheme->getMaxGhostWidth()) + 1);
} // setGhostWidths

int
CoarseFineGhostFill::ComponentFill::computeInputGhostWidth() const
{
    // The input data of a value extend to the fine layers that follow the ghost cell, at most the ratio and the
    // fill ghost width away from the ghost cell, and as many layers deep as the scheme reads.
    int input_fill_layers = 0;
    for (int ln = std::max(1, d_coarsest_ln + 1); ln <= d_finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        const IntVector<NDIM> ratio = level->getRatioToCoarserLevel();
        for (int axis = 0; axis < NDIM; ++axis)
        {
            input_fill_layers =
                std::max(input_fill_layers, std::min(d_fill_ghost_width(axis), getMaxSetLayers(ratio(axis))));
        }
    }
    return d_fill_ghost_width.max() + input_fill_layers + d_scheme->getFineStencilWidth() - 1;
} // computeInputGhostWidth

void
CoarseFineGhostFill::ComponentFill::setUpLevel(const int ln)
{
    LevelFillData& level_data = d_levels[ln];
    level_data = LevelFillData();
    level_data.level = d_hierarchy->getPatchLevel(ln);
    const IntVector<NDIM> ratio = level_data.level->getRatioToCoarserLevel();

    // The fill sets at most getMaxSetLayers() layers along each axis, so without a refine operator, which sets them,
    // the deeper coarse-fine ghost layers would stay unset.
    for (int axis = 0; axis < NDIM && !d_has_refine_op; ++axis)
    {
        const int layers = d_fill_ghost_width(axis);
        const int max_set_layers = getMaxSetLayers(ratio(axis));
        if (layers > max_set_layers)
        {
            Pointer<Variable<NDIM>> var;
            VariableDatabase<NDIM>::getDatabase()->mapIndexToVariable(d_data_idx, var);
            TBOX_ERROR("CoarseFineGhostFill::setUpLevel():\n"
                       << "  the coarse-fine ghost fill of variable " << var->getName() << " must set " << layers
                       << " ghost cell layers along axis " << axis
                       << ", but the quadratic coarse-fine interpolation sets at most " << max_set_layers
                       << " on level " << ln << ", the smaller of the refinement ratio " << ratio(axis)
                       << " and its maximum ghost width " << d_scheme->getMaxGhostWidth() << "\n"
                       << "  use a ghost width or a fill pattern width of at most " << max_set_layers << "\n");
        }
    }
    for (int axis = 0; axis < NDIM; ++axis)
    {
        if (ratio(axis) < 2)
        {
            TBOX_ERROR("CoarseFineGhostFill::setUpLevel():\n"
                       << "  the coarse-fine interpolation requires a refinement ratio of at least 2 but the ratio "
                          "of level "
                       << ln << " is " << ratio(axis) << " along axis " << axis << "\n");
        }
    }
    const BoxArray<NDIM>& level_boxes = level_data.level->getBoxes();
    for (int b = 0; b < level_boxes.getNumberOfBoxes(); ++b)
    {
        for (int axis = 0; axis < NDIM; ++axis)
        {
            if (level_boxes[b].numberCells(axis) < d_scheme->getFineStencilWidth())
            {
                TBOX_ERROR("CoarseFineGhostFill::setUpLevel():\n"
                           << "  patch box " << level_boxes[b] << " of level " << ln << " is "
                           << level_boxes[b].numberCells(axis) << " cells wide along axis " << axis
                           << ", but the coarse-fine interpolation requires at least "
                           << d_scheme->getFineStencilWidth() << "\n");
            }
        }
    }

    // A tree of the boxes of the level without periodic images; the periodic offsets shift the queries.
    level_data.box_tree = new BoxTree<NDIM>(level_boxes);
    level_data.offsets =
        periodic_image_offsets(d_hierarchy->getGridGeometry()->getPeriodicShift(level_data.level->getRatio()));
    const Box<NDIM> domain_box = level_data.level->getPhysicalDomain().getBoundingBox();
    for (std::size_t array_number = 0; array_number < numArrays(); ++array_number)
    {
        // The cells (faces) of the domain include the faces on a periodic boundary, which are in the domain and in
        // an image of it, and the boundary normal faces of the physical domain. In the coarse-fine ghost layers,
        // the physical boundary fill, which runs after this fill, also sets them and determines the Dirichlet
        // values.
        const BoxList<NDIM> domain_list(index_box(domain_box, getFaceAxis(array_number)));
        BoxList<NDIM> image_domain = domain_list;
        for (const auto& offset : level_data.offsets)
        {
            BoxList<NDIM> image = domain_list;
            image.shift(-offset);
            image.removeIntersections(image_domain);
            image_domain.unionBoxes(image);
        }
        level_data.image_domain.push_back(image_domain);
    }

    // The kernel calls of the local patches.
    for (PatchLevel<NDIM>::Iterator p(level_data.level); p; p++)
    {
        std::vector<BoxList<NDIM>> input_blocks;
        std::vector<KernelCall> calls = computeKernelCalls(ln, p(), input_blocks);
        if (calls.empty())
        {
            continue;
        }
        PatchFillData& patch_data = level_data.patches[p()];
        patch_data.calls = std::move(calls);
        patch_data.input_blocks.resize(numArrays());
        for (std::size_t array_number = 0; array_number < numArrays(); ++array_number)
        {
            const BoxList<NDIM> disjoint = disjoint_blocks(input_blocks[array_number]);
            for (BoxList<NDIM>::Iterator it(disjoint); it; it++)
            {
                patch_data.input_blocks[array_number].push_back(std::make_unique<InputBlock>(*it, d_depth));
                patch_data.input_blocks[array_number].back()->data.fillAll(std::numeric_limits<double>::quiet_NaN());
            }
        }

        // The cells (faces) of each array and direction that get values, and the boxes whose cells (faces) have the
        // same set of directions.
        patch_data.values.resize(numArrays());
        patch_data.directions_boxes.resize(numArrays());
        std::vector<std::array<BoxList<NDIM>, 2 * NDIM>> regions(numArrays());
        std::vector<std::array<BoxList<NDIM>, 2 * NDIM>> local_regions(numArrays());
        std::vector<std::array<std::vector<BoxList<NDIM>>, 2 * NDIM>> layer_regions(numArrays());
        for (const KernelCall& call : patch_data.calls)
        {
            const std::size_t array_number = array_index(call.face_axis);
            const int location_index = get_location_index(call.axis, call.sign);
            std::vector<BoxList<NDIM>>& layers = layer_regions[array_number][location_index];
            if (layers.size() < call.layer_value_indices.size()) layers.resize(call.layer_value_indices.size());
            for (std::size_t k = 0; k < call.layer_value_indices.size(); ++k)
            {
                layers[k].unionBoxes(call.layer_value_indices[k]);
                regions[array_number][location_index].unionBoxes(call.layer_value_indices[k]);
                if (call.local)
                {
                    local_regions[array_number][location_index].unionBoxes(call.layer_value_indices[k]);
                }
            }
        }
        for (std::size_t array_number = 0; array_number < numArrays(); ++array_number)
        {
            std::size_t num_layers = 0;
            for (int location_index = 0; location_index < 2 * NDIM; ++location_index)
            {
                const BoxList<NDIM>& region = regions[array_number][location_index];
                if (region.isEmpty())
                {
                    continue;
                }
                patch_data.values[array_number][location_index] =
                    std::make_unique<ArrayData<NDIM, double>>(region.getBoundingBox(), d_depth);
                patch_data.values[array_number][location_index]->fillAll(std::numeric_limits<double>::quiet_NaN());
                num_layers = std::max(num_layers, layer_regions[array_number][location_index].size());
            }

            // A ghost takes the directions in which it lies in the smallest layer, so that its value does not depend on
            // how many layers the fill sets, and averages the values of those directions. The layers are taken in
            // increasing order, and a ghost that a smaller layer sets is left out of the larger ones.
            std::vector<DirectionsBox> directions_boxes;
            BoxList<NDIM> set_by_smaller_layers;
            for (std::size_t k = 0; k < num_layers; ++k)
            {
                std::array<BoxList<NDIM>, 2 * NDIM> layer_region;
                for (int location_index = 0; location_index < 2 * NDIM; ++location_index)
                {
                    if (k < layer_regions[array_number][location_index].size())
                    {
                        layer_region[location_index] = layer_regions[array_number][location_index][k];
                        layer_region[location_index].removeIntersections(set_by_smaller_layers);
                    }
                }
                for (const auto& [box, directions] : split_by_directions(layer_region))
                {
                    directions_boxes.push_back({ box, directions, {} });
                }
                for (const BoxList<NDIM>& region : layer_region)
                {
                    set_by_smaller_layers.unionBoxes(region);
                }
            }

            // The later sweeps of the level smoothers recompute the values of the ghosts that have one direction,
            // when the fine layers of that direction lie on the patch. A ghost with several directions (at a
            // reentrant corner or edge of the fine level) keeps the value that it has after the first computation
            // of the smoothing call (the average of its directions), or, after a prolongation, the
            // value of the refine operator for the whole call. Its other directions use fine values of other
            // patches, which only a schedule brings, and an average with a stale part would depend on the patch
            // layout. The lag is confined to these ghosts, and it is the same for every layout.
            for (auto& directions_box : directions_boxes)
            {
                const int num_directions = static_cast<int>(
                    std::count(directions_box.directions.begin(), directions_box.directions.end(), true));
                if (num_directions != 1)
                {
                    continue;
                }
                for (int location_index = 0; location_index < 2 * NDIM; ++location_index)
                {
                    if (!directions_box.directions[location_index]) continue;
                    BoxList<NDIM> local_boxes = local_regions[array_number][location_index];
                    local_boxes.intersectBoxes(directions_box.box);
                    if (!local_boxes.isEmpty())
                    {
                        directions_box.local_boxes.emplace_back(location_index, local_boxes);
                    }
                }
            }
            patch_data.directions_boxes[array_number] = directions_boxes;
        }
    }
    level_data.active = !level_data.patches.empty();
    allocateWorkData(ln);
    // A rank with local patches builds the schedules even if no local patch has a kernel call, because it can own
    // source patches whose values another rank waits for.
    level_data.input_schedule.setNull();
    level_data.local_input_schedule.setNull();
    if (PatchLevel<NDIM>::Iterator first_patch(level_data.level); first_patch)
    {
        buildInputSchedules(ln);
    }
} // setUpLevel

std::vector<CoarseFineGhostFill::ComponentFill::KernelCall>
CoarseFineGhostFill::ComponentFill::computeKernelCalls(const int ln,
                                                       const int patch_number,
                                                       std::vector<BoxList<NDIM>>& input_blocks) const
{
    const LevelFillData& level_data = d_levels[ln];
    const Box<NDIM>& patch_box = level_data.level->getBoxes()[patch_number];
    const IntVector<NDIM> ratio = level_data.level->getRatioToCoarserLevel();
    const std::vector<BoxList<NDIM>> fill_region = fill_pattern_indices(d_factory, d_fill_pattern, patch_box, ln);
    input_blocks.assign(numArrays(), BoxList<NDIM>());
    std::vector<KernelCall> calls;
    for (std::size_t array_number = 0; array_number < numArrays(); ++array_number)
    {
        const std::optional<int> face_axis = getFaceAxis(array_number);
        const Box<NDIM> region_box = fill_region[array_number].getBoundingBox();
        for (int axis = 0; axis < NDIM; ++axis)
        {
            const int max_fill_layers = std::min(d_fill_ghost_width(axis), getMaxSetLayers(ratio(axis)));
            for (const int sign : { +1, -1 })
            {
                IntVector<NDIM> toward(0);
                toward(axis) = -sign;

                // The first layer of the fine level in front of the fill region, with the layers after it that the
                // scheme reads: the cells (faces) c + k sign e_axis of the first layer with a cell (face) c of the fill
                // region at the distance k, at most max_fill_layers.
                Box<NDIM> window = region_box;
                window.lower(axis) -= max_fill_layers + d_scheme->getFineStencilWidth();
                window.upper(axis) += max_fill_layers + d_scheme->getFineStencilWidth();
                const BoxList<NDIM> fine = fine_indices(level_data.box_tree, level_data.offsets, face_axis, window);
                BoxList<NDIM> behind = fine;
                behind.shift(-toward);
                BoxList<NDIM> layer = fine;
                layer.removeIntersections(behind);
                // The cells of fine layers 1 to max_fill_layers in front of the fill region that the fill reads.
                Box<NDIM> fine_read_box = region_box;
                if (sign > 0)
                {
                    fine_read_box.lower(axis) += 1;
                    fine_read_box.upper(axis) += max_fill_layers;
                }
                else
                {
                    fine_read_box.lower(axis) -= max_fill_layers;
                    fine_read_box.upper(axis) -= 1;
                }
                layer.intersectBoxes(fine_read_box);
                if (layer.isEmpty())
                {
                    continue;
                }
                // The cells (faces) of the first layer that the following fine layers read by the scheme also
                // cover.
                BoxList<NDIM> read_layer = layer;
                for (int k = 1; k < d_scheme->getFineStencilWidth(); ++k)
                {
                    BoxList<NDIM> ahead = fine;
                    IntVector<NDIM> shift(0);
                    shift(axis) = -sign * k;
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
                        remove_fine(chain, level_data.box_tree, level_data.offsets, face_axis);
                        chain.intersectBoxes(level_data.image_domain[array_number]);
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
                    to_first(axis) = (m - 1) * sign;
                    to_next(axis) = m * sign;
                    BoxList<NDIM> columns = layer_boxes[m];
                    columns.shift(to_first);
                    if (m < num_layers)
                    {
                        BoxList<NDIM> deeper = layer_boxes[m + 1];
                        deeper.shift(to_next);
                        columns.removeIntersections(deeper);
                    }
                    for (BoxList<NDIM>::Iterator it(columns); it; it++)
                    {
                        Box<NDIM> column_box = *it;
                        if (sign > 0)
                        {
                            column_box.lower(axis) -= (m - 1);
                        }
                        else
                        {
                            column_box.upper(axis) += (m - 1);
                        }

                        // Cut the column box at the tangential bounds of the patch, so that the fine layers that a
                        // box reads either all lie in the data of the patch or none does along the tangential axes.
                        // Then whether a ghost value is computed from the data of the patch alone does not depend
                        // on where the column box ends.
                        std::vector<Box<NDIM>> column_boxes(1, column_box);
                        for (int t = 0; t < NDIM; ++t)
                        {
                            if (t == axis) continue;
                            const int lower = patch_box.lower(t);
                            const int upper = patch_box.upper(t) + (face_axis == t ? 1 : 0);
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
                            KernelCall call;
                            call.face_axis = face_axis;
                            call.axis = axis;
                            call.sign = sign;
                            call.kernel_box = kernel_box(box, face_axis, axis, sign, patch_box);
                            for (int k = 1; k <= num_layers; ++k)
                            {
                                BoxList<NDIM> fill_layer_box = layer_boxes[k];
                                fill_layer_box.intersectBoxes(box);
                                fill_layer_box.intersectBoxes(fill_region[array_number]);
                                call.layer_value_indices.push_back(fill_layer_box);
                            }
                            if (std::all_of(call.layer_value_indices.begin(),
                                            call.layer_value_indices.end(),
                                            [](const BoxList<NDIM>& layer) { return layer.isEmpty(); }))
                            {
                                continue;
                            }

                            // The kernels read the first layers of the fine level next to the column box.
                            Box<NDIM> first = call.kernel_box;
                            if (sign > 0)
                            {
                                first.lower(axis) = first.upper(axis);
                            }
                            else
                            {
                                first.upper(axis) = first.lower(axis);
                            }
                            Box<NDIM> fine_layer = filled_index_box(first, face_axis, axis, sign);
                            fine_layer.shift(axis, sign);
                            call.stencil = fine_layer;
                            for (int k = 1; k < d_scheme->getFineStencilWidth(); ++k)
                            {
                                fine_layer.shift(axis, sign);
                                call.stencil += fine_layer;
                            }
                            TBOX_ASSERT(index_box(Box<NDIM>::grow(patch_box, IntVector<NDIM>(d_input_gcw)), face_axis)
                                            .contains(call.stencil));
                            call.local = index_box(patch_box, face_axis).contains(call.stencil);
                            input_blocks[array_number].unionBoxes(other_patch_indices(level_data.box_tree,
                                                                                      level_data.level->getBoxes(),
                                                                                      level_data.offsets,
                                                                                      patch_number,
                                                                                      face_axis,
                                                                                      call.stencil));
                            calls.push_back(std::move(call));
                        }
                    }
                }
            }
        }
    }
    return calls;
} // computeKernelCalls

void
CoarseFineGhostFill::ComponentFill::buildInputSchedules(const int ln)
{
    LevelFillData& level_data = d_levels[ln];
    level_data.input_schedule = new SAMRAI::tbox::Schedule();
    level_data.local_input_schedule = new SAMRAI::tbox::Schedule();
    const BoxArray<NDIM>& boxes = level_data.level->getBoxes();
    const ProcessorMapping& mapping = level_data.level->getProcessorMapping();
    const int my_rank = SAMRAI_MPI::getRank();

    // The local patches and the patches that can send input values to them or receive input values from them: the
    // patches within the input width and the extra layer of faces of input_boxes(). A patch is near another patch
    // exactly if the second is near the first, so the senders and the receivers of a transaction agree on it.
    std::set<int> patches;
    for (PatchLevel<NDIM>::Iterator p(level_data.level); p; p++)
    {
        patches.insert(p());
        for (const auto& offset : level_data.offsets)
        {
            Box<NDIM> query = Box<NDIM>::grow(boxes[p()], IntVector<NDIM>(d_input_gcw + 1));
            query.shift(offset);
            tbox::Array<int> near;
            level_data.box_tree->findOverlapIndices(near, query);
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
        computeKernelCalls(ln, dst_patch, blocks);
        for (std::size_t array_number = 0; array_number < numArrays(); ++array_number)
        {
            const std::optional<int> face_axis = getFaceAxis(array_number);
            const BoxList<NDIM> disjoint = disjoint_blocks(blocks[array_number]);
            int block_number = 0;
            for (BoxList<NDIM>::Iterator bit(disjoint); bit; bit++, ++block_number)
            {
                ArrayData<NDIM, double>* dst_data = nullptr;
                if (dst_is_local)
                {
                    InputBlock& block = *level_data.patches.at(dst_patch).input_blocks[array_number][block_number];
                    TBOX_ASSERT(block.box == *bit);
                    dst_data = &block.data;
                }
                BoxList<NDIM> claimed;
                for (const InputBox& input :
                     input_boxes(level_data.box_tree, boxes, level_data.offsets, dst_patch, face_axis, *bit))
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
                    for (BoxList<NDIM>::Iterator fit(fresh); fit; fit++)
                    {
                        Pointer<PatchLevel<NDIM>> level = level_data.level;
                        auto src = [this, level, src_patch, array_number]() -> ArrayData<NDIM, double>&
                        {
                            Pointer<PatchData<NDIM>> data = level->getPatch(src_patch)->getPatchData(d_input_data_idx);
                            return getArray(*data, getFaceAxis(array_number));
                        };
                        auto dst = [dst_data]() -> ArrayData<NDIM, double>& { return *dst_data; };
                        (src_rank == dst_rank ? level_data.local_input_schedule : level_data.input_schedule)
                            ->appendTransaction(
                                new ArrayDataTransaction(src_rank, dst_rank, *fit, input.offset, d_depth, src, dst));
                    }
                }
            }
        }
    }
} // buildInputSchedules

void
CoarseFineGhostFill::ComponentFill::allocateWorkData(const int ln)
{
    LevelFillData& level_data = d_levels[ln];
    for (auto& entry : level_data.patches)
    {
        PatchFillData& patch_data = entry.second;

        // The data of a direction cover the kernel boxes of its calls and the fine layers of the patch next to
        // them.
        std::array<Box<NDIM>, 2 * NDIM> frames;
        for (const auto& call : patch_data.calls)
        {
            const int location_index = get_location_index(call.axis, call.sign);
            Box<NDIM> frame = call.kernel_box;
            Box<NDIM> inside = call.kernel_box;
            inside.shift(call.axis, d_scheme->getFineStencilWidth() * call.sign);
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
            const Box<NDIM> ghost_box = Box<NDIM>::grow(frames[location_index], IntVector<NDIM>(d_work_gcw));
            for (std::size_t array_number = 0; array_number < numArrays(); ++array_number)
            {
                const Box<NDIM> array_box = index_box(ghost_box, getFaceAxis(array_number));
                patch_data.interpolated_coarse_values[location_index].push_back(
                    std::make_unique<ArrayData<NDIM, double>>(array_box, d_depth));
                patch_data.interpolated_coarse_values[location_index].back()->fillAll(
                    std::numeric_limits<double>::quiet_NaN());
                patch_data.work[location_index].push_back(
                    std::make_unique<ArrayData<NDIM, double>>(array_box, d_depth));
                patch_data.work[location_index].back()->fillAll(0.0);
            }
        }
    }
} // allocateWorkData

void
CoarseFineGhostFill::ComponentFill::interpolateCoarseValues(PatchFillData& patch_data,
                                                            const Patch<NDIM>& coarse,
                                                            const Box<NDIM>& fine_box,
                                                            const IntVector<NDIM>& ratio)
{
    Pointer<PatchData<NDIM>> coarse_data = coarse.getPatchData(d_data_idx);
    for (const auto& call : patch_data.calls)
    {
        // The coarse patch covers the cells of the fine box, which holds the ghost cells that the schedule fills. The
        // normal component of side-centered data sits on the face of its kernel cell that is away from the fine level,
        // so the kernel cell of an outermost ghost face with the fine level beyond it lies one cell outside the fine
        // box. The kernels read there the coarse faces of the coarse cells that cover the fine box.
        Box<NDIM> covered = fine_box;
        if (call.face_axis == call.axis)
        {
            if (call.sign > 0)
            {
                covered.upper(call.axis) += 1;
            }
            else
            {
                covered.lower(call.axis) -= 1;
            }
        }
        const Box<NDIM> kernel = call.kernel_box * covered;
        if (kernel.empty())
        {
            continue;
        }
        const int location_index = get_location_index(call.axis, call.sign);
        d_scheme->interpolateCoarseValues(
            *patch_data.interpolated_coarse_values[location_index][array_index(call.face_axis)],
            getArray(*coarse_data, call.face_axis),
            call.face_axis,
            BoundaryBox<NDIM>(kernel, 1, location_index),
            ratio);
    }
} // interpolateCoarseValues

void
CoarseFineGhostFill::ComponentFill::extendCoarseData(Patch<NDIM>& coarse, const double fill_time)
{
    if ((!d_robin_extension_op && !d_extrap_extension_op) || !coarse.getPatchGeometry()->getTouchesRegularBoundary())
    {
        return;
    }
    const IntVector<NDIM> ghost_layers = IntVector<NDIM>::min(coarse.getPatchData(d_data_idx)->getGhostCellWidth(),
                                                              IntVector<NDIM>(d_extension.ghost_layers));
    if (d_extrap_extension_op)
    {
        d_extrap_extension_op->setPhysicalBoundaryConditions(coarse, fill_time, ghost_layers);
        return;
    }
    // The coarse-fine scheme reads the values of the outermost tangential faces of one layer, which boundary data that
    // read the patch data two layers beyond the patch faces would compute from values outside the data.
    if (ghost_layers.min() < 2)
    {
        if (const std::optional<BoundaryBox<NDIM>> bdry_box =
                find_patch_data_dependent_boundary_box(d_bc_coefs, coarse, fill_time))
        {
            Pointer<Variable<NDIM>> var;
            VariableDatabase<NDIM>::getDatabase()->mapIndexToVariable(d_data_idx, var);
            TBOX_ERROR(
                "CoarseFineGhostFill::setPhysicalBoundaryConditions():\n"
                << "  the boundary data of variable " << var->getName() << " at location index "
                << bdry_box->getLocationIndex() << " read the patch data two layers beyond the patch faces,\n"
                << "  but the coarse data of the coarse-fine interpolation are extended by one layer, because the "
                << "smallest\n  ghost cell width of the data filled together is one\n"
                << "  register all data of the fill with two ghost cells, or give a preconditioner the boundary "
                << "conditions\n  of the intermediate velocity\n");
        }
    }
    // The values on the Dirichlet faces of side-centered data come first: if the source of the fill differs from the
    // destination, the fill sets them only in the destination data.
    if (d_is_side_data)
    {
        set_side_data_at_dirichlet_boundaries(coarse, d_data_idx, d_bc_coefs, d_homogeneous_bc, fill_time);
    }
    d_robin_extension_op->setPhysicalBoundaryConditions(coarse, fill_time, ghost_layers);
} // extendCoarseData

void
CoarseFineGhostFill::ComponentFill::computeKernelCallValues(PatchFillData& patch_data,
                                                            Patch<NDIM>& patch,
                                                            const IntVector<NDIM>& ratio,
                                                            const KernelCall& call,
                                                            const bool use_inputs) const
{
    Pointer<PatchData<NDIM>> input_data = patch.getPatchData(d_input_data_idx);
    const int location_index = get_location_index(call.axis, call.sign);
    const std::size_t array_number = array_index(call.face_axis);
    const Box<NDIM> filled = filled_index_box(call.kernel_box, call.face_axis, call.axis, call.sign);

    // The interpolated coarse values and the fine values that the formula uses, where the kernel uses them. The
    // fine values of the patch come from its input data, and those of other patches from the input blocks.
    ArrayData<NDIM, double>& work = *patch_data.work[location_index][array_number];
    copy_on(work, *patch_data.interpolated_coarse_values[location_index][array_number], filled);
    copy_on(work, getArray(*input_data, call.face_axis), call.stencil);
    if (use_inputs)
    {
        for (const auto& block : patch_data.input_blocks[array_number])
        {
            copy_on(work, block->data, block->box * call.stencil);
        }
    }
    d_scheme->computeGhostValues(work, call.face_axis, BoundaryBox<NDIM>(call.kernel_box, 1, location_index), ratio);
    // The values go to the arrays of the direction.
    for (const BoxList<NDIM>& layer : call.layer_value_indices)
    {
        for (BoxList<NDIM>::Iterator it(layer); it; it++)
        {
            copy_on(*patch_data.values[array_number][location_index], work, *it);
        }
    }
} // computeKernelCallValues

/////////////////////////////// PUBLIC ///////////////////////////////////////

int
coarse_fine_ghost_fill_stencil_width(const CoarseFineInterpolationScheme& scheme, const CoarseDataExtension& extension)
{
    int extension_width = 0;
    switch (extension.kind)
    {
    case CoarseDataExtension::Kind::NONE:
        break;
    case CoarseDataExtension::Kind::LINEAR_EXTRAPOLATION:
        extension_width = 1;
        break;
    case CoarseDataExtension::Kind::QUADRATIC_EXTRAPOLATION:
        extension_width = 2;
        break;
    case CoarseDataExtension::Kind::QUADRATIC_ROBIN:
        extension_width = extension.ghost_layers;
        break;
    }
    return std::max(scheme.getCoarseStencilWidth(), extension_width);
} // coarse_fine_ghost_fill_stencil_width

bool
allows_quadratic_coarse_data_extension(const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs)
{
    return std::none_of(bc_coefs.begin(),
                        bc_coefs.end(),
                        [](const RobinBcCoefStrategy<NDIM>* bc_coef)
                        {
                            const auto extended_bc_coef = dynamic_cast<const ExtendedRobinBcCoefStrategy*>(bc_coef);
                            return extended_bc_coef && !extended_bc_coef->allowsQuadraticCoarseDataExtension();
                        });
} // allows_quadratic_coarse_data_extension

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
        d_components.push_back(std::make_unique<ComponentFill>(
            hierarchy, coarsest_ln, finest_ln, settings, /*is_side_data*/ !sc_var.isNull()));
    }
    return;
} // CoarseFineGhostFill

CoarseFineGhostFill::~CoarseFineGhostFill() = default;

void
CoarseFineGhostFill::setPhysicalBcCoefs(const unsigned int comp,
                                        const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs)
{
    TBOX_ASSERT(comp < d_components.size());
    d_components[comp]->setPhysicalBcCoefs(bc_coefs);
    return;
} // setPhysicalBcCoefs

void
CoarseFineGhostFill::setHomogeneousBc(const bool homogeneous_bc)
{
    for (auto& component : d_components)
    {
        component->setHomogeneousBc(homogeneous_bc);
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
        d_components[k]->setDataIndices(data_idxs[k], input_data_idxs.empty() ? data_idxs[k] : input_data_idxs[k]);
    }
    // The input messages travel while the schedule runs.
    for (auto& component : d_components)
    {
        component->beginInputs(ln);
    }
    schedule.fillData(time);
    for (auto& component : d_components)
    {
        component->finishInputs(ln);
        component->setInputsCurrent(ln, true);
    }
    for (auto& component : d_components)
    {
        component->computeValues(ln);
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
        d_components[k]->setDataIndices(data_idxs[k], data_idxs[k]);
    }
    schedule.fillData(time);
    for (auto& component : d_components)
    {
        component->setInputsCurrent(ln, false);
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
    for (auto& component : d_components)
    {
        component->resetLevels(finest_ln, coarsest_reset_ln, finest_reset_ln);
    }
    return;
} // resetLevels

void
CoarseFineGhostFill::zero(const std::vector<int>& data_idxs, const int ln)
{
    TBOX_ASSERT(data_idxs.size() == d_components.size());
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        d_components[k]->setDataIndices(data_idxs[k], data_idxs[k]);
        d_components[k]->zero(ln);
    }
    return;
} // zero

void
CoarseFineGhostFill::computeValues(const std::vector<int>& data_idxs, const int ln)
{
    TBOX_ASSERT(data_idxs.size() == d_components.size());
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        d_components[k]->setDataIndices(data_idxs[k], data_idxs[k]);
        d_components[k]->computeValues(ln);
    }
    return;
} // computeValues

void
CoarseFineGhostFill::computeLocalValues(const std::vector<int>& data_idxs, const int ln)
{
    TBOX_ASSERT(data_idxs.size() == d_components.size());
    for (std::size_t k = 0; k < d_components.size(); ++k)
    {
        d_components[k]->setDataIndices(data_idxs[k], data_idxs[k]);
        d_components[k]->computeLocalValues(ln);
    }
    return;
} // computeLocalValues

void
CoarseFineGhostFill::setPhysicalBoundaryConditions(Patch<NDIM>& patch,
                                                   const double fill_time,
                                                   const IntVector<NDIM>& /*ghost_width_to_fill*/)
{
    // The schedule calls this for the temporary coarse patches, which are not in the hierarchy, before it refines their
    // data. The data of the hierarchy patches keep the values of the physical boundary fills.
    if (patch.inHierarchy()) return;
    for (auto& component : d_components)
    {
        component->extendCoarseData(patch, fill_time);
    }
    return;
} // setPhysicalBoundaryConditions

IntVector<NDIM>
CoarseFineGhostFill::getRefineOpStencilWidth() const
{
    IntVector<NDIM> stencil_width(0);
    for (const auto& component : d_components)
    {
        stencil_width = IntVector<NDIM>::max(stencil_width, component->getRefineOpStencilWidth());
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
    for (auto& component : d_components)
    {
        component->postprocessRefine(fine, coarse, fine_box, ratio);
    }
    return;
} // postprocessRefine

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
