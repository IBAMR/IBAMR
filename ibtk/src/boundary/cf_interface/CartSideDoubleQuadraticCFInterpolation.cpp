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

#include <ibtk/CartSideDoubleQuadraticCFInterpolation.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/Array.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <Box.h>
#include <CartesianPatchGeometry.h>
#include <CoarseFineBoundary.h>
#include <ComponentSelector.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <RefineAlgorithm.h>
#include <RefineOperator.h>
#include <RefineSchedule.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideVariable.h>
#include <Variable.h>
#include <VariableContext.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
static const int GHOST_WIDTH_TO_FILL = 1;

// The boundary fill box of a codimension-one coarse-fine boundary box, cut at the patch box along the axes other than
// the normal.
BoundaryBox<NDIM>
get_boundary_fill_box(const BoundaryBox<NDIM>& bdry_box,
                      const CartesianPatchGeometry<NDIM>& pgeom,
                      const Box<NDIM>& patch_box,
                      const IntVector<NDIM>& ghost_width_to_fill)
{
    Box<NDIM> box = pgeom.getBoundaryFillBox(bdry_box, patch_box, ghost_width_to_fill);
    const int normal_axis = bdry_box.getLocationIndex() / 2;
    for (int axis = 0; axis < NDIM; ++axis)
    {
        if (axis == normal_axis) continue;
        box.lower(axis) = std::max(box.lower(axis), patch_box.lower(axis));
        box.upper(axis) = std::min(box.upper(axis), patch_box.upper(axis));
    }
    return BoundaryBox<NDIM>(box, 1, bdry_box.getLocationIndex());
} // get_boundary_fill_box

// Copy the values of src on the box to dst where the indicator is not 1, that is, on the faces that no patch of the
// level contains.
void
copy_where_not_indicated(ArrayData<NDIM, double>& dst,
                         const ArrayData<NDIM, double>& src,
                         const ArrayData<NDIM, int>& indicator,
                         const Box<NDIM>& box)
{
    for (Box<NDIM>::Iterator b(box); b; b++)
    {
        const hier::Index<NDIM>& i = b();
        if (indicator(i, 0) == 1) continue;
        for (int depth = 0; depth < dst.getDepth(); ++depth)
        {
            dst(i, depth) = src(i, depth);
        }
    }
} // copy_where_not_indicated
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

CartSideDoubleQuadraticCFInterpolation::CartSideDoubleQuadraticCFInterpolation()
{
    // Setup scratch variables.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> context = var_db->getContext("CartSideDoubleQuadraticCFInterpolation::CONTEXT");
    if (var_db->checkVariableExists(d_sc_indicator_var->getName()))
    {
        d_sc_indicator_var = var_db->getVariable(d_sc_indicator_var->getName());
        d_sc_indicator_idx = var_db->mapVariableAndContextToIndex(d_sc_indicator_var, context);
    }
    else
    {
        d_sc_indicator_idx = var_db->registerVariableAndContext(d_sc_indicator_var, context, GHOST_WIDTH_TO_FILL);
    }
    return;
} // CartSideDoubleQuadraticCFInterpolation

CartSideDoubleQuadraticCFInterpolation::~CartSideDoubleQuadraticCFInterpolation()
{
    clearPatchHierarchy();
    return;
} // ~CartSideDoubleQuadraticCFInterpolation

void
CartSideDoubleQuadraticCFInterpolation::setPhysicalBoundaryConditions(Patch<NDIM>& /*patch*/,
                                                                      const double /*fill_time*/,
                                                                      const IntVector<NDIM>& /*ghost_width_to_fill*/)
{
    // intentionally blank
    return;
} // setPhysicalBoundaryConditions

IntVector<NDIM>
CartSideDoubleQuadraticCFInterpolation::getRefineOpStencilWidth() const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(d_refine_op->getStencilWidth().max() <= d_scheme.getCoarseStencilWidth());
#endif
    return IntVector<NDIM>(d_scheme.getCoarseStencilWidth());
} // getRefineOpStencilWidth

void
CartSideDoubleQuadraticCFInterpolation::preprocessRefine(Patch<NDIM>& /*fine*/,
                                                         const Patch<NDIM>& /*coarse*/,
                                                         const Box<NDIM>& /*fine_box*/,
                                                         const IntVector<NDIM>& /*ratio*/)
{
    // intentionally blank
    return;
} // preprocessRefine

void
CartSideDoubleQuadraticCFInterpolation::postprocessRefine(Patch<NDIM>& fine,
                                                          const Patch<NDIM>& coarse,
                                                          const Box<NDIM>& fine_box,
                                                          const IntVector<NDIM>& ratio)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(d_hierarchy);
#endif
    // Ensure that the fine patch is located on the expected destination level;
    // if not, we are not guaranteed to have appropriate coarse-fine interface
    // boundary box information.
    if (!fine.inHierarchy())
    {
        for (const auto& patch_data_index : d_patch_data_indices)
        {
            d_refine_op->refine(fine, coarse, patch_data_index, patch_data_index, fine_box, ratio);
        }
        return;
    }
#if !defined(NDEBUG)
    else
    {
        // Ensure the fine patch corresponds to the expected patch in the cached
        // patch hierarchy.
        const int patch_num = fine.getPatchNumber();
        const int fine_patch_level_num = fine.getPatchLevelNumber();
        Pointer<PatchLevel<NDIM>> fine_level = d_hierarchy->getPatchLevel(fine_patch_level_num);
        TBOX_ASSERT(&fine == fine_level->getPatch(patch_num).getPointer());
    }
#endif
    // Get the co-dimension 1 cf boundary boxes.
    const int patch_num = fine.getPatchNumber();
    const int fine_patch_level_num = fine.getPatchLevelNumber();
    const Array<BoundaryBox<NDIM>>& cf_bdry_codim1_boxes =
        d_cf_boundary[fine_patch_level_num].getBoundaries(patch_num, 1);
    if (cf_bdry_codim1_boxes.size() == 0) return;

    // Get the patch data.
    for (const auto& patch_data_index : d_patch_data_indices)
    {
        Pointer<SideData<NDIM, double>> fdata = fine.getPatchData(patch_data_index);
        Pointer<SideData<NDIM, double>> cdata = coarse.getPatchData(patch_data_index);
        Pointer<SideData<NDIM, int>> indicator_data = fine.getPatchData(d_sc_indicator_idx);
#if !defined(NDEBUG)
        TBOX_ASSERT(fdata);
        TBOX_ASSERT(cdata);
        TBOX_ASSERT(cdata->getDepth() == fdata->getDepth());
        TBOX_ASSERT(indicator_data);
        TBOX_ASSERT((indicator_data->getGhostCellWidth()).max() == GHOST_WIDTH_TO_FILL);
        TBOX_ASSERT((indicator_data->getGhostCellWidth()).min() == GHOST_WIDTH_TO_FILL);
#endif
        const IntVector<NDIM> ghost_width_to_fill = GHOST_WIDTH_TO_FILL;
        Pointer<CartesianPatchGeometry<NDIM>> pgeom_fine = fine.getPatchGeometry();
        const Box<NDIM>& patch_box_fine = fine.getBox();
        for (int k = 0; k < cf_bdry_codim1_boxes.size(); ++k)
        {
            const BoundaryBox<NDIM> boundary_fill_box =
                get_boundary_fill_box(cf_bdry_codim1_boxes[k], *pgeom_fine, patch_box_fine, ghost_width_to_fill);
            if (boundary_fill_box.getBox().empty()) continue;
            for (int axis = 0; axis < NDIM; ++axis)
            {
                // The scheme sets the faces of the cells of the boundary fill box, which may include faces of other
                // patches of the level. The values are computed in a copy and kept only on the other faces.
                ArrayData<NDIM, double>& fine_array = fdata->getArrayData(axis);
                const Box<NDIM> face_box = SideGeometry<NDIM>::toSideBox(boundary_fill_box.getBox(), axis);
                ArrayData<NDIM, double> work(face_box, fdata->getDepth());
                work.copy(fine_array, face_box);
                d_scheme.interpolateCoarseValues(work, cdata->getArrayData(axis), axis, boundary_fill_box, ratio);
                copy_where_not_indicated(fine_array, work, indicator_data->getArrayData(axis), face_box);
            }
        }
    }
    return;
} // postprocessRefine

void
CartSideDoubleQuadraticCFInterpolation::setConsistentInterpolationScheme(const bool consistent_type_2_bdry)
{
    d_consistent_type_2_bdry = consistent_type_2_bdry;
    return;
} // setConsistentInterpolationScheme

void
CartSideDoubleQuadraticCFInterpolation::setPatchDataIndex(const int patch_data_index)
{
    std::set<int> patch_data_indices;
    patch_data_indices.insert(patch_data_index);
    setPatchDataIndices(patch_data_indices);
    return;
} // setPatchDataIndex

void
CartSideDoubleQuadraticCFInterpolation::setPatchDataIndices(const std::set<int>& patch_data_indices)
{
    for (const int patch_data_index : patch_data_indices)
    {
        if (!detail::has_uniform_ghost_cell_width(patch_data_index))
        {
            TBOX_ERROR("CartSideDoubleQuadraticCFInterpolation::setPatchDataIndices():\n"
                       << "   patch data does not have uniform ghost cell widths" << std::endl);
        }
    }
    d_patch_data_indices.clear();
    d_patch_data_indices = patch_data_indices;
    return;
} // setPatchDataIndices

void
CartSideDoubleQuadraticCFInterpolation::setPatchDataIndices(const ComponentSelector& patch_data_indices)
{
    std::set<int> patch_data_index_set;
    for (int l = 0; l < patch_data_indices.getSize(); ++l)
    {
        if (patch_data_indices.isSet(l))
        {
            const int patch_data_index = l;
            patch_data_index_set.insert(patch_data_index);
        }
    }
    setPatchDataIndices(patch_data_index_set);
    return;
} // setPatchDataIndices

void
CartSideDoubleQuadraticCFInterpolation::setPatchHierarchy(Pointer<PatchHierarchy<NDIM>> hierarchy)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(hierarchy);
#endif
    if (d_hierarchy) clearPatchHierarchy();
    d_hierarchy = hierarchy;
    const int finest_level_number = d_hierarchy->getFinestLevelNumber();

    d_cf_boundary.resize(finest_level_number + 1);
    const IntVector<NDIM>& max_ghost_width = GHOST_WIDTH_TO_FILL;
    for (int ln = 0; ln <= finest_level_number; ++ln)
    {
        d_cf_boundary[ln] = CoarseFineBoundary<NDIM>(*d_hierarchy, ln, max_ghost_width);
    }

    Pointer<RefineAlgorithm<NDIM>> refine_alg = new RefineAlgorithm<NDIM>();
    Pointer<RefineOperator<NDIM>> refine_op = nullptr;
    refine_alg->registerRefine(d_sc_indicator_idx, // destination
                               d_sc_indicator_idx, // source
                               d_sc_indicator_idx, // temporary work space
                               refine_op);
    for (int ln = 0; ln <= finest_level_number; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        if (!level->checkAllocated(d_sc_indicator_idx))
        {
            level->allocatePatchData(d_sc_indicator_idx, 0.0);
        }
        else
        {
            level->setTime(0.0, d_sc_indicator_idx);
        }
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<SideData<NDIM, int>> sc_indicator_data = patch->getPatchData(d_sc_indicator_idx);
            sc_indicator_data->fillAll(0, sc_indicator_data->getGhostBox());
            sc_indicator_data->fillAll(1, sc_indicator_data->getBox());
        }
        refine_alg->createSchedule(d_hierarchy->getPatchLevel(ln))->fillData(0.0);
    }
    return;
} // setPatchHierarchy

void
CartSideDoubleQuadraticCFInterpolation::clearPatchHierarchy()
{
    d_hierarchy.setNull();
    d_cf_boundary.clear();
    return;
} // clearPatchHierarchy

void
CartSideDoubleQuadraticCFInterpolation::computeNormalExtension(Patch<NDIM>& patch,
                                                               const IntVector<NDIM>& ratio,
                                                               const IntVector<NDIM>& /*ghost_width_to_fill*/)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(d_hierarchy);
#endif
    // Ensure that the fine patch is located on the expected destination level;
    // if not, we are not guaranteed to have appropriate coarse-fine interface
    // boundary box information.
    if (!patch.inHierarchy())
    {
        return;
    }
#if !defined(NDEBUG)
    else
    {
        const int patch_num = patch.getPatchNumber();
        const int patch_level_num = patch.getPatchLevelNumber();
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(patch_level_num);
        TBOX_ASSERT(&patch == level->getPatch(patch_num).getPointer());
    }
#endif
    // Get the co-dimension 1 cf boundary boxes.
    const int patch_num = patch.getPatchNumber();
    const int patch_level_num = patch.getPatchLevelNumber();
    const Array<BoundaryBox<NDIM>>& cf_bdry_codim1_boxes = d_cf_boundary[patch_level_num].getBoundaries(patch_num, 1);
    const int n_cf_bdry_codim1_boxes = cf_bdry_codim1_boxes.size();

    // Check to see if there are any co-dimension 1 coarse-fine boundary boxes
    // associated with the patch; if not, there is nothing to do.
    if (n_cf_bdry_codim1_boxes == 0) return;

    // Get the patch data.
    for (const auto& patch_data_index : d_patch_data_indices)
    {
        Pointer<SideData<NDIM, double>> data = patch.getPatchData(patch_data_index);
        Pointer<SideData<NDIM, int>> indicator_data = patch.getPatchData(d_sc_indicator_idx);
#if !defined(NDEBUG)
        TBOX_ASSERT(data);
        TBOX_ASSERT(indicator_data);
        TBOX_ASSERT((indicator_data->getGhostCellWidth()).max() == GHOST_WIDTH_TO_FILL);
        TBOX_ASSERT((indicator_data->getGhostCellWidth()).min() == GHOST_WIDTH_TO_FILL);
#endif
        const IntVector<NDIM> ghost_width_to_fill = GHOST_WIDTH_TO_FILL;
        Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
        const Box<NDIM>& patch_box = patch.getBox();
        for (int axis = 0; axis < NDIM; ++axis)
        {
            // The values of each boundary fill box are computed from the values before any of them was set.
            ArrayData<NDIM, double>& array = data->getArrayData(axis);
            ArrayData<NDIM, double> array_copy(array.getBox(), array.getDepth());
            array_copy.copy(array, array.getBox());
            for (int k = 0; k < n_cf_bdry_codim1_boxes; ++k)
            {
                const BoundaryBox<NDIM> boundary_fill_box =
                    get_boundary_fill_box(cf_bdry_codim1_boxes[k], *pgeom, patch_box, ghost_width_to_fill);
                if (boundary_fill_box.getBox().empty()) continue;

                // The scheme reads the fine values next to the boundary fill box. It sets the values in a copy, which
                // are kept only on the faces that no patch of the level contains.
                const int location_index = boundary_fill_box.getLocationIndex();
                const int normal_axis = location_index / 2;
                Box<NDIM> stencil_box = boundary_fill_box.getBox();
                if (location_index % 2 == 0)
                {
                    stencil_box.upper(normal_axis) += d_scheme.getFineStencilWidth();
                }
                else
                {
                    stencil_box.lower(normal_axis) -= d_scheme.getFineStencilWidth();
                }
                ArrayData<NDIM, double> work(SideGeometry<NDIM>::toSideBox(stencil_box, axis), array.getDepth());
                work.copy(array_copy, work.getBox());
                d_scheme.computeGhostValues(work, axis, boundary_fill_box, ratio);
                copy_where_not_indicated(array,
                                         work,
                                         indicator_data->getArrayData(axis),
                                         SideGeometry<NDIM>::toSideBox(boundary_fill_box.getBox(), axis));
            }
        }
    }
    return;
} // computeNormalExtension

/////////////////////////////// PROTECTED ////////////////////////////////////

/////////////////////////////// PRIVATE //////////////////////////////////////

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
