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

#include <ibtk/CartCellDoubleQuadraticCFInterpolation.h>
#include <ibtk/CartSideDoubleQuadraticCFInterpolation.h>
#include <ibtk/CoarseFineBoundaryRefinePatchStrategy.h>
#include <ibtk/private/CoarseFineGhostFill.h>

#include <tbox/Array.h>
#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <Box.h>
#include <BoxList.h>
#include <CellData.h>
#include <CellVariable.h>
#include <CoarseFineBoundary.h>
#include <IntVector.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <ProcessorMapping.h>
#include <RefineSchedule.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideVariable.h>
#include <Variable.h>
#include <VariableDatabase.h>

#include <memory>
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
ArrayData<NDIM, double>&
get_array_data(Patch<NDIM>& patch, const int data_idx, const unsigned int axis, const bool is_side_data)
{
    if (is_side_data)
    {
        Pointer<SideData<NDIM, double>> data = patch.getPatchData(data_idx);
        return data->getArrayData(axis);
    }
    Pointer<CellData<NDIM, double>> data = patch.getPatchData(data_idx);
    return data->getArrayData();
}
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

CoarseFineGhostFill::CoarseFineGhostFill(Pointer<PatchHierarchy<NDIM>> hierarchy,
                                         const int coarsest_ln,
                                         const int finest_ln,
                                         const std::vector<int>& data_idxs)
    : d_hierarchy(hierarchy), d_coarsest_ln(coarsest_ln)
{
    d_components.reserve(data_idxs.size());
    for (const int data_idx : data_idxs)
    {
        Component comp;
        Pointer<Variable<NDIM>> var;
        VariableDatabase<NDIM>::getDatabase()->mapIndexToVariable(data_idx, var);
        Pointer<CellVariable<NDIM, double>> cc_var = var;
        Pointer<SideVariable<NDIM, double>> sc_var = var;
        if (cc_var)
        {
            comp.backend = std::make_unique<CartCellDoubleQuadraticCFInterpolation>();
            comp.is_side_data = false;
        }
        else if (sc_var)
        {
            comp.backend = std::make_unique<CartSideDoubleQuadraticCFInterpolation>();
            comp.is_side_data = true;
        }
        else
        {
            TBOX_ERROR("CoarseFineGhostFill::CoarseFineGhostFill():\n"
                       << "  patch data index " << data_idx
                       << " does not belong to a CellVariable<double> or a SideVariable<double>" << std::endl);
        }
        comp.backend->setPatchDataIndex(data_idx);
        comp.backend->setPatchHierarchy(d_hierarchy);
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
CoarseFineGhostFill::setPhysicalBoundaryConditions(Patch<NDIM>& patch,
                                                   const double fill_time,
                                                   const IntVector<NDIM>& ghost_width_to_fill)
{
    for (Component& comp : d_components)
    {
        comp.backend->setPhysicalBoundaryConditions(patch, fill_time, ghost_width_to_fill);
    }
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
CoarseFineGhostFill::preprocessRefine(Patch<NDIM>& fine,
                                      const Patch<NDIM>& coarse,
                                      const Box<NDIM>& fine_box,
                                      const IntVector<NDIM>& ratio)
{
    for (Component& comp : d_components)
    {
        comp.backend->preprocessRefine(fine, coarse, fine_box, ratio);
    }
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

    comp.stored_cf_boundary_values[ln].clear();
    comp.stored_cf_boundary_values[ln].resize(num_local_patches);
    const CoarseFineBoundary<NDIM> cf_boundary(*d_hierarchy, ln, IntVector<NDIM>(1));
    int patch_counter = 0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++, ++patch_counter)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const Box<NDIM>& patch_box = patch->getBox();
        const tbox::Array<BoundaryBox<NDIM>>& cf_bdry_codim1_boxes =
            cf_boundary.getBoundaries(patch->getPatchNumber(), /*boundary type*/ 1);
        for (int k = 0; k < cf_bdry_codim1_boxes.size(); ++k)
        {
            const BoundaryBox<NDIM>& bdry_box = cf_bdry_codim1_boxes[k];

            // Remove from the boundary box the corner cells, which are not part of the interface. The location index
            // is 2 * (axis normal to the face) + side.
            const int bdry_axis = bdry_box.getLocationIndex() / 2;
            Box<NDIM> face_box = patch_box;
            face_box.grow(bdry_axis, 1);
            const Box<NDIM> cf_box = bdry_box.getBox() * face_box;
            if (!comp.is_side_data)
            {
                comp.stored_cf_boundary_values[ln][patch_counter].push_back({ 0, cf_box, nullptr });
                continue;
            }
            for (unsigned int axis = 0; axis < NDIM; ++axis)
            {
                // Only the sides outside the patch box are ghost sides: the sides on the patch boundary belong to
                // the patch.
                BoxList<NDIM> ghost_sides(SideGeometry<NDIM>::toSideBox(cf_box, axis));
                ghost_sides.removeIntersections(SideGeometry<NDIM>::toSideBox(patch_box, axis));
                for (BoxList<NDIM>::Iterator b(ghost_sides); b; b++)
                {
                    comp.stored_cf_boundary_values[ln][patch_counter].push_back({ axis, b(), nullptr });
                }
            }
        }
    }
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
        const int depth = get_array_data(*patch, data_idx, 0, comp.is_side_data).getDepth();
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
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const IntVector<NDIM>& ghost_width_to_fill = patch->getPatchData(data_idx)->getGhostCellWidth();
        comp.backend->computeNormalExtension(*patch, ratio, ghost_width_to_fill);
    }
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
            const ArrayData<NDIM, double>& src = get_array_data(*patch, data_idx, stored.axis, comp.is_side_data);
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
            ArrayData<NDIM, double>& dst = get_array_data(*patch, data_idx, stored.axis, comp.is_side_data);
            TBOX_ASSERT(stored.data && stored.data->getDepth() == dst.getDepth());
            dst.copy(*stored.data, stored.box);
        }
    }
    return;
} // restore

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
