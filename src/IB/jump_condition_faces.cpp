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

#include <ibamr/private/jump_condition_faces.h>

#include <tbox/Pointer.h>

#include <Box.h>
#include <BoxArray.h>
#include <Index.h>
#include <Patch.h>
#include <PatchGeometry.h>
#include <SideIndex.h>

#include <ibamr/app_namespaces.h>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
namespace detail
{
bool
patch_adds_jump_at_face(const SideIndex<NDIM>& i_s, const Patch<NDIM>& patch, const BoxArray<NDIM>& level_boxes)
{
    const int axis = i_s.getAxis();
    const Box<NDIM>& patch_box = patch.getBox();
    const auto level_contains = [&level_boxes](const hier::Index<NDIM>& i)
    {
        for (int k = 0; k < level_boxes.getNumberOfBoxes(); ++k)
        {
            if (level_boxes[k].contains(i)) return true;
        }
        return false;
    };
    const hier::Index<NDIM> cell_above = i_s;
    hier::Index<NDIM> cell_below = i_s;
    cell_below(axis) -= 1;
    if (patch_box.contains(cell_above)) return true;
    if (level_contains(cell_above)) return false;
    if (patch_box.contains(cell_below)) return true;
    if (level_contains(cell_below)) return false;
    const int side = i_s(axis) > patch_box.upper(axis) ? 1 : 0;
    const Pointer<PatchGeometry<NDIM>> patch_geom = patch.getPatchGeometry();
    return patch_geom->getTouchesRegularBoundary(axis, side) || patch_geom->getTouchesPeriodicBoundary(axis, side);
}
} // namespace detail
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
