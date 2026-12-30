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

#include <ibamr/private/find_finest_patch.h>

#include <ibtk/IndexUtilities.h>

#include <tbox/Array.h>
#include <tbox/Utilities.h>

#include <Box.h>
#include <BoxArray.h>
#include <BoxTree.h>
#include <CartesianGridGeometry.h>
#include <IntVector.h>
#include <PatchLevel.h>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
namespace detail
{
std::optional<PatchAndCell>
find_finest_patch(const double* const X, const Pointer<PatchHierarchy<NDIM>> hierarchy)
{
    const int finest_ln = hierarchy->getFinestLevelNumber();
    const IntVector<NDIM>& finest_ratio = hierarchy->getPatchLevel(finest_ln)->getRatio();
    const Pointer<CartesianGridGeometry<NDIM>> grid_geom = hierarchy->getGridGeometry();
    const hier::Index<NDIM> finest_i = IndexUtilities::getAssignedCellIndex(X, grid_geom, finest_ratio);
    tbox::Array<int> patch_nums;
    for (int ln = finest_ln; ln >= 0; --ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        const hier::Index<NDIM> i = IndexUtilities::coarsen(finest_i, finest_ratio / level->getRatio());
        level->getBoxTree()->findOverlapIndices(patch_nums, Box<NDIM>(i, i));
        if (patch_nums.size() != 0)
        {
            TBOX_ASSERT(patch_nums.size() == 1);
            // For a point outside a periodic domain, the tree finds the periodic image of a patch.
            if (!level->getBoxes()[patch_nums[0]].contains(i)) return std::nullopt;
            return PatchAndCell{ ln, patch_nums[0], i };
        }
    }
    return std::nullopt;
}
} // namespace detail
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
