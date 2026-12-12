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

#include <ibtk/IBTK_MPI.h>
#include <ibtk/private/patch_level_overlaps.h>

#include <tbox/Array.h>

#include <BoxArray.h>
#include <BoxTree.h>

#include <algorithm>

#include <ibtk/app_namespaces.h>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
std::optional<std::pair<int, int>>
find_overlapping_patches(Pointer<PatchLevel<NDIM>> level)
{
    const BoxArray<NDIM>& boxes = level->getBoxes();
    const int n_boxes = boxes.getNumberOfBoxes();
    Pointer<BoxTree<NDIM>> box_tree = level->getBoxTree();

    // Each processor finds the lowest overlapping pair (first, second), first < second, among the pairs that contain
    // one of its patches. Every pair contains a patch of some processor, so the lowest of these is the lowest pair
    // overall.
    int first = n_boxes;
    int second = n_boxes;
    tbox::Array<int> indices;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        const int k = p();
        // The indices include k itself.
        box_tree->findOverlapIndices(indices, boxes[k]);
        for (int m = 0; m < indices.getSize(); ++m)
        {
            const int l = indices[m];
            if (l == k)
            {
                continue;
            }
            const int i = std::min(k, l);
            const int j = std::max(k, l);
            if (i < first || (i == first && j < second))
            {
                first = i;
                second = j;
            }
        }
    }
    const int global_first = IBTK_MPI::minReduction(first);
    if (global_first == n_boxes)
    {
        return std::nullopt;
    }
    const int global_second = IBTK_MPI::minReduction(first == global_first ? second : n_boxes);
    return std::make_pair(global_first, global_second);
}
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
