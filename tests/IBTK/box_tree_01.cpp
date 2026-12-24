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

// Find the boxes of a BoxTree that overlap a query box, for 40 boxes at both ends of the int index range and near the
// origin, and check each result against a search of every box. The boxes span more than INT_MAX cells in every
// direction.

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>

#include <tbox/Array.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>

#include <Box.h>
#include <BoxArray.h>
#include <BoxTree.h>
#include <Index.h>

#include <algorithm>
#include <string>
#include <vector>

#include <ibtk/app_namespaces.h>

namespace
{
// Return the box of 4 cells in each direction whose lower corner has every index equal to lower.
hier::Box<NDIM>
make_box(const int lower)
{
    return hier::Box<NDIM>(hier::Index<NDIM>(lower), hier::Index<NDIM>(lower + 3));
}

// Print the indices of the boxes that the tree finds, and whether a search of every box finds the same indices.
void
query(const std::string& label,
      const hier::BoxTree<NDIM>& tree,
      const hier::BoxArray<NDIM>& boxes,
      const hier::Box<NDIM>& region)
{
    tbox::Array<int> found;
    tree.findOverlapIndices(found, region);
    std::vector<int> tree_indices;
    for (int k = 0; k < found.getSize(); ++k) tree_indices.push_back(found[k]);
    std::sort(tree_indices.begin(), tree_indices.end());

    std::vector<int> direct_indices;
    for (int i = 0; i < boxes.getNumberOfBoxes(); ++i)
    {
        if (boxes[i].intersects(region)) direct_indices.push_back(i);
    }

    plog << label << ": " << region << '\n';
    plog << "  found:";
    for (const int i : tree_indices) plog << ' ' << i;
    plog << '\n';
    plog << "  same as a search of every box: " << (tree_indices == direct_indices ? "yes" : "no") << '\n';
}
} // namespace

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);

        // Boxes 0 to 13 lie near -2^31, boxes 14 to 26 near the origin, and boxes 27 to 39 near 2^31 - 1, 1000 cells
        // apart in each group.
        hier::BoxArray<NDIM> boxes(40);
        for (int i = 0; i < 14; ++i) boxes[i] = make_box(-2000000000 + 1000 * i);
        for (int i = 14; i < 27; ++i) boxes[i] = make_box(-6000 + 1000 * (i - 14));
        for (int i = 27; i < 40; ++i) boxes[i] = make_box(2000000000 - 1000 * (i - 27));
        const hier::BoxTree<NDIM> tree(boxes);

        query("low end", tree, boxes, hier::Box<NDIM>(hier::Index<NDIM>(-2000000000), hier::Index<NDIM>(-1999995000)));
        query("high end", tree, boxes, hier::Box<NDIM>(hier::Index<NDIM>(1999995000), hier::Index<NDIM>(2000000003)));
        query(
            "between the groups", tree, boxes, hier::Box<NDIM>(hier::Index<NDIM>(1000000), hier::Index<NDIM>(2000000)));
        query("near the origin", tree, boxes, hier::Box<NDIM>(hier::Index<NDIM>(-10), hier::Index<NDIM>(1000)));
    }
}
