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

// Coalesce lists of tiles with BoxList::coalesceBoxes(). IBSAMRAI2 searches lists of fewer than 200 boxes directly
// and longer lists with a BoxTree, so each kind of list is coalesced with about 100 and about 300 boxes. The last
// list adds a box far from the others, at INT_MAX / 2 in every direction, so that the BoxTree spans that many cells.

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>

#include <tbox/PIO.h>
#include <tbox/Pointer.h>

#include <Box.h>
#include <BoxList.h>
#include <Index.h>

#include <climits>
#include <string>
#include <vector>

#include <ibtk/app_namespaces.h>

namespace
{
// Return number[0] * ... * number[NDIM - 1] tiles of 4 cells in each direction, separated by gap cells, in a fixed
// shuffled order, so that the search has to find the boxes to merge.
std::vector<hier::Box<NDIM>>
make_tiles(const int number[NDIM], const int gap)
{
    int num_tiles = 1;
    for (int d = 0; d < NDIM; ++d) num_tiles *= number[d];
    std::vector<hier::Box<NDIM>> tiles;
    for (int t = 0; t < num_tiles; ++t)
    {
        // 37 shares no factor with the tile counts used below, so this visits every tile once.
        int rest = (37 * t) % num_tiles;
        hier::Index<NDIM> lower, upper;
        for (int d = 0; d < NDIM; ++d)
        {
            lower(d) = (rest % number[d]) * (4 + gap);
            upper(d) = lower(d) + 3;
            rest /= number[d];
        }
        tiles.push_back(hier::Box<NDIM>(lower, upper));
    }
    return tiles;
}

// Coalesce the boxes and print the result. A result of more than 20 boxes is compared with the boxes passed in
// instead of being printed.
void
coalesce(const std::string& label, const std::vector<hier::Box<NDIM>>& boxes)
{
    hier::BoxList<NDIM> list;
    for (const hier::Box<NDIM>& box : boxes) list.appendItem(box);
    list.coalesceBoxes();

    plog << label << ": " << boxes.size() << " boxes in, " << list.getNumberOfItems() << " out, "
         << list.getTotalSizeOfBoxes() << " cells\n";
    if (list.getNumberOfItems() <= 20)
    {
        for (hier::BoxList<NDIM>::Iterator it(list); it; it++) plog << "  " << it() << '\n';
        return;
    }
    bool unchanged = (list.getNumberOfItems() == static_cast<int>(boxes.size()));
    std::size_t k = 0;
    for (hier::BoxList<NDIM>::Iterator it(list); unchanged && it; it++, ++k) unchanged = (it() == boxes[k]);
    plog << "  same boxes in the same order: " << (unchanged ? "yes" : "no") << '\n';
}
} // namespace

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);

#if (NDIM == 2)
        const int few[NDIM] = { 10, 10 };
        const int many[NDIM] = { 15, 20 };
#else
        const int few[NDIM] = { 4, 5, 5 };
        const int many[NDIM] = { 6, 7, 7 };
#endif
        coalesce("touching tiles, few", make_tiles(few, 0));
        coalesce("touching tiles, many", make_tiles(many, 0));
        coalesce("separated tiles, few", make_tiles(few, 1));
        coalesce("separated tiles, many", make_tiles(many, 1));

        std::vector<hier::Box<NDIM>> far_apart = make_tiles(many, 0);
        const hier::Index<NDIM> far_corner(INT_MAX / 2);
        far_apart.push_back(hier::Box<NDIM>(far_corner, far_corner));
        coalesce("touching tiles, many, and a box far away", far_apart);
    }
}
