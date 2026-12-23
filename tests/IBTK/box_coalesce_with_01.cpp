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

// Coalesce pairs of boxes that end at INT_MAX with Box::coalesceWith(). The boxes are the same in every direction but
// the last, where they touch, one contains the other, or there is a gap between them. Each pair is coalesced in both
// orders, since only one order compares against the upper end of the box that ends at INT_MAX.

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>

#include <tbox/PIO.h>
#include <tbox/Pointer.h>

#include <Box.h>
#include <Index.h>

#include <climits>
#include <string>

#include <ibtk/app_namespaces.h>

namespace
{
// Return the box with cells 0 to 9 in every direction but the last, and cells lower to upper in the last.
hier::Box<NDIM>
make_box(const int lower, const int upper)
{
    hier::Index<NDIM> lo(0), hi(9);
    lo(NDIM - 1) = lower;
    hi(NDIM - 1) = upper;
    return hier::Box<NDIM>(lo, hi);
}

// Coalesce b into a copy of a and print whether that worked and the resulting box.
void
coalesce(const std::string& label, const hier::Box<NDIM>& a, const hier::Box<NDIM>& b)
{
    hier::Box<NDIM> result(a);
    const bool coalesced = result.coalesceWith(b);
    plog << label << ": " << (coalesced ? "coalesced, " : "not coalesced, ") << result << '\n';
}
} // namespace

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);

        const hier::Box<NDIM> top = make_box(INT_MAX - 9, INT_MAX);
        const hier::Box<NDIM> below = make_box(INT_MAX - 19, INT_MAX - 10);
        const hier::Box<NDIM> around = make_box(INT_MAX - 19, INT_MAX);
        const hier::Box<NDIM> apart = make_box(INT_MAX - 20, INT_MAX - 11);

        coalesce("touching, top into below", below, top);
        coalesce("touching, below into top", top, below);
        coalesce("nested, top into around", around, top);
        coalesce("nested, around into top", top, around);
        coalesce("apart, top into apart", apart, top);
        coalesce("apart, apart into top", top, apart);
    }
}
