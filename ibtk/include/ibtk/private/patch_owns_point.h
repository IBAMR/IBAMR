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

/////////////////////////////// INCLUDE GUARD ////////////////////////////////

#ifndef included_IBTK_private_patch_owns_point
#define included_IBTK_private_patch_owns_point

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <CartesianPatchGeometry.h>

/////////////////////////////// FUNCTION DEFINITIONS /////////////////////////

namespace IBTK
{
namespace detail
{
/**
 * Return whether the patch described by @p patch_geom owns the point @p X. In each direction, a patch owns the points
 * with x_lower <= X < x_upper, and also those with X == x_upper when that face lies on a physical boundary, since no
 * other patch owns them. Every point in the domain then belongs to exactly one patch of a level. Points on a periodic
 * boundary are not shifted.
 */
template <class DoubleArray>
inline bool
patch_owns_point(const SAMRAI::geom::CartesianPatchGeometry<NDIM>& patch_geom, const DoubleArray& X)
{
    const double* const x_lower = patch_geom.getXLower();
    const double* const x_upper = patch_geom.getXUpper();
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        const bool inside = (X[d] >= x_lower[d]) &&
                            ((X[d] < x_upper[d]) || (patch_geom.getTouchesRegularBoundary(d, 1) && X[d] <= x_upper[d]));
        if (!inside) return false;
    }
    return true;
}
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_patch_owns_point
