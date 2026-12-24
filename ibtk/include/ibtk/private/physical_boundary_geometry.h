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

#ifndef included_IBTK_physical_boundary_geometry
#define included_IBTK_physical_boundary_geometry

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <Patch.h>

#include <string>

namespace IBTK
{
namespace detail
{
/*!
 * \brief Return whether \a patch has a codimension one boundary box on side \a side (0 for lower, 1 for upper) of
 * axis \a axis.
 *
 * On a patch that crosses a periodic boundary, as a temporary coarse patch of a refine schedule can,
 * SAMRAI::hier::PatchGeometry::getTouchesRegularBoundary(axis, side) is true on both sides of every non-periodic
 * axis, but the boundary boxes are correct.
 */
bool touches_physical_boundary(const SAMRAI::hier::Patch<NDIM>& patch, int axis, int side);

/*!
 * \brief Stop with an error if \a patch touches both physical boundaries along an axis and has fewer than
 * \a min_cells cells along that axis.
 */
void check_patch_width_between_boundaries(const SAMRAI::hier::Patch<NDIM>& patch, int min_cells);

/*!
 * \brief Return the refine operator stencil width of extrapolation of type \a extrap_type, the number of cells beyond
 * the first that it uses: zero for \p "CONSTANT", one for \p "LINEAR", and two for \p "QUADRATIC".
 */
int get_extrapolation_stencil_width(const std::string& extrap_type);
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_physical_boundary_geometry
