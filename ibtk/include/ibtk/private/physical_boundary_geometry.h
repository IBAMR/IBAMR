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

#include <ibtk/PhysicalBoundaryScheme.h>

#include <tbox/Array.h>
#include <tbox/Pointer.h>

#include <BoundaryBox.h>
#include <Box.h>
#include <BoxArray.h>
#include <GridGeometry.h>
#include <Index.h>
#include <IntVector.h>

#include <string>

namespace IBTK
{
namespace detail
{
/*!
 * \brief Return whether the patch with co-dimension 1 physical boundary boxes \a physical_codim1_boxes touches both
 * boundaries along the axis of the boundary at \a location_index.
 */
bool touches_opposite_boundary(const SAMRAI::tbox::Array<SAMRAI::hier::BoundaryBox<NDIM>>& physical_codim1_boxes,
                               unsigned int location_index);

/*!
 * \brief Return the refine operator stencil width of extrapolation of type \a extrap_type, the number of cells beyond
 * the first that it uses: zero for \p "CONSTANT", one for \p "LINEAR", and two for \p "QUADRATIC".
 */
int get_extrapolation_stencil_width(const std::string& extrap_type);

/*!
 * \brief Return the Robin physical boundary scheme of interpolation type \a type, which is \p "LINEAR" or
 * \p "QUADRATIC".
 */
PhysicalBoundaryScheme make_robin_physical_boundary_scheme(const std::string& type);

/*!
 * \brief Return the extrapolation physical boundary scheme of extrapolation type \a extrap_type, which is
 * \p "CONSTANT", \p "LINEAR", or \p "QUADRATIC". Stop with an error for another type.
 */
PhysicalBoundaryScheme make_extrapolation_physical_boundary_scheme(const std::string& extrap_type);

/*!
 * \brief Return the physical domain of \a grid_geom, refined by \a ratio, together with its periodic images.
 */
SAMRAI::hier::BoxArray<NDIM>
get_periodic_physical_domain(const SAMRAI::tbox::Pointer<SAMRAI::hier::GridGeometry<NDIM>>& grid_geom,
                             const SAMRAI::hier::IntVector<NDIM>& ratio);

/*!
 * \brief Return whether the cell on the interior side of face \a i_face, normal to \a bdry_normal_axis, is in
 * \a domain. The interior side is the upper side if \a bdry_is_lower, and the lower side otherwise. For a face in a
 * physical boundary plane, this is whether the face lies on the boundary or inside the domain rather than beyond a
 * corner.
 */
bool is_interior_side_cell_in_domain(SAMRAI::hier::Index<NDIM> i_face,
                                     unsigned int bdry_normal_axis,
                                     bool bdry_is_lower,
                                     const SAMRAI::hier::BoxArray<NDIM>& domain);

/*!
 * \brief Return the index \a i, moved into the patch box \a patch_box along the normal axes of a boundary box
 * bdry_box, which has location index \a location_index and co-dimension \a codim. On each normal axis of bdry_box,
 * the axes along which it is one cell wide (k axes for codimension k), set the index to the bound of the patch box on
 * that side; leave the other axes unchanged. The index must lie outside the patch box along those axes.
 */
SAMRAI::hier::Index<NDIM> clamp_to_patch_box_along_normal_axes(SAMRAI::hier::Index<NDIM> i,
                                                               const SAMRAI::hier::Box<NDIM>& patch_box,
                                                               int location_index,
                                                               int codim);
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_physical_boundary_geometry
