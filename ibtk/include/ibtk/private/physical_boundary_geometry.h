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

#include <BoundaryBox.h>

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
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_physical_boundary_geometry
