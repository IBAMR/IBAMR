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

#include <string>

namespace IBTK
{
namespace detail
{
/*!
 * \brief Return the refine operator stencil width of extrapolation of type \a extrap_type, the number of cells beyond
 * the first that it uses: zero for \p "CONSTANT", one for \p "LINEAR", and two for \p "QUADRATIC".
 */
int get_extrapolation_stencil_width(const std::string& extrap_type);
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_physical_boundary_geometry
