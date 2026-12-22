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

#ifndef included_IBTK_private_transfer_operator_registration
#define included_IBTK_private_transfer_operator_registration

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <CartesianGridGeometry.h>

/////////////////////////////// FUNCTION DEFINITIONS /////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief Register the IBTK coarsen and refine operators (cubic cell and side coarsening, RT0 side coarsening, and RT0
 * side refinement) with \a geometry.
 *
 * Further calls on the same geometry do nothing.
 */
void register_ibtk_transfer_operators(SAMRAI::geom::CartesianGridGeometry<NDIM>& geometry);
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_transfer_operator_registration
