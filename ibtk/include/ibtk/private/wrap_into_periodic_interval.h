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

#ifndef included_IBTK_private_wrap_into_periodic_interval
#define included_IBTK_private_wrap_into_periodic_interval

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

/////////////////////////////// FUNCTION DEFINITIONS /////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief Return x mapped into the periodic interval [x_lo, x_up) by whole periods, so that x_lo <= result < x_up
 * holds exactly.
 *
 * Stops with an error if x is not finite or the period does not change x.
 */
double wrap_into_periodic_interval(double x, double x_lo, double x_up);
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_wrap_into_periodic_interval
