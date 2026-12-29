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

#ifndef included_IBTK_private_smg_supports_period
#define included_IBTK_private_smg_supports_period

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

/////////////////////////////// FUNCTION DEFINITIONS /////////////////////////

namespace IBTK
{
namespace detail
{
/**
 * Return whether hypre's SMG solver converges on a grid with period @p period in some direction. The period is that
 * given to hypre: zero if the grid is not periodic in that direction. SMG supports zero and powers of two.
 */
inline bool
smg_supports_period(const int period)
{
    if (period == 0) return true;
    int odd_factor = period;
    while (odd_factor % 2 == 0)
    {
        odd_factor /= 2;
    }
    return odd_factor == 1;
} // smg_supports_period
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_smg_supports_period
