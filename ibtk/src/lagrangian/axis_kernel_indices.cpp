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

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/private/axis_kernel_indices.h>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/////////////////////////////// PUBLIC ///////////////////////////////////////

void
get_axis_kernel_indices(const int cell,
                        const double fraction,
                        const bool staggered,
                        int& nearest_index,
                        int& bracket_index,
                        double& offset)
{
    const int upper_half = fraction >= 0.5 ? 1 : 0;
    if (staggered)
    {
        nearest_index = cell + upper_half;
        bracket_index = cell;
        offset = fraction;
    }
    else
    {
        nearest_index = cell;
        bracket_index = cell + upper_half - 1;
        offset = fraction + 0.5 - upper_half;
    }
    return;
} // get_axis_kernel_indices

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
