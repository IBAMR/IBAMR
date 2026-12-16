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

#ifndef included_IBTK_axis_kernel_indices
#define included_IBTK_axis_kernel_indices

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

namespace IBTK
{
namespace detail
{
/*!
 * \brief Set the data point nearest a point, the data point below it, and the offset of the point from the data point
 * below it in units of dx, along one axis, from the cell and in-cell fraction of the point in the level.
 *
 * Along a staggered axis, the data points are the cell faces; along the other axes, they are the cell centers. This is
 * the rule that LEInteractor uses for its kernel evaluations.
 */
void get_axis_kernel_indices(int cell,
                             double fraction,
                             bool staggered,
                             int& nearest_index,
                             int& bracket_index,
                             double& offset);
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_axis_kernel_indices
