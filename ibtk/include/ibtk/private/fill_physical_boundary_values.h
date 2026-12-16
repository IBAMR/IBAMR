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

#ifndef included_IBTK_fill_physical_boundary_values
#define included_IBTK_fill_physical_boundary_values

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <IntVector.h>
#include <PatchLevel.h>
#include <RefinePatchStrategy.h>

namespace IBTK
{
namespace detail
{
/*!
 * \brief Set the physical boundary values of the patches of \a level with \a strategy at time \a fill_time over the
 * ghost width \a ghost_width, as SAMRAI::xfer::RefineSchedule::fillData() does after it fills the other ghost values.
 */
void fill_physical_boundary_values(SAMRAI::hier::PatchLevel<NDIM>& level,
                                   SAMRAI::xfer::RefinePatchStrategy<NDIM>& strategy,
                                   double fill_time,
                                   const SAMRAI::hier::IntVector<NDIM>& ghost_width);
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_fill_physical_boundary_values
