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

#ifndef included_IBTK_depends_on_target_patch_data
#define included_IBTK_depends_on_target_patch_data

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <BoundaryBox.h>
#include <Patch.h>
#include <RobinBcCoefStrategy.h>

#include <optional>
#include <vector>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief Return whether \a bc_coef is an ExtendedRobinBcCoefStrategy whose boundary data on \a bdry_box of \a patch at
 * \a fill_time depend on the target patch data. Wrappers that pass the data of \a bc_coef through call this function.
 */
bool depends_on_target_patch_data(const SAMRAI::solv::RobinBcCoefStrategy<NDIM>* bc_coef,
                                  const SAMRAI::hier::Patch<NDIM>& patch,
                                  const SAMRAI::hier::BoundaryBox<NDIM>& bdry_box,
                                  double fill_time);

/*!
 * \brief Return the first codimension-1 boundary box of \a patch on which the boundary data of one of \a bc_coefs at
 * \a fill_time depend on the target patch data, as determined by depends_on_target_patch_data(), or std::nullopt if
 * there is none. The accumulation of ghost values into the patch data is the transpose of the fill only if the boundary
 * data do not depend on the patch data.
 */
std::optional<SAMRAI::hier::BoundaryBox<NDIM>>
find_patch_data_dependent_boundary_box(const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                       const SAMRAI::hier::Patch<NDIM>& patch,
                                       double fill_time);
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_depends_on_target_patch_data
