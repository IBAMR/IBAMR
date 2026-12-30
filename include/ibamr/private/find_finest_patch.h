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

#ifndef included_IBAMR_private_find_finest_patch
#define included_IBAMR_private_find_finest_patch

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

#include <tbox/Pointer.h>

#include <Index.h>
#include <PatchHierarchy.h>

#include <optional>

/////////////////////////////// FUNCTION DECLARATIONS ////////////////////////

namespace IBAMR
{
namespace detail
{
/*!
 * A patch of a hierarchy and one of its cells. The patch can belong to another processor.
 */
struct PatchAndCell
{
    int level_number;
    int patch_number;
    SAMRAI::hier::Index<NDIM> cell_index;
};

/*!
 * Return the patch and the cell to which the point \p X belongs, on the finest level that covers \p X. Return nothing
 * if \p X is outside the domain, even if the domain is periodic. IBTK::IndexUtilities::getAssignedCellIndex() gives the
 * cell on the finest level of \p hierarchy, and coarsening its index gives the cells on the other levels.
 *
 * Every processor returns the same result for the same point, without communication.
 */
std::optional<PatchAndCell> find_finest_patch(const double* X,
                                              SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> hierarchy);
} // namespace detail
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_private_find_finest_patch
