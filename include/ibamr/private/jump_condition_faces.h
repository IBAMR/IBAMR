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

#ifndef included_IBAMR_private_jump_condition_faces
#define included_IBAMR_private_jump_condition_faces

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

#include <BoxArray.h>
#include <Patch.h>
#include <SideIndex.h>

/////////////////////////////// FUNCTION DEFINITIONS /////////////////////////

namespace IBAMR
{
namespace detail
{
/**
 * Return whether @p patch adds the jump at face @p i_s, so that exactly one patch of the level does: the patch that
 * contains the cell above the face, else the one that contains the cell below it, else, for a face outside the level,
 * the one on that side's domain boundary. The indices of @p i_s tangential to the face must lie in the patch box.
 *
 * @p level_boxes are the boxes of the patch's level. They are searched one by one, but only for faces outside the
 * patch.
 */
bool patch_adds_jump_at_face(const SAMRAI::pdat::SideIndex<NDIM>& i_s,
                             const SAMRAI::hier::Patch<NDIM>& patch,
                             const SAMRAI::hier::BoxArray<NDIM>& level_boxes);
} // namespace detail
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_private_jump_condition_faces
