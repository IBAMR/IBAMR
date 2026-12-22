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

#ifndef included_IBTK_private_CoarseFineGhostFillPatch
#define included_IBTK_private_CoarseFineGhostFillPatch

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/CoarseFineInterpolationScheme.h>

#include <tbox/Array.h>
#include <tbox/Pointer.h>

#include <BoundaryBox.h>
#include <Box.h>
#include <IntVector.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <RefineOperator.h>

#include <set>

/////////////////////////////// FUNCTION DECLARATIONS ////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief Call scheme.coarsePart() for each patch data index and each codimension-one coarse-fine boundary box of a
 * fine patch.
 *
 * Data is SAMRAI::pdat::CellData<NDIM, double> or SAMRAI::pdat::SideData<NDIM, double>. The boundary fill box of each
 * boundary box has the given number of layers. For side data, fine_face_indicator_idx is the patch data index of the
 * fine face indicator. It is unused for cell data.
 */
template <class Data>
void compute_coarse_part_on_patch(const CoarseFineInterpolationScheme& scheme,
                                  SAMRAI::hier::Patch<NDIM>& fine,
                                  const SAMRAI::hier::Patch<NDIM>& coarse,
                                  const std::set<int>& patch_data_indices,
                                  const SAMRAI::tbox::Array<SAMRAI::hier::BoundaryBox<NDIM>>& cf_bdry_codim1_boxes,
                                  const SAMRAI::hier::IntVector<NDIM>& ratio,
                                  int layers,
                                  int fine_face_indicator_idx);

/*!
 * \brief Call scheme.complete() for each patch data index and each codimension-one coarse-fine boundary box of a
 * patch.
 *
 * For side data, the coarse part and the fine values are a copy of the patch data that is made once for each patch
 * data index before the boundary boxes are visited.
 */
template <class Data>
void complete_on_patch(const CoarseFineInterpolationScheme& scheme,
                       SAMRAI::hier::Patch<NDIM>& patch,
                       const std::set<int>& patch_data_indices,
                       const SAMRAI::tbox::Array<SAMRAI::hier::BoundaryBox<NDIM>>& cf_bdry_codim1_boxes,
                       const SAMRAI::hier::IntVector<NDIM>& ratio,
                       int layers,
                       int fine_face_indicator_idx);

/*!
 * \brief Refine the patch data of a fine patch that is not in the hierarchy with the refine operator.
 */
void refine_on_temporary_level(SAMRAI::xfer::RefineOperator<NDIM>& refine_op,
                               SAMRAI::hier::Patch<NDIM>& fine,
                               const SAMRAI::hier::Patch<NDIM>& coarse,
                               const std::set<int>& patch_data_indices,
                               const SAMRAI::hier::Box<NDIM>& fine_box,
                               const SAMRAI::hier::IntVector<NDIM>& ratio);

/*!
 * \brief Register the patch data index of the fine face indicator, or return the existing index.
 *
 * The indicator is 1 on the faces of each patch of a level and 0 on the ghost faces that no patch of the level
 * contains. It has one ghost layer.
 */
int register_fine_face_indicator();

/*!
 * \brief Allocate the fine face indicator on each level of the hierarchy, if necessary, and set its values.
 */
void fill_fine_face_indicator(SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> hierarchy,
                              int fine_face_indicator_idx);
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_CoarseFineGhostFillPatch
