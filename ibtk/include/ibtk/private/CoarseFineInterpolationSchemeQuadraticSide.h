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

#ifndef included_IBTK_private_CoarseFineInterpolationSchemeQuadraticSide
#define included_IBTK_private_CoarseFineInterpolationSchemeQuadraticSide

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/private/CoarseFineInterpolationScheme.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <IntVector.h>

#include <optional>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief Class CoarseFineInterpolationSchemeQuadraticSide computes the fine ghost values of side-centered data at a
 * coarse-fine interface by quadratic interpolation.
 *
 * interpolateCoarseValues() interpolates the coarse values along the interface, through three coarse values along each
 * axis other than the normal. On faces normal to such an axis, it interpolates along that axis with a cubic through
 * four coarse values. computeGhostValues() then computes each ghost value from the quadratic polynomial along the
 * normal through the interpolated coarse value and the two nearest fine values. The argument face_axis must be set.
 *
 * The scheme reads one coarse cell around the coarsened box and two fine positions along the normal, and computes at
 * most eight layers of ghost cells. The refinement ratio is at most 16.
 */
class CoarseFineInterpolationSchemeQuadraticSide final : public CoarseFineInterpolationScheme
{
public:
    int getCoarseStencilWidth() const override;

    int getFineStencilWidth() const override;

    int getMaxGhostWidth() const override;

    void interpolateCoarseValues(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                                 const SAMRAI::pdat::ArrayData<NDIM, double>& coarse_data,
                                 std::optional<int> face_axis,
                                 const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                                 const SAMRAI::hier::IntVector<NDIM>& ratio) const override;

    void computeGhostValues(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                            std::optional<int> face_axis,
                            const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                            const SAMRAI::hier::IntVector<NDIM>& ratio) const override;
};
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_CoarseFineInterpolationSchemeQuadraticSide
