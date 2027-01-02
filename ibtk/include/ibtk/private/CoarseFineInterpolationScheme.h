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

#ifndef included_IBTK_private_CoarseFineInterpolationScheme
#define included_IBTK_private_CoarseFineInterpolationScheme

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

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
 * \brief Class CoarseFineInterpolationScheme is an abstract base class for the computation of fine ghost values at a
 * coarse-fine interface from coarse and fine values.
 *
 * Consider a side of a fine patch that lies on a coarse-fine interface, with normal axis d. The ghost cells across that
 * side lie in the region of the coarser level. A scheme computes their values in two steps, each on one array of the
 * fine patch data, for one boundary fill box at a time:
 *
 * - interpolateCoarseValues() interpolates coarse values along the interface. Its results, the interpolated coarse
 *   values, are computed from coarse values only.
 * - computeGhostValues() replaces the interpolated coarse values with the ghost values, which it computes from the
 *   interpolated coarse values and the fine values next to the interface along the normal.
 *
 * A scheme serves one data centering. For cell-centered values, the array holds the values and face_axis is
 * std::nullopt. For side-centered values, the array holds the values on the faces normal to the axis face_axis. Each
 * step reads and writes only the array that it is given, so a caller treats side-centered data one axis at a time. A
 * scheme does not see patches, levels, schedules, or communication.
 *
 * <h2>The boundary fill box</h2>
 *
 * The argument boundary_fill_box is a codimension-one SAMRAI::hier::BoundaryBox. Its location index, 2 * d + 1 for the
 * upper side and 2 * d for the lower side, gives the side of the patch on the interface. Its box contains the ghost
 * cells whose values the step computes. They are the layers of cells 1, 2, ..., k across the interface, for k at most
 * getMaxGhostWidth() and at most the refinement ratio along the normal, so that they lie in the first layer of coarse
 * cells across the interface.
 *
 * <h2>The values that a step sets and reads</h2>
 *
 * Both steps set the same positions: the cells of the box for cell-centered values; for side-centered values, the
 * faces normal to face_axis of the cells of the box, except the faces on the interface itself.
 *
 * interpolateCoarseValues() reads the coarse values at the positions of coarse_data within getCoarseStencilWidth()
 * coarse cells of the coarsened box. It reads no fine values.
 *
 * computeGhostValues() reads, for each position that it sets, the interpolated coarse value at that position and the
 * fine values at the first getFineStencilWidth() positions inside the patch on the line through that position along the
 * normal. For cells, these are the first cells of the patch. For faces normal to the interface, they are the face on
 * the interface and the faces after it. For faces normal to another axis, they are the faces of the first cells of the
 * patch. The step reads no other values of the array and no value that it sets for another position, so it computes the
 * same ghost values whatever the order of the positions and whether the array contains other values.
 *
 * Each step writes only the positions that it sets. The arrays must contain the positions that a step sets and reads.
 * Equal arguments give equal results.
 */
class CoarseFineInterpolationScheme
{
public:
    /*!
     * \brief Default constructor.
     */
    CoarseFineInterpolationScheme() = default;

    /*!
     * \brief Destructor.
     */
    virtual ~CoarseFineInterpolationScheme() = default;

    /*!
     * \brief The number of coarse cells around the coarsened box of a boundary fill box at which
     * interpolateCoarseValues() reads coarse values.
     */
    virtual int getCoarseStencilWidth() const = 0;

    /*!
     * \brief The number of fine positions along the normal that computeGhostValues() reads for each position that it
     * sets.
     */
    virtual int getFineStencilWidth() const = 0;

    /*!
     * \brief The largest number of layers of ghost cells across the interface that the scheme computes.
     */
    virtual int getMaxGhostWidth() const = 0;

    /*!
     * \brief Interpolate coarse values along the interface, and set the results at the positions of the ghost values in
     * a boundary fill box.
     *
     * \param data              The array of the fine values, in which the interpolated coarse values are set.
     * \param coarse_data       The array of the coarse values, with the same depth as data.
     * \param face_axis         The axis normal to the faces of the values, or std::nullopt for cell-centered values.
     * \param boundary_fill_box The ghost cells whose values the step computes, and the side of the patch.
     * \param ratio             The refinement ratio between the fine level and the next coarser level.
     */
    virtual void interpolateCoarseValues(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                                         const SAMRAI::pdat::ArrayData<NDIM, double>& coarse_data,
                                         std::optional<int> face_axis,
                                         const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                                         const SAMRAI::hier::IntVector<NDIM>& ratio) const = 0;

    /*!
     * \brief Replace the interpolated coarse values in a boundary fill box with the ghost values.
     *
     * \param data              The array that contains the interpolated coarse values and the fine values, in which the
     *                          ghost values are set.
     * \param face_axis         The axis normal to the faces of the values, or std::nullopt for cell-centered values.
     * \param boundary_fill_box The ghost cells whose values the step computes, and the side of the patch.
     * \param ratio             The refinement ratio between the fine level and the next coarser level.
     */
    virtual void computeGhostValues(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                                    std::optional<int> face_axis,
                                    const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                                    const SAMRAI::hier::IntVector<NDIM>& ratio) const = 0;

private:
    CoarseFineInterpolationScheme(const CoarseFineInterpolationScheme& from) = delete;

    CoarseFineInterpolationScheme& operator=(const CoarseFineInterpolationScheme& that) = delete;
};
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_CoarseFineInterpolationScheme
