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

#ifndef included_IBTK_private_PhysicalBoundarySchemeExtrapolation
#define included_IBTK_private_PhysicalBoundarySchemeExtrapolation

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/private/PhysicalBoundarySchemeBoxwise.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <Box.h>

#include <optional>
#include <string>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief Class PhysicalBoundarySchemeExtrapolation is an abstract base class for schemes that set ghost values by
 * constant, linear, or quadratic extrapolation from the interior values.
 *
 * Each ghost value is extrapolated along each direction normal to the boundary from the nearest one, two, or three
 * values at or inside the boundary along that direction. At a boundary box of codimension two or three, the linear
 * extrapolation adds the extrapolated differences along the normal directions to the nearest interior value, and the
 * quadratic extrapolation is the mean of the extrapolations along the normal directions, which read values set at the
 * boundary boxes of lower codimension. Where the largest stencil width of the patch is less than the order, the scheme
 * extrapolates with the order that the width supports. The schemes have no transposes: they stop with an error.
 *
 * Derived classes extrapolate one array of patch data of one centering.
 */
class PhysicalBoundarySchemeExtrapolation : public PhysicalBoundarySchemeBoxwise
{
public:
    /*!
     * \brief Constructor that sets the order of the extrapolation: 0 (constant), 1 (linear), or 2 (quadratic).
     */
    explicit PhysicalBoundarySchemeExtrapolation(int order);

    int getRefineOpStencilWidth(int smallest_ghost_width, int largest_ghost_width) const override;

    bool usesCoefficients() const override;

protected:
    std::string getName() const override;

    int getMinInwardLayers(int ghost_width, bool normal_component, int max_stencil_width) const override;

    void computeGhostValues(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                            std::optional<int> axis,
                            const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                            int depth,
                            const BoundaryConditionCoefficients* coefficients,
                            const PhysicalBoundaryPatchGeometry& patch_geometry) const override;

    void computeEdgeAndCornerGhostValues(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                                         std::optional<int> axis,
                                         const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                                         int depth,
                                         const PhysicalBoundaryPatchGeometry& patch_geometry) const override;

private:
    /*!
     * \brief Set the ghost values of one depth of an array in a boundary fill box by extrapolation of the given order.
     *
     * \param data              The array.
     * \param axis              The axis of the array.
     * \param boundary_fill_box The boundary fill box.
     * \param depth             The data depth.
     * \param order             The order of the extrapolation, at most the largest stencil width of the patch.
     * \param patch_box         The patch box.
     */
    virtual void extrapolateArray(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                                  std::optional<int> axis,
                                  const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                                  int depth,
                                  int order,
                                  const SAMRAI::hier::Box<NDIM>& patch_box) const = 0;

    int d_order;
};

/*!
 * \brief Class PhysicalBoundarySchemeExtrapolationCell sets the ghost values of cell-centered data by extrapolation.
 * The argument axis must be std::nullopt.
 */
class PhysicalBoundarySchemeExtrapolationCell final : public PhysicalBoundarySchemeExtrapolation
{
public:
    /*!
     * \brief Constructor that sets the order of the extrapolation: 0 (constant), 1 (linear), or 2 (quadratic).
     */
    explicit PhysicalBoundarySchemeExtrapolationCell(int order);

    bool appliesTo(const SAMRAI::hier::PatchData<NDIM>& data) const override;

private:
    void extrapolateArray(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                          std::optional<int> axis,
                          const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                          int depth,
                          int order,
                          const SAMRAI::hier::Box<NDIM>& patch_box) const override;
};

/*!
 * \brief Class PhysicalBoundarySchemeExtrapolationNode sets the ghost values of node-centered data by extrapolation.
 * The argument axis must be std::nullopt.
 */
class PhysicalBoundarySchemeExtrapolationNode final : public PhysicalBoundarySchemeExtrapolation
{
public:
    /*!
     * \brief Constructor that sets the order of the extrapolation: 0 (constant), 1 (linear), or 2 (quadratic).
     */
    explicit PhysicalBoundarySchemeExtrapolationNode(int order);

    bool appliesTo(const SAMRAI::hier::PatchData<NDIM>& data) const override;

private:
    void extrapolateArray(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                          std::optional<int> axis,
                          const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                          int depth,
                          int order,
                          const SAMRAI::hier::Box<NDIM>& patch_box) const override;
};

/*!
 * \brief Class PhysicalBoundarySchemeExtrapolationSide sets the ghost values of side-centered data by extrapolation.
 * The argument axis must be set.
 */
class PhysicalBoundarySchemeExtrapolationSide final : public PhysicalBoundarySchemeExtrapolation
{
public:
    /*!
     * \brief Constructor that sets the order of the extrapolation: 0 (constant), 1 (linear), or 2 (quadratic).
     */
    explicit PhysicalBoundarySchemeExtrapolationSide(int order);

    bool appliesTo(const SAMRAI::hier::PatchData<NDIM>& data) const override;

private:
    void extrapolateArray(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                          std::optional<int> axis,
                          const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                          int depth,
                          int order,
                          const SAMRAI::hier::Box<NDIM>& patch_box) const override;
};

/*!
 * \brief Class PhysicalBoundarySchemeExtrapolationEdge sets the ghost values of edge-centered data by extrapolation.
 * The argument axis must be set.
 */
class PhysicalBoundarySchemeExtrapolationEdge final : public PhysicalBoundarySchemeExtrapolation
{
public:
    /*!
     * \brief Constructor that sets the order of the extrapolation: 0 (constant), 1 (linear), or 2 (quadratic).
     */
    explicit PhysicalBoundarySchemeExtrapolationEdge(int order);

    bool appliesTo(const SAMRAI::hier::PatchData<NDIM>& data) const override;

private:
    void extrapolateArray(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                          std::optional<int> axis,
                          const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                          int depth,
                          int order,
                          const SAMRAI::hier::Box<NDIM>& patch_box) const override;
};

/*!
 * \brief Class PhysicalBoundarySchemeExtrapolationFace sets the ghost values of face-centered data by extrapolation.
 * The argument axis must be set.
 */
class PhysicalBoundarySchemeExtrapolationFace final : public PhysicalBoundarySchemeExtrapolation
{
public:
    /*!
     * \brief Constructor that sets the order of the extrapolation: 0 (constant), 1 (linear), or 2 (quadratic).
     */
    explicit PhysicalBoundarySchemeExtrapolationFace(int order);

    bool appliesTo(const SAMRAI::hier::PatchData<NDIM>& data) const override;

private:
    void extrapolateArray(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                          std::optional<int> axis,
                          const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                          int depth,
                          int order,
                          const SAMRAI::hier::Box<NDIM>& patch_box) const override;
};
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_PhysicalBoundarySchemeExtrapolation
