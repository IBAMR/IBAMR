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

#ifndef included_IBTK_private_PhysicalBoundarySchemeRobinLinearSide
#define included_IBTK_private_PhysicalBoundarySchemeRobinLinearSide

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/private/PhysicalBoundarySchemeBoxwise.h>

#include <ArrayData.h>
#include <BoundaryBox.h>

#include <optional>
#include <string>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief Class PhysicalBoundarySchemeRobinLinearSide sets the ghost values of side-centered data by linear
 * interpolation of the Robin boundary condition.
 *
 * At a boundary box of codimension one, the scheme sets the ghost values of the component normal to the boundary from
 * the coefficients, the face on the boundary, and the faces that mirror the ghost faces across it; where b = 0, it
 * first sets the face on the boundary to g / a. It sets the tangential components as
 * PhysicalBoundarySchemeRobinLinearCell sets cell-centered values. At edges and corners, it
 * extrapolates linearly from the values set at the boundary boxes of lower codimension. The argument axis must be set.
 * The scheme provides the transposes.
 */
class PhysicalBoundarySchemeRobinLinearSide final : public PhysicalBoundarySchemeBoxwise
{
public:
    int getRefineOpStencilWidth(int smallest_ghost_width, int largest_ghost_width) const override;

    bool usesCoefficients() const override;

    bool appliesTo(const SAMRAI::hier::PatchData<NDIM>& data) const override;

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

    void computeGhostValuesTranspose(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                                     std::optional<int> axis,
                                     const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                                     int depth,
                                     const BoundaryConditionCoefficients* coefficients,
                                     const PhysicalBoundaryPatchGeometry& patch_geometry) const override;

    void computeEdgeAndCornerGhostValuesTranspose(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                                                  std::optional<int> axis,
                                                  const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                                                  int depth,
                                                  const PhysicalBoundaryPatchGeometry& patch_geometry) const override;

private:
    /*!
     * \brief Apply computeGhostValues() if adjoint_op is 0 and its transpose if adjoint_op is 1.
     */
    void computeGhostValuesOrTranspose(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                                       std::optional<int> axis,
                                       const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                                       int depth,
                                       const BoundaryConditionCoefficients* coefficients,
                                       const PhysicalBoundaryPatchGeometry& patch_geometry,
                                       int adjoint_op) const;

    /*!
     * \brief Apply computeEdgeAndCornerGhostValues() if adjoint_op is 0 and its transpose if adjoint_op is 1.
     */
    void computeEdgeAndCornerGhostValuesOrTranspose(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                                                    std::optional<int> axis,
                                                    const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                                                    int depth,
                                                    const PhysicalBoundaryPatchGeometry& patch_geometry,
                                                    int adjoint_op) const;
};
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_PhysicalBoundarySchemeRobinLinearSide
