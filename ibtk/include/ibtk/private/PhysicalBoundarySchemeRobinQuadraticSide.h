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

#ifndef included_IBTK_private_PhysicalBoundarySchemeRobinQuadraticSide
#define included_IBTK_private_PhysicalBoundarySchemeRobinQuadraticSide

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
 * \brief Class PhysicalBoundarySchemeRobinQuadraticSide sets the ghost values of side-centered data by quadratic
 * interpolation of the Robin boundary condition.
 *
 * A fill of w ghost layers needs at least max(2, w) + 1 cells along an axis of a patch that touches both physical
 * boundaries of that axis. The stencil width of the refine operator is the ghost width of the data. At edges and
 * corners, it is exact for quadratic functions and uses only the values set at the boundary boxes of lower codimension
 * and the two cells nearest to the corner along each boundary normal, with the corner at the boundary face along the
 * axis of the component. The argument axis must be set. The scheme provides the transposes.
 */
class PhysicalBoundarySchemeRobinQuadraticSide final : public PhysicalBoundarySchemeBoxwise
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

#endif // #ifndef included_IBTK_private_PhysicalBoundarySchemeRobinQuadraticSide
