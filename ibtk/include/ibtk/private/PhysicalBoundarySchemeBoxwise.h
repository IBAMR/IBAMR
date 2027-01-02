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

#ifndef included_IBTK_private_PhysicalBoundarySchemeBoxwise
#define included_IBTK_private_PhysicalBoundarySchemeBoxwise

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/private/PhysicalBoundaryScheme.h>

#include <tbox/Array.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <Box.h>
#include <IntVector.h>
#include <Patch.h>

#include <array>
#include <optional>
#include <string>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief The boundary condition coefficients a, b, and g of one data depth on one boundary box, in the form
 * a u + b du/dn = g.
 *
 * The array g is zero in the homogeneous case. The arrays lie on the side boundary box of the boundary box of
 * codimension one, possibly trimmed to the boundary fill box and extended tangentially.
 */
struct BoundaryConditionCoefficients
{
    const SAMRAI::pdat::ArrayData<NDIM, double>& a;
    const SAMRAI::pdat::ArrayData<NDIM, double>& b;
    const SAMRAI::pdat::ArrayData<NDIM, double>& g;
};

/*!
 * \brief The geometry of the patch that the steps of a PhysicalBoundarySchemeBoxwise read.
 */
struct PhysicalBoundaryPatchGeometry
{
    /*!
     * The patch box, in cell index space.
     */
    SAMRAI::hier::Box<NDIM> patch_box;

    /*!
     * The grid spacing of the patch.
     */
    std::array<double, NDIM> dx;

    /*!
     * The largest stencil width that the steps can use.
     *
     * \see PhysicalBoundaryConditions::max_stencil_width
     */
    int max_stencil_width;
};

/*!
 * \brief Class PhysicalBoundarySchemeBoxwise is an abstract base class for physical boundary schemes that set the
 * ghost values one boundary box at a time, each on one array of the patch data.
 *
 * The class implements setGhostValues() and setGhostValuesTranspose(). setGhostValues() visits the boundary boxes of
 * the patch in order of increasing codimension: for side-centered data, the boundary boxes of codimension one first for
 * the component normal to the boundary and then for the tangential components. It calls computeGhostValues() for the
 * boundary boxes of codimension one and computeEdgeAndCornerGhostValues() for those of codimension two and three, once
 * for each array and data depth. setGhostValuesTranspose() calls the transposes of the steps in the reverse order. For
 * a scheme that uses coefficients, the class evaluates them before each call of computeGhostValues(), with the patch
 * geometry shifted to the faces of the tangential components of side-centered data. The class stops with an error if
 * a patch that touches both physical boundaries of an axis has fewer cells along it than getMinInwardLayers() returns,
 * or if the number of coefficient objects does not match the depth of the data.
 *
 * A scheme that uses coefficients fills cell-centered and side-centered data. A scheme that does not use them fills the
 * centerings that its steps support.
 *
 * <h2>The arguments of the steps</h2>
 *
 * Each step reads and writes one depth of one array of the patch data. The array holds the ghost values. For
 * cell-centered and node-centered data, axis is std::nullopt. For side-centered and face-centered data, axis is the
 * axis normal to the faces of the array; for edge-centered data, it is the direction of the edges of the array.
 *
 * The argument boundary_fill_box is a SAMRAI::hier::BoundaryBox whose box is the boundary fill box, in cell index
 * space: the ghost cells to fill. Its boundary type is the codimension, and its location index gives the boundary of
 * the patch.
 */
class PhysicalBoundarySchemeBoxwise : public PhysicalBoundaryScheme
{
public:
    void setGhostValues(SAMRAI::hier::Patch<NDIM>& patch,
                        int data_idx,
                        const PhysicalBoundaryConditions& conditions,
                        const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) const override;

    void setGhostValuesTranspose(SAMRAI::hier::Patch<NDIM>& patch,
                                 int data_idx,
                                 const PhysicalBoundaryConditions& conditions,
                                 const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) const override;

protected:
    /*!
     * \brief Return the name of the scheme, which error messages name.
     */
    virtual std::string getName() const = 0;

    /*!
     * \brief Return the minimum number of cells along an axis of a patch that touches both physical boundaries of that
     * axis for computeGhostValues(), or zero if there is no minimum.
     *
     * \param ghost_width       The number of ghost layers that the fill sets.
     * \param normal_component  Whether the values are those of the component of side-centered data normal to the
     *                          boundary.
     * \param max_stencil_width The largest stencil width that the steps can use.
     */
    virtual int getMinInwardLayers(int ghost_width, bool normal_component, int max_stencil_width) const = 0;

    /*!
     * \brief Set the ghost values of one depth of an array in a boundary fill box of codimension one.
     *
     * \param data              The array.
     * \param axis              The axis of the array.
     * \param boundary_fill_box The boundary fill box.
     * \param depth             The data depth.
     * \param coefficients      The boundary condition coefficients, or nullptr for a scheme that does not use them.
     * \param patch_geometry    The geometry of the patch.
     */
    virtual void computeGhostValues(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                                    std::optional<int> axis,
                                    const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                                    int depth,
                                    const BoundaryConditionCoefficients* coefficients,
                                    const PhysicalBoundaryPatchGeometry& patch_geometry) const = 0;

    /*!
     * \brief Set the ghost values of one depth of an array in a boundary fill box of codimension two or three, from the
     * values set at the boundary boxes of lower codimension.
     *
     * The arguments are those of computeGhostValues().
     */
    virtual void computeEdgeAndCornerGhostValues(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                                                 std::optional<int> axis,
                                                 const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                                                 int depth,
                                                 const PhysicalBoundaryPatchGeometry& patch_geometry) const = 0;

    /*!
     * \brief Apply the transpose of computeGhostValues(). By default, stop with an error: the scheme has no transpose.
     */
    virtual void computeGhostValuesTranspose(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                                             std::optional<int> axis,
                                             const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                                             int depth,
                                             const BoundaryConditionCoefficients* coefficients,
                                             const PhysicalBoundaryPatchGeometry& patch_geometry) const;

    /*!
     * \brief Apply the transpose of computeEdgeAndCornerGhostValues(). By default, stop with an error: the scheme has
     * no transpose.
     */
    virtual void computeEdgeAndCornerGhostValuesTranspose(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                                                          std::optional<int> axis,
                                                          const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                                                          int depth,
                                                          const PhysicalBoundaryPatchGeometry& patch_geometry) const;

private:
    void fillUsingCoefficients(SAMRAI::hier::Patch<NDIM>& patch,
                               int data_idx,
                               const PhysicalBoundaryConditions& conditions,
                               const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill,
                               bool transpose) const;

    void fillWithoutCoefficients(SAMRAI::hier::Patch<NDIM>& patch,
                                 int data_idx,
                                 const PhysicalBoundaryConditions& conditions,
                                 const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill,
                                 bool transpose) const;

    void fillCodim1Normal(int data_idx,
                          const SAMRAI::tbox::Array<SAMRAI::hier::BoundaryBox<NDIM>>& physical_codim1_boxes,
                          const PhysicalBoundaryConditions& conditions,
                          const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill,
                          SAMRAI::hier::Patch<NDIM>& patch,
                          bool transpose) const;

    void fillCodim1Transverse(int data_idx,
                              const SAMRAI::tbox::Array<SAMRAI::hier::BoundaryBox<NDIM>>& physical_codim1_boxes,
                              const PhysicalBoundaryConditions& conditions,
                              const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill,
                              SAMRAI::hier::Patch<NDIM>& patch,
                              bool transpose) const;

    /*!
     * \brief Call computeGhostValues(), or computeGhostValuesTranspose() if transpose is true.
     */
    void applyGhostValueStep(SAMRAI::pdat::ArrayData<NDIM, double>& data,
                             std::optional<int> axis,
                             const SAMRAI::hier::BoundaryBox<NDIM>& boundary_fill_box,
                             int depth,
                             const BoundaryConditionCoefficients& coefficients,
                             const PhysicalBoundaryPatchGeometry& patch_geometry,
                             bool transpose) const;

    void fillCodim2Or3(int data_idx,
                       const SAMRAI::tbox::Array<SAMRAI::hier::BoundaryBox<NDIM>>& physical_boxes,
                       const PhysicalBoundaryConditions& conditions,
                       const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill,
                       SAMRAI::hier::Patch<NDIM>& patch,
                       bool transpose) const;
};

/*!
 * \brief Set the boundary faces of the side-centered data data_idx on patch at which the normal component has a
 * Dirichlet condition (b = 0 in a*u + b*du/dn = g) to g/a, or to zero for homogeneous conditions. The coefficients are
 * evaluated as in PhysicalBoundarySchemeBoxwise, on the boundary boxes trimmed to the ghost width of the data. Stops
 * with an error if the number of coefficient objects does not match the depth of the data.
 */
void set_side_data_at_dirichlet_boundaries(SAMRAI::hier::Patch<NDIM>& patch,
                                           int data_idx,
                                           const PhysicalBoundaryConditions& conditions);
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_PhysicalBoundarySchemeBoxwise
