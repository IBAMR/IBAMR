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

#ifndef included_IBTK_PhysicalBoundaryScheme
#define included_IBTK_PhysicalBoundaryScheme

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ArrayData.h>
#include <Box.h>
#include <CellData.h>
#include <EdgeData.h>
#include <FaceData.h>
#include <NodeData.h>
#include <SideData.h>

#include <array>
#include <memory>
#include <string>
#include <utility>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
/*!
 * \brief The stencil widths of a physical boundary scheme.
 *
 * The widths are functions of the ghost widths of the data that the scheme fills: the smallest and the largest ghost
 * width over the components of all the data. For the layers inward from a boundary, the ghost width is the number of
 * layers that a fill sets there, which can be less than the ghost width of the data.
 */
struct PhysicalBoundaryStencilWidths
{
    /*!
     * The number of cells beyond the first that SAMRAI sets on the temporary patches of a refine schedule, so that the
     * scheme can read them.
     */
    int refine_op_stencil_width = 0;

    /*!
     * The fewest layers inward from the boundary, counted as patch cells plus filled ghost cells, that the rule for a
     * codimension-one boundary box needs for cell-centered data and for the tangential components of side-centered
     * data. Zero means that there is no check.
     */
    int min_inward_layers = 0;

    /*!
     * The fewest layers inward from the boundary that the rule needs for the normal component of side-centered data in
     * a boundary box with no face on which the coefficient b is exactly zero. A box with faces of both kinds needs the
     * larger of this number and min_normal_dirichlet_inward_layers. Zero means that there is no check.
     */
    int min_normal_inward_layers = 0;

    /*!
     * The fewest layers inward from the boundary that the rule needs for the normal component of side-centered data in
     * a boundary box whose faces all have the coefficient b exactly zero (Dirichlet faces). Zero means that there is no
     * check.
     */
    int min_normal_dirichlet_inward_layers = 0;

    /*!
     * Which patches the component checks for the layers that a scheme without coefficients reads. The value true
     * checks only the patches that touch the opposite boundary, which is the extrapolation rule: on other patches the
     * ghost cells set by the refine operator provide the layers. The value false means that the component does not
     * check. A scheme that uses coefficients is always checked by the Robin rule, which counts the ghost cells that the
     * fill sets on the patch before the scheme runs, and the component ignores this value.
     */
    bool check_only_patches_touching_opposite_boundary = false;
};

/*!
 * \brief One boundary box of the physical boundary of a patch, in whose boundary fill box a scheme sets values.
 */
struct PhysicalBoundaryFillBox
{
    /*!
     * The ghost cells to fill, which are the boundary fill box of the boundary box.
     */
    SAMRAI::hier::Box<NDIM> box;

    /*!
     * The location index of the boundary box.
     */
    int location_index;

    /*!
     * The codimension of the boundary box, which is 1, 2, or 3.
     */
    int codim;

    /*!
     * The grid spacing of the patch. A scheme does not see the patch.
     */
    std::array<double, NDIM> dx;

    /*!
     * The largest stencil width that the scheme can use. It is INT_MAX on a patch of the hierarchy and for a scheme
     * that uses coefficients. For a scheme that does not, it is the refine operator stencil width on a temporary patch
     * of a refine schedule, where SAMRAI sets only that many ghost cells beyond the first.
     */
    int max_stencil_width;
};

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
 * \brief The weights of the affine rule that sets one ghost value from interior values and the coefficient g of a Robin
 * boundary condition a u + b du/dn = g:
 *
 * u_ghost = sum over j < num_interior_values of interior_weights[j] u(interior_layers[j]) + g_weight g.
 *
 * Layer 0 is the cells next to the boundary, and layer j lies j cells further inward.
 */
struct GhostValueWeights
{
    int num_interior_values = 0;
    std::array<int, 3> interior_layers = {};
    std::array<double, 3> interior_weights = {};
    double g_weight = 0.0;
};

/*!
 * \brief A physical boundary scheme sets ghost values at the physical boundary of a patch from interior values and, for
 * schemes that use them, boundary condition coefficients.
 *
 * The scheme sets the values in one boundary fill box. The scheme does not see patches, levels, schedules, or
 * communication. The component that owns the patches, IBTK::detail::PhysicalBoundaryGhostFill, calls the scheme once
 * for each boundary fill box of each patch, in a fixed order: boundary boxes of codimension one first, then those of
 * codimension two, then those of codimension three. The scheme reads the patch box and ghost width from the data.
 *
 * A scheme type S provides the following members:
 * - <code>std::string name() const</code>, which names the scheme in error messages;
 * - <code>PhysicalBoundaryStencilWidths widths(int smallest_ghost_width, int largest_ghost_width) const</code>;
 * - <code>bool usesCoefficients() const</code>, which is true if complete() needs the coefficients.
 *
 * For each centering that it supports, cell, side, edge, face, or node, with data of type D in
 * <code>CellData<NDIM, double></code> and so on:
 * - <code>void complete(const BoundaryConditionCoefficients*, D&, int depth, const PhysicalBoundaryFillBox&)
 *   const</code>, which sets the values for a boundary box of codimension one from the interior values and the
 *   coefficients, or by extrapolation;
 * - <code>void compose(D&, int depth, const PhysicalBoundaryFillBox&) const</code>, which sets the values for a
 *   boundary box of codimension two or three from the values that complete() set at the boundary boxes of lower
 *   codimension.
 *
 * The side-centered form of complete() takes the component to fill, <code>int data_axis</code>, before the boundary
 * fill box. A scheme that fills all components of side-centered data at once ignores it, and the component passes -1.
 * The coefficients can be null for a scheme that does not use them.
 *
 * A scheme can also provide completeTranspose() and composeTranspose() for cell-centered and side-centered data, with
 * the same arguments as complete() and compose(). They accumulate the ghost values into the interior values. They are
 * the transposes of complete() and compose() as linear operators on the values, if the coefficients are fixed.
 * hasTranspose() returns whether the scheme provides them.
 *
 * A scheme that uses the coefficients can also provide
 * <code>GhostValueWeights ghostValueWeights(double a, double b, double dx, int ghost_layer) const</code>, the weights
 * of the rule by which complete() sets a value of cell-centered data or of a tangential component of side-centered
 * data.
 *
 * A handle is copyable and shares an immutable model of the scheme, like the handle of the coarse-fine interpolation
 * scheme. The operations of the model are const, so sharing gives the handle value semantics.
 */
class PhysicalBoundaryScheme
{
public:
    /*!
     * \brief Constructor that constructs a scheme of type Scheme in place from args.
     */
    template <class Scheme, class... Args>
    explicit PhysicalBoundaryScheme(std::in_place_type_t<Scheme>, Args&&... args);

    /*!
     * \brief Copy constructor. The copy shares the scheme.
     */
    PhysicalBoundaryScheme(const PhysicalBoundaryScheme& from) = default;

    /*!
     * \brief Assignment operator. The handle then shares the scheme of that.
     */
    PhysicalBoundaryScheme& operator=(const PhysicalBoundaryScheme& that) = default;

    /*!
     * \brief Return the name of the scheme.
     */
    std::string name() const;

    /*!
     * \brief Return the stencil widths for data with the given smallest and largest ghost widths.
     */
    PhysicalBoundaryStencilWidths widths(int smallest_ghost_width, int largest_ghost_width) const;

    /*!
     * \brief Return whether complete() uses the boundary condition coefficients.
     */
    bool usesCoefficients() const;

    /*!
     * \brief Return whether the scheme provides the transposes.
     */
    bool hasTranspose() const;

    /*!
     * \brief Return the weights of the rule by which complete() sets the value of cell-centered data, or of a
     * tangential component of side-centered data, in ghost layer ghost_layer at one location on the boundary, for the
     * boundary condition coefficients a and b.
     *
     * The argument dx is the grid spacing normal to the boundary. Ghost layer 0 is the layer of ghost cells next to the
     * boundary. The transpose of the rule adds interior_weights[j] times the ghost value to the interior value in layer
     * interior_layers[j].
     */
    GhostValueWeights ghostValueWeights(double a, double b, double dx, int ghost_layer) const;

    /*!
     * \name Boundary boxes of codimension one.
     */
    //\{

    void complete(const BoundaryConditionCoefficients* coefficients,
                  SAMRAI::pdat::CellData<NDIM, double>& data,
                  int depth,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const;

    void complete(const BoundaryConditionCoefficients* coefficients,
                  SAMRAI::pdat::SideData<NDIM, double>& data,
                  int depth,
                  int data_axis,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const;

    void complete(const BoundaryConditionCoefficients* coefficients,
                  SAMRAI::pdat::EdgeData<NDIM, double>& data,
                  int depth,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const;

    void complete(const BoundaryConditionCoefficients* coefficients,
                  SAMRAI::pdat::FaceData<NDIM, double>& data,
                  int depth,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const;

    void complete(const BoundaryConditionCoefficients* coefficients,
                  SAMRAI::pdat::NodeData<NDIM, double>& data,
                  int depth,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const;

    //\}

    /*!
     * \name Boundary boxes of codimension two and three.
     */
    //\{

    void compose(SAMRAI::pdat::CellData<NDIM, double>& data,
                 int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box) const;

    void compose(SAMRAI::pdat::SideData<NDIM, double>& data,
                 int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box) const;

    void compose(SAMRAI::pdat::EdgeData<NDIM, double>& data,
                 int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box) const;

    void compose(SAMRAI::pdat::FaceData<NDIM, double>& data,
                 int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box) const;

    void compose(SAMRAI::pdat::NodeData<NDIM, double>& data,
                 int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box) const;

    //\}

    /*!
     * \name Transposes, for cell-centered and side-centered data.
     */
    //\{

    void completeTranspose(const BoundaryConditionCoefficients* coefficients,
                           SAMRAI::pdat::CellData<NDIM, double>& data,
                           int depth,
                           const PhysicalBoundaryFillBox& boundary_fill_box) const;

    void completeTranspose(const BoundaryConditionCoefficients* coefficients,
                           SAMRAI::pdat::SideData<NDIM, double>& data,
                           int depth,
                           int data_axis,
                           const PhysicalBoundaryFillBox& boundary_fill_box) const;

    void composeTranspose(SAMRAI::pdat::CellData<NDIM, double>& data,
                          int depth,
                          const PhysicalBoundaryFillBox& boundary_fill_box) const;

    void composeTranspose(SAMRAI::pdat::SideData<NDIM, double>& data,
                          int depth,
                          const PhysicalBoundaryFillBox& boundary_fill_box) const;

    //\}

private:
    class Operations;

    template <class Scheme>
    class Model;

    std::shared_ptr<const Operations> d_operations;
};

/*!
 * \brief Return the scheme that sets the ghost values by linear interpolation of the Robin boundary condition.
 *
 * The scheme uses the first cell or face inward from the boundary and the coefficients a, b, and g, and reads one cell
 * beyond the first. It provides the transposes and ghostValueWeights().
 */
PhysicalBoundaryScheme make_linear_robin_physical_boundary_scheme();

/*!
 * \brief Return the scheme that sets the ghost values by quadratic interpolation of the Robin boundary condition.
 *
 * A fill of w ghost layers uses up to w + 1 cells inward from the boundary, which must lie in the patch or in the ghost
 * cells filled before the scheme runs. The stencil width of the refine operator is the ghost width of the data. It
 * provides the transposes.
 */
PhysicalBoundaryScheme make_quadratic_robin_physical_boundary_scheme();

/*!
 * \brief Return the scheme that sets the ghost values equal to the nearest interior value.
 */
PhysicalBoundaryScheme make_constant_extrapolation_physical_boundary_scheme();

/*!
 * \brief Return the scheme that sets the ghost values by linear extrapolation from the two nearest interior values
 * along each direction normal to the boundary.
 */
PhysicalBoundaryScheme make_linear_extrapolation_physical_boundary_scheme();

/*!
 * \brief Return the scheme that sets the ghost values by quadratic extrapolation from the three nearest interior values
 * along each direction normal to the boundary, and the mean of the extrapolations at boundaries of codimension two and
 * three.
 */
PhysicalBoundaryScheme make_quadratic_extrapolation_physical_boundary_scheme();
} // namespace IBTK

#include <ibtk/private/PhysicalBoundaryScheme-inl.h>

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_PhysicalBoundaryScheme
