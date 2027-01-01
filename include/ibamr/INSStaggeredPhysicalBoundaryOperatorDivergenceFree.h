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

#ifndef included_IBAMR_INSStaggeredPhysicalBoundaryOperatorDivergenceFree
#define included_IBAMR_INSStaggeredPhysicalBoundaryOperatorDivergenceFree

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

#include <ibtk/RobinPhysBdryPatchStrategy.h>

#include <IntVector.h>

#include <memory>
#include <set>
#include <vector>

namespace IBAMR
{
class INSHierarchyIntegrator;
namespace detail
{
class PhysicalBoundarySchemeDivergenceFreeSide;
} // namespace detail
} // namespace IBAMR
namespace IBTK
{
namespace detail
{
class PhysicalBoundaryScheme;
} // namespace detail
} // namespace IBTK
namespace SAMRAI
{
namespace hier
{
template <int DIM>
class Patch;
} // namespace hier
} // namespace SAMRAI

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBAMR
{
/*!
 * \brief Class INSStaggeredPhysicalBoundaryOperatorDivergenceFree sets side-centered velocity ghost values outside the
 * physical boundaries so that each ghost cell has zero discrete divergence, or the divergence of the adjacent interior
 * cell if the fluid solver has a velocity divergence function.
 *
 * The boundary conditions are the velocity boundary conditions that were registered with the fluid solver when the
 * operator was created, which the constructor passes to setPhysicalBcCoefs() of IBTK::RobinPhysBdryPatchStrategy. They
 * must prescribe the velocity or the traction. Create the operator after registering them. Calling setPhysicalBcCoef()
 * or setPhysicalBcCoefs() replaces them. The operator stores no data between fills. Ghost values that depend on a face
 * outside the patch box grown by the filled ghost width are NaN. Requirements:
 * - The domain is a single box at least as wide as the filled ghost width along each non-periodic direction.
 * - Each patch that touches a physical boundary is at least as wide as the filled ghost width normal to it.
 * - The velocity patch data have depth one.
 * - With a variable viscosity, the interpolated viscosity data that setMuPatchDataIndex() receives have at least the
 *   filled ghost width.
 */
class INSStaggeredPhysicalBoundaryOperatorDivergenceFree : public IBTK::RobinPhysBdryPatchStrategy
{
public:
    /*!
     * \brief Constructor.
     *
     * \param fluid_solver    Integrator that provides the registered velocity boundary conditions, the traction
     *                        interpretation, and the velocity divergence function. The integrator must outlive this
     *                        object.
     * \param homogeneous_bc  Whether to use homogeneous boundary conditions.
     */
    INSStaggeredPhysicalBoundaryOperatorDivergenceFree(const INSHierarchyIntegrator* fluid_solver, bool homogeneous_bc);

    /*!
     * \brief Destructor.
     */
    ~INSStaggeredPhysicalBoundaryOperatorDivergenceFree();

    /*!
     * \brief Set the patch data index of the viscosity that the fill reads. Until this function is called, the fill
     * uses the constant viscosity of the Stokes specifications of the fluid solver, so a fluid solver with a variable
     * viscosity calls it before the first fill.
     *
     * The index is not a constructor argument because a fluid solver with a variable viscosity creates this operator
     * before it registers the patch data of the interpolated viscosity.
     *
     * \param mu_interp_idx  Patch data index of the viscosity at the nodes (2D) or edges (3D), or IBTK::invalid_index
     *                       if the viscosity is the constant of the Stokes specifications of the fluid solver.
     */
    void setMuPatchDataIndex(int mu_interp_idx);

    /*!
     * \name Implementation of SAMRAI::xfer::RefinePatchStrategy and
     * IBTK::RobinPhysBdryPatchStrategy interfaces.
     */
    //\{

    /*!
     * \brief Set the velocity ghost values outside the physical boundaries within ghost_width_to_fill. The fill neither
     * uses nor changes faces beyond it. The caller sets the ghost values inside the domain first.
     */
    void setPhysicalBoundaryConditions(SAMRAI::hier::Patch<NDIM>& patch,
                                       double fill_time,
                                       const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) override;

    /*!
     * \brief Return zero: the fill uses no ghost layer beyond those that it fills.
     */
    SAMRAI::hier::IntVector<NDIM> getRefineOpStencilWidth() const override;

    /*!
     * \brief Apply the transpose of the homogeneous extension: add each value outside the physical boundaries to the
     * values that it depends on, and set it to zero. Values at the faces that the extension cannot compute, the
     * outermost layer that it sets to NaN, are discarded: the extension never defines them and interpolation never
     * reads them. Contributions to ghost faces inside the domain stay in place. The caller either adds them to the
     * patches that store them, or discards them when each patch spreads every point of its ghost region.
     *
     * Then the normal velocity at each face on a boundary with a traction condition is doubled. The result is the
     * adjoint of the homogeneous fill for the inner product in which such a face has half a cell volume, the control
     * volume of its momentum equation.
     */
    void accumulateFromPhysicalBoundaryData(SAMRAI::hier::Patch<NDIM>& patch,
                                            double fill_time,
                                            const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) override;

    /*!
     * \brief Return the index of the interpolated viscosity if it is not constant, which the fill reads at the physical
     * boundaries, and otherwise no index.
     */
    std::set<int> getOperatorCoefficientPatchDataIndices() const override;

    //\}

private:
    /*!
     * \brief Default constructor.
     *
     * \note This constructor is not implemented and should not be used.
     */
    INSStaggeredPhysicalBoundaryOperatorDivergenceFree() = delete;

    /*!
     * \brief Copy constructor.
     *
     * \note This constructor is not implemented and should not be used.
     */
    INSStaggeredPhysicalBoundaryOperatorDivergenceFree(const INSStaggeredPhysicalBoundaryOperatorDivergenceFree& from) =
        delete;

    /*!
     * \brief Assignment operator.
     *
     * \note This operator is not implemented and should not be used.
     */
    INSStaggeredPhysicalBoundaryOperatorDivergenceFree&
    operator=(const INSStaggeredPhysicalBoundaryOperatorDivergenceFree& that) = delete;

    /*!
     * The scheme in d_schemes, which this object sets up.
     */
    detail::PhysicalBoundarySchemeDivergenceFreeSide* d_scheme = nullptr;

    /*!
     * The divergence-free scheme.
     */
    std::vector<std::unique_ptr<const IBTK::detail::PhysicalBoundaryScheme>> d_schemes;
};
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_INSStaggeredPhysicalBoundaryOperatorDivergenceFree
