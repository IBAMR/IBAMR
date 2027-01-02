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

#ifndef included_IBAMR_private_PhysicalBoundarySchemeDivergenceFreeSide
#define included_IBAMR_private_PhysicalBoundarySchemeDivergenceFreeSide

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/PhysicalBoundaryScheme.h>

#include <IntVector.h>
#include <Patch.h>
#include <PatchData.h>
#include <RobinBcCoefStrategy.h>

#include <vector>

namespace IBAMR
{
class INSHierarchyIntegrator;
} // namespace IBAMR

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBAMR
{
namespace detail
{
/*!
 * \brief Class PhysicalBoundarySchemeDivergenceFreeSide sets the ghost values of side-centered velocity data of depth
 * one outside the physical boundaries of a single-box domain so that each ghost cell has zero discrete divergence, or
 * the divergence of the interior cell next to the boundary with the same tangential indices if the fluid solver has a
 * velocity divergence function.
 *
 * The boundary condition coefficient objects are the velocity boundary conditions of the fluid solver, NDIM of them,
 * which must prescribe the velocity or the traction. The scheme sets the ghost values beyond one boundary, then those
 * beyond two, and in 3D those beyond three. Across each boundary it sets the tangential components first and then the
 * normal component one layer at a time, and a value beyond several boundaries is the average of the values across them.
 * setGhostValuesTranspose() runs the same loops in reverse. Both evaluate the coefficients once for each component and
 * boundary, and the scheme stores nothing between fills.
 *
 * setGhostValuesTranspose() then doubles the normal velocity at each face on a boundary where that component has a
 * traction condition, at every such face in the filled data. The result is the adjoint of the homogeneous fill for the
 * inner product in which such a face has half a cell volume, the control volume of its momentum equation, so spreading
 * passes the whole force of a point near an open boundary to the fluid.
 *
 * The fill uses only the faces of the patch box grown by the filled ghost width, and ghost values that depend on a face
 * outside it are NaN. The scheme reads the traction interpretation, the velocity divergence function, the patch
 * hierarchy, and the constant viscosity of the Stokes specifications of the fluid solver at each fill.
 */
class PhysicalBoundarySchemeDivergenceFreeSide : public IBTK::detail::PhysicalBoundaryScheme
{
public:
    /*!
     * \brief Constructor.
     *
     * \param fluid_solver  Integrator that provides the traction interpretation, the velocity divergence function, the
     *                      patch hierarchy, and the viscosity. The integrator must outlive this object.
     */
    explicit PhysicalBoundarySchemeDivergenceFreeSide(const INSHierarchyIntegrator& fluid_solver);

    /*!
     * \brief Set the viscosity that the fill reads: the patch data index of the viscosity at the nodes (2D) or edges
     * (3D), or IBTK::invalid_index (the default) for the constant viscosity of the Stokes specifications of the fluid
     * solver.
     */
    void setMuPatchDataIndex(int mu_interp_idx);

    /*!
     * \brief Return the viscosity that setMuPatchDataIndex() set.
     */
    int getMuPatchDataIndex() const;

    /*!
     * \name Implementation of IBTK::detail::PhysicalBoundaryScheme interface.
     */
    //\{

    void setGhostValues(SAMRAI::hier::Patch<NDIM>& patch,
                        int data_idx,
                        const IBTK::detail::PhysicalBoundaryConditions& conditions,
                        const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) const override;

    /*!
     * \brief Apply the transpose of the homogeneous extension: set the values at the faces that the extension cannot
     * compute to zero, which is their exact adjoint, then add each value outside the physical boundaries to the values
     * that it depends on, and set it to zero. A fill of zero data with homogeneous conditions finds those faces.
     * Contributions to ghost faces inside the domain stay in place. Then double the normal velocity at the faces on
     * boundaries with a traction condition.
     */
    void setGhostValuesTranspose(SAMRAI::hier::Patch<NDIM>& patch,
                                 int data_idx,
                                 const IBTK::detail::PhysicalBoundaryConditions& conditions,
                                 const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) const override;

    /*!
     * \brief Return zero: the fill uses no ghost layer beyond those that it fills.
     */
    int getRefineOpStencilWidth(int smallest_ghost_width, int largest_ghost_width) const override;

    /*!
     * \brief Return true: the fill reads the types and the data of the boundary conditions.
     */
    bool usesCoefficients() const override;

    /*!
     * \brief Return whether data is side-centered data of type double.
     */
    bool appliesTo(const SAMRAI::hier::PatchData<NDIM>& data) const override;

    //\}

private:
    /*!
     * \brief The extension of the velocity on one patch for one fill.
     */
    class PatchExtension;

    PhysicalBoundarySchemeDivergenceFreeSide(const PhysicalBoundarySchemeDivergenceFreeSide& from) = delete;

    PhysicalBoundarySchemeDivergenceFreeSide& operator=(const PhysicalBoundarySchemeDivergenceFreeSide& that) = delete;

    /*!
     * The integrator that provides the traction interpretation, the velocity divergence function, the patch hierarchy,
     * and the viscosity.
     */
    const INSHierarchyIntegrator& d_fluid_solver;

    /*!
     * The patch data index of the viscosity at the nodes (2D) or edges (3D), or IBTK::invalid_index.
     */
    int d_mu_interp_idx = IBTK::invalid_index;
};
} // namespace detail
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_private_PhysicalBoundarySchemeDivergenceFreeSide
