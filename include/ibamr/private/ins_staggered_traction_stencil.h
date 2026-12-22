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

#ifndef included_IBAMR_ins_staggered_traction_stencil
#define included_IBAMR_ins_staggered_traction_stencil

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

#include <tbox/Pointer.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <CartesianGridGeometry.h>
#include <Index.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <RobinBcCoefStrategy.h>
#include <SideData.h>
#include <SideIndex.h>

#include <array>
#include <functional>
#include <vector>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
namespace detail
{
/*!
 * \brief Stencil weight[0]*u(idx[0]) + weight[1]*u(idx[1]) for the normal velocity in the TRACTION condition at a face
 * on a boundary. Beyond a corner, the weights are those of linear extrapolation, or of constant extrapolation from a
 * boundary segment of one face. If the normal velocity u_b is prescribed on the adjacent boundary
 * (adjacent_location_index), the caller calls useAdjacentBoundaryValue() and adds 2*u_b.
 */
struct NormalVelocityStencil
{
    /*!
     * \brief The faces of the stencil.
     */
    std::array<SAMRAI::pdat::SideIndex<NDIM>, 2> idx;

    /*!
     * \brief The weights of the values at the faces.
     */
    std::array<double, 2> weight;

    /*!
     * \brief Whether the face lies beyond a corner of the physical boundary.
     */
    bool beyond_corner = false;

    /*!
     * \brief The location index of the adjacent boundary, if beyond_corner is true.
     */
    unsigned int adjacent_location_index = 0;

    /*!
     * \brief Whether useAdjacentBoundaryValue() has been called.
     */
    bool uses_adjacent_boundary_value = false;

    /*!
     * \brief Replace the weighted sum by minus the value at the nearest face. The member beyond_corner must be true.
     */
    void useAdjacentBoundaryValue();
};

/*!
 * \brief Return the stencil of the normal velocity at the face \a i_face beyond a corner of the boundary normal to
 * \a bdry_normal_axis, where the boundary segment ends along \a tangential_axis. The nearest face on the boundary is
 * \a i_face + \a step along \a tangential_axis. The stencil also uses the second nearest face if \a can_extrapolate
 * is true.
 */
NormalVelocityStencil get_corner_normal_velocity_stencil(SAMRAI::hier::Index<NDIM> i_face,
                                                         unsigned int bdry_normal_axis,
                                                         unsigned int tangential_axis,
                                                         int step,
                                                         bool can_extrapolate);

/*!
 * \brief Return whether any face of \a acoef_data and \a bcoef_data has a TRACTION condition.
 */
bool has_traction_face(const SAMRAI::pdat::ArrayData<NDIM, double>& acoef_data,
                       const SAMRAI::pdat::ArrayData<NDIM, double>& bcoef_data);

/*!
 * \brief Correct the coefficients of the TRACTION condition mu*(du_tan/dx_norm + du_norm/dx_tan) = g on the tangential
 * velocity component \a tangential_axis at the boundary normal to \a bdry_normal_axis.
 *
 * The geometry of \a patch is that of the faces of component \a tangential_axis, as RobinBcCoefStrategy::setBcCoefs()
 * receives it for side-centered data. The corrected coefficients are (0, 1) and a value that includes du_norm/dx_tan;
 * the coefficients of faces with a velocity condition are unchanged. \a get_mu returns the viscosity at a face given
 * its traction datum g, and is evaluated only at TRACTION faces. \a patch_hierarchy must be set.
 */
void correct_traction_coefficients(SAMRAI::pdat::ArrayData<NDIM, double>& acoef_data,
                                   SAMRAI::pdat::ArrayData<NDIM, double>& bcoef_data,
                                   SAMRAI::pdat::ArrayData<NDIM, double>& gcoef_data,
                                   const SAMRAI::pdat::SideData<NDIM, double>& u_data,
                                   const SAMRAI::hier::Patch<NDIM>& patch,
                                   unsigned int bdry_normal_axis,
                                   bool bdry_is_lower,
                                   unsigned int tangential_axis,
                                   SAMRAI::solv::RobinBcCoefStrategy<NDIM>* normal_bc_coef,
                                   bool homogeneous_bc,
                                   const SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>>& patch_hierarchy,
                                   const std::function<double(const SAMRAI::hier::Index<NDIM>&, double)>& get_mu,
                                   double fill_time);

/*!
 * \brief Return the normal velocity on the face, farther from the boundary, of the ghost cell \a i_g outside the
 * physical boundary normal to \a bdry_normal_axis (the lower boundary if \a bdry_is_lower), such that the discrete
 * divergence of \a u_data vanishes in \a i_g. The function ignores \a u_data on that face.
 */
double get_divergence_free_ghost_value(const SAMRAI::pdat::SideData<NDIM, double>& u_data,
                                       const SAMRAI::hier::Index<NDIM>& i_g,
                                       unsigned int bdry_normal_axis,
                                       bool bdry_is_lower,
                                       const double* dx);

/*!
 * \brief Return whether any of \a u_bc_coefs is a StokesBcCoefStrategy with TRACTION conditions.
 */
bool has_normal_stress_term(const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& u_bc_coefs);

/*!
 * Return whether the TRACTION conditions of the velocity component with the Robin coefficient object \a comp_bc_coef
 * make its boundary data on \a bdry_box of \a patch at \a fill_time depend on the velocity: the component is tangential
 * to the box and a face that the fill sets has TRACTION coefficients.
 */
bool traction_data_depend_on_velocity(SAMRAI::solv::RobinBcCoefStrategy<NDIM>* comp_bc_coef,
                                      unsigned int comp_idx,
                                      const SAMRAI::hier::Patch<NDIM>& patch,
                                      const SAMRAI::hier::BoundaryBox<NDIM>& bdry_box,
                                      double fill_time);

/*!
 * \brief Return whether the Robin coefficient b of the velocity component \a comp_idx, evaluated by \a comp_bc_coef at
 * the faces of that component on \a bdry_box of \a patch at \a fill_time, is nonzero at any face. The test is exact.
 */
bool has_nonzero_robin_b(SAMRAI::solv::RobinBcCoefStrategy<NDIM>* comp_bc_coef,
                         unsigned int comp_idx,
                         const SAMRAI::hier::Patch<NDIM>& patch,
                         const SAMRAI::hier::BoundaryBox<NDIM>& bdry_box,
                         double fill_time);

/*!
 * \brief Return whether any side of the coarsest-level domain of \a grid_geom that is not periodic has TRACTION
 * conditions: whether a boundary condition object of \a u_bc_coefs that derives from IBTK::ExtendedRobinBcCoefStrategy
 * requires two ghost layers on a boundary box of that side (see requiresTwoGhostLayers()). The function evaluates the
 * coefficients on a temporary patch that spans the domain box, and needs no patch hierarchy. The domain must be a
 * single box.
 */
bool has_traction_boundary(const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
                           const SAMRAI::geom::CartesianGridGeometry<NDIM>& grid_geom);
} // namespace detail
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_ins_staggered_traction_stencil
