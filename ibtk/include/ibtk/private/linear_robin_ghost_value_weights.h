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

#ifndef included_IBTK_private_linear_robin_ghost_value_weights
#define included_IBTK_private_linear_robin_ghost_value_weights

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief The weights of the affine rule that sets one ghost value from the interior value that mirrors it across the
 * boundary and the coefficient g of a Robin boundary condition a u + b du/dn = g:
 *
 * u_ghost = interior_weight u_interior + g_weight g.
 */
struct GhostValueWeights
{
    double interior_weight = 0.0;
    double g_weight = 0.0;
};

/*!
 * \brief Return the weights of the rule by which PhysicalBoundarySchemeRobinLinearCell sets a value of cell-centered
 * data, and PhysicalBoundarySchemeRobinLinearSide a value of a tangential component of side-centered data, in ghost
 * layer ghost_layer at one location on the boundary, for the boundary condition coefficients a and b.
 *
 * The argument dx is the grid spacing normal to the boundary. Ghost layer 0 is the layer of ghost cells next to the
 * boundary, and ghost layer k mirrors the interior layer k cells inward from the cells next to the boundary. The
 * transpose of the rule adds interior_weight times the ghost value to that interior value.
 */
GhostValueWeights linear_robin_ghost_value_weights(double a, double b, double dx, int ghost_layer);
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_linear_robin_ghost_value_weights
