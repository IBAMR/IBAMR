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

#ifndef included_IBTK_private_robin_boundary_condition_classification
#define included_IBTK_private_robin_boundary_condition_classification

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief The kind of condition that the coefficients (a, b) of a Robin condition a*u + b*du/dn = g impose.
 */
enum class RobinBoundaryConditionType
{
    /*! The value is prescribed: b == 0 and a != 0. */
    DIRICHLET,
    /*! The normal derivative is prescribed: a == 0 and b != 0. */
    NEUMANN,
    /*! Any other coefficients. */
    ROBIN
};

/*!
 * \brief Return the kind of condition that the Robin coefficients (a, b) impose. The tests of the coefficients are
 * exact.
 */
RobinBoundaryConditionType classify_robin_boundary_condition(double a, double b);
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_robin_boundary_condition_classification
