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

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/private/ins_velocity_boundary_condition.h>

#include <ibtk/private/robin_boundary_condition_classification.h>

#include <tbox/Utilities.h>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
namespace detail
{
/////////////////////////////// PUBLIC ///////////////////////////////////////

VelocityBoundaryConditionType
classify_velocity_boundary_condition(const double a, const double b)
{
    const IBTK::detail::RobinBoundaryConditionType type = IBTK::detail::classify_robin_boundary_condition(a, b);
    if (type == IBTK::detail::RobinBoundaryConditionType::DIRICHLET && a == 1.0)
    {
        return VelocityBoundaryConditionType::VELOCITY;
    }
    if (type == IBTK::detail::RobinBoundaryConditionType::NEUMANN && b == 1.0)
    {
        return VelocityBoundaryConditionType::TRACTION;
    }
    TBOX_ERROR("classify_velocity_boundary_condition():\n"
               << "  unsupported velocity boundary condition coefficients (a, b) = (" << a << ", " << b << ")\n"
               << "  use (a, b) = (1, 0) to prescribe the velocity or (0, 1) to prescribe the traction\n");
    return VelocityBoundaryConditionType::VELOCITY;
} // classify_velocity_boundary_condition

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
