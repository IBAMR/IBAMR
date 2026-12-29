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

#include <ibamr/private/ins_velocity_bc.h>

#include <ibtk/private/robin_bc_classification.h>

#include <tbox/Utilities.h>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
namespace detail
{
/////////////////////////////// PUBLIC ///////////////////////////////////////

VelocityBcType
classify_velocity_bc(const double a, const double b)
{
    const IBTK::detail::RobinBcType type = IBTK::detail::classify_robin_bc(a, b);
    if (type == IBTK::detail::RobinBcType::DIRICHLET && a == 1.0)
    {
        return VelocityBcType::VELOCITY;
    }
    if (type == IBTK::detail::RobinBcType::NEUMANN && b == 1.0)
    {
        return VelocityBcType::TRACTION;
    }
    TBOX_ERROR("classify_velocity_bc():\n"
               << "  unsupported velocity boundary condition coefficients (a, b) = (" << a << ", " << b << ")\n"
               << "  use (a, b) = (1, 0) to prescribe the velocity or (0, 1) to prescribe the traction\n");
    return VelocityBcType::VELOCITY;
} // classify_velocity_bc

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
