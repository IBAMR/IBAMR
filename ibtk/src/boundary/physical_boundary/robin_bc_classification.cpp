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

#include <ibtk/private/robin_bc_classification.h>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/////////////////////////////// PUBLIC ///////////////////////////////////////

RobinBcType
classify_robin_bc(const double a, const double b)
{
    if (b == 0.0 && a != 0.0)
    {
        return RobinBcType::DIRICHLET;
    }
    if (a == 0.0 && b != 0.0)
    {
        return RobinBcType::NEUMANN;
    }
    return RobinBcType::ROBIN;
} // classify_robin_bc
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
