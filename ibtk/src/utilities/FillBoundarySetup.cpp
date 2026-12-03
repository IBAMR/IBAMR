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

#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/private/FillBoundarySetup.h>

#include <tbox/Utilities.h>

#include <string>
#include <utility>
#include <vector>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/////////////////////////////// PUBLIC ///////////////////////////////////////

bool
FillBoundarySetup::changed(const std::vector<HierarchyGhostCellInterpolation::InterpolationTransactionComponent>& comps)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!comps.empty());
#endif
    std::vector<std::string> extrap_types;
    std::vector<std::vector<bool>> null_robin_bc_coefs;
    for (const auto& comp : comps)
    {
        extrap_types.push_back(comp.d_phys_bdry_extrap_type);
        null_robin_bc_coefs.emplace_back();
        for (const auto* coef : comp.d_robin_bc_coefs)
        {
            null_robin_bc_coefs.back().push_back(!coef);
        }
    }
    if (extrap_types == d_extrap_types && null_robin_bc_coefs == d_null_robin_bc_coefs)
    {
        return false;
    }
    d_extrap_types = std::move(extrap_types);
    d_null_robin_bc_coefs = std::move(null_robin_bc_coefs);
    return true;
} // changed

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
