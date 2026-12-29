// ---------------------------------------------------------------------
//
// Copyright (c) 2014 - 2026 by the IBAMR developers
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

#include <ibtk/ExtendedRobinBcCoefStrategy.h>
#include <ibtk/PhysicalBoundaryUtilities.h>
#include <ibtk/private/depends_on_target_patch_data.h>

#include <tbox/Array.h>
#include <tbox/Utilities.h>

#include <ostream>
#include <string>
#include <vector>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

/////////////////////////////// PUBLIC ///////////////////////////////////////

void
ExtendedRobinBcCoefStrategy::setTargetPatchDataIndex(int target_data_idx)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(target_data_idx >= 0);
#endif
    d_target_data_idx = target_data_idx;
    return;
} // setTargetPatchDataIndex

void
ExtendedRobinBcCoefStrategy::clearTargetPatchDataIndex()
{
    d_target_data_idx = invalid_index;
    return;
} // clearTargetPatchDataIndex

void
ExtendedRobinBcCoefStrategy::setHomogeneousBc(bool homogeneous_bc)
{
    d_homogeneous_bc = homogeneous_bc;
    return;
} // setHomogeneousBc

bool
ExtendedRobinBcCoefStrategy::dependsOnTargetPatchData(const Patch<NDIM>& /*patch*/,
                                                      const BoundaryBox<NDIM>& /*bdry_box*/,
                                                      const double /*fill_time*/) const
{
    return false;
} // dependsOnTargetPatchData

bool
ExtendedRobinBcCoefStrategy::requiresTwoGhostLayers(const Patch<NDIM>& /*patch*/,
                                                    const BoundaryBox<NDIM>& /*bdry_box*/) const
{
    return false;
} // requiresTwoGhostLayers

/////////////////////////////// PROTECTED ////////////////////////////////////

/////////////////////////////// PRIVATE //////////////////////////////////////

namespace detail
{
bool
depends_on_target_patch_data(const RobinBcCoefStrategy<NDIM>* const bc_coef,
                             const Patch<NDIM>& patch,
                             const BoundaryBox<NDIM>& bdry_box,
                             const double fill_time)
{
    const auto p_extended_bc_coef = dynamic_cast<const ExtendedRobinBcCoefStrategy*>(bc_coef);
    return p_extended_bc_coef && p_extended_bc_coef->dependsOnTargetPatchData(patch, bdry_box, fill_time);
} // depends_on_target_patch_data

void
check_boundary_data_do_not_depend_on_patch_data(const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                                const Patch<NDIM>& patch,
                                                const double fill_time,
                                                const std::string& caller)
{
    const Array<BoundaryBox<NDIM>>& bdry_boxes = PhysicalBoundaryUtilities::getPhysicalBoundaryCodim1Boxes(patch);
    for (int n = 0; n < bdry_boxes.size(); ++n)
    {
        for (const auto& bc_coef : bc_coefs)
        {
            if (depends_on_target_patch_data(bc_coef, patch, bdry_boxes[n], fill_time))
            {
                TBOX_ERROR(caller << ":\n"
                                  << "  the boundary data of a boundary condition object depend on the patch data on "
                                     "the boundary box "
                                  << bdry_boxes[n].getBox() << " of the patch\n"
                                  << "  for TRACTION conditions, use INSStaggeredDivergenceFreePhysBdryOp; otherwise "
                                     "use boundary data that do not depend on the patch data\n");
            }
        }
    }
} // check_boundary_data_do_not_depend_on_patch_data
} // namespace detail

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
