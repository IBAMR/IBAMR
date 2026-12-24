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

#include <ibtk/CartSideRobinPhysBdryOp.h>
#include <ibtk/RobinPhysBdryPatchStrategy.h>
#include <ibtk/private/PhysicalBoundaryGhostFill.h>

#include <tbox/Utilities.h>

#include <ComponentSelector.h>
#include <IntVector.h>
#include <Patch.h>
#include <RobinBcCoefStrategy.h>

#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// PUBLIC ///////////////////////////////////////

CartSideRobinPhysBdryOp::CartSideRobinPhysBdryOp()
    : RobinPhysBdryPatchStrategy(),
      d_fill(detail::make_robin_ghost_fill("CartSideRobinPhysBdryOp", d_type, detail::CoefficientDataCentering::SIDE))
{
    // intentionally blank
    return;
} // CartSideRobinPhysBdryOp

CartSideRobinPhysBdryOp::CartSideRobinPhysBdryOp(const int patch_data_index,
                                                 const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                                 const bool homogeneous_bc,
                                                 std::string type)
    : RobinPhysBdryPatchStrategy(),
      d_type(std::move(type)),
      d_fill(detail::make_robin_ghost_fill("CartSideRobinPhysBdryOp", d_type, detail::CoefficientDataCentering::SIDE))
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!bc_coefs.empty() && bc_coefs.size() % NDIM == 0);
#endif
    setPatchDataIndex(patch_data_index);
    setPhysicalBcCoefs(bc_coefs);
    setHomogeneousBc(homogeneous_bc);
    return;
} // CartSideRobinPhysBdryOp

CartSideRobinPhysBdryOp::CartSideRobinPhysBdryOp(const std::set<int>& patch_data_indices,
                                                 const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                                 const bool homogeneous_bc,
                                                 std::string type)
    : RobinPhysBdryPatchStrategy(),
      d_type(std::move(type)),
      d_fill(detail::make_robin_ghost_fill("CartSideRobinPhysBdryOp", d_type, detail::CoefficientDataCentering::SIDE))
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!bc_coefs.empty() && bc_coefs.size() % NDIM == 0);
#endif
    setPatchDataIndices(patch_data_indices);
    setPhysicalBcCoefs(bc_coefs);
    setHomogeneousBc(homogeneous_bc);
    return;
} // CartSideRobinPhysBdryOp

CartSideRobinPhysBdryOp::CartSideRobinPhysBdryOp(const ComponentSelector& patch_data_indices,
                                                 const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                                 const bool homogeneous_bc,
                                                 std::string type)
    : RobinPhysBdryPatchStrategy(),
      d_type(std::move(type)),
      d_fill(detail::make_robin_ghost_fill("CartSideRobinPhysBdryOp", d_type, detail::CoefficientDataCentering::SIDE))
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!bc_coefs.empty() && bc_coefs.size() % NDIM == 0);
#endif
    setPatchDataIndices(patch_data_indices);
    setPhysicalBcCoefs(bc_coefs);
    setHomogeneousBc(homogeneous_bc);
    return;
} // CartSideRobinPhysBdryOp

CartSideRobinPhysBdryOp::~CartSideRobinPhysBdryOp()
{
    // intentionally blank
    return;
} // ~CartSideRobinPhysBdryOp

void
CartSideRobinPhysBdryOp::setPhysicalBoundaryConditions(Patch<NDIM>& patch,
                                                       const double fill_time,
                                                       const IntVector<NDIM>& ghost_width_to_fill)
{
    d_fill->setState(d_patch_data_indices, d_bc_coefs, d_homogeneous_bc);
    d_fill->setPhysicalBoundaryConditions(patch, fill_time, ghost_width_to_fill);
    return;
} // setPhysicalBoundaryConditions

IntVector<NDIM>
CartSideRobinPhysBdryOp::getRefineOpStencilWidth() const
{
    d_fill->setState(d_patch_data_indices, d_bc_coefs, d_homogeneous_bc);
    return d_fill->getRefineOpStencilWidth();
} // getRefineOpStencilWidth

void
CartSideRobinPhysBdryOp::accumulateFromPhysicalBoundaryData(Patch<NDIM>& patch,
                                                            const double fill_time,
                                                            const IntVector<NDIM>& ghost_width_to_fill)
{
    d_fill->setState(d_patch_data_indices, d_bc_coefs, d_homogeneous_bc);
    d_fill->accumulateFromPhysicalBoundaryData(patch, fill_time, ghost_width_to_fill);
    return;
} // accumulateFromPhysicalBoundaryData

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
