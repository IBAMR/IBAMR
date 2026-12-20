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

#include <ibtk/CartCellRobinPhysBdryOp.h>
#include <ibtk/RobinPhysBdryPatchStrategy.h>
#include <ibtk/private/PhysicalBoundaryGhostFill.h>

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

CartCellRobinPhysBdryOp::CartCellRobinPhysBdryOp()
    : RobinPhysBdryPatchStrategy(),
      d_fill(detail::make_robin_ghost_fill("CartCellRobinPhysBdryOp", d_type, detail::CoefficientDataCentering::CELL))
{
    // intentionally blank
    return;
} // CartCellRobinPhysBdryOp

CartCellRobinPhysBdryOp::CartCellRobinPhysBdryOp(const int patch_data_index,
                                                 RobinBcCoefStrategy<NDIM>* const bc_coef,
                                                 const bool homogeneous_bc,
                                                 std::string type)
    : RobinPhysBdryPatchStrategy(),
      d_type(std::move(type)),
      d_fill(detail::make_robin_ghost_fill("CartCellRobinPhysBdryOp", d_type, detail::CoefficientDataCentering::CELL))
{
    setPatchDataIndex(patch_data_index);
    setPhysicalBcCoef(bc_coef);
    setHomogeneousBc(homogeneous_bc);
    return;
} // CartCellRobinPhysBdryOp

CartCellRobinPhysBdryOp::CartCellRobinPhysBdryOp(const std::set<int>& patch_data_indices,
                                                 RobinBcCoefStrategy<NDIM>* const bc_coef,
                                                 const bool homogeneous_bc,
                                                 std::string type)
    : RobinPhysBdryPatchStrategy(),
      d_type(std::move(type)),
      d_fill(detail::make_robin_ghost_fill("CartCellRobinPhysBdryOp", d_type, detail::CoefficientDataCentering::CELL))
{
    setPatchDataIndices(patch_data_indices);
    setPhysicalBcCoef(bc_coef);
    setHomogeneousBc(homogeneous_bc);
    return;
} // CartCellRobinPhysBdryOp

CartCellRobinPhysBdryOp::CartCellRobinPhysBdryOp(const ComponentSelector& patch_data_indices,
                                                 RobinBcCoefStrategy<NDIM>* const bc_coef,
                                                 const bool homogeneous_bc,
                                                 std::string type)
    : RobinPhysBdryPatchStrategy(),
      d_type(std::move(type)),
      d_fill(detail::make_robin_ghost_fill("CartCellRobinPhysBdryOp", d_type, detail::CoefficientDataCentering::CELL))
{
    setPatchDataIndices(patch_data_indices);
    setPhysicalBcCoef(bc_coef);
    setHomogeneousBc(homogeneous_bc);
    return;
} // CartCellRobinPhysBdryOp

CartCellRobinPhysBdryOp::CartCellRobinPhysBdryOp(const int patch_data_index,
                                                 const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                                 const bool homogeneous_bc,
                                                 std::string type)
    : RobinPhysBdryPatchStrategy(),
      d_type(std::move(type)),
      d_fill(detail::make_robin_ghost_fill("CartCellRobinPhysBdryOp", d_type, detail::CoefficientDataCentering::CELL))
{
    setPatchDataIndex(patch_data_index);
    setPhysicalBcCoefs(bc_coefs);
    setHomogeneousBc(homogeneous_bc);
    return;
} // CartCellRobinPhysBdryOp

CartCellRobinPhysBdryOp::CartCellRobinPhysBdryOp(const std::set<int>& patch_data_indices,
                                                 const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                                 const bool homogeneous_bc,
                                                 std::string type)
    : RobinPhysBdryPatchStrategy(),
      d_type(std::move(type)),
      d_fill(detail::make_robin_ghost_fill("CartCellRobinPhysBdryOp", d_type, detail::CoefficientDataCentering::CELL))
{
    setPatchDataIndices(patch_data_indices);
    setPhysicalBcCoefs(bc_coefs);
    setHomogeneousBc(homogeneous_bc);
    return;
} // CartCellRobinPhysBdryOp

CartCellRobinPhysBdryOp::CartCellRobinPhysBdryOp(const ComponentSelector& patch_data_indices,
                                                 const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                                 const bool homogeneous_bc,
                                                 std::string type)
    : RobinPhysBdryPatchStrategy(),
      d_type(std::move(type)),
      d_fill(detail::make_robin_ghost_fill("CartCellRobinPhysBdryOp", d_type, detail::CoefficientDataCentering::CELL))
{
    setPatchDataIndices(patch_data_indices);
    setPhysicalBcCoefs(bc_coefs);
    setHomogeneousBc(homogeneous_bc);
    return;
} // CartCellRobinPhysBdryOp

CartCellRobinPhysBdryOp::~CartCellRobinPhysBdryOp()
{
    // intentionally blank
    return;
} // ~CartCellRobinPhysBdryOp

void
CartCellRobinPhysBdryOp::setPhysicalBoundaryConditions(Patch<NDIM>& patch,
                                                       const double fill_time,
                                                       const IntVector<NDIM>& ghost_width_to_fill)
{
    d_fill->setState(d_patch_data_indices, d_bc_coefs, d_homogeneous_bc);
    d_fill->setPhysicalBoundaryConditions(patch, fill_time, ghost_width_to_fill);
    return;
} // setPhysicalBoundaryConditions

IntVector<NDIM>
CartCellRobinPhysBdryOp::getRefineOpStencilWidth() const
{
    d_fill->setState(d_patch_data_indices, d_bc_coefs, d_homogeneous_bc);
    return d_fill->getRefineOpStencilWidth();
} // getRefineOpStencilWidth

void
CartCellRobinPhysBdryOp::accumulateFromPhysicalBoundaryData(Patch<NDIM>& patch,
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
