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

#include <ibtk/CartExtrapPhysBdryOp.h>
#include <ibtk/private/PhysicalBoundaryGhostFill.h>
#include <ibtk/private/physical_boundary_geometry.h>

#include <ComponentSelector.h>
#include <IntVector.h>
#include <Patch.h>

#include <memory>
#include <set>
#include <string>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// PUBLIC ///////////////////////////////////////

CartExtrapPhysBdryOp::CartExtrapPhysBdryOp()
    : d_fill(std::make_unique<detail::PhysicalBoundaryGhostFill>(
          "CartExtrapPhysBdryOp",
          detail::make_extrapolation_physical_boundary_scheme("CONSTANT")))
{
    // intentionally blank
    return;
} // CartExtrapPhysBdryOp

CartExtrapPhysBdryOp::CartExtrapPhysBdryOp(const int patch_data_index, const std::string& extrap_type)
    : d_fill(std::make_unique<detail::PhysicalBoundaryGhostFill>(
          "CartExtrapPhysBdryOp",
          detail::make_extrapolation_physical_boundary_scheme(extrap_type)))
{
    setPatchDataIndex(patch_data_index);
    return;
} // CartExtrapPhysBdryOp

CartExtrapPhysBdryOp::CartExtrapPhysBdryOp(const std::set<int>& patch_data_indices, const std::string& extrap_type)
    : d_fill(std::make_unique<detail::PhysicalBoundaryGhostFill>(
          "CartExtrapPhysBdryOp",
          detail::make_extrapolation_physical_boundary_scheme(extrap_type)))
{
    setPatchDataIndices(patch_data_indices);
    return;
} // CartExtrapPhysBdryOp

CartExtrapPhysBdryOp::CartExtrapPhysBdryOp(const ComponentSelector& patch_data_indices, const std::string& extrap_type)
    : d_fill(std::make_unique<detail::PhysicalBoundaryGhostFill>(
          "CartExtrapPhysBdryOp",
          detail::make_extrapolation_physical_boundary_scheme(extrap_type)))
{
    setPatchDataIndices(patch_data_indices);
    return;
} // CartExtrapPhysBdryOp

CartExtrapPhysBdryOp::~CartExtrapPhysBdryOp()
{
    // intentionally blank
    return;
} // ~CartExtrapPhysBdryOp

void
CartExtrapPhysBdryOp::setPatchDataIndex(const int patch_data_index)
{
    d_fill->setPatchDataIndex(patch_data_index);
    return;
} // setPatchDataIndex

void
CartExtrapPhysBdryOp::setPatchDataIndices(const std::set<int>& patch_data_indices)
{
    d_fill->setPatchDataIndices(patch_data_indices);
    return;
} // setPatchDataIndices

void
CartExtrapPhysBdryOp::setPatchDataIndices(const ComponentSelector& patch_data_indices)
{
    std::set<int> patch_data_index_set;
    for (int l = 0; l < patch_data_indices.getSize(); ++l)
    {
        if (patch_data_indices.isSet(l))
        {
            const int patch_data_index = l;
            patch_data_index_set.insert(patch_data_index);
        }
    }
    setPatchDataIndices(patch_data_index_set);
    return;
} // setPatchDataIndices

void
CartExtrapPhysBdryOp::setExtrapolationType(const std::string& extrap_type)
{
    // Ensure that the extrapolation type is supported by this class.
    d_fill->setScheme(detail::make_extrapolation_physical_boundary_scheme(extrap_type));
    return;
} // setExtrapolationType

void
CartExtrapPhysBdryOp::setPhysicalBoundaryConditions(Patch<NDIM>& patch,
                                                    const double fill_time,
                                                    const IntVector<NDIM>& ghost_width_to_fill)
{
    d_fill->setPhysicalBoundaryConditions(patch, fill_time, ghost_width_to_fill);
    return;
} // setPhysicalBoundaryConditions

IntVector<NDIM>
CartExtrapPhysBdryOp::getRefineOpStencilWidth() const
{
    return d_fill->getRefineOpStencilWidth();
} // getRefineOpStencilWidth

void
CartExtrapPhysBdryOp::preprocessRefine(Patch<NDIM>& /*fine*/,
                                       const Patch<NDIM>& /*coarse*/,
                                       const Box<NDIM>& /*fine_box*/,
                                       const IntVector<NDIM>& /*ratio*/)
{
    // intentionally blank
    return;
} // preprocessRefine

void
CartExtrapPhysBdryOp::postprocessRefine(Patch<NDIM>& /*fine*/,
                                        const Patch<NDIM>& /*coarse*/,
                                        const Box<NDIM>& /*fine_box*/,
                                        const IntVector<NDIM>& /*ratio*/)
{
    // intentionally blank
    return;
} // postprocessRefine

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
