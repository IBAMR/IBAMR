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
#include <ibtk/private/PhysicalBoundaryScheme.h>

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
{
    setExtrapolationType("CONSTANT");
    return;
} // CartExtrapPhysBdryOp

CartExtrapPhysBdryOp::CartExtrapPhysBdryOp(const int patch_data_index, const std::string& extrap_type)
{
    setPatchDataIndex(patch_data_index);
    setExtrapolationType(extrap_type);
    return;
} // CartExtrapPhysBdryOp

CartExtrapPhysBdryOp::CartExtrapPhysBdryOp(const std::set<int>& patch_data_indices, const std::string& extrap_type)
{
    setPatchDataIndices(patch_data_indices);
    setExtrapolationType(extrap_type);
    return;
} // CartExtrapPhysBdryOp

CartExtrapPhysBdryOp::CartExtrapPhysBdryOp(const ComponentSelector& patch_data_indices, const std::string& extrap_type)
{
    setPatchDataIndices(patch_data_indices);
    setExtrapolationType(extrap_type);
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
    d_patch_data_indices.clear();
    d_patch_data_indices.insert(patch_data_index);
    return;
} // setPatchDataIndex

void
CartExtrapPhysBdryOp::setPatchDataIndices(const std::set<int>& patch_data_indices)
{
    d_patch_data_indices = patch_data_indices;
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
    d_schemes = detail::make_extrapolation_schemes(extrap_type);
    return;
} // setExtrapolationType

void
CartExtrapPhysBdryOp::setMaximumStencilWidth(const int max_stencil_width)
{
    d_max_stencil_width = max_stencil_width;
    return;
} // setMaximumStencilWidth

void
CartExtrapPhysBdryOp::setPhysicalBoundaryConditions(Patch<NDIM>& patch,
                                                    const double fill_time,
                                                    const IntVector<NDIM>& ghost_width_to_fill)
{
    detail::set_physical_boundary_ghost_values(
        patch, d_patch_data_indices, d_schemes, {}, false, fill_time, ghost_width_to_fill, d_max_stencil_width);
    return;
} // setPhysicalBoundaryConditions

IntVector<NDIM>
CartExtrapPhysBdryOp::getRefineOpStencilWidth() const
{
    return detail::get_physical_boundary_refine_op_stencil_width(d_patch_data_indices, d_schemes, d_max_stencil_width);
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
