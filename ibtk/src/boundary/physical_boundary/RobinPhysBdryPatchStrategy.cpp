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

#include <ibtk/RobinPhysBdryPatchStrategy.h>
#include <ibtk/ibtk_utilities.h>

#include <Box.h>
#include <ComponentSelector.h>

#include <set>
#include <vector>

#include <ibtk/app_namespaces.h> // IWYU pragma: keep

namespace SAMRAI
{
namespace hier
{
template <int DIM>
class Patch;
} // namespace hier

namespace solv
{
template <int DIM>
class RobinBcCoefStrategy;
} // namespace solv
} // namespace SAMRAI

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

/////////////////////////////// PUBLIC ///////////////////////////////////////

void
RobinPhysBdryPatchStrategy::setPatchDataIndex(const int patch_data_index)
{
    std::set<int> patch_data_indices;
    patch_data_indices.insert(patch_data_index);
    setPatchDataIndices(patch_data_indices);
    return;
} // setPatchDataIndex

void
RobinPhysBdryPatchStrategy::setPatchDataIndices(const std::set<int>& patch_data_indices)
{
    for (const int patch_data_index : patch_data_indices)
    {
        if (!detail::has_uniform_ghost_cell_width(patch_data_index))
        {
            TBOX_ERROR("RobinPhysBdryPatchStrategy::setPatchDataIndices():\n"
                       << "  patch data for patch data index " << patch_data_index
                       << " does not have uniform ghost cell widths." << std::endl);
        }
    }
    d_patch_data_indices.clear();
    d_patch_data_indices = patch_data_indices;
    return;
} // setPatchDataIndices

void
RobinPhysBdryPatchStrategy::setPatchDataIndices(const ComponentSelector& patch_data_indices)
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
RobinPhysBdryPatchStrategy::setPhysicalBcCoef(RobinBcCoefStrategy<NDIM>* const bc_coef)
{
    setPhysicalBcCoefs(std::vector<RobinBcCoefStrategy<NDIM>*>(1, bc_coef));
    return;
} // setPhysicalBcCoef

void
RobinPhysBdryPatchStrategy::setPhysicalBcCoefs(const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs)
{
#if !defined(NDEBUG)
    for (unsigned int l = 0; l < bc_coefs.size(); ++l)
    {
        TBOX_ASSERT(bc_coefs[l]);
    }
#endif
    d_bc_coefs = bc_coefs;
    return;
} // setPhysicalBcCoefs

void
RobinPhysBdryPatchStrategy::setHomogeneousBc(bool homogeneous_bc)
{
    d_homogeneous_bc = homogeneous_bc;
    return;
} // setHomogeneousBc

bool
RobinPhysBdryPatchStrategy::getHomogeneousBc() const
{
    return d_homogeneous_bc;
} // getHomogeneousBc

void
RobinPhysBdryPatchStrategy::preprocessRefine(Patch<NDIM>& /*fine*/,
                                             const Patch<NDIM>& /*coarse*/,
                                             const Box<NDIM>& /*fine_box*/,
                                             const IntVector<NDIM>& /*ratio*/)
{
    // intentionally blank
    return;
} // preprocessRefine

void
RobinPhysBdryPatchStrategy::postprocessRefine(Patch<NDIM>& /*fine*/,
                                              const Patch<NDIM>& /*coarse*/,
                                              const Box<NDIM>& /*fine_box*/,
                                              const IntVector<NDIM>& /*ratio*/)
{
    // intentionally blank
    return;
} // postprocessRefine

void
RobinPhysBdryPatchStrategy::accumulateFromPhysicalBoundaryData(Patch<NDIM>& /*patch*/,
                                                               double /*fill_time*/,
                                                               const IntVector<NDIM>& /*ghost_width_to_fill*/)
{
    TBOX_ERROR("RobinPhysBdryPatchStrategy::accumulateFromPhysicalBoundaryData(): unimplemented\n");
    return;
} // accumulateFromPhysicalBoundaryData

void
RobinPhysBdryPatchStrategy::scaleSpreadDataAtPhysicalBoundaries(Patch<NDIM>& /*patch*/,
                                                                double /*fill_time*/,
                                                                const IntVector<NDIM>& /*ghost_width_to_fill*/)
{
    return;
} // scaleSpreadDataAtPhysicalBoundaries

void
RobinPhysBdryPatchStrategy::accumulateSpreadDataFromPhysicalBoundaries(Patch<NDIM>& patch,
                                                                       const double fill_time,
                                                                       const IntVector<NDIM>& ghost_width_to_fill)
{
    accumulateFromPhysicalBoundaryData(patch, fill_time, ghost_width_to_fill);
    scaleSpreadDataAtPhysicalBoundaries(patch, fill_time, ghost_width_to_fill);
    return;
} // accumulateSpreadDataFromPhysicalBoundaries

std::set<int>
RobinPhysBdryPatchStrategy::getOperatorCoefficientPatchDataIndices() const
{
    return {};
} // getOperatorCoefficientPatchDataIndices

/////////////////////////////// PROTECTED ////////////////////////////////////

/////////////////////////////// PRIVATE //////////////////////////////////////

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
