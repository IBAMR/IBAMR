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

#include <ibamr/INSHierarchyIntegrator.h>
#include <ibamr/INSStaggeredPhysicalBoundaryOperatorDivergenceFree.h>
#include <ibamr/private/PhysicalBoundarySchemeDivergenceFreeSide.h>

#include <ibtk/RobinPhysBdryPatchStrategy.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/PhysicalBoundaryScheme.h>

#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <IntVector.h>
#include <Patch.h>
#include <PatchDataFactory.h>
#include <PatchDescriptor.h>
#include <VariableDatabase.h>

#include <memory>
#include <set>
#include <utility>
#include <vector>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// PUBLIC ///////////////////////////////////////

INSStaggeredPhysicalBoundaryOperatorDivergenceFree::INSStaggeredPhysicalBoundaryOperatorDivergenceFree(
    const INSHierarchyIntegrator* const fluid_solver,
    const bool homogeneous_bc)
{
    auto scheme = std::make_unique<detail::PhysicalBoundarySchemeDivergenceFreeSide>(*fluid_solver);
    d_scheme = scheme.get();
    d_schemes.push_back(std::move(scheme));
    setPhysicalBcCoefs(fluid_solver->getRegisteredVelocityBoundaryConditions());
    setHomogeneousBc(homogeneous_bc);
    return;
} // INSStaggeredPhysicalBoundaryOperatorDivergenceFree

INSStaggeredPhysicalBoundaryOperatorDivergenceFree::~INSStaggeredPhysicalBoundaryOperatorDivergenceFree() = default;

void
INSStaggeredPhysicalBoundaryOperatorDivergenceFree::setMuPatchDataIndex(const int mu_interp_idx)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(mu_interp_idx == invalid_index ||
                (mu_interp_idx >= 0 &&
                 VariableDatabase<NDIM>::getDatabase()->getPatchDescriptor()->getPatchDataFactory(mu_interp_idx)));
#endif
    d_scheme->setMuPatchDataIndex(mu_interp_idx);
    return;
} // setMuPatchDataIndex

void
INSStaggeredPhysicalBoundaryOperatorDivergenceFree::setPhysicalBoundaryConditions(
    Patch<NDIM>& patch,
    const double fill_time,
    const IntVector<NDIM>& ghost_width_to_fill)
{
    IBTK::detail::set_physical_boundary_ghost_values(
        patch, d_patch_data_indices, d_schemes, d_bc_coefs, d_homogeneous_bc, fill_time, ghost_width_to_fill);
    return;
} // setPhysicalBoundaryConditions

IntVector<NDIM>
INSStaggeredPhysicalBoundaryOperatorDivergenceFree::getRefineOpStencilWidth() const
{
    return IBTK::detail::get_physical_boundary_refine_op_stencil_width(d_patch_data_indices, d_schemes);
} // getRefineOpStencilWidth

void
INSStaggeredPhysicalBoundaryOperatorDivergenceFree::accumulateFromPhysicalBoundaryData(
    Patch<NDIM>& patch,
    const double fill_time,
    const IntVector<NDIM>& ghost_width_to_fill)
{
    IBTK::detail::accumulate_physical_boundary_ghost_values(
        patch, d_patch_data_indices, d_schemes, d_bc_coefs, d_homogeneous_bc, fill_time, ghost_width_to_fill);
    return;
} // accumulateFromPhysicalBoundaryData

std::set<int>
INSStaggeredPhysicalBoundaryOperatorDivergenceFree::getOperatorCoefficientPatchDataIndices() const
{
    const int mu_interp_idx = d_scheme->getMuPatchDataIndex();
    return mu_interp_idx == invalid_index ? std::set<int>() : std::set<int>{ mu_interp_idx };
} // getOperatorCoefficientPatchDataIndices

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
