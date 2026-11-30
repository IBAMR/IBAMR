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

#include <ibtk/CartCellRobinPhysBdryOp.h>
#include <ibtk/CartExtrapPhysBdryOp.h>
#include <ibtk/CartSideRobinPhysBdryOp.h>
#include <ibtk/private/CoarseBoundaryDataExtension.h>

#include <tbox/Pointer.h>

#include <CellData.h>
#include <PatchData.h>
#include <PatchGeometry.h>

#include <algorithm>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/////////////////////////////// PUBLIC ///////////////////////////////////////

void
extend_coarse_data(Patch<NDIM>& coarse_patch,
                   const int data_idx,
                   const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                   const bool homogeneous_bc,
                   const double fill_time,
                   const bool extend_linearly)
{
    // Linear extrapolation and the Robin value use layers 0 and 1, which exist on every temporary patch next to a
    // boundary.
    Pointer<PatchData<NDIM>> coarse_data = coarse_patch.getPatchData(data_idx);
    IntVector<NDIM> width = coarse_data->getGhostCellWidth();
    width.min(IntVector<NDIM>(1));
    if (extend_linearly)
    {
        CartExtrapPhysBdryOp op(data_idx, "LINEAR");
        op.setPhysicalBoundaryConditions(coarse_patch, fill_time, width);
    }
    else if (Pointer<CellData<NDIM, double>>(coarse_data))
    {
        CartCellRobinPhysBdryOp op(data_idx, bc_coefs, homogeneous_bc, "QUADRATIC");
        op.setPhysicalBoundaryConditions(coarse_patch, fill_time, width);
    }
    else
    {
        CartSideRobinPhysBdryOp op(data_idx, bc_coefs, homogeneous_bc, "QUADRATIC");
        // Set the data at Dirichlet boundaries here: if the source differs from the destination, a fill sets these
        // values only in the destination data.
        op.setDataAtDirichletBoundaries(coarse_patch, fill_time);
        op.setPhysicalBoundaryConditions(coarse_patch, fill_time, width);
    }
    return;
} // extend_coarse_data

void
CoarseBoundaryDataExtension::setExtension(const int data_idx,
                                          const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                          const bool homogeneous_bc,
                                          const double fill_time,
                                          const bool extend_linearly)
{
    d_data_idx = data_idx;
    d_bc_coefs = bc_coefs;
    d_homogeneous_bc = homogeneous_bc;
    d_fill_time = fill_time;
    d_extend_linearly = extend_linearly;
    return;
} // setExtension

void
CoarseBoundaryDataExtension::setPhysicalBoundaryConditions(Patch<NDIM>& /*patch*/,
                                                           const double /*fill_time*/,
                                                           const IntVector<NDIM>& /*ghost_width_to_fill*/)
{
    // intentionally blank
    return;
} // setPhysicalBoundaryConditions

IntVector<NDIM>
CoarseBoundaryDataExtension::getRefineOpStencilWidth() const
{
    return IntVector<NDIM>(1);
} // getRefineOpStencilWidth

void
CoarseBoundaryDataExtension::preprocessRefine(Patch<NDIM>& /*fine*/,
                                              const Patch<NDIM>& /*coarse*/,
                                              const Box<NDIM>& /*fine_box*/,
                                              const IntVector<NDIM>& /*ratio*/)
{
    // intentionally blank
    return;
} // preprocessRefine

void
CoarseBoundaryDataExtension::postprocessRefine(Patch<NDIM>& fine,
                                               const Patch<NDIM>& coarse,
                                               const Box<NDIM>& /*fine_box*/,
                                               const IntVector<NDIM>& /*ratio*/)
{
    // Interpolation from coarse data occurs only on patches of the hierarchy. As in HierarchyGhostCellInterpolation,
    // only components with Robin coefficients are extended.
    if (!fine.inHierarchy() || !coarse.getPatchGeometry()->getTouchesRegularBoundary() ||
        std::none_of(d_bc_coefs.begin(), d_bc_coefs.end(), [](const auto* coef) { return coef != nullptr; }))
    {
        return;
    }
    // The data of the temporary coarse patch, which SAMRAI passes as const, are scratch data of the schedule.
    extend_coarse_data(
        const_cast<Patch<NDIM>&>(coarse), d_data_idx, d_bc_coefs, d_homogeneous_bc, d_fill_time, d_extend_linearly);
    return;
} // postprocessRefine

/////////////////////////////// PROTECTED ////////////////////////////////////

/////////////////////////////// PRIVATE //////////////////////////////////////

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
