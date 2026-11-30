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
#include <ibtk/private/centering_and_depth.h>

#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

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

CoarseDataExtensionOp::CoarseDataExtensionOp(const int data_idx,
                                             const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                             const bool homogeneous_bc,
                                             const bool extend_linearly)
    : d_data_idx(data_idx)
{
    if (extend_linearly)
    {
        auto op = std::make_unique<CartExtrapPhysBdryOp>(data_idx, "LINEAR");
        d_linear_op = op.get();
        d_op = std::move(op);
    }
    else if (get_centering_and_depth(data_idx).centering == DataCentering::CELL)
    {
        auto op = std::make_unique<CartCellRobinPhysBdryOp>(data_idx, bc_coefs, homogeneous_bc, "QUADRATIC");
        d_robin_op = op.get();
        d_op = std::move(op);
    }
    else
    {
        auto op = std::make_unique<CartSideRobinPhysBdryOp>(data_idx, bc_coefs, homogeneous_bc, "QUADRATIC");
        d_robin_op = op.get();
        d_side_robin_op = op.get();
        d_op = std::move(op);
    }
    return;
} // CoarseDataExtensionOp

CoarseDataExtensionOp::~CoarseDataExtensionOp() = default;

void
CoarseDataExtensionOp::reset(const int data_idx,
                             const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                             const bool homogeneous_bc)
{
    d_data_idx = data_idx;
    if (d_robin_op)
    {
        d_robin_op->setPatchDataIndex(data_idx);
        d_robin_op->setPhysicalBcCoefs(bc_coefs);
        d_robin_op->setHomogeneousBc(homogeneous_bc);
    }
    else
    {
        d_linear_op->setPatchDataIndex(data_idx);
    }
    return;
} // reset

void
CoarseDataExtensionOp::setHomogeneousBc(const bool homogeneous_bc)
{
    if (d_robin_op) d_robin_op->setHomogeneousBc(homogeneous_bc);
    return;
} // setHomogeneousBc

bool
CoarseDataExtensionOp::extendsLinearly() const
{
    return d_linear_op != nullptr;
} // extendsLinearly

void
CoarseDataExtensionOp::extend(Patch<NDIM>& coarse_patch, const double fill_time)
{
    // Linear extrapolation and the Robin value use layers 0 and 1, which exist on every temporary patch next to a
    // boundary.
    IntVector<NDIM> width = coarse_patch.getPatchData(d_data_idx)->getGhostCellWidth();
    width.min(IntVector<NDIM>(1));
    // Set the data at Dirichlet boundaries here: if the source differs from the destination, the pre-step of fillData()
    // sets these values only in the destination data.
    if (d_side_robin_op) d_side_robin_op->setDataAtDirichletBoundaries(coarse_patch, fill_time);
    d_op->setPhysicalBoundaryConditions(coarse_patch, fill_time, width);
    return;
} // extend

void
CoarseBoundaryDataExtension::setExtension(const int data_idx,
                                          const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                          const bool homogeneous_bc,
                                          const double fill_time,
                                          const bool extend_linearly)
{
    d_has_robin_coefs =
        std::any_of(bc_coefs.begin(), bc_coefs.end(), [](const RobinBcCoefStrategy<NDIM>* coef) { return coef; });
    d_fill_time = fill_time;
    if (!d_has_robin_coefs) return;
    if (!d_op)
    {
        d_op = std::make_unique<CoarseDataExtensionOp>(data_idx, bc_coefs, homogeneous_bc, extend_linearly);
    }
    else
    {
        TBOX_ASSERT(d_op->extendsLinearly() == extend_linearly);
        d_op->reset(data_idx, bc_coefs, homogeneous_bc);
    }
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
    if (!fine.inHierarchy() || !coarse.getPatchGeometry()->getTouchesRegularBoundary() || !d_has_robin_coefs) return;
    // The data of the temporary coarse patch, which SAMRAI passes as const, are scratch data of the schedule.
    d_op->extend(const_cast<Patch<NDIM>&>(coarse), d_fill_time);
    return;
} // postprocessRefine

/////////////////////////////// PROTECTED ////////////////////////////////////

/////////////////////////////// PRIVATE //////////////////////////////////////

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
