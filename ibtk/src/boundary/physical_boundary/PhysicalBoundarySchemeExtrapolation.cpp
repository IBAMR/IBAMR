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

#include <ibtk/PhysicalBoundaryUtilities.h>
#include <ibtk/private/PhysicalBoundarySchemeExtrapolation.h>

#include <tbox/Utilities.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <Box.h>
#include <CellData.h>
#include <EdgeData.h>
#include <EdgeGeometry.h>
#include <FaceData.h>
#include <FaceGeometry.h>
#include <Index.h>
#include <IntVector.h>
#include <NodeData.h>
#include <NodeGeometry.h>
#include <PatchData.h>
#include <SideData.h>
#include <SideGeometry.h>

#include <algorithm>
#include <cmath>
#include <optional>
#include <string>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
template <typename D, typename I>
inline double
compute_linear_extrap(D& patch_data, const I& i, const I& i_intr, const IntVector<NDIM>& i_shft, const int depth)
{
    double ret_val = patch_data(i_intr, depth);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        if (i_shft(d) != 0)
        {
            const I& i_intr0 = i_intr;
            I i_intr1 = i_intr;
            i_intr1(d) += i_shft(d);

            const double& f0 = patch_data(i_intr0, depth);
            const double& f1 = patch_data(i_intr1, depth);

            const double du = f0 - f1;
            const double delta = std::abs(i(d) - i_intr(d));

            ret_val += du * delta;
        }
    }
    return ret_val;
} // compute_linear_extrap

// Extrapolate quadratically along each direction normal to the boundary and return the mean. At a boundary of
// codimension 2 or 3, this uses the values already set at the boundaries of lower codimension.
template <typename D, typename I>
inline double
compute_quadratic_extrap(D& patch_data, const I& i, const I& i_intr, const IntVector<NDIM>& i_shft, const int depth)
{
    double sum = 0.0;
    int n_normal_directions = 0;
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        if (i_shft(d) != 0)
        {
            I i_intr0 = i;
            i_intr0(d) = i_intr(d);

            I i_intr1 = i_intr0;
            i_intr1(d) += i_shft(d);

            I i_intr2 = i_intr1;
            i_intr2(d) += i_shft(d);

            const double& f0 = patch_data(i_intr0, depth);
            const double& f1 = patch_data(i_intr1, depth);
            const double& f2 = patch_data(i_intr2, depth);

            const double x = std::abs(i(d) - i_intr(d));

            sum +=
                (1.0 / 2.0 * f2 - f1 + 1.0 / 2.0 * f0) * x * x + (1.0 / 2.0 * f2 - 2.0 * f1 + 3.0 / 2.0 * f0) * x + f0;
            ++n_normal_directions;
        }
    }
    return sum / n_normal_directions;
} // compute_quadratic_extrap

// Set the values of one component of data at the positions of index_box by extrapolation of the given order from the
// values at or inside the boundary of interior_box. The shift is +1 along each direction normal to a lower boundary, -1
// along each direction normal to an upper boundary, and 0 along the other directions.
void
extrapolate(const int order,
            ArrayData<NDIM, double>& data,
            const int depth,
            const Box<NDIM>& index_box,
            const Box<NDIM>& interior_box,
            const IntVector<NDIM>& i_shft)
{
    for (Box<NDIM>::Iterator b(index_box); b; b++)
    {
        const hier::Index<NDIM>& i = b();
        hier::Index<NDIM> i_intr = i;
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            if (i_shft(d) == +1)
            {
                i_intr(d) = interior_box.lower(d);
            }
            else if (i_shft(d) == -1)
            {
                i_intr(d) = interior_box.upper(d);
            }
        }

        // Perform constant, linear, or quadratic extrapolation.
        switch (order)
        {
        case 0:
            data(i, depth) = data(i_intr, depth);
            break;
        case 1:
            data(i, depth) = compute_linear_extrap(data, i, i_intr, i_shft, depth);
            break;
        case 2:
            data(i, depth) = compute_quadratic_extrap(data, i, i_intr, i_shft, depth);
            break;
        }
    }
} // extrapolate

// Return the shift of extrapolate() along each direction of the patch for the boundary box.
IntVector<NDIM>
get_normal_shift(const BoundaryBox<NDIM>& boundary_fill_box)
{
    const int location_index = boundary_fill_box.getLocationIndex();
    const int codim = boundary_fill_box.getBoundaryType();
    IntVector<NDIM> i_shft = 0;
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        if (PhysicalBoundaryUtilities::isLower(location_index, codim, d))
        {
            i_shft(d) = +1; // use interior data for extrapolation
        }
        else if (PhysicalBoundaryUtilities::isUpper(location_index, codim, d))
        {
            i_shft(d) = -1; // use interior data for extrapolation
        }
    }
    return i_shft;
} // get_normal_shift

// Return the ghost box of the patch data whose array is data. Along each array direction j, the array is indexed by the
// patch direction (first_direction + j) % NDIM.
Box<NDIM>
get_ghost_box(const ArrayData<NDIM, double>& data, const Box<NDIM>& patch_box, const int first_direction)
{
    IntVector<NDIM> ghost_width;
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        ghost_width(d) = patch_box.lower(d) - data.getBox().lower((d + NDIM - first_direction) % NDIM);
    }
    return Box<NDIM>::grow(patch_box, ghost_width);
} // get_ghost_box

} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

PhysicalBoundarySchemeExtrapolation::PhysicalBoundarySchemeExtrapolation(const int order) : d_order(order)
{
    // intentionally blank
} // PhysicalBoundarySchemeExtrapolation

int
PhysicalBoundarySchemeExtrapolation::getRefineOpStencilWidth(const int smallest_ghost_width,
                                                             const int /*largest_ghost_width*/) const
{
    return std::min(d_order, smallest_ghost_width);
} // getRefineOpStencilWidth

bool
PhysicalBoundarySchemeExtrapolation::usesCoefficients() const
{
    return false;
} // usesCoefficients

PhysicalBoundarySchemeExtrapolationCell::PhysicalBoundarySchemeExtrapolationCell(const int order)
    : PhysicalBoundarySchemeExtrapolation(order)
{
    // intentionally blank
} // PhysicalBoundarySchemeExtrapolationCell

PhysicalBoundarySchemeExtrapolationNode::PhysicalBoundarySchemeExtrapolationNode(const int order)
    : PhysicalBoundarySchemeExtrapolation(order)
{
    // intentionally blank
} // PhysicalBoundarySchemeExtrapolationNode

PhysicalBoundarySchemeExtrapolationSide::PhysicalBoundarySchemeExtrapolationSide(const int order)
    : PhysicalBoundarySchemeExtrapolation(order)
{
    // intentionally blank
} // PhysicalBoundarySchemeExtrapolationSide

PhysicalBoundarySchemeExtrapolationEdge::PhysicalBoundarySchemeExtrapolationEdge(const int order)
    : PhysicalBoundarySchemeExtrapolation(order)
{
    // intentionally blank
} // PhysicalBoundarySchemeExtrapolationEdge

PhysicalBoundarySchemeExtrapolationFace::PhysicalBoundarySchemeExtrapolationFace(const int order)
    : PhysicalBoundarySchemeExtrapolation(order)
{
    // intentionally blank
} // PhysicalBoundarySchemeExtrapolationFace

/////////////////////////////// PROTECTED ////////////////////////////////////

std::string
PhysicalBoundarySchemeExtrapolation::getName() const
{
    return d_order == 0 ? "CONSTANT" : d_order == 1 ? "LINEAR" : "QUADRATIC";
} // getName

int
PhysicalBoundarySchemeExtrapolation::getMinInwardLayers(const int /*ghost_width*/,
                                                        const bool /*normal_component*/,
                                                        const int max_stencil_width) const
{
    return std::min(d_order, max_stencil_width) + 1;
} // getMinInwardLayers

void
PhysicalBoundarySchemeExtrapolation::computeGhostValues(ArrayData<NDIM, double>& data,
                                                        const std::optional<int> axis,
                                                        const BoundaryBox<NDIM>& boundary_fill_box,
                                                        const int depth,
                                                        const BoundaryConditionCoefficients* const /*coefficients*/,
                                                        const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    extrapolateArray(data,
                     axis,
                     boundary_fill_box,
                     depth,
                     std::min(d_order, patch_geometry.max_stencil_width),
                     patch_geometry.patch_box);
} // computeGhostValues

void
PhysicalBoundarySchemeExtrapolation::computeEdgeAndCornerGhostValues(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    extrapolateArray(data,
                     axis,
                     boundary_fill_box,
                     depth,
                     std::min(d_order, patch_geometry.max_stencil_width),
                     patch_geometry.patch_box);
} // computeEdgeAndCornerGhostValues

/////////////////////////////// PRIVATE //////////////////////////////////////

bool
PhysicalBoundarySchemeExtrapolationCell::appliesTo(const PatchData<NDIM>& data) const
{
    return dynamic_cast<const CellData<NDIM, double>*>(&data) != nullptr;
} // appliesTo

void
PhysicalBoundarySchemeExtrapolationCell::extrapolateArray(ArrayData<NDIM, double>& data,
                                                          const std::optional<int> axis,
                                                          const BoundaryBox<NDIM>& boundary_fill_box,
                                                          const int depth,
                                                          const int order,
                                                          const Box<NDIM>& patch_box) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!axis);
#endif
    NULL_USE(axis);
    const Box<NDIM> ghost_box = get_ghost_box(data, patch_box, 0);
    extrapolate(
        order, data, depth, boundary_fill_box.getBox() * ghost_box, patch_box, get_normal_shift(boundary_fill_box));
} // extrapolateArray

bool
PhysicalBoundarySchemeExtrapolationNode::appliesTo(const PatchData<NDIM>& data) const
{
    return dynamic_cast<const NodeData<NDIM, double>*>(&data) != nullptr;
} // appliesTo

void
PhysicalBoundarySchemeExtrapolationNode::extrapolateArray(ArrayData<NDIM, double>& data,
                                                          const std::optional<int> axis,
                                                          const BoundaryBox<NDIM>& boundary_fill_box,
                                                          const int depth,
                                                          const int order,
                                                          const Box<NDIM>& patch_box) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!axis);
#endif
    NULL_USE(axis);
    const Box<NDIM> ghost_box = get_ghost_box(data, patch_box, 0);
    extrapolate(order,
                data,
                depth,
                NodeGeometry<NDIM>::toNodeBox(boundary_fill_box.getBox() * ghost_box),
                NodeGeometry<NDIM>::toNodeBox(patch_box),
                get_normal_shift(boundary_fill_box));
} // extrapolateArray

bool
PhysicalBoundarySchemeExtrapolationSide::appliesTo(const PatchData<NDIM>& data) const
{
    return dynamic_cast<const SideData<NDIM, double>*>(&data) != nullptr;
} // appliesTo

void
PhysicalBoundarySchemeExtrapolationSide::extrapolateArray(ArrayData<NDIM, double>& data,
                                                          const std::optional<int> axis,
                                                          const BoundaryBox<NDIM>& boundary_fill_box,
                                                          const int depth,
                                                          const int order,
                                                          const Box<NDIM>& patch_box) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(axis);
#endif
    const Box<NDIM> ghost_box = get_ghost_box(data, patch_box, 0);
    extrapolate(order,
                data,
                depth,
                SideGeometry<NDIM>::toSideBox(boundary_fill_box.getBox() * ghost_box, *axis),
                SideGeometry<NDIM>::toSideBox(patch_box, *axis),
                get_normal_shift(boundary_fill_box));
} // extrapolateArray

bool
PhysicalBoundarySchemeExtrapolationEdge::appliesTo(const PatchData<NDIM>& data) const
{
    return dynamic_cast<const EdgeData<NDIM, double>*>(&data) != nullptr;
} // appliesTo

void
PhysicalBoundarySchemeExtrapolationEdge::extrapolateArray(ArrayData<NDIM, double>& data,
                                                          const std::optional<int> axis,
                                                          const BoundaryBox<NDIM>& boundary_fill_box,
                                                          const int depth,
                                                          const int order,
                                                          const Box<NDIM>& patch_box) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(axis);
#endif
    const Box<NDIM> ghost_box = get_ghost_box(data, patch_box, 0);
    extrapolate(order,
                data,
                depth,
                EdgeGeometry<NDIM>::toEdgeBox(boundary_fill_box.getBox() * ghost_box, *axis),
                EdgeGeometry<NDIM>::toEdgeBox(patch_box, *axis),
                get_normal_shift(boundary_fill_box));
} // extrapolateArray

bool
PhysicalBoundarySchemeExtrapolationFace::appliesTo(const PatchData<NDIM>& data) const
{
    return dynamic_cast<const FaceData<NDIM, double>*>(&data) != nullptr;
} // appliesTo

void
PhysicalBoundarySchemeExtrapolationFace::extrapolateArray(ArrayData<NDIM, double>& data,
                                                          const std::optional<int> axis,
                                                          const BoundaryBox<NDIM>& boundary_fill_box,
                                                          const int depth,
                                                          const int order,
                                                          const Box<NDIM>& patch_box) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(axis);
#endif
    // The face-centered array of axis is indexed along array direction j by the patch direction (axis + j) % NDIM.
    const Box<NDIM> ghost_box = get_ghost_box(data, patch_box, *axis);
    const IntVector<NDIM> normal_shift = get_normal_shift(boundary_fill_box);
    IntVector<NDIM> i_shft;
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        i_shft((NDIM - *axis + d) % NDIM) = normal_shift(d);
    }
    extrapolate(order,
                data,
                depth,
                FaceGeometry<NDIM>::toFaceBox(boundary_fill_box.getBox() * ghost_box, *axis),
                FaceGeometry<NDIM>::toFaceBox(patch_box, *axis),
                i_shft);
} // extrapolateArray

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
