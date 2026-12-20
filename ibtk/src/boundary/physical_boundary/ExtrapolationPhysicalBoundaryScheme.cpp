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

#include <ibtk/PhysicalBoundaryScheme.h>
#include <ibtk/PhysicalBoundaryUtilities.h>

#include <Box.h>
#include <CellData.h>
#include <CellIterator.h>
#include <EdgeData.h>
#include <EdgeIndex.h>
#include <EdgeIterator.h>
#include <FaceData.h>
#include <FaceIndex.h>
#include <FaceIterator.h>
#include <IntVector.h>
#include <NodeData.h>
#include <NodeIndex.h>
#include <NodeIterator.h>
#include <SideData.h>
#include <SideIndex.h>
#include <SideIterator.h>

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <string>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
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
void
extrapolate_cell(const int stencil_width,
                 CellData<NDIM, double>& data,
                 const int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box)
{
    CellData<NDIM, double>* const patch_data = &data;
    const Box<NDIM>& patch_box = patch_data->getBox();
    const hier::Index<NDIM>& patch_lower = patch_box.lower();
    const hier::Index<NDIM>& patch_upper = patch_box.upper();
    const Box<NDIM>& ghost_box = patch_data->getGhostBox();
    const Box<NDIM>& bdry_fill_box = boundary_fill_box.box;
    const unsigned int location_index = boundary_fill_box.location_index;
    const int codim = boundary_fill_box.codim;
#if (NDIM == 2)
    const std::array<bool, NDIM> is_lower = { { PhysicalBoundaryUtilities::isLower(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 1) } };
    const std::array<bool, NDIM> is_upper = { { PhysicalBoundaryUtilities::isUpper(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 1) } };
#endif
#if (NDIM == 3)
    const std::array<bool, NDIM> is_lower = { { PhysicalBoundaryUtilities::isLower(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 1),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 2) } };
    const std::array<bool, NDIM> is_upper = { { PhysicalBoundaryUtilities::isUpper(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 1),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 2) } };
#endif
    // Loop over the boundary box indices and compute the nearest
    // interior index.
    for (CellIterator<NDIM> b(bdry_fill_box * ghost_box); b; b++)
    {
        const CellIndex<NDIM>& i = b();
        CellIndex<NDIM> i_intr = i;
        IntVector<NDIM> i_shft = 0;
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            if (is_lower[d])
            {
                i_intr(d) = patch_lower(d);
                i_shft(d) = +1; // use interior data for extrapolation
            }
            else if (is_upper[d])
            {
                i_intr(d) = patch_upper(d);
                i_shft(d) = -1; // use interior data for extrapolation
            }
        }

        // Perform constant, linear, or quadratic extrapolation.
        switch (stencil_width)
        {
        case 0:
            (*patch_data)(i, depth) = (*patch_data)(i_intr, depth);
            break;
        case 1:
            (*patch_data)(i, depth) = compute_linear_extrap(*patch_data, i, i_intr, i_shft, depth);
            break;
        case 2:
            (*patch_data)(i, depth) = compute_quadratic_extrap(*patch_data, i, i_intr, i_shft, depth);
            break;
        }
    }
}

void
extrapolate_edge(const int stencil_width,
                 EdgeData<NDIM, double>& data,
                 const int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box)
{
    EdgeData<NDIM, double>* const patch_data = &data;
    const Box<NDIM>& patch_box = patch_data->getBox();
    const hier::Index<NDIM>& patch_lower = patch_box.lower();
    const hier::Index<NDIM>& patch_upper = patch_box.upper();
    const Box<NDIM>& ghost_box = patch_data->getGhostBox();
    const Box<NDIM>& bdry_fill_box = boundary_fill_box.box;
    const unsigned int location_index = boundary_fill_box.location_index;
    const int codim = boundary_fill_box.codim;
#if (NDIM == 2)
    const std::array<bool, NDIM> is_lower = { { PhysicalBoundaryUtilities::isLower(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 1) } };
    const std::array<bool, NDIM> is_upper = { { PhysicalBoundaryUtilities::isUpper(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 1) } };
#endif
#if (NDIM == 3)
    const std::array<bool, NDIM> is_lower = { { PhysicalBoundaryUtilities::isLower(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 1),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 2) } };
    const std::array<bool, NDIM> is_upper = { { PhysicalBoundaryUtilities::isUpper(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 1),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 2) } };
#endif
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        for (EdgeIterator<NDIM> b(bdry_fill_box * ghost_box, axis); b; b++)
        {
            const EdgeIndex<NDIM> i = b();
            EdgeIndex<NDIM> i_bdry = i;
            IntVector<NDIM> i_shft = 0;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                if (is_lower[d])
                {
                    i_bdry(d) = patch_lower(d);
                    i_shft(d) = +1; // use interior data for extrapolation
                }
                else if (is_upper[d])
                {
                    // Edge-centered data are cell-centered along the edge and node-centered in the
                    // other directions.
                    if (axis == d)
                    {
                        i_bdry(d) = patch_upper(d);
                    }
                    else
                    {
                        i_bdry(d) = patch_upper(d) + 1;
                    }
                    i_shft(d) = -1; // use interior data for extrapolation
                }
            }

            // Perform constant, linear, or quadratic extrapolation.
            switch (stencil_width)
            {
            case 0:
                (*patch_data)(i, depth) = (*patch_data)(i_bdry, depth);
                break;
            case 1:
                (*patch_data)(i, depth) = compute_linear_extrap(*patch_data, i, i_bdry, i_shft, depth);
                break;
            case 2:
                (*patch_data)(i, depth) = compute_quadratic_extrap(*patch_data, i, i_bdry, i_shft, depth);
                break;
            }
        }
    }
}

void
extrapolate_face(const int stencil_width,
                 FaceData<NDIM, double>& data,
                 const int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box)
{
    FaceData<NDIM, double>* const patch_data = &data;
    const Box<NDIM>& patch_box = patch_data->getBox();
    const hier::Index<NDIM>& patch_lower = patch_box.lower();
    const hier::Index<NDIM>& patch_upper = patch_box.upper();
    const Box<NDIM>& ghost_box = patch_data->getGhostBox();
    const Box<NDIM>& bdry_fill_box = boundary_fill_box.box;
    const unsigned int location_index = boundary_fill_box.location_index;
    const int codim = boundary_fill_box.codim;
#if (NDIM == 2)
    const std::array<bool, NDIM> is_lower = { { PhysicalBoundaryUtilities::isLower(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 1) } };
    const std::array<bool, NDIM> is_upper = { { PhysicalBoundaryUtilities::isUpper(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 1) } };
#endif
#if (NDIM == 3)
    const std::array<bool, NDIM> is_lower = { { PhysicalBoundaryUtilities::isLower(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 1),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 2) } };
    const std::array<bool, NDIM> is_upper = { { PhysicalBoundaryUtilities::isUpper(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 1),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 2) } };
#endif
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        for (FaceIterator<NDIM> b(bdry_fill_box * ghost_box, axis); b; b++)
        {
            const FaceIndex<NDIM> i = b();
            FaceIndex<NDIM> i_bdry = i;
            IntVector<NDIM> i_shft = 0;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                if (is_lower[d])
                {
                    i_bdry((NDIM - axis + d) % NDIM) = patch_lower(d);
                    i_shft((NDIM - axis + d) % NDIM) = +1; // use interior data for extrapolation
                }
                else if (is_upper[d])
                {
                    if (axis != d)
                    {
                        i_bdry((NDIM - axis + d) % NDIM) = patch_upper(d);
                    }
                    else
                    {
                        i_bdry((NDIM - axis + d) % NDIM) = patch_upper(d) + 1;
                    }
                    i_shft((NDIM - axis + d) % NDIM) = -1; // use interior data for extrapolation
                }
            }

            // Perform constant, linear, or quadratic extrapolation.
            switch (stencil_width)
            {
            case 0:
                (*patch_data)(i, depth) = (*patch_data)(i_bdry, depth);
                break;
            case 1:
                (*patch_data)(i, depth) = compute_linear_extrap(*patch_data, i, i_bdry, i_shft, depth);
                break;
            case 2:
                (*patch_data)(i, depth) = compute_quadratic_extrap(*patch_data, i, i_bdry, i_shft, depth);
                break;
            }
        }
    }
}

void
extrapolate_node(const int stencil_width,
                 NodeData<NDIM, double>& data,
                 const int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box)
{
    NodeData<NDIM, double>* const patch_data = &data;
    const Box<NDIM>& patch_box = patch_data->getBox();
    const hier::Index<NDIM>& patch_lower = patch_box.lower();
    const hier::Index<NDIM>& patch_upper = patch_box.upper();
    const Box<NDIM>& ghost_box = patch_data->getGhostBox();
    const Box<NDIM>& bdry_fill_box = boundary_fill_box.box;
    const unsigned int location_index = boundary_fill_box.location_index;
    const int codim = boundary_fill_box.codim;
#if (NDIM == 2)
    const std::array<bool, NDIM> is_lower = { { PhysicalBoundaryUtilities::isLower(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 1) } };
    const std::array<bool, NDIM> is_upper = { { PhysicalBoundaryUtilities::isUpper(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 1) } };
#endif
#if (NDIM == 3)
    const std::array<bool, NDIM> is_lower = { { PhysicalBoundaryUtilities::isLower(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 1),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 2) } };
    const std::array<bool, NDIM> is_upper = { { PhysicalBoundaryUtilities::isUpper(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 1),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 2) } };
#endif
    // Loop over the boundary box indices and compute the
    // nearest interior index.
    for (NodeIterator<NDIM> b(bdry_fill_box * ghost_box); b; b++)
    {
        const NodeIndex<NDIM>& i = b();
        NodeIndex<NDIM> i_bdry = i;
        IntVector<NDIM> i_shft = 0;
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            if (is_lower[d])
            {
                i_bdry(d) = patch_lower(d);
                i_shft(d) = +1; // use interior data for extrapolation
            }
            else if (is_upper[d])
            {
                i_bdry(d) = patch_upper(d) + 1;
                i_shft(d) = -1; // use interior data for extrapolation
            }
        }

        // Perform constant, linear, or quadratic extrapolation.
        switch (stencil_width)
        {
        case 0:
            (*patch_data)(i, depth) = (*patch_data)(i_bdry, depth);
            break;
        case 1:
            (*patch_data)(i, depth) = compute_linear_extrap(*patch_data, i, i_bdry, i_shft, depth);
            break;
        case 2:
            (*patch_data)(i, depth) = compute_quadratic_extrap(*patch_data, i, i_bdry, i_shft, depth);
            break;
        }
    }
}

void
extrapolate_side(const int stencil_width,
                 SideData<NDIM, double>& data,
                 const int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box)
{
    SideData<NDIM, double>* const patch_data = &data;
    const Box<NDIM>& patch_box = patch_data->getBox();
    const hier::Index<NDIM>& patch_lower = patch_box.lower();
    const hier::Index<NDIM>& patch_upper = patch_box.upper();
    const Box<NDIM>& ghost_box = patch_data->getGhostBox();
    const Box<NDIM>& bdry_fill_box = boundary_fill_box.box;
    const unsigned int location_index = boundary_fill_box.location_index;
    const int codim = boundary_fill_box.codim;
#if (NDIM == 2)
    const std::array<bool, NDIM> is_lower = { { PhysicalBoundaryUtilities::isLower(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 1) } };
    const std::array<bool, NDIM> is_upper = { { PhysicalBoundaryUtilities::isUpper(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 1) } };
#endif
#if (NDIM == 3)
    const std::array<bool, NDIM> is_lower = { { PhysicalBoundaryUtilities::isLower(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 1),
                                                PhysicalBoundaryUtilities::isLower(location_index, codim, 2) } };
    const std::array<bool, NDIM> is_upper = { { PhysicalBoundaryUtilities::isUpper(location_index, codim, 0),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 1),
                                                PhysicalBoundaryUtilities::isUpper(location_index, codim, 2) } };
#endif
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        for (SideIterator<NDIM> b(bdry_fill_box * ghost_box, axis); b; b++)
        {
            const SideIndex<NDIM> i = b();
            SideIndex<NDIM> i_bdry = i;
            IntVector<NDIM> i_shft = 0;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                if (is_lower[d])
                {
                    i_bdry(d) = patch_lower(d);
                    i_shft(d) = +1; // use interior data for extrapolation
                }
                else if (is_upper[d])
                {
                    if (axis != d)
                    {
                        i_bdry(d) = patch_upper(d);
                    }
                    else
                    {
                        i_bdry(d) = patch_upper(d) + 1;
                    }
                    i_shft(d) = -1; // use interior data for extrapolation
                }
            }

            // Perform constant, linear, or quadratic extrapolation.
            switch (stencil_width)
            {
            case 0:
                (*patch_data)(i, depth) = (*patch_data)(i_bdry, depth);
                break;
            case 1:
                (*patch_data)(i, depth) = compute_linear_extrap(*patch_data, i, i_bdry, i_shft, depth);
                break;
            case 2:
                (*patch_data)(i, depth) = compute_quadratic_extrap(*patch_data, i, i_bdry, i_shft, depth);
                break;
            }
        }
    }
}

// Constant, linear, or quadratic extrapolation from interior values, which uses one, two, or three cells inward from
// the boundary. The scheme extrapolates with the order that the stencil width supports where it is less than the order
// of the scheme, which is the case on the temporary patches of a refine schedule.
class ExtrapolationScheme
{
public:
    explicit ExtrapolationScheme(const int stencil_width) : d_stencil_width(stencil_width)
    {
    }

    std::string name() const
    {
        return d_stencil_width == 0 ? "CONSTANT" : d_stencil_width == 1 ? "LINEAR" : "QUADRATIC";
    }

    PhysicalBoundaryStencilWidths widths(const int smallest_ghost_width, const int /*largest_ghost_width*/) const
    {
        PhysicalBoundaryStencilWidths widths;
        widths.refine_op_stencil_width = std::min(d_stencil_width, smallest_ghost_width);
        widths.min_inward_layers = widths.refine_op_stencil_width + 1;
        widths.check_only_patches_touching_opposite_boundary = true;
        return widths;
    }

    bool usesCoefficients() const
    {
        return false;
    }

    void complete(const BoundaryConditionCoefficients* const,
                  CellData<NDIM, double>& data,
                  const int depth,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        extrapolate_cell(stencil_width(boundary_fill_box), data, depth, boundary_fill_box);
    }

    void complete(const BoundaryConditionCoefficients* const,
                  SideData<NDIM, double>& data,
                  const int depth,
                  const int /*data_axis*/,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        extrapolate_side(stencil_width(boundary_fill_box), data, depth, boundary_fill_box);
    }

    void complete(const BoundaryConditionCoefficients* const,
                  EdgeData<NDIM, double>& data,
                  const int depth,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        extrapolate_edge(stencil_width(boundary_fill_box), data, depth, boundary_fill_box);
    }

    void complete(const BoundaryConditionCoefficients* const,
                  FaceData<NDIM, double>& data,
                  const int depth,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        extrapolate_face(stencil_width(boundary_fill_box), data, depth, boundary_fill_box);
    }

    void complete(const BoundaryConditionCoefficients* const,
                  NodeData<NDIM, double>& data,
                  const int depth,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        extrapolate_node(stencil_width(boundary_fill_box), data, depth, boundary_fill_box);
    }

    // At boundaries of codimension two and three, the extrapolation of each centering is the mean of the
    // extrapolations along the directions normal to the boundary, so compose() is the same loop as complete().
    void compose(CellData<NDIM, double>& data, const int depth, const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        complete(nullptr, data, depth, boundary_fill_box);
    }

    void compose(SideData<NDIM, double>& data, const int depth, const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        complete(nullptr, data, depth, -1, boundary_fill_box);
    }

    void compose(EdgeData<NDIM, double>& data, const int depth, const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        complete(nullptr, data, depth, boundary_fill_box);
    }

    void compose(FaceData<NDIM, double>& data, const int depth, const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        complete(nullptr, data, depth, boundary_fill_box);
    }

    void compose(NodeData<NDIM, double>& data, const int depth, const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        complete(nullptr, data, depth, boundary_fill_box);
    }

private:
    int stencil_width(const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        return std::min(d_stencil_width, boundary_fill_box.max_stencil_width);
    }

    int d_stencil_width;
};
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

PhysicalBoundaryScheme
make_constant_extrapolation_physical_boundary_scheme()
{
    static const PhysicalBoundaryScheme scheme(std::in_place_type<ExtrapolationScheme>, 0);
    return scheme;
}

PhysicalBoundaryScheme
make_linear_extrapolation_physical_boundary_scheme()
{
    static const PhysicalBoundaryScheme scheme(std::in_place_type<ExtrapolationScheme>, 1);
    return scheme;
}

PhysicalBoundaryScheme
make_quadratic_extrapolation_physical_boundary_scheme()
{
    static const PhysicalBoundaryScheme scheme(std::in_place_type<ExtrapolationScheme>, 2);
    return scheme;
}

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
