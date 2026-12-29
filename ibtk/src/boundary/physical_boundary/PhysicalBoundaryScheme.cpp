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

#include <ibtk/PhysicalBoundaryScheme.h>
#include <ibtk/private/physical_boundary_geometry.h>

#include <tbox/Utilities.h>

#include <string>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// PUBLIC ///////////////////////////////////////

std::string
PhysicalBoundaryScheme::name() const
{
    return d_operations->name();
}

PhysicalBoundaryStencilWidths
PhysicalBoundaryScheme::widths(const int smallest_ghost_width, const int largest_ghost_width) const
{
    return d_operations->widths(smallest_ghost_width, largest_ghost_width);
}

bool
PhysicalBoundaryScheme::usesCoefficients() const
{
    return d_operations->usesCoefficients();
}

bool
PhysicalBoundaryScheme::hasTranspose() const
{
    return d_operations->hasTranspose();
}

GhostValueWeights
PhysicalBoundaryScheme::ghostValueWeights(const double a, const double b, const double dx, const int ghost_layer) const
{
    return d_operations->ghostValueWeights(a, b, dx, ghost_layer);
}

void
PhysicalBoundaryScheme::complete(const BoundaryConditionCoefficients* coefficients,
                                 SAMRAI::pdat::CellData<NDIM, double>& data,
                                 int depth,
                                 const PhysicalBoundaryFillBox& boundary_fill_box) const
{
    d_operations->complete(coefficients, data, depth, boundary_fill_box);
}

void
PhysicalBoundaryScheme::complete(const BoundaryConditionCoefficients* coefficients,
                                 SAMRAI::pdat::SideData<NDIM, double>& data,
                                 int depth,
                                 int data_axis,
                                 const PhysicalBoundaryFillBox& boundary_fill_box) const
{
    d_operations->complete(coefficients, data, depth, data_axis, boundary_fill_box);
}

void
PhysicalBoundaryScheme::complete(const BoundaryConditionCoefficients* coefficients,
                                 SAMRAI::pdat::EdgeData<NDIM, double>& data,
                                 int depth,
                                 const PhysicalBoundaryFillBox& boundary_fill_box) const
{
    d_operations->complete(coefficients, data, depth, boundary_fill_box);
}

void
PhysicalBoundaryScheme::complete(const BoundaryConditionCoefficients* coefficients,
                                 SAMRAI::pdat::FaceData<NDIM, double>& data,
                                 int depth,
                                 const PhysicalBoundaryFillBox& boundary_fill_box) const
{
    d_operations->complete(coefficients, data, depth, boundary_fill_box);
}

void
PhysicalBoundaryScheme::complete(const BoundaryConditionCoefficients* coefficients,
                                 SAMRAI::pdat::NodeData<NDIM, double>& data,
                                 int depth,
                                 const PhysicalBoundaryFillBox& boundary_fill_box) const
{
    d_operations->complete(coefficients, data, depth, boundary_fill_box);
}

void
PhysicalBoundaryScheme::compose(SAMRAI::pdat::CellData<NDIM, double>& data,
                                int depth,
                                const PhysicalBoundaryFillBox& boundary_fill_box) const
{
    d_operations->compose(data, depth, boundary_fill_box);
}

void
PhysicalBoundaryScheme::compose(SAMRAI::pdat::SideData<NDIM, double>& data,
                                int depth,
                                const PhysicalBoundaryFillBox& boundary_fill_box) const
{
    d_operations->compose(data, depth, boundary_fill_box);
}

void
PhysicalBoundaryScheme::compose(SAMRAI::pdat::EdgeData<NDIM, double>& data,
                                int depth,
                                const PhysicalBoundaryFillBox& boundary_fill_box) const
{
    d_operations->compose(data, depth, boundary_fill_box);
}

void
PhysicalBoundaryScheme::compose(SAMRAI::pdat::FaceData<NDIM, double>& data,
                                int depth,
                                const PhysicalBoundaryFillBox& boundary_fill_box) const
{
    d_operations->compose(data, depth, boundary_fill_box);
}

void
PhysicalBoundaryScheme::compose(SAMRAI::pdat::NodeData<NDIM, double>& data,
                                int depth,
                                const PhysicalBoundaryFillBox& boundary_fill_box) const
{
    d_operations->compose(data, depth, boundary_fill_box);
}

void
PhysicalBoundaryScheme::completeTranspose(const BoundaryConditionCoefficients* coefficients,
                                          SAMRAI::pdat::CellData<NDIM, double>& data,
                                          int depth,
                                          const PhysicalBoundaryFillBox& boundary_fill_box) const
{
    d_operations->completeTranspose(coefficients, data, depth, boundary_fill_box);
}

void
PhysicalBoundaryScheme::completeTranspose(const BoundaryConditionCoefficients* coefficients,
                                          SAMRAI::pdat::SideData<NDIM, double>& data,
                                          int depth,
                                          int data_axis,
                                          const PhysicalBoundaryFillBox& boundary_fill_box) const
{
    d_operations->completeTranspose(coefficients, data, depth, data_axis, boundary_fill_box);
}

void
PhysicalBoundaryScheme::composeTranspose(SAMRAI::pdat::CellData<NDIM, double>& data,
                                         int depth,
                                         const PhysicalBoundaryFillBox& boundary_fill_box) const
{
    d_operations->composeTranspose(data, depth, boundary_fill_box);
}

void
PhysicalBoundaryScheme::composeTranspose(SAMRAI::pdat::SideData<NDIM, double>& data,
                                         int depth,
                                         const PhysicalBoundaryFillBox& boundary_fill_box) const
{
    d_operations->composeTranspose(data, depth, boundary_fill_box);
}

namespace detail
{
PhysicalBoundaryScheme
make_robin_physical_boundary_scheme(const std::string& type)
{
    if (type == "LINEAR")
    {
        return make_linear_robin_physical_boundary_scheme();
    }
    if (type == "QUADRATIC")
    {
        return make_quadratic_robin_physical_boundary_scheme();
    }
    TBOX_ERROR("PhysicalBoundaryScheme:\n"
               << "  unknown Robin interpolation type: " << type << "\n"
               << "  valid selections are: LINEAR or QUADRATIC\n");
    return make_linear_robin_physical_boundary_scheme();
}

PhysicalBoundaryScheme
make_extrapolation_physical_boundary_scheme(const std::string& type)
{
    switch (get_extrapolation_stencil_width(type))
    {
    case 0:
        return make_constant_extrapolation_physical_boundary_scheme();
    case 1:
        return make_linear_extrapolation_physical_boundary_scheme();
    default:
        return make_quadratic_extrapolation_physical_boundary_scheme();
    }
}
} // namespace detail

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
