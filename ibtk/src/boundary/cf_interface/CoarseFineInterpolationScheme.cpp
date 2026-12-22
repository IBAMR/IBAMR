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

#include <ibtk/CoarseFineInterpolationScheme.h>

#include <CellData.h>
#include <CellVariable.h>
#include <SideData.h>
#include <SideVariable.h>
#include <Variable.h>

#include <utility>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// The scheme fills no ghost values, so the component never calls coarsePart() or complete().
class RefineOperatorOnlyScheme
{
public:
    CoarseFineStencilWidths widths(const CellVariable<NDIM, double>& /*var*/) const
    {
        return { 0, 0 };
    }

    CoarseFineStencilWidths widths(const SideVariable<NDIM, double>& /*var*/) const
    {
        return { 0, 0 };
    }

    void coarsePart(const CellData<NDIM, double>& /*coarse_data*/,
                    CellData<NDIM, double>& /*ghost_data*/,
                    const CoarseFineBoundaryFillBox& /*boundary_fill_box*/) const
    {
    }

    void coarsePart(const SideData<NDIM, double>& /*coarse_data*/,
                    SideData<NDIM, double>& /*ghost_data*/,
                    const SideData<NDIM, int>& /*fine_face_indicator*/,
                    const CoarseFineBoundaryFillBox& /*boundary_fill_box*/) const
    {
    }

    void complete(const CellData<NDIM, double>& /*coarse_part_data*/,
                  const CellData<NDIM, double>& /*fine_data*/,
                  CellData<NDIM, double>& /*ghost_data*/,
                  const CoarseFineBoundaryFillBox& /*boundary_fill_box*/) const
    {
    }

    void complete(const SideData<NDIM, double>& /*coarse_part_data*/,
                  const SideData<NDIM, double>& /*fine_data*/,
                  SideData<NDIM, double>& /*ghost_data*/,
                  const SideData<NDIM, int>& /*fine_face_indicator*/,
                  const CoarseFineBoundaryFillBox& /*boundary_fill_box*/) const
    {
    }
};
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

bool
CoarseFineInterpolationScheme::supports(const Variable<NDIM>& var) const
{
    return d_operations->supports(var);
}

CoarseFineStencilWidths
CoarseFineInterpolationScheme::widths(const CellVariable<NDIM, double>& var) const
{
    return d_operations->widths(var);
}

CoarseFineStencilWidths
CoarseFineInterpolationScheme::widths(const SideVariable<NDIM, double>& var) const
{
    return d_operations->widths(var);
}

void
CoarseFineInterpolationScheme::coarsePart(const CellData<NDIM, double>& coarse_data,
                                          CellData<NDIM, double>& ghost_data,
                                          const CoarseFineBoundaryFillBox& boundary_fill_box) const
{
    d_operations->coarsePart(coarse_data, ghost_data, boundary_fill_box);
}

void
CoarseFineInterpolationScheme::coarsePart(const SideData<NDIM, double>& coarse_data,
                                          SideData<NDIM, double>& ghost_data,
                                          const SideData<NDIM, int>& fine_face_indicator,
                                          const CoarseFineBoundaryFillBox& boundary_fill_box) const
{
    d_operations->coarsePart(coarse_data, ghost_data, fine_face_indicator, boundary_fill_box);
}

void
CoarseFineInterpolationScheme::complete(const CellData<NDIM, double>& coarse_part_data,
                                        const CellData<NDIM, double>& fine_data,
                                        CellData<NDIM, double>& ghost_data,
                                        const CoarseFineBoundaryFillBox& boundary_fill_box) const
{
    d_operations->complete(coarse_part_data, fine_data, ghost_data, boundary_fill_box);
}

void
CoarseFineInterpolationScheme::complete(const SideData<NDIM, double>& coarse_part_data,
                                        const SideData<NDIM, double>& fine_data,
                                        SideData<NDIM, double>& ghost_data,
                                        const SideData<NDIM, int>& fine_face_indicator,
                                        const CoarseFineBoundaryFillBox& boundary_fill_box) const
{
    d_operations->complete(coarse_part_data, fine_data, ghost_data, fine_face_indicator, boundary_fill_box);
}

CoarseFineInterpolationScheme
make_refine_operator_only_coarse_fine_interpolation_scheme()
{
    static const CoarseFineInterpolationScheme scheme(std::in_place_type<RefineOperatorOnlyScheme>);
    return scheme;
} // make_refine_operator_only_coarse_fine_interpolation_scheme

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
