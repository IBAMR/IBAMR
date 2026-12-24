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

#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/CoarseFineInterpolationSchemeQuadraticCell.h>
#include <ibtk/private/CoarseFineInterpolationSchemeQuadraticSide.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <Box.h>
#include <IntVector.h>

#include <optional>

#include <ibtk/namespaces.h> // IWYU pragma: keep

// FORTRAN ROUTINES
#if (NDIM == 2)
#define CC_QUAD_TANGENTIAL_INTERPOLATION_FC                                                                            \
    IBTK_FC_FUNC(ccquadtangentialinterpolation2d, CCQUADTANGENTIALINTERPOLATION2D)
#define CC_QUAD_NORMAL_INTERPOLATION_FC IBTK_FC_FUNC(ccquadnormalinterpolation2d, CCQUADNORMALINTERPOLATION2D)
#define SC_QUAD_TANGENTIAL_INTERPOLATION_FC                                                                            \
    IBTK_FC_FUNC(scquadtangentialinterpolation2d, SCQUADTANGENTIALINTERPOLATION2D)
#define SC_QUAD_NORMAL_INTERPOLATION_FC IBTK_FC_FUNC(scquadnormalinterpolation2d, SCQUADNORMALINTERPOLATION2D)
#endif
#if (NDIM == 3)
#define CC_QUAD_TANGENTIAL_INTERPOLATION_FC                                                                            \
    IBTK_FC_FUNC(ccquadtangentialinterpolation3d, CCQUADTANGENTIALINTERPOLATION3D)
#define CC_QUAD_NORMAL_INTERPOLATION_FC IBTK_FC_FUNC(ccquadnormalinterpolation3d, CCQUADNORMALINTERPOLATION3D)
#define SC_QUAD_TANGENTIAL_INTERPOLATION_FC                                                                            \
    IBTK_FC_FUNC(scquadtangentialinterpolation3d, SCQUADTANGENTIALINTERPOLATION3D)
#define SC_QUAD_NORMAL_INTERPOLATION_FC IBTK_FC_FUNC(scquadnormalinterpolation3d, SCQUADNORMALINTERPOLATION3D)
#endif

// Function interfaces
extern "C"
{
    void CC_QUAD_TANGENTIAL_INTERPOLATION_FC(double* U_fine,
                                             const int& U_fine_gcw,
                                             const double* U_coarse,
                                             const int& U_crse_gcw,
                                             const int& ilowerf0,
                                             const int& iupperf0,
                                             const int& ilowerf1,
                                             const int& iupperf1,
#if (NDIM == 3)
                                             const int& ilowerf2,
                                             const int& iupperf2,
#endif
                                             const int& ilowerc0,
                                             const int& iupperc0,
                                             const int& ilowerc1,
                                             const int& iupperc1,
#if (NDIM == 3)
                                             const int& ilowerc2,
                                             const int& iupperc2,
#endif
                                             const int& location_index,
                                             const int* ratio_to_coarser,
                                             const int* blower,
                                             const int* bupper);

    void CC_QUAD_NORMAL_INTERPOLATION_FC(double* U,
                                         const int& U_gcw,
                                         const int& ilower0,
                                         const int& iupper0,
                                         const int& ilower1,
                                         const int& iupper1,
#if (NDIM == 3)
                                         const int& ilower2,
                                         const int& iupper2,
#endif
                                         const int& location_index,
                                         const int* ratio_to_coarser,
                                         const int* blower,
                                         const int* bupper);

    void SC_QUAD_TANGENTIAL_INTERPOLATION_FC(double* U_fine,
                                             const int& ilowerf0,
                                             const int& iupperf0,
                                             const int& ilowerf1,
                                             const int& iupperf1,
#if (NDIM == 3)
                                             const int& ilowerf2,
                                             const int& iupperf2,
#endif
                                             const double* U_crse,
                                             const int& ilowerc0,
                                             const int& iupperc0,
                                             const int& ilowerc1,
                                             const int& iupperc1,
#if (NDIM == 3)
                                             const int& ilowerc2,
                                             const int& iupperc2,
#endif
                                             const int& face_axis,
                                             const int& location_index,
                                             const int* ratio_to_coarser,
                                             const int* blower,
                                             const int* bupper);

    void SC_QUAD_NORMAL_INTERPOLATION_FC(double* U,
                                         const int& ilower0,
                                         const int& iupper0,
                                         const int& ilower1,
                                         const int& iupper1,
#if (NDIM == 3)
                                         const int& ilower2,
                                         const int& iupper2,
#endif
                                         const int& face_axis,
                                         const int& location_index,
                                         const int* ratio_to_coarser,
                                         const int* blower,
                                         const int* bupper);
}

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
constexpr int COARSE_STENCIL_WIDTH = 1;
constexpr int FINE_STENCIL_WIDTH = 2;
constexpr int MAX_GHOST_WIDTH = 8;

#if !defined(NDEBUG)
// Whether a boundary fill box meets the requirements that the kernels rely on.
bool
is_valid_boundary_fill_box(const BoundaryBox<NDIM>& boundary_fill_box, const IntVector<NDIM>& ratio)
{
    if (boundary_fill_box.getBoundaryType() != 1) return false;
    const int normal_axis = boundary_fill_box.getLocationIndex() / 2;
    const int width = boundary_fill_box.getBox().numberCells(normal_axis);
    if (width > MAX_GHOST_WIDTH || width > ratio(normal_axis)) return false;
    for (int axis = 0; axis < NDIM; ++axis)
    {
        if (axis != normal_axis && ratio(axis) > 16) return false;
    }
    return true;
} // is_valid_boundary_fill_box
#endif
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

int
CoarseFineInterpolationSchemeQuadraticCell::getCoarseStencilWidth() const
{
    return COARSE_STENCIL_WIDTH;
} // getCoarseStencilWidth

int
CoarseFineInterpolationSchemeQuadraticCell::getFineStencilWidth() const
{
    return FINE_STENCIL_WIDTH;
} // getFineStencilWidth

int
CoarseFineInterpolationSchemeQuadraticCell::getMaxGhostWidth() const
{
    return MAX_GHOST_WIDTH;
} // getMaxGhostWidth

void
CoarseFineInterpolationSchemeQuadraticCell::interpolateCoarseValues(ArrayData<NDIM, double>& data,
                                                                    const ArrayData<NDIM, double>& coarse_data,
                                                                    const std::optional<int> face_axis,
                                                                    const BoundaryBox<NDIM>& boundary_fill_box,
                                                                    const IntVector<NDIM>& ratio) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!face_axis);
    TBOX_ASSERT(data.getDepth() == coarse_data.getDepth());
    TBOX_ASSERT(is_valid_boundary_fill_box(boundary_fill_box, ratio));
#endif
    NULL_USE(face_axis);
    // The kernels index the arrays by their own boxes, which contain the ghost cells, so the arrays have no further
    // ghost cells.
    const Box<NDIM>& fine_box = data.getBox();
    const Box<NDIM>& coarse_box = coarse_data.getBox();
    const Box<NDIM>& fill_box = boundary_fill_box.getBox();
    const int location_index = boundary_fill_box.getLocationIndex();
    for (int depth = 0; depth < data.getDepth(); ++depth)
    {
        double* const U_fine = data.getPointer(depth);
        const double* const U_crse = coarse_data.getPointer(depth);
        CC_QUAD_TANGENTIAL_INTERPOLATION_FC(U_fine,
                                            /*U_fine_gcw*/ 0,
                                            U_crse,
                                            /*U_crse_gcw*/ 0,
                                            fine_box.lower(0),
                                            fine_box.upper(0),
                                            fine_box.lower(1),
                                            fine_box.upper(1),
#if (NDIM == 3)
                                            fine_box.lower(2),
                                            fine_box.upper(2),
#endif
                                            coarse_box.lower(0),
                                            coarse_box.upper(0),
                                            coarse_box.lower(1),
                                            coarse_box.upper(1),
#if (NDIM == 3)
                                            coarse_box.lower(2),
                                            coarse_box.upper(2),
#endif
                                            location_index,
                                            ratio,
                                            fill_box.lower(),
                                            fill_box.upper());
    }
    return;
} // interpolateCoarseValues

void
CoarseFineInterpolationSchemeQuadraticCell::computeGhostValues(ArrayData<NDIM, double>& data,
                                                               const std::optional<int> face_axis,
                                                               const BoundaryBox<NDIM>& boundary_fill_box,
                                                               const IntVector<NDIM>& ratio) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!face_axis);
    TBOX_ASSERT(is_valid_boundary_fill_box(boundary_fill_box, ratio));
#endif
    NULL_USE(face_axis);
    const Box<NDIM>& box = data.getBox();
    const Box<NDIM>& fill_box = boundary_fill_box.getBox();
    const int location_index = boundary_fill_box.getLocationIndex();
    for (int depth = 0; depth < data.getDepth(); ++depth)
    {
        double* const U = data.getPointer(depth);
        CC_QUAD_NORMAL_INTERPOLATION_FC(U,
                                        /*U_gcw*/ 0,
                                        box.lower(0),
                                        box.upper(0),
                                        box.lower(1),
                                        box.upper(1),
#if (NDIM == 3)
                                        box.lower(2),
                                        box.upper(2),
#endif
                                        location_index,
                                        ratio,
                                        fill_box.lower(),
                                        fill_box.upper());
    }
    return;
} // computeGhostValues

int
CoarseFineInterpolationSchemeQuadraticSide::getCoarseStencilWidth() const
{
    return COARSE_STENCIL_WIDTH;
} // getCoarseStencilWidth

int
CoarseFineInterpolationSchemeQuadraticSide::getFineStencilWidth() const
{
    return FINE_STENCIL_WIDTH;
} // getFineStencilWidth

int
CoarseFineInterpolationSchemeQuadraticSide::getMaxGhostWidth() const
{
    return MAX_GHOST_WIDTH;
} // getMaxGhostWidth

void
CoarseFineInterpolationSchemeQuadraticSide::interpolateCoarseValues(ArrayData<NDIM, double>& data,
                                                                    const ArrayData<NDIM, double>& coarse_data,
                                                                    const std::optional<int> face_axis,
                                                                    const BoundaryBox<NDIM>& boundary_fill_box,
                                                                    const IntVector<NDIM>& ratio) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(face_axis);
    TBOX_ASSERT(data.getDepth() == coarse_data.getDepth());
    TBOX_ASSERT(is_valid_boundary_fill_box(boundary_fill_box, ratio));
#endif
    // The kernels index the arrays by their own boxes, which contain the ghost cells, so the arrays have no further
    // ghost cells.
    const Box<NDIM>& fine_box = data.getBox();
    const Box<NDIM>& coarse_box = coarse_data.getBox();
    const Box<NDIM>& fill_box = boundary_fill_box.getBox();
    const int location_index = boundary_fill_box.getLocationIndex();
    for (int depth = 0; depth < data.getDepth(); ++depth)
    {
        double* const U_fine = data.getPointer(depth);
        const double* const U_crse = coarse_data.getPointer(depth);
        SC_QUAD_TANGENTIAL_INTERPOLATION_FC(U_fine,
                                            fine_box.lower(0),
                                            fine_box.upper(0),
                                            fine_box.lower(1),
                                            fine_box.upper(1),
#if (NDIM == 3)
                                            fine_box.lower(2),
                                            fine_box.upper(2),
#endif
                                            U_crse,
                                            coarse_box.lower(0),
                                            coarse_box.upper(0),
                                            coarse_box.lower(1),
                                            coarse_box.upper(1),
#if (NDIM == 3)
                                            coarse_box.lower(2),
                                            coarse_box.upper(2),
#endif
                                            *face_axis,
                                            location_index,
                                            ratio,
                                            fill_box.lower(),
                                            fill_box.upper());
    }
    return;
} // interpolateCoarseValues

void
CoarseFineInterpolationSchemeQuadraticSide::computeGhostValues(ArrayData<NDIM, double>& data,
                                                               const std::optional<int> face_axis,
                                                               const BoundaryBox<NDIM>& boundary_fill_box,
                                                               const IntVector<NDIM>& ratio) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(face_axis);
    TBOX_ASSERT(is_valid_boundary_fill_box(boundary_fill_box, ratio));
#endif
    const Box<NDIM>& box = data.getBox();
    const Box<NDIM>& fill_box = boundary_fill_box.getBox();
    const int location_index = boundary_fill_box.getLocationIndex();
    for (int depth = 0; depth < data.getDepth(); ++depth)
    {
        double* const U = data.getPointer(depth);
        SC_QUAD_NORMAL_INTERPOLATION_FC(U,
                                        box.lower(0),
                                        box.upper(0),
                                        box.lower(1),
                                        box.upper(1),
#if (NDIM == 3)
                                        box.lower(2),
                                        box.upper(2),
#endif
                                        *face_axis,
                                        location_index,
                                        ratio,
                                        fill_box.lower(),
                                        fill_box.upper());
    }
    return;
} // computeGhostValues

/////////////////////////////// PROTECTED ////////////////////////////////////

/////////////////////////////// PRIVATE //////////////////////////////////////

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
