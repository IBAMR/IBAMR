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

#include <ibtk/CoarseFineInterpolationScheme.h>
#include <ibtk/ibtk_utilities.h>

#include <CellData.h>
#include <CellVariable.h>
#include <SideData.h>
#include <SideVariable.h>

#include <utility>

#include <ibtk/namespaces.h> // IWYU pragma: keep

// FORTRAN ROUTINES
#if (NDIM == 2)
#define CC_QUAD_TANGENTIAL_INTERPOLATION_FC                                                                            \
    IBTK_FC_FUNC(ccquadtangentialinterpolation2d, CCQUADTANGENTIALINTERPOLATION2D)
#define CC_QUAD_NORMAL_INTERPOLATION_FC IBTK_FC_FUNC(ccquadnormalinterpolation2d, CCQUADNORMALINTERPOLATION2D)
#endif
#if (NDIM == 3)
#define CC_QUAD_TANGENTIAL_INTERPOLATION_FC                                                                            \
    IBTK_FC_FUNC(ccquadtangentialinterpolation3d, CCQUADTANGENTIALINTERPOLATION3D)
#define CC_QUAD_NORMAL_INTERPOLATION_FC IBTK_FC_FUNC(ccquadnormalinterpolation3d, CCQUADNORMALINTERPOLATION3D)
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
}

// FORTRAN ROUTINES
#if (NDIM == 2)
#define SC_QUAD_TANGENTIAL_INTERPOLATION_FC                                                                            \
    IBTK_FC_FUNC(scquadtangentialinterpolation2d, SCQUADTANGENTIALINTERPOLATION2D)
#define SC_QUAD_NORMAL_INTERPOLATION_FC IBTK_FC_FUNC(scquadnormalinterpolation2d, SCQUADNORMALINTERPOLATION2D)
#endif
#if (NDIM == 3)
#define SC_QUAD_TANGENTIAL_INTERPOLATION_FC                                                                            \
    IBTK_FC_FUNC(scquadtangentialinterpolation3d, SCQUADTANGENTIALINTERPOLATION3D)
#define SC_QUAD_NORMAL_INTERPOLATION_FC IBTK_FC_FUNC(scquadnormalinterpolation3d, SCQUADNORMALINTERPOLATION3D)
#endif

// Function interfaces
extern "C"
{
    void SC_QUAD_TANGENTIAL_INTERPOLATION_FC(double* U_fine0,
                                             double* U_fine1,
#if (NDIM == 3)
                                             double* U_fine2,
#endif
                                             const int& U_fine_gcw,
                                             const double* U_crse0,
                                             const double* U_crse1,
#if (NDIM == 3)
                                             const double* U_crse2,
#endif
                                             const int& U_crse_gcw,
                                             const int* sc_indicator0,
                                             const int* sc_indicator1,
#if (NDIM == 3)
                                             const int* sc_indicator2,
#endif
                                             const int& sc_indicator_gcw,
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

    void SC_QUAD_NORMAL_INTERPOLATION_FC(double* U0,
                                         double* U1,
#if (NDIM == 3)
                                         double* U2,
#endif
                                         const int& U_gcw,
                                         const double* W0,
                                         const double* W1,
#if (NDIM == 3)
                                         const double* W2,
#endif
                                         const int& W_gcw,
                                         const int* sc_indicator0,
                                         const int* sc_indicator1,
#if (NDIM == 3)
                                         const int* sc_indicator2,
#endif
                                         const int& sc_indicator_gcw,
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
}

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// The kernels read the coarse part and the fine values from the same array, so the arguments of complete() that
// contain them must refer to the same data.
class QuadraticScheme
{
public:
    CoarseFineStencilWidths widths(const CellVariable<NDIM, double>& /*var*/) const
    {
        return { COARSE_STENCIL_WIDTH, MAX_LAYERS, FINE_LAYERS_READ };
    }

    CoarseFineStencilWidths widths(const SideVariable<NDIM, double>& /*var*/) const
    {
        return { COARSE_STENCIL_WIDTH, MAX_LAYERS, FINE_LAYERS_READ };
    }

    void coarsePart(const CellData<NDIM, double>& coarse_data,
                    CellData<NDIM, double>& ghost_data,
                    const CoarseFineBoundaryFillBox& boundary_fill_box) const
    {
        const int U_fine_ghosts = (ghost_data.getGhostCellWidth()).max();
        const int U_crse_ghosts = (coarse_data.getGhostCellWidth()).max();
        const Box<NDIM>& patch_box_fine = ghost_data.getBox();
        const Box<NDIM>& patch_box_crse = coarse_data.getBox();
        const Box<NDIM>& bc_fill_box = boundary_fill_box.box;
        for (int depth = 0; depth < ghost_data.getDepth(); ++depth)
        {
            double* const U_fine = ghost_data.getPointer(depth);
            const double* const U_crse = coarse_data.getPointer(depth);
            CC_QUAD_TANGENTIAL_INTERPOLATION_FC(U_fine,
                                                U_fine_ghosts,
                                                U_crse,
                                                U_crse_ghosts,
                                                patch_box_fine.lower(0),
                                                patch_box_fine.upper(0),
                                                patch_box_fine.lower(1),
                                                patch_box_fine.upper(1),
#if (NDIM == 3)
                                                patch_box_fine.lower(2),
                                                patch_box_fine.upper(2),
#endif
                                                patch_box_crse.lower(0),
                                                patch_box_crse.upper(0),
                                                patch_box_crse.lower(1),
                                                patch_box_crse.upper(1),
#if (NDIM == 3)
                                                patch_box_crse.lower(2),
                                                patch_box_crse.upper(2),
#endif
                                                boundary_fill_box.location_index,
                                                boundary_fill_box.ratio,
                                                bc_fill_box.lower(),
                                                bc_fill_box.upper());
        }
    }

    void complete(const CellData<NDIM, double>& /*coarse_part_data*/,
                  const CellData<NDIM, double>& /*fine_data*/,
                  CellData<NDIM, double>& ghost_data,
                  const CoarseFineBoundaryFillBox& boundary_fill_box) const
    {
        const int U_ghosts = (ghost_data.getGhostCellWidth()).max();
        const Box<NDIM>& patch_box = ghost_data.getBox();
        const Box<NDIM>& bc_fill_box = boundary_fill_box.box;
        for (int depth = 0; depth < ghost_data.getDepth(); ++depth)
        {
            double* const U = ghost_data.getPointer(depth);
            CC_QUAD_NORMAL_INTERPOLATION_FC(U,
                                            U_ghosts,
                                            patch_box.lower(0),
                                            patch_box.upper(0),
                                            patch_box.lower(1),
                                            patch_box.upper(1),
#if (NDIM == 3)
                                            patch_box.lower(2),
                                            patch_box.upper(2),
#endif
                                            boundary_fill_box.location_index,
                                            boundary_fill_box.ratio,
                                            bc_fill_box.lower(),
                                            bc_fill_box.upper());
        }
    }

    void coarsePart(const SideData<NDIM, double>& coarse_data,
                    SideData<NDIM, double>& ghost_data,
                    const SideData<NDIM, int>& fine_face_indicator,
                    const CoarseFineBoundaryFillBox& boundary_fill_box) const
    {
        const int U_fine_ghosts = (ghost_data.getGhostCellWidth()).max();
        const int U_crse_ghosts = (coarse_data.getGhostCellWidth()).max();
        const int fine_face_indicator_ghosts = (fine_face_indicator.getGhostCellWidth()).max();
        const Box<NDIM>& patch_box_fine = ghost_data.getBox();
        const Box<NDIM>& patch_box_crse = coarse_data.getBox();
        const Box<NDIM>& bc_fill_box = boundary_fill_box.box;
        const int* const fine_face_indicator0 = fine_face_indicator.getPointer(0);
        const int* const fine_face_indicator1 = fine_face_indicator.getPointer(1);
#if (NDIM == 3)
        const int* const fine_face_indicator2 = fine_face_indicator.getPointer(2);
#endif
        for (int depth = 0; depth < ghost_data.getDepth(); ++depth)
        {
            double* const U_fine0 = ghost_data.getPointer(0, depth);
            double* const U_fine1 = ghost_data.getPointer(1, depth);
#if (NDIM == 3)
            double* const U_fine2 = ghost_data.getPointer(2, depth);
#endif
            const double* const U_crse0 = coarse_data.getPointer(0, depth);
            const double* const U_crse1 = coarse_data.getPointer(1, depth);
#if (NDIM == 3)
            const double* const U_crse2 = coarse_data.getPointer(2, depth);
#endif
            SC_QUAD_TANGENTIAL_INTERPOLATION_FC(U_fine0,
                                                U_fine1,
#if (NDIM == 3)
                                                U_fine2,
#endif
                                                U_fine_ghosts,
                                                U_crse0,
                                                U_crse1,
#if (NDIM == 3)
                                                U_crse2,
#endif
                                                U_crse_ghosts,
                                                fine_face_indicator0,
                                                fine_face_indicator1,
#if (NDIM == 3)
                                                fine_face_indicator2,
#endif
                                                fine_face_indicator_ghosts,
                                                patch_box_fine.lower(0),
                                                patch_box_fine.upper(0),
                                                patch_box_fine.lower(1),
                                                patch_box_fine.upper(1),
#if (NDIM == 3)
                                                patch_box_fine.lower(2),
                                                patch_box_fine.upper(2),
#endif
                                                patch_box_crse.lower(0),
                                                patch_box_crse.upper(0),
                                                patch_box_crse.lower(1),
                                                patch_box_crse.upper(1),
#if (NDIM == 3)
                                                patch_box_crse.lower(2),
                                                patch_box_crse.upper(2),
#endif
                                                boundary_fill_box.location_index,
                                                boundary_fill_box.ratio,
                                                bc_fill_box.lower(),
                                                bc_fill_box.upper());
        }
    }

    void complete(const SideData<NDIM, double>& coarse_part_data,
                  const SideData<NDIM, double>& /*fine_data*/,
                  SideData<NDIM, double>& ghost_data,
                  const SideData<NDIM, int>& fine_face_indicator,
                  const CoarseFineBoundaryFillBox& boundary_fill_box) const
    {
        const int U_ghosts = (ghost_data.getGhostCellWidth()).max();
        const int W_ghosts = (coarse_part_data.getGhostCellWidth()).max();
        const int fine_face_indicator_ghosts = (fine_face_indicator.getGhostCellWidth()).max();
        const Box<NDIM>& patch_box = ghost_data.getBox();
        const Box<NDIM>& bc_fill_box = boundary_fill_box.box;
        const int* const fine_face_indicator0 = fine_face_indicator.getPointer(0);
        const int* const fine_face_indicator1 = fine_face_indicator.getPointer(1);
#if (NDIM == 3)
        const int* const fine_face_indicator2 = fine_face_indicator.getPointer(2);
#endif
        for (int depth = 0; depth < ghost_data.getDepth(); ++depth)
        {
            double* const U0 = ghost_data.getPointer(0, depth);
            double* const U1 = ghost_data.getPointer(1, depth);
#if (NDIM == 3)
            double* const U2 = ghost_data.getPointer(2, depth);
#endif
            const double* const W0 = coarse_part_data.getPointer(0, depth);
            const double* const W1 = coarse_part_data.getPointer(1, depth);
#if (NDIM == 3)
            const double* const W2 = coarse_part_data.getPointer(2, depth);
#endif
            SC_QUAD_NORMAL_INTERPOLATION_FC(U0,
                                            U1,
#if (NDIM == 3)
                                            U2,
#endif
                                            U_ghosts,
                                            W0,
                                            W1,
#if (NDIM == 3)
                                            W2,
#endif
                                            W_ghosts,
                                            fine_face_indicator0,
                                            fine_face_indicator1,
#if (NDIM == 3)
                                            fine_face_indicator2,
#endif
                                            fine_face_indicator_ghosts,
                                            patch_box.lower(0),
                                            patch_box.upper(0),
                                            patch_box.lower(1),
                                            patch_box.upper(1),
#if (NDIM == 3)
                                            patch_box.lower(2),
                                            patch_box.upper(2),
#endif
                                            boundary_fill_box.location_index,
                                            boundary_fill_box.ratio,
                                            bc_fill_box.lower(),
                                            bc_fill_box.upper());
        }
    }

private:
    static constexpr int COARSE_STENCIL_WIDTH = 1;
    static constexpr int MAX_LAYERS = 8;
    static constexpr int FINE_LAYERS_READ = 2;
};
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

CoarseFineInterpolationScheme
make_quadratic_coarse_fine_interpolation_scheme()
{
    static const CoarseFineInterpolationScheme scheme(std::in_place_type<QuadraticScheme>);
    return scheme;
} // make_quadratic_coarse_fine_interpolation_scheme

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
