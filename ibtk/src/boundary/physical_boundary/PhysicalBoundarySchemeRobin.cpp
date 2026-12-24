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

#include <ibtk/private/PhysicalBoundarySchemeRobinLinearCell.h>
#include <ibtk/private/PhysicalBoundarySchemeRobinLinearSide.h>
#include <ibtk/private/PhysicalBoundarySchemeRobinQuadraticCell.h>
#include <ibtk/private/PhysicalBoundarySchemeRobinQuadraticSide.h>
#include <ibtk/private/linear_robin_ghost_value_weights.h>

#include <tbox/Utilities.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <Box.h>
#include <CellData.h>
#include <PatchData.h>
#include <SideData.h>
#include <SideGeometry.h>

#include <algorithm>
#include <optional>
#include <string>

#include <ibtk/namespaces.h> // IWYU pragma: keep

// FORTRAN ROUTINES
#if (NDIM == 2)
#define CC_ROBIN_PHYS_BDRY_OP_1_X_FC IBTK_FC_FUNC(ccrobinphysbdryop1x2d, CCROBINPHYSBDRYOP1X2D)
#define CC_ROBIN_PHYS_BDRY_OP_1_Y_FC IBTK_FC_FUNC(ccrobinphysbdryop1y2d, CCROBINPHYSBDRYOP1Y2D)
#define CC_ROBIN_PHYS_BDRY_QUAD_OP_1_X_FC IBTK_FC_FUNC(ccrobinphysbdryquadop1x2d, CCROBINPHYSBDRYQUADOP1X2D)
#define CC_ROBIN_PHYS_BDRY_QUAD_OP_1_Y_FC IBTK_FC_FUNC(ccrobinphysbdryquadop1y2d, CCROBINPHYSBDRYQUADOP1Y2D)
#define CC_ROBIN_PHYS_BDRY_OP_2_FC IBTK_FC_FUNC(ccrobinphysbdryop22d, CCROBINPHYSBDRYOP22D)
#define CC_ROBIN_PHYS_BDRY_QUAD_OP_2_FC IBTK_FC_FUNC(ccrobinphysbdryquadop22d, CCROBINPHYSBDRYQUADOP22D)
#endif // if (NDIM == 2)

#if (NDIM == 3)
#define CC_ROBIN_PHYS_BDRY_OP_1_X_FC IBTK_FC_FUNC(ccrobinphysbdryop1x3d, CCROBINPHYSBDRYOP1X3D)
#define CC_ROBIN_PHYS_BDRY_OP_1_Y_FC IBTK_FC_FUNC(ccrobinphysbdryop1y3d, CCROBINPHYSBDRYOP1Y3D)
#define CC_ROBIN_PHYS_BDRY_OP_1_Z_FC IBTK_FC_FUNC(ccrobinphysbdryop1z3d, CCROBINPHYSBDRYOP1Z3D)
#define CC_ROBIN_PHYS_BDRY_QUAD_OP_1_X_FC IBTK_FC_FUNC(ccrobinphysbdryquadop1x3d, CCROBINPHYSBDRYQUADOP1X3D)
#define CC_ROBIN_PHYS_BDRY_QUAD_OP_1_Y_FC IBTK_FC_FUNC(ccrobinphysbdryquadop1y3d, CCROBINPHYSBDRYQUADOP1Y3D)
#define CC_ROBIN_PHYS_BDRY_QUAD_OP_1_Z_FC IBTK_FC_FUNC(ccrobinphysbdryquadop1z3d, CCROBINPHYSBDRYQUADOP1Z3D)
#define CC_ROBIN_PHYS_BDRY_OP_2_FC IBTK_FC_FUNC(ccrobinphysbdryop23d, CCROBINPHYSBDRYOP23D)
#define CC_ROBIN_PHYS_BDRY_OP_3_FC IBTK_FC_FUNC(ccrobinphysbdryop33d, CCROBINPHYSBDRYOP33D)
#define CC_ROBIN_PHYS_BDRY_QUAD_OP_2_FC IBTK_FC_FUNC(ccrobinphysbdryquadop23d, CCROBINPHYSBDRYQUADOP23D)
#define CC_ROBIN_PHYS_BDRY_QUAD_OP_3_FC IBTK_FC_FUNC(ccrobinphysbdryquadop33d, CCROBINPHYSBDRYQUADOP33D)
#endif // if (NDIM == 3)

#if (NDIM == 2)
#define SC_ROBIN_PHYS_BDRY_OP_1_X_FC IBTK_FC_FUNC(scrobinphysbdryop1x2d, SCROBINPHYSBDRYOP1X2D)
#define SC_ROBIN_PHYS_BDRY_OP_1_Y_FC IBTK_FC_FUNC(scrobinphysbdryop1y2d, SCROBINPHYSBDRYOP1Y2D)
#define SC_ROBIN_PHYS_BDRY_QUAD_OP_1_X_FC IBTK_FC_FUNC(scrobinphysbdryquadop1x2d, SCROBINPHYSBDRYQUADOP1X2D)
#define SC_ROBIN_PHYS_BDRY_QUAD_OP_1_Y_FC IBTK_FC_FUNC(scrobinphysbdryquadop1y2d, SCROBINPHYSBDRYQUADOP1Y2D)
#define SC_ROBIN_PHYS_BDRY_OP_2_FC IBTK_FC_FUNC(scrobinphysbdryop22d, SCROBINPHYSBDRYOP22D)
#endif // if (NDIM == 2)

#if (NDIM == 3)
#define SC_ROBIN_PHYS_BDRY_OP_1_X_FC IBTK_FC_FUNC(scrobinphysbdryop1x3d, SCROBINPHYSBDRYOP1X3D)
#define SC_ROBIN_PHYS_BDRY_OP_1_Y_FC IBTK_FC_FUNC(scrobinphysbdryop1y3d, SCROBINPHYSBDRYOP1Y3D)
#define SC_ROBIN_PHYS_BDRY_OP_1_Z_FC IBTK_FC_FUNC(scrobinphysbdryop1z3d, SCROBINPHYSBDRYOP1Z3D)
#define SC_ROBIN_PHYS_BDRY_QUAD_OP_1_X_FC IBTK_FC_FUNC(scrobinphysbdryquadop1x3d, SCROBINPHYSBDRYQUADOP1X3D)
#define SC_ROBIN_PHYS_BDRY_QUAD_OP_1_Y_FC IBTK_FC_FUNC(scrobinphysbdryquadop1y3d, SCROBINPHYSBDRYQUADOP1Y3D)
#define SC_ROBIN_PHYS_BDRY_QUAD_OP_1_Z_FC IBTK_FC_FUNC(scrobinphysbdryquadop1z3d, SCROBINPHYSBDRYQUADOP1Z3D)
#define SC_ROBIN_PHYS_BDRY_OP_2_FC IBTK_FC_FUNC(scrobinphysbdryop23d, SCROBINPHYSBDRYOP22D)
#define SC_ROBIN_PHYS_BDRY_OP_3_FC IBTK_FC_FUNC(scrobinphysbdryop33d, SCROBINPHYSBDRYOP32D)
#endif // if (NDIM == 3)

extern "C"
{
    void CC_ROBIN_PHYS_BDRY_OP_1_X_FC(double* U,
                                      const int& U_gcw,
                                      const int& n_fill,
                                      const double* acoef,
                                      const double* bcoef,
                                      const double* gcoef,
                                      const int& location_index,
                                      const int& ilower0,
                                      const int& iupper0,
                                      const int& ilower1,
                                      const int& iupper1,
#if (NDIM == 3)
                                      const int& ilower2,
                                      const int& iupper2,
#endif
                                      const int& blower1,
                                      const int& bupper1,
#if (NDIM == 3)
                                      const int& blower2,
                                      const int& bupper2,
#endif
                                      const double* dx,
                                      const int& adjoint_op);

    void CC_ROBIN_PHYS_BDRY_QUAD_OP_1_X_FC(double* U,
                                           const int& U_gcw,
                                           const int& n_fill,
                                           const double* acoef,
                                           const double* bcoef,
                                           const double* gcoef,
                                           const int& location_index,
                                           const int& ilower0,
                                           const int& iupper0,
                                           const int& ilower1,
                                           const int& iupper1,
#if (NDIM == 3)
                                           const int& ilower2,
                                           const int& iupper2,
#endif
                                           const int& blower1,
                                           const int& bupper1,
#if (NDIM == 3)
                                           const int& blower2,
                                           const int& bupper2,
#endif
                                           const double* dx,
                                           const int& adjoint_op);

    void CC_ROBIN_PHYS_BDRY_OP_1_Y_FC(double* U,
                                      const int& U_gcw,
                                      const int& n_fill,
                                      const double* acoef,
                                      const double* bcoef,
                                      const double* gcoef,
                                      const int& location_index,
                                      const int& ilower0,
                                      const int& iupper0,
                                      const int& ilower1,
                                      const int& iupper1,
#if (NDIM == 3)
                                      const int& ilower2,
                                      const int& iupper2,
#endif
                                      const int& blower0,
                                      const int& bupper0,
#if (NDIM == 3)
                                      const int& blower2,
                                      const int& bupper2,
#endif
                                      const double* dx,
                                      const int& adjoint_op);

    void CC_ROBIN_PHYS_BDRY_QUAD_OP_1_Y_FC(double* U,
                                           const int& U_gcw,
                                           const int& n_fill,
                                           const double* acoef,
                                           const double* bcoef,
                                           const double* gcoef,
                                           const int& location_index,
                                           const int& ilower0,
                                           const int& iupper0,
                                           const int& ilower1,
                                           const int& iupper1,
#if (NDIM == 3)
                                           const int& ilower2,
                                           const int& iupper2,
#endif
                                           const int& blower0,
                                           const int& bupper0,
#if (NDIM == 3)
                                           const int& blower2,
                                           const int& bupper2,
#endif
                                           const double* dx,
                                           const int& adjoint_op);

#if (NDIM == 3)
    void CC_ROBIN_PHYS_BDRY_OP_1_Z_FC(double* U,
                                      const int& U_gcw,
                                      const int& n_fill,
                                      const double* acoef,
                                      const double* bcoef,
                                      const double* gcoef,
                                      const int& location_index,
                                      const int& ilower0,
                                      const int& iupper0,
                                      const int& ilower1,
                                      const int& iupper1,
                                      const int& ilower2,
                                      const int& iupper2,
                                      const int& blower0,
                                      const int& bupper0,
                                      const int& blower1,
                                      const int& bupper1,
                                      const double* dx,
                                      const int& adjoint_op);

    void CC_ROBIN_PHYS_BDRY_QUAD_OP_1_Z_FC(double* U,
                                           const int& U_gcw,
                                           const int& n_fill,
                                           const double* acoef,
                                           const double* bcoef,
                                           const double* gcoef,
                                           const int& location_index,
                                           const int& ilower0,
                                           const int& iupper0,
                                           const int& ilower1,
                                           const int& iupper1,
                                           const int& ilower2,
                                           const int& iupper2,
                                           const int& blower0,
                                           const int& bupper0,
                                           const int& blower1,
                                           const int& bupper1,
                                           const double* dx,
                                           const int& adjoint_op);
#endif

    void CC_ROBIN_PHYS_BDRY_OP_2_FC(double* U,
                                    const int& U_gcw,
                                    const int& location_index,
                                    const int& ilower0,
                                    const int& iupper0,
                                    const int& ilower1,
                                    const int& iupper1,
#if (NDIM == 3)
                                    const int& ilower2,
                                    const int& iupper2,
#endif
                                    const int& blower0,
                                    const int& bupper0,
                                    const int& blower1,
                                    const int& bupper1,
#if (NDIM == 3)
                                    const int& blower2,
                                    const int& bupper2,
#endif
                                    const int& adjoint_op);

    void CC_ROBIN_PHYS_BDRY_QUAD_OP_2_FC(double* U,
                                         const int& U_gcw,
                                         const int& location_index,
                                         const int& ilower0,
                                         const int& iupper0,
                                         const int& ilower1,
                                         const int& iupper1,
#if (NDIM == 3)
                                         const int& ilower2,
                                         const int& iupper2,
#endif
                                         const int& blower0,
                                         const int& bupper0,
                                         const int& blower1,
                                         const int& bupper1,
#if (NDIM == 3)
                                         const int& blower2,
                                         const int& bupper2,
#endif
                                         const int& adjoint_op);

#if (NDIM == 3)
    void CC_ROBIN_PHYS_BDRY_OP_3_FC(double* U,
                                    const int& U_gcw,
                                    const int& location_index,
                                    const int& ilower0,
                                    const int& iupper0,
                                    const int& ilower1,
                                    const int& iupper1,
                                    const int& ilower2,
                                    const int& iupper2,
                                    const int& blower0,
                                    const int& bupper0,
                                    const int& blower1,
                                    const int& bupper1,
                                    const int& blower2,
                                    const int& bupper2,
                                    const int& adjoint_op);

    void CC_ROBIN_PHYS_BDRY_QUAD_OP_3_FC(double* U,
                                         const int& U_gcw,
                                         const int& location_index,
                                         const int& ilower0,
                                         const int& iupper0,
                                         const int& ilower1,
                                         const int& iupper1,
                                         const int& ilower2,
                                         const int& iupper2,
                                         const int& blower0,
                                         const int& bupper0,
                                         const int& blower1,
                                         const int& bupper1,
                                         const int& blower2,
                                         const int& bupper2,
                                         const int& adjoint_op);
#endif

    void SC_ROBIN_PHYS_BDRY_OP_1_X_FC(double* u0,
                                      const int& u_gcw,
                                      const int& n_fill,
                                      const double* acoef,
                                      const double* bcoef,
                                      const double* gcoef,
                                      const int& location_index,
                                      const int& ilower0,
                                      const int& iupper0,
                                      const int& ilower1,
                                      const int& iupper1,
#if (NDIM == 3)
                                      const int& ilower2,
                                      const int& iupper2,
#endif
                                      const int& blower1,
                                      const int& bupper1,
#if (NDIM == 3)
                                      const int& blower2,
                                      const int& bupper2,
#endif
                                      const double* dx,
                                      const int& adjoint_op);

    void SC_ROBIN_PHYS_BDRY_OP_1_Y_FC(double* u1,
                                      const int& u_gcw,
                                      const int& n_fill,
                                      const double* acoef,
                                      const double* bcoef,
                                      const double* gcoef,
                                      const int& location_index,
                                      const int& ilower0,
                                      const int& iupper0,
                                      const int& ilower1,
                                      const int& iupper1,
#if (NDIM == 3)
                                      const int& ilower2,
                                      const int& iupper2,
#endif
                                      const int& blower0,
                                      const int& bupper0,
#if (NDIM == 3)
                                      const int& blower2,
                                      const int& bupper2,
#endif
                                      const double* dx,
                                      const int& adjoint_op);

#if (NDIM == 3)
    void SC_ROBIN_PHYS_BDRY_OP_1_Z_FC(double* u2,
                                      const int& u_gcw,
                                      const int& n_fill,
                                      const double* acoef,
                                      const double* bcoef,
                                      const double* gcoef,
                                      const int& location_index,
                                      const int& ilower0,
                                      const int& iupper0,
                                      const int& ilower1,
                                      const int& iupper1,
                                      const int& ilower2,
                                      const int& iupper2,
                                      const int& blower0,
                                      const int& bupper0,
                                      const int& blower1,
                                      const int& bupper1,
                                      const double* dx,
                                      const int& adjoint_op);
#endif

    void SC_ROBIN_PHYS_BDRY_QUAD_OP_1_X_FC(double* u1,
                                           const int& u_gcw,
                                           const int& n_fill,
                                           const double* acoef,
                                           const double* bcoef,
                                           const double* gcoef,
                                           const int& location_index,
                                           const int& ilower0,
                                           const int& iupper0,
                                           const int& ilower1,
                                           const int& iupper1,
#if (NDIM == 3)
                                           const int& ilower2,
                                           const int& iupper2,
#endif
                                           const int& blower0,
                                           const int& bupper0,
#if (NDIM == 3)
                                           const int& blower2,
                                           const int& bupper2,
#endif
                                           const double* dx,
                                           const int& adjoint_op);

    void SC_ROBIN_PHYS_BDRY_QUAD_OP_1_Y_FC(double* u1,
                                           const int& u_gcw,
                                           const int& n_fill,
                                           const double* acoef,
                                           const double* bcoef,
                                           const double* gcoef,
                                           const int& location_index,
                                           const int& ilower0,
                                           const int& iupper0,
                                           const int& ilower1,
                                           const int& iupper1,
#if (NDIM == 3)
                                           const int& ilower2,
                                           const int& iupper2,
#endif
                                           const int& blower0,
                                           const int& bupper0,
#if (NDIM == 3)
                                           const int& blower2,
                                           const int& bupper2,
#endif
                                           const double* dx,
                                           const int& adjoint_op);

#if (NDIM == 3)
    void SC_ROBIN_PHYS_BDRY_QUAD_OP_1_Z_FC(double* u2,
                                           const int& u_gcw,
                                           const int& n_fill,
                                           const double* acoef,
                                           const double* bcoef,
                                           const double* gcoef,
                                           const int& location_index,
                                           const int& ilower0,
                                           const int& iupper0,
                                           const int& ilower1,
                                           const int& iupper1,
                                           const int& ilower2,
                                           const int& iupper2,
                                           const int& blower0,
                                           const int& bupper0,
                                           const int& blower1,
                                           const int& bupper1,
                                           const double* dx,
                                           const int& adjoint_op);
#endif

    void SC_ROBIN_PHYS_BDRY_OP_2_FC(double* u,
                                    const int& u_gcw,
                                    const int& axis,
                                    const int& location_index,
                                    const int& ilower0,
                                    const int& iupper0,
                                    const int& ilower1,
                                    const int& iupper1,
#if (NDIM == 3)
                                    const int& ilower2,
                                    const int& iupper2,
#endif
                                    const int& blower0,
                                    const int& bupper0,
                                    const int& blower1,
                                    const int& bupper1,
#if (NDIM == 3)
                                    const int& blower2,
                                    const int& bupper2,
#endif
                                    const int& adjoint_op);

#if (NDIM == 3)
    void SC_ROBIN_PHYS_BDRY_OP_3_FC(double* u,
                                    const int& u_gcw,
                                    const int& axis,
                                    const int& location_index,
                                    const int& ilower0,
                                    const int& iupper0,
                                    const int& ilower1,
                                    const int& iupper1,
                                    const int& ilower2,
                                    const int& iupper2,
                                    const int& blower0,
                                    const int& bupper0,
                                    const int& blower1,
                                    const int& bupper1,
                                    const int& blower2,
                                    const int& bupper2,
                                    const int& adjoint_op);
#endif
}
/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Return the largest ghost width of the patch data of the array, which the kernels take as the ghost width of all
// directions.
int
get_ghost_width(const ArrayData<NDIM, double>& data, const Box<NDIM>& patch_box)
{
    int ghost_width = 0;
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        ghost_width = std::max(ghost_width, patch_box.lower(d) - data.getBox().lower(d));
    }
    return ghost_width;
}

// Return the number of ghost layers of a boundary box of codimension one that a fill sets: the number of cells of the
// fill box normal to the boundary. The kernels set these layers, and the cells inward that they read depend on their
// number.
int
get_fill_layers(const BoundaryBox<NDIM>& boundary_fill_box)
{
    return boundary_fill_box.getBox().numberCells(boundary_fill_box.getLocationIndex() / 2);
}

// Call the linear kernel for the boundary box with location index location_index that sets the ghost values of one
// component of cell-centered data, or of a component of side-centered data tangential to the boundary. The kernel
// reads the patch bounds of the component and the bounds of the tangential extent of the coefficients.
void
cc_robin_linear_codim1(const int adjoint_op,
                       double* const U,
                       const int U_gcw,
                       const int n_fill,
                       const BoundaryConditionCoefficients& coefficients,
                       const int location_index,
                       const Box<NDIM>& patch_box,
                       const Box<NDIM>& bc_box,
                       const double* const dx)
{
    const double* const acoef = coefficients.a.getPointer();
    const double* const bcoef = coefficients.b.getPointer();
    const double* const gcoef = coefficients.g.getPointer();
    switch (location_index)
    {
    case 0: // lower x
    case 1: // upper x
        CC_ROBIN_PHYS_BDRY_OP_1_X_FC(U,
                                     U_gcw,
                                     n_fill,
                                     acoef,
                                     bcoef,
                                     gcoef,
                                     location_index,
                                     patch_box.lower(0),
                                     patch_box.upper(0),
                                     patch_box.lower(1),
                                     patch_box.upper(1),
#if (NDIM == 3)
                                     patch_box.lower(2),
                                     patch_box.upper(2),
#endif
                                     bc_box.lower(1),
                                     bc_box.upper(1),
#if (NDIM == 3)
                                     bc_box.lower(2),
                                     bc_box.upper(2),
#endif
                                     dx,
                                     adjoint_op);
        break;
    case 2: // lower y
    case 3: // upper y
        CC_ROBIN_PHYS_BDRY_OP_1_Y_FC(U,
                                     U_gcw,
                                     n_fill,
                                     acoef,
                                     bcoef,
                                     gcoef,
                                     location_index,
                                     patch_box.lower(0),
                                     patch_box.upper(0),
                                     patch_box.lower(1),
                                     patch_box.upper(1),
#if (NDIM == 3)
                                     patch_box.lower(2),
                                     patch_box.upper(2),
#endif
                                     bc_box.lower(0),
                                     bc_box.upper(0),
#if (NDIM == 3)
                                     bc_box.lower(2),
                                     bc_box.upper(2),
#endif
                                     dx,
                                     adjoint_op);
        break;
#if (NDIM == 3)
    case 4: // lower z
    case 5: // upper z
        CC_ROBIN_PHYS_BDRY_OP_1_Z_FC(U,
                                     U_gcw,
                                     n_fill,
                                     acoef,
                                     bcoef,
                                     gcoef,
                                     location_index,
                                     patch_box.lower(0),
                                     patch_box.upper(0),
                                     patch_box.lower(1),
                                     patch_box.upper(1),
                                     patch_box.lower(2),
                                     patch_box.upper(2),
                                     bc_box.lower(0),
                                     bc_box.upper(0),
                                     bc_box.lower(1),
                                     bc_box.upper(1),
                                     dx,
                                     adjoint_op);
        break;
#endif
    default:
        TBOX_ASSERT(false);
    }
}

// Call the quadratic kernel for the boundary box with location index location_index that sets the ghost values of one
// component of cell-centered data, or of a component of side-centered data tangential to the boundary. The kernel
// reads the patch bounds of the component and the bounds of the tangential extent of the coefficients.
void
cc_robin_quadratic_codim1(const int adjoint_op,
                          double* const U,
                          const int U_gcw,
                          const int n_fill,
                          const BoundaryConditionCoefficients& coefficients,
                          const int location_index,
                          const Box<NDIM>& patch_box,
                          const Box<NDIM>& bc_box,
                          const double* const dx)
{
    const double* const acoef = coefficients.a.getPointer();
    const double* const bcoef = coefficients.b.getPointer();
    const double* const gcoef = coefficients.g.getPointer();
    switch (location_index)
    {
    case 0: // lower x
    case 1: // upper x
        CC_ROBIN_PHYS_BDRY_QUAD_OP_1_X_FC(U,
                                          U_gcw,
                                          n_fill,
                                          acoef,
                                          bcoef,
                                          gcoef,
                                          location_index,
                                          patch_box.lower(0),
                                          patch_box.upper(0),
                                          patch_box.lower(1),
                                          patch_box.upper(1),
#if (NDIM == 3)
                                          patch_box.lower(2),
                                          patch_box.upper(2),
#endif
                                          bc_box.lower(1),
                                          bc_box.upper(1),
#if (NDIM == 3)
                                          bc_box.lower(2),
                                          bc_box.upper(2),
#endif
                                          dx,
                                          adjoint_op);
        break;
    case 2: // lower y
    case 3: // upper y
        CC_ROBIN_PHYS_BDRY_QUAD_OP_1_Y_FC(U,
                                          U_gcw,
                                          n_fill,
                                          acoef,
                                          bcoef,
                                          gcoef,
                                          location_index,
                                          patch_box.lower(0),
                                          patch_box.upper(0),
                                          patch_box.lower(1),
                                          patch_box.upper(1),
#if (NDIM == 3)
                                          patch_box.lower(2),
                                          patch_box.upper(2),
#endif
                                          bc_box.lower(0),
                                          bc_box.upper(0),
#if (NDIM == 3)
                                          bc_box.lower(2),
                                          bc_box.upper(2),
#endif
                                          dx,
                                          adjoint_op);
        break;
#if (NDIM == 3)
    case 4: // lower z
    case 5: // upper z
        CC_ROBIN_PHYS_BDRY_QUAD_OP_1_Z_FC(U,
                                          U_gcw,
                                          n_fill,
                                          acoef,
                                          bcoef,
                                          gcoef,
                                          location_index,
                                          patch_box.lower(0),
                                          patch_box.upper(0),
                                          patch_box.lower(1),
                                          patch_box.upper(1),
                                          patch_box.lower(2),
                                          patch_box.upper(2),
                                          bc_box.lower(0),
                                          bc_box.upper(0),
                                          bc_box.lower(1),
                                          bc_box.upper(1),
                                          dx,
                                          adjoint_op);
        break;
#endif
    default:
        TBOX_ASSERT(false);
    }
}

// Call the linear kernel for the boundary box with location index location_index that sets the ghost values of the
// component of side-centered data normal to the boundary.
void
sc_robin_linear_codim1(const int adjoint_op,
                       double* const u,
                       const int u_gcw,
                       const int n_fill,
                       const BoundaryConditionCoefficients& coefficients,
                       const int location_index,
                       const Box<NDIM>& patch_box,
                       const Box<NDIM>& bc_coef_box,
                       const double* const dx)
{
    const double* const acoef = coefficients.a.getPointer();
    const double* const bcoef = coefficients.b.getPointer();
    const double* const gcoef = coefficients.g.getPointer();
    if (location_index == 0 || location_index == 1)
    {
        SC_ROBIN_PHYS_BDRY_OP_1_X_FC(u,
                                     u_gcw,
                                     n_fill,
                                     acoef,
                                     bcoef,
                                     gcoef,
                                     location_index,
                                     patch_box.lower(0),
                                     patch_box.upper(0),
                                     patch_box.lower(1),
                                     patch_box.upper(1),
#if (NDIM == 3)
                                     patch_box.lower(2),
                                     patch_box.upper(2),
#endif
                                     bc_coef_box.lower(1),
                                     bc_coef_box.upper(1),
#if (NDIM == 3)
                                     bc_coef_box.lower(2),
                                     bc_coef_box.upper(2),
#endif
                                     dx,
                                     adjoint_op);
    }
    else if (location_index == 2 || location_index == 3)
    {
        SC_ROBIN_PHYS_BDRY_OP_1_Y_FC(u,
                                     u_gcw,
                                     n_fill,
                                     acoef,
                                     bcoef,
                                     gcoef,
                                     location_index,
                                     patch_box.lower(0),
                                     patch_box.upper(0),
                                     patch_box.lower(1),
                                     patch_box.upper(1),
#if (NDIM == 3)
                                     patch_box.lower(2),
                                     patch_box.upper(2),
#endif
                                     bc_coef_box.lower(0),
                                     bc_coef_box.upper(0),
#if (NDIM == 3)
                                     bc_coef_box.lower(2),
                                     bc_coef_box.upper(2),
#endif
                                     dx,
                                     adjoint_op);
    }
#if (NDIM == 3)
    else if (location_index == 4 || location_index == 5)
    {
        SC_ROBIN_PHYS_BDRY_OP_1_Z_FC(u,
                                     u_gcw,
                                     n_fill,
                                     acoef,
                                     bcoef,
                                     gcoef,
                                     location_index,
                                     patch_box.lower(0),
                                     patch_box.upper(0),
                                     patch_box.lower(1),
                                     patch_box.upper(1),
                                     patch_box.lower(2),
                                     patch_box.upper(2),
                                     bc_coef_box.lower(0),
                                     bc_coef_box.upper(0),
                                     bc_coef_box.lower(1),
                                     bc_coef_box.upper(1),
                                     dx,
                                     adjoint_op);
    }
#endif
}

// Call the quadratic kernel for the boundary box with location index location_index that sets the ghost values of the
// component of side-centered data normal to the boundary.
void
sc_robin_quadratic_codim1(const int adjoint_op,
                          double* const u,
                          const int u_gcw,
                          const int n_fill,
                          const BoundaryConditionCoefficients& coefficients,
                          const int location_index,
                          const Box<NDIM>& patch_box,
                          const Box<NDIM>& bc_coef_box,
                          const double* const dx)
{
    const double* const acoef = coefficients.a.getPointer();
    const double* const bcoef = coefficients.b.getPointer();
    const double* const gcoef = coefficients.g.getPointer();
    if (location_index == 0 || location_index == 1)
    {
        SC_ROBIN_PHYS_BDRY_QUAD_OP_1_X_FC(u,
                                          u_gcw,
                                          n_fill,
                                          acoef,
                                          bcoef,
                                          gcoef,
                                          location_index,
                                          patch_box.lower(0),
                                          patch_box.upper(0),
                                          patch_box.lower(1),
                                          patch_box.upper(1),
#if (NDIM == 3)
                                          patch_box.lower(2),
                                          patch_box.upper(2),
#endif
                                          bc_coef_box.lower(1),
                                          bc_coef_box.upper(1),
#if (NDIM == 3)
                                          bc_coef_box.lower(2),
                                          bc_coef_box.upper(2),
#endif
                                          dx,
                                          adjoint_op);
    }
    else if (location_index == 2 || location_index == 3)
    {
        SC_ROBIN_PHYS_BDRY_QUAD_OP_1_Y_FC(u,
                                          u_gcw,
                                          n_fill,
                                          acoef,
                                          bcoef,
                                          gcoef,
                                          location_index,
                                          patch_box.lower(0),
                                          patch_box.upper(0),
                                          patch_box.lower(1),
                                          patch_box.upper(1),
#if (NDIM == 3)
                                          patch_box.lower(2),
                                          patch_box.upper(2),
#endif
                                          bc_coef_box.lower(0),
                                          bc_coef_box.upper(0),
#if (NDIM == 3)
                                          bc_coef_box.lower(2),
                                          bc_coef_box.upper(2),
#endif
                                          dx,
                                          adjoint_op);
    }
#if (NDIM == 3)
    else if (location_index == 4 || location_index == 5)
    {
        SC_ROBIN_PHYS_BDRY_QUAD_OP_1_Z_FC(u,
                                          u_gcw,
                                          n_fill,
                                          acoef,
                                          bcoef,
                                          gcoef,
                                          location_index,
                                          patch_box.lower(0),
                                          patch_box.upper(0),
                                          patch_box.lower(1),
                                          patch_box.upper(1),
                                          patch_box.lower(2),
                                          patch_box.upper(2),
                                          bc_coef_box.lower(0),
                                          bc_coef_box.upper(0),
                                          bc_coef_box.lower(1),
                                          bc_coef_box.upper(1),
                                          dx,
                                          adjoint_op);
    }
#endif
}

// Set the ghost values of one component of cell-centered data at a boundary box of codimension two or three by linear
// extrapolation from the values at the boundary boxes of lower codimension, or apply the transpose.
void
compose_cell(const int adjoint_op,
             double* const U,
             const int U_gcw,
             const BoundaryBox<NDIM>& boundary_fill_box,
             const Box<NDIM>& patch_box)
{
    const int location_index = boundary_fill_box.getLocationIndex();
    const Box<NDIM>& bc_fill_box = boundary_fill_box.getBox();
    if (boundary_fill_box.getBoundaryType() == 2)
    {
        CC_ROBIN_PHYS_BDRY_OP_2_FC(U,
                                   U_gcw,
                                   location_index,
                                   patch_box.lower(0),
                                   patch_box.upper(0),
                                   patch_box.lower(1),
                                   patch_box.upper(1),
#if (NDIM == 3)
                                   patch_box.lower(2),
                                   patch_box.upper(2),
#endif
                                   bc_fill_box.lower(0),
                                   bc_fill_box.upper(0),
                                   bc_fill_box.lower(1),
                                   bc_fill_box.upper(1),
#if (NDIM == 3)
                                   bc_fill_box.lower(2),
                                   bc_fill_box.upper(2),
#endif
                                   adjoint_op);
    }
#if (NDIM > 2)
    else
    {
        CC_ROBIN_PHYS_BDRY_OP_3_FC(U,
                                   U_gcw,
                                   location_index,
                                   patch_box.lower(0),
                                   patch_box.upper(0),
                                   patch_box.lower(1),
                                   patch_box.upper(1),
                                   patch_box.lower(2),
                                   patch_box.upper(2),
                                   bc_fill_box.lower(0),
                                   bc_fill_box.upper(0),
                                   bc_fill_box.lower(1),
                                   bc_fill_box.upper(1),
                                   bc_fill_box.lower(2),
                                   bc_fill_box.upper(2),
                                   adjoint_op);
    }
#endif
}

// Set the ghost values of the component of side-centered data normal to axis at a boundary box of codimension two or
// three by linear extrapolation from the values at the boundary boxes of lower codimension, or apply the transpose. In
// three dimensions, the component along an edge is extrapolated as cell-centered data is.
void
compose_side(const int adjoint_op,
             double* const u,
             const int u_gcw,
             const int axis,
             const BoundaryBox<NDIM>& boundary_fill_box,
             const Box<NDIM>& patch_box)
{
    const int location_index = boundary_fill_box.getLocationIndex();
    const Box<NDIM>& bc_fill_box = boundary_fill_box.getBox();
    if (boundary_fill_box.getBoundaryType() == 2)
    {
#if (NDIM == 3)
        // The edges of boundary boxes with location indices 0-3 lie along x, 4-7 along y, and 8-11 along z.
        if (axis == location_index / 4)
        {
            const Box<NDIM> side_box = SideGeometry<NDIM>::toSideBox(patch_box, axis);
            const Box<NDIM> side_bc_fill_box = SideGeometry<NDIM>::toSideBox(bc_fill_box, axis);
            CC_ROBIN_PHYS_BDRY_OP_2_FC(u,
                                       u_gcw,
                                       location_index,
                                       side_box.lower(0),
                                       side_box.upper(0),
                                       side_box.lower(1),
                                       side_box.upper(1),
                                       side_box.lower(2),
                                       side_box.upper(2),
                                       side_bc_fill_box.lower(0),
                                       side_bc_fill_box.upper(0),
                                       side_bc_fill_box.lower(1),
                                       side_bc_fill_box.upper(1),
                                       side_bc_fill_box.lower(2),
                                       side_bc_fill_box.upper(2),
                                       adjoint_op);
            return;
        }
#endif
        SC_ROBIN_PHYS_BDRY_OP_2_FC(u,
                                   u_gcw,
                                   axis,
                                   location_index,
                                   patch_box.lower(0),
                                   patch_box.upper(0),
                                   patch_box.lower(1),
                                   patch_box.upper(1),
#if (NDIM == 3)
                                   patch_box.lower(2),
                                   patch_box.upper(2),
#endif
                                   bc_fill_box.lower(0),
                                   bc_fill_box.upper(0),
                                   bc_fill_box.lower(1),
                                   bc_fill_box.upper(1),
#if (NDIM == 3)
                                   bc_fill_box.lower(2),
                                   bc_fill_box.upper(2),
#endif
                                   adjoint_op);
    }
#if (NDIM > 2)
    else
    {
        SC_ROBIN_PHYS_BDRY_OP_3_FC(u,
                                   u_gcw,
                                   axis,
                                   location_index,
                                   patch_box.lower(0),
                                   patch_box.upper(0),
                                   patch_box.lower(1),
                                   patch_box.upper(1),
                                   patch_box.lower(2),
                                   patch_box.upper(2),
                                   bc_fill_box.lower(0),
                                   bc_fill_box.upper(0),
                                   bc_fill_box.lower(1),
                                   bc_fill_box.upper(1),
                                   bc_fill_box.lower(2),
                                   bc_fill_box.upper(2),
                                   adjoint_op);
    }
#endif
}

// Set the ghost values of one component of cell-centered data at a boundary box of codimension two or three, exactly
// for quadratic functions, from the values at the boundary boxes of lower codimension and the cells nearest to the
// corner, or apply the transpose.
void
compose_cell_quadratic(const int adjoint_op,
                       double* const U,
                       const int U_gcw,
                       const BoundaryBox<NDIM>& boundary_fill_box,
                       const Box<NDIM>& patch_box)
{
    const int location_index = boundary_fill_box.getLocationIndex();
    const Box<NDIM>& bc_fill_box = boundary_fill_box.getBox();
    if (boundary_fill_box.getBoundaryType() == 2)
    {
        CC_ROBIN_PHYS_BDRY_QUAD_OP_2_FC(U,
                                        U_gcw,
                                        location_index,
                                        patch_box.lower(0),
                                        patch_box.upper(0),
                                        patch_box.lower(1),
                                        patch_box.upper(1),
#if (NDIM == 3)
                                        patch_box.lower(2),
                                        patch_box.upper(2),
#endif
                                        bc_fill_box.lower(0),
                                        bc_fill_box.upper(0),
                                        bc_fill_box.lower(1),
                                        bc_fill_box.upper(1),
#if (NDIM == 3)
                                        bc_fill_box.lower(2),
                                        bc_fill_box.upper(2),
#endif
                                        adjoint_op);
    }
#if (NDIM > 2)
    else
    {
        CC_ROBIN_PHYS_BDRY_QUAD_OP_3_FC(U,
                                        U_gcw,
                                        location_index,
                                        patch_box.lower(0),
                                        patch_box.upper(0),
                                        patch_box.lower(1),
                                        patch_box.upper(1),
                                        patch_box.lower(2),
                                        patch_box.upper(2),
                                        bc_fill_box.lower(0),
                                        bc_fill_box.upper(0),
                                        bc_fill_box.lower(1),
                                        bc_fill_box.upper(1),
                                        bc_fill_box.lower(2),
                                        bc_fill_box.upper(2),
                                        adjoint_op);
    }
#endif
}

// Set the ghost values of the component of side-centered data normal to axis at a boundary box of codimension two or
// three, exactly for quadratic functions, as for cell-centered data on the side boxes. The fill box excludes the
// boundary faces normal to axis, which are set at the adjacent boundaries. If adjoint_op is 1, apply the transpose.
void
compose_side_quadratic(const int adjoint_op,
                       double* const u,
                       const int u_gcw,
                       const int axis,
                       const BoundaryBox<NDIM>& boundary_fill_box,
                       const Box<NDIM>& patch_box)
{
    const Box<NDIM> side_box = SideGeometry<NDIM>::toSideBox(patch_box, axis);
    Box<NDIM> side_bc_fill_box = SideGeometry<NDIM>::toSideBox(boundary_fill_box.getBox(), axis);
    if (side_bc_fill_box.upper(axis) == side_box.lower(axis))
    {
        side_bc_fill_box.upper(axis) -= 1;
    }
    else if (side_bc_fill_box.lower(axis) == side_box.upper(axis))
    {
        side_bc_fill_box.lower(axis) += 1;
    }
    const BoundaryBox<NDIM> side_boundary_fill_box(
        side_bc_fill_box, boundary_fill_box.getBoundaryType(), boundary_fill_box.getLocationIndex());
    compose_cell_quadratic(adjoint_op, u, u_gcw, side_boundary_fill_box, side_box);
}
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

int
PhysicalBoundarySchemeRobinLinearCell::getRefineOpStencilWidth(const int /*smallest_ghost_width*/,
                                                               const int largest_ghost_width) const
{
    // Ghost layer k + 1 reads the cell k cells beyond the first, so the fill of g ghost layers uses g - 1 cells
    // beyond the first. On a temporary patch, the deeper layers would otherwise be computed from unset cells.
    return std::max(1, largest_ghost_width - 1);
} // getRefineOpStencilWidth

bool
PhysicalBoundarySchemeRobinLinearCell::usesCoefficients() const
{
    return true;
} // usesCoefficients

int
PhysicalBoundarySchemeRobinLinearSide::getRefineOpStencilWidth(const int /*smallest_ghost_width*/,
                                                               const int largest_ghost_width) const
{
    // Ghost layer k + 1 reads the cell k cells beyond the first, so the fill of g ghost layers uses g - 1 cells
    // beyond the first. On a temporary patch, the deeper layers would otherwise be computed from unset cells.
    return std::max(1, largest_ghost_width - 1);
} // getRefineOpStencilWidth

bool
PhysicalBoundarySchemeRobinLinearSide::usesCoefficients() const
{
    return true;
} // usesCoefficients

int
PhysicalBoundarySchemeRobinQuadraticCell::getRefineOpStencilWidth(const int /*smallest_ghost_width*/,
                                                                  const int largest_ghost_width) const
{
    return std::max(1, largest_ghost_width);
} // getRefineOpStencilWidth

bool
PhysicalBoundarySchemeRobinQuadraticCell::usesCoefficients() const
{
    return true;
} // usesCoefficients

int
PhysicalBoundarySchemeRobinQuadraticSide::getRefineOpStencilWidth(const int /*smallest_ghost_width*/,
                                                                  const int largest_ghost_width) const
{
    return std::max(1, largest_ghost_width);
} // getRefineOpStencilWidth

bool
PhysicalBoundarySchemeRobinQuadraticSide::usesCoefficients() const
{
    return true;
} // usesCoefficients

GhostValueWeights
linear_robin_ghost_value_weights(const double a, const double b, const double dx, const int ghost_layer)
{
    const double n = 1.0 + 2.0 * ghost_layer;
    GhostValueWeights w;
    w.interior_weight = -(a * n * dx - 2.0 * b) / (a * n * dx + 2.0 * b);
    w.g_weight = 2.0 * n * dx / (a * n * dx + 2.0 * b);
    return w;
} // linear_robin_ghost_value_weights

/////////////////////////////// PROTECTED ////////////////////////////////////

bool
PhysicalBoundarySchemeRobinLinearCell::appliesTo(const PatchData<NDIM>& data) const
{
    return dynamic_cast<const CellData<NDIM, double>*>(&data) != nullptr;
} // appliesTo

std::string
PhysicalBoundarySchemeRobinLinearCell::getName() const
{
    return "LINEAR";
} // getName

int
PhysicalBoundarySchemeRobinLinearCell::getMinInwardLayers(const int /*ghost_width*/,
                                                          const bool /*normal_component*/,
                                                          const int /*max_stencil_width*/) const
{
    return 0;
} // getMinInwardLayers

void
PhysicalBoundarySchemeRobinLinearCell::computeGhostValues(ArrayData<NDIM, double>& data,
                                                          const std::optional<int> axis,
                                                          const BoundaryBox<NDIM>& boundary_fill_box,
                                                          const int depth,
                                                          const BoundaryConditionCoefficients* const coefficients,
                                                          const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, coefficients, patch_geometry, /*adjoint_op*/ 0);
} // computeGhostValues

void
PhysicalBoundarySchemeRobinLinearCell::computeEdgeAndCornerGhostValues(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeEdgeAndCornerGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, patch_geometry, /*adjoint_op*/ 0);
} // computeEdgeAndCornerGhostValues

void
PhysicalBoundarySchemeRobinLinearCell::computeGhostValuesTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const BoundaryConditionCoefficients* const coefficients,
    const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, coefficients, patch_geometry, /*adjoint_op*/ 1);
} // computeGhostValuesTranspose

void
PhysicalBoundarySchemeRobinLinearCell::computeEdgeAndCornerGhostValuesTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeEdgeAndCornerGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, patch_geometry, /*adjoint_op*/ 1);
} // computeEdgeAndCornerGhostValuesTranspose

bool
PhysicalBoundarySchemeRobinLinearSide::appliesTo(const PatchData<NDIM>& data) const
{
    return dynamic_cast<const SideData<NDIM, double>*>(&data) != nullptr;
} // appliesTo

std::string
PhysicalBoundarySchemeRobinLinearSide::getName() const
{
    return "LINEAR";
} // getName

int
PhysicalBoundarySchemeRobinLinearSide::getMinInwardLayers(const int /*ghost_width*/,
                                                          const bool /*normal_component*/,
                                                          const int /*max_stencil_width*/) const
{
    return 0;
} // getMinInwardLayers

void
PhysicalBoundarySchemeRobinLinearSide::computeGhostValues(ArrayData<NDIM, double>& data,
                                                          const std::optional<int> axis,
                                                          const BoundaryBox<NDIM>& boundary_fill_box,
                                                          const int depth,
                                                          const BoundaryConditionCoefficients* const coefficients,
                                                          const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, coefficients, patch_geometry, /*adjoint_op*/ 0);
} // computeGhostValues

void
PhysicalBoundarySchemeRobinLinearSide::computeEdgeAndCornerGhostValues(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeEdgeAndCornerGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, patch_geometry, /*adjoint_op*/ 0);
} // computeEdgeAndCornerGhostValues

void
PhysicalBoundarySchemeRobinLinearSide::computeGhostValuesTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const BoundaryConditionCoefficients* const coefficients,
    const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, coefficients, patch_geometry, /*adjoint_op*/ 1);
} // computeGhostValuesTranspose

void
PhysicalBoundarySchemeRobinLinearSide::computeEdgeAndCornerGhostValuesTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeEdgeAndCornerGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, patch_geometry, /*adjoint_op*/ 1);
} // computeEdgeAndCornerGhostValuesTranspose

bool
PhysicalBoundarySchemeRobinQuadraticCell::appliesTo(const PatchData<NDIM>& data) const
{
    return dynamic_cast<const CellData<NDIM, double>*>(&data) != nullptr;
} // appliesTo

std::string
PhysicalBoundarySchemeRobinQuadraticCell::getName() const
{
    return "QUADRATIC";
} // getName

int
PhysicalBoundarySchemeRobinQuadraticCell::getMinInwardLayers(const int ghost_width,
                                                             const bool /*normal_component*/,
                                                             const int /*max_stencil_width*/) const
{
    return ghost_width + 1;
} // getMinInwardLayers

void
PhysicalBoundarySchemeRobinQuadraticCell::computeGhostValues(ArrayData<NDIM, double>& data,
                                                             const std::optional<int> axis,
                                                             const BoundaryBox<NDIM>& boundary_fill_box,
                                                             const int depth,
                                                             const BoundaryConditionCoefficients* const coefficients,
                                                             const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, coefficients, patch_geometry, /*adjoint_op*/ 0);
} // computeGhostValues

void
PhysicalBoundarySchemeRobinQuadraticCell::computeEdgeAndCornerGhostValues(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeEdgeAndCornerGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, patch_geometry, /*adjoint_op*/ 0);
} // computeEdgeAndCornerGhostValues
void
PhysicalBoundarySchemeRobinQuadraticCell::computeGhostValuesTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const BoundaryConditionCoefficients* const coefficients,
    const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, coefficients, patch_geometry, /*adjoint_op*/ 1);
} // computeGhostValuesTranspose

void
PhysicalBoundarySchemeRobinQuadraticCell::computeEdgeAndCornerGhostValuesTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeEdgeAndCornerGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, patch_geometry, /*adjoint_op*/ 1);
} // computeEdgeAndCornerGhostValuesTranspose

bool
PhysicalBoundarySchemeRobinQuadraticSide::appliesTo(const PatchData<NDIM>& data) const
{
    return dynamic_cast<const SideData<NDIM, double>*>(&data) != nullptr;
} // appliesTo

std::string
PhysicalBoundarySchemeRobinQuadraticSide::getName() const
{
    return "QUADRATIC";
} // getName

int
PhysicalBoundarySchemeRobinQuadraticSide::getMinInwardLayers(const int ghost_width,
                                                             const bool normal_component,
                                                             const int /*max_stencil_width*/) const
{
    return normal_component ? std::max(2, ghost_width) + 1 : ghost_width + 1;
} // getMinInwardLayers

void
PhysicalBoundarySchemeRobinQuadraticSide::computeGhostValues(ArrayData<NDIM, double>& data,
                                                             const std::optional<int> axis,
                                                             const BoundaryBox<NDIM>& boundary_fill_box,
                                                             const int depth,
                                                             const BoundaryConditionCoefficients* const coefficients,
                                                             const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, coefficients, patch_geometry, /*adjoint_op*/ 0);
} // computeGhostValues

void
PhysicalBoundarySchemeRobinQuadraticSide::computeEdgeAndCornerGhostValues(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeEdgeAndCornerGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, patch_geometry, /*adjoint_op*/ 0);
} // computeEdgeAndCornerGhostValues

void
PhysicalBoundarySchemeRobinQuadraticSide::computeGhostValuesTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const BoundaryConditionCoefficients* const coefficients,
    const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, coefficients, patch_geometry, /*adjoint_op*/ 1);
} // computeGhostValuesTranspose

void
PhysicalBoundarySchemeRobinQuadraticSide::computeEdgeAndCornerGhostValuesTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const PhysicalBoundaryPatchGeometry& patch_geometry) const
{
    computeEdgeAndCornerGhostValuesOrTranspose(data, axis, boundary_fill_box, depth, patch_geometry, /*adjoint_op*/ 1);
} // computeEdgeAndCornerGhostValuesTranspose

/////////////////////////////// PRIVATE //////////////////////////////////////

void
PhysicalBoundarySchemeRobinLinearCell::computeGhostValuesOrTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const BoundaryConditionCoefficients* const coefficients,
    const PhysicalBoundaryPatchGeometry& patch_geometry,
    const int adjoint_op) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!axis);
    TBOX_ASSERT(coefficients);
#endif
    NULL_USE(axis);
    cc_robin_linear_codim1(adjoint_op,
                           data.getPointer(depth),
                           get_ghost_width(data, patch_geometry.patch_box),
                           get_fill_layers(boundary_fill_box),
                           *coefficients,
                           boundary_fill_box.getLocationIndex(),
                           patch_geometry.patch_box,
                           boundary_fill_box.getBox(),
                           patch_geometry.dx.data());
} // computeGhostValuesOrTranspose

void
PhysicalBoundarySchemeRobinLinearCell::computeEdgeAndCornerGhostValuesOrTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const PhysicalBoundaryPatchGeometry& patch_geometry,
    const int adjoint_op) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!axis);
#endif
    NULL_USE(axis);
    compose_cell(adjoint_op,
                 data.getPointer(depth),
                 get_ghost_width(data, patch_geometry.patch_box),
                 boundary_fill_box,
                 patch_geometry.patch_box);
} // computeEdgeAndCornerGhostValuesOrTranspose

void
PhysicalBoundarySchemeRobinLinearSide::computeGhostValuesOrTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const BoundaryConditionCoefficients* const coefficients,
    const PhysicalBoundaryPatchGeometry& patch_geometry,
    const int adjoint_op) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(axis);
    TBOX_ASSERT(coefficients);
#endif
    const int location_index = boundary_fill_box.getLocationIndex();
    const int ghost_width = get_ghost_width(data, patch_geometry.patch_box);
    const Box<NDIM>& bc_coef_box = coefficients->a.getBox();
    if (*axis == location_index / 2)
    {
        sc_robin_linear_codim1(adjoint_op,
                               data.getPointer(depth),
                               ghost_width,
                               get_fill_layers(boundary_fill_box),
                               *coefficients,
                               location_index,
                               patch_geometry.patch_box,
                               bc_coef_box,
                               patch_geometry.dx.data());
    }
    else
    {
        cc_robin_linear_codim1(adjoint_op,
                               data.getPointer(depth),
                               ghost_width,
                               get_fill_layers(boundary_fill_box),
                               *coefficients,
                               location_index,
                               SideGeometry<NDIM>::toSideBox(patch_geometry.patch_box, *axis),
                               bc_coef_box,
                               patch_geometry.dx.data());
    }
} // computeGhostValuesOrTranspose

void
PhysicalBoundarySchemeRobinLinearSide::computeEdgeAndCornerGhostValuesOrTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const PhysicalBoundaryPatchGeometry& patch_geometry,
    const int adjoint_op) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(axis);
#endif
    compose_side(adjoint_op,
                 data.getPointer(depth),
                 get_ghost_width(data, patch_geometry.patch_box),
                 *axis,
                 boundary_fill_box,
                 patch_geometry.patch_box);
} // computeEdgeAndCornerGhostValuesOrTranspose

void
PhysicalBoundarySchemeRobinQuadraticCell::computeGhostValuesOrTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const BoundaryConditionCoefficients* const coefficients,
    const PhysicalBoundaryPatchGeometry& patch_geometry,
    const int adjoint_op) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!axis);
    TBOX_ASSERT(coefficients);
#endif
    NULL_USE(axis);
    cc_robin_quadratic_codim1(adjoint_op,
                              data.getPointer(depth),
                              get_ghost_width(data, patch_geometry.patch_box),
                              get_fill_layers(boundary_fill_box),
                              *coefficients,
                              boundary_fill_box.getLocationIndex(),
                              patch_geometry.patch_box,
                              boundary_fill_box.getBox(),
                              patch_geometry.dx.data());
} // computeGhostValuesOrTranspose

void
PhysicalBoundarySchemeRobinQuadraticCell::computeEdgeAndCornerGhostValuesOrTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const PhysicalBoundaryPatchGeometry& patch_geometry,
    const int adjoint_op) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!axis);
#endif
    NULL_USE(axis);
    compose_cell_quadratic(adjoint_op,
                           data.getPointer(depth),
                           get_ghost_width(data, patch_geometry.patch_box),
                           boundary_fill_box,
                           patch_geometry.patch_box);
} // computeEdgeAndCornerGhostValuesOrTranspose

void
PhysicalBoundarySchemeRobinQuadraticSide::computeGhostValuesOrTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const BoundaryConditionCoefficients* const coefficients,
    const PhysicalBoundaryPatchGeometry& patch_geometry,
    const int adjoint_op) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(axis);
    TBOX_ASSERT(coefficients);
#endif
    const int location_index = boundary_fill_box.getLocationIndex();
    const int ghost_width = get_ghost_width(data, patch_geometry.patch_box);
    const Box<NDIM>& bc_coef_box = coefficients->a.getBox();
    if (*axis == location_index / 2)
    {
        sc_robin_quadratic_codim1(adjoint_op,
                                  data.getPointer(depth),
                                  ghost_width,
                                  get_fill_layers(boundary_fill_box),
                                  *coefficients,
                                  location_index,
                                  patch_geometry.patch_box,
                                  bc_coef_box,
                                  patch_geometry.dx.data());
    }
    else
    {
        cc_robin_quadratic_codim1(adjoint_op,
                                  data.getPointer(depth),
                                  ghost_width,
                                  get_fill_layers(boundary_fill_box),
                                  *coefficients,
                                  location_index,
                                  SideGeometry<NDIM>::toSideBox(patch_geometry.patch_box, *axis),
                                  bc_coef_box,
                                  patch_geometry.dx.data());
    }
} // computeGhostValuesOrTranspose

void
PhysicalBoundarySchemeRobinQuadraticSide::computeEdgeAndCornerGhostValuesOrTranspose(
    ArrayData<NDIM, double>& data,
    const std::optional<int> axis,
    const BoundaryBox<NDIM>& boundary_fill_box,
    const int depth,
    const PhysicalBoundaryPatchGeometry& patch_geometry,
    const int adjoint_op) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(axis);
#endif
    compose_side_quadratic(adjoint_op,
                           data.getPointer(depth),
                           get_ghost_width(data, patch_geometry.patch_box),
                           *axis,
                           boundary_fill_box,
                           patch_geometry.patch_box);
} // computeEdgeAndCornerGhostValuesOrTranspose

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
