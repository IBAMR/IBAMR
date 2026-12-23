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

#include <tbox/Utilities.h>

#include <ArrayData.h>
#include <Box.h>
#include <CellData.h>
#include <SideData.h>
#include <SideGeometry.h>

#include <algorithm>
#include <array>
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
#define SC_ROBIN_PHYS_BDRY_QUAD_OP_2_FC IBTK_FC_FUNC(scrobinphysbdryquadop22d, SCROBINPHYSBDRYQUADOP22D)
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
#define SC_ROBIN_PHYS_BDRY_QUAD_OP_2_FC IBTK_FC_FUNC(scrobinphysbdryquadop23d, SCROBINPHYSBDRYQUADOP23D)
#define SC_ROBIN_PHYS_BDRY_QUAD_OP_3_FC IBTK_FC_FUNC(scrobinphysbdryquadop33d, SCROBINPHYSBDRYQUADOP33D)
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

    void SC_ROBIN_PHYS_BDRY_OP_2_FC(double* u0,
                                    double* u1,
#if (NDIM == 3)
                                    double* u2,
#endif
                                    const int& u_gcw,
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

    void SC_ROBIN_PHYS_BDRY_QUAD_OP_2_FC(double* u0,
                                         double* u1,
#if (NDIM == 3)
                                         double* u2,
#endif
                                         const int& u_gcw,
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
    void SC_ROBIN_PHYS_BDRY_OP_3_FC(double* u0,
                                    double* u1,
                                    double* u2,
                                    const int& u_gcw,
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

    void SC_ROBIN_PHYS_BDRY_QUAD_OP_3_FC(double* u0,
                                         double* u1,
                                         double* u2,
                                         const int& u_gcw,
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
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Call the kernel for the boundary box with location index location_index that sets the ghost values of one component
// of cell-centered data, or of the components of side-centered data tangential to the boundary. The kernel reads the
// patch bounds of the component and the bounds of the tangential extent of the coefficients.
void
cc_robin_codim1(const bool linear,
                const int adjoint_op,
                double* const U,
                const int U_gcw,
                const int n_fill,
                const double* const acoef,
                const double* const bcoef,
                const double* const gcoef,
                const int location_index,
                const Box<NDIM>& patch_box,
                const Box<NDIM>& bc_box,
                const double* const dx)
{
    switch (location_index)
    {
    case 0: // lower x
    case 1: // upper x
        if (linear)
        {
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
        }
        else
        {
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
        }
        break;
    case 2: // lower y
    case 3: // upper y
        if (linear)
        {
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
        }
        else
        {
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
        }
        break;
#if (NDIM == 3)
    case 4: // lower z
    case 5: // upper z
        if (linear)
        {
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
        }
        else
        {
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
        }
        break;
#endif
    default:
        TBOX_ASSERT(false);
    }
}

// Call the kernel for the boundary box with location index location_index that sets the ghost values of the component
// of side-centered data normal to the boundary.
void
sc_robin_codim1(const bool linear,
                const int adjoint_op,
                double* const u,
                const int u_gcw,
                const int n_fill,
                const double* const acoef,
                const double* const bcoef,
                const double* const gcoef,
                const int location_index,
                const Box<NDIM>& patch_box,
                const Box<NDIM>& bc_coef_box,
                const double* const dx)
{
    if (location_index == 0 || location_index == 1)
    {
        if (linear)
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
        else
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
    }
    else if (location_index == 2 || location_index == 3)
    {
        if (linear)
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
        else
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
    }
#if (NDIM == 3)
    else if (location_index == 4 || location_index == 5)
    {
        if (linear)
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
        else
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
    }
#endif
}

void
complete_cell(const bool linear,
              const int adjoint_op,
              const BoundaryConditionCoefficients* const coefficients,
              CellData<NDIM, double>& data,
              const int depth,
              const PhysicalBoundaryFillBox& boundary_fill_box)
{
    const int data_gcw = (data.getGhostCellWidth()).max();
    // The kernels set the layers of the fill box normal to the boundary.
    const int n_fill = boundary_fill_box.box.numberCells(boundary_fill_box.location_index / 2);
    cc_robin_codim1(linear,
                    adjoint_op,
                    data.getPointer(depth),
                    data_gcw,
                    n_fill,
                    coefficients->a.getPointer(),
                    coefficients->b.getPointer(),
                    coefficients->g.getPointer(),
                    boundary_fill_box.location_index,
                    data.getBox(),
                    boundary_fill_box.box,
                    boundary_fill_box.dx.data());
}

void
complete_side(const bool linear,
              const int adjoint_op,
              const BoundaryConditionCoefficients* const coefficients,
              SideData<NDIM, double>& data,
              const int depth,
              const int data_axis,
              const PhysicalBoundaryFillBox& boundary_fill_box)
{
    const int data_gcw = (data.getGhostCellWidth()).max();
    // The kernels set the layers of the fill box normal to the boundary.
    const int n_fill = boundary_fill_box.box.numberCells(boundary_fill_box.location_index / 2);
    const Box<NDIM>& bc_coef_box = coefficients->a.getBox();
    if (data_axis == boundary_fill_box.location_index / 2)
    {
        sc_robin_codim1(linear,
                        adjoint_op,
                        data.getPointer(data_axis, depth),
                        data_gcw,
                        n_fill,
                        coefficients->a.getPointer(),
                        coefficients->b.getPointer(),
                        coefficients->g.getPointer(),
                        boundary_fill_box.location_index,
                        data.getBox(),
                        bc_coef_box,
                        boundary_fill_box.dx.data());
    }
    else
    {
        cc_robin_codim1(linear,
                        adjoint_op,
                        data.getPointer(data_axis, depth),
                        data_gcw,
                        n_fill,
                        coefficients->a.getPointer(),
                        coefficients->b.getPointer(),
                        coefficients->g.getPointer(),
                        boundary_fill_box.location_index,
                        SideGeometry<NDIM>::toSideBox(data.getBox(), data_axis),
                        bc_coef_box,
                        boundary_fill_box.dx.data());
    }
}

void
compose_cell(const bool linear,
             const int adjoint_op,
             CellData<NDIM, double>& data,
             const int depth,
             const PhysicalBoundaryFillBox& boundary_fill_box)
{
    const Box<NDIM>& patch_box = data.getBox();
    const int data_gcw = (data.getGhostCellWidth()).max();
    const int location_index = boundary_fill_box.location_index;
    const Box<NDIM>& bc_fill_box = boundary_fill_box.box;
    const auto cc_codim2_kernel = [linear, adjoint_op](auto... args)
    {
        if (linear)
        {
            CC_ROBIN_PHYS_BDRY_OP_2_FC(args..., adjoint_op);
        }
        else
        {
            CC_ROBIN_PHYS_BDRY_QUAD_OP_2_FC(args..., adjoint_op);
        }
    };
#if (NDIM == 3)
    const auto cc_codim3_kernel = [linear, adjoint_op](auto... args)
    {
        if (linear)
        {
            CC_ROBIN_PHYS_BDRY_OP_3_FC(args..., adjoint_op);
        }
        else
        {
            CC_ROBIN_PHYS_BDRY_QUAD_OP_3_FC(args..., adjoint_op);
        }
    };
#endif
    if (boundary_fill_box.codim == 2)
    {
        cc_codim2_kernel(data.getPointer(depth),
                         data_gcw,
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
#if (NDIM == 2)
                         bc_fill_box.upper(1));
#else
                         bc_fill_box.upper(1),
                         bc_fill_box.lower(2),
                         bc_fill_box.upper(2));
#endif
    }
#if (NDIM > 2)
    else
    {
        cc_codim3_kernel(data.getPointer(depth),
                         data_gcw,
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
                         bc_fill_box.upper(2));
    }
#endif
}

void
compose_side(const bool linear,
             const int adjoint_op,
             SideData<NDIM, double>& data,
             const int depth,
             const PhysicalBoundaryFillBox& boundary_fill_box)
{
    const Box<NDIM>& patch_box = data.getBox();
    const int data_gcw = (data.getGhostCellWidth()).max();
    const int location_index = boundary_fill_box.location_index;
    const Box<NDIM>& bc_fill_box = boundary_fill_box.box;
    const auto sc_codim2_kernel = [linear, adjoint_op](auto... args)
    {
        if (linear)
        {
            SC_ROBIN_PHYS_BDRY_OP_2_FC(args..., adjoint_op);
        }
        else
        {
            SC_ROBIN_PHYS_BDRY_QUAD_OP_2_FC(args..., adjoint_op);
        }
    };
#if (NDIM == 3)
    const auto cc_codim2_kernel = [linear, adjoint_op](auto... args)
    {
        if (linear)
        {
            CC_ROBIN_PHYS_BDRY_OP_2_FC(args..., adjoint_op);
        }
        else
        {
            CC_ROBIN_PHYS_BDRY_QUAD_OP_2_FC(args..., adjoint_op);
        }
    };
    const auto sc_codim3_kernel = [linear, adjoint_op](auto... args)
    {
        if (linear)
        {
            SC_ROBIN_PHYS_BDRY_OP_3_FC(args..., adjoint_op);
        }
        else
        {
            SC_ROBIN_PHYS_BDRY_QUAD_OP_3_FC(args..., adjoint_op);
        }
    };
#endif
    if (boundary_fill_box.codim == 2)
    {
#if (NDIM == 3)
        std::array<Box<NDIM>, NDIM> side_box;
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            side_box[axis] = SideGeometry<NDIM>::toSideBox(patch_box, axis);
        }
#endif
        sc_codim2_kernel(data.getPointer(0, depth),
                         data.getPointer(1, depth),
#if (NDIM == 3)
                         data.getPointer(2, depth),
#endif
                         data_gcw,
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
#if (NDIM == 2)
                         bc_fill_box.upper(1));
#else
                         bc_fill_box.upper(1),
                         bc_fill_box.lower(2),
                         bc_fill_box.upper(2));
#endif
#if (NDIM == 3)
        if (location_index < 4)
        {
            static const unsigned int axis = 0;
            Box<NDIM> side_bc_fill_box = SideGeometry<NDIM>::toSideBox(bc_fill_box, axis);
            cc_codim2_kernel(data.getPointer(axis, depth),
                             data_gcw,
                             location_index,
                             side_box[axis].lower(0),
                             side_box[axis].upper(0),
                             side_box[axis].lower(1),
                             side_box[axis].upper(1),
                             side_box[axis].lower(2),
                             side_box[axis].upper(2),
                             side_bc_fill_box.lower(0),
                             side_bc_fill_box.upper(0),
                             side_bc_fill_box.lower(1),
                             side_bc_fill_box.upper(1),
                             side_bc_fill_box.lower(2),
                             side_bc_fill_box.upper(2));
        }
        else if (location_index >= 4 && location_index < 8)
        {
            static const unsigned int axis = 1;
            Box<NDIM> side_bc_fill_box = SideGeometry<NDIM>::toSideBox(bc_fill_box, axis);
            cc_codim2_kernel(data.getPointer(axis, depth),
                             data_gcw,
                             location_index,
                             side_box[axis].lower(0),
                             side_box[axis].upper(0),
                             side_box[axis].lower(1),
                             side_box[axis].upper(1),
                             side_box[axis].lower(2),
                             side_box[axis].upper(2),
                             side_bc_fill_box.lower(0),
                             side_bc_fill_box.upper(0),
                             side_bc_fill_box.lower(1),
                             side_bc_fill_box.upper(1),
                             side_bc_fill_box.lower(2),
                             side_bc_fill_box.upper(2));
        }
        else if (location_index >= 8 && location_index < 12)
        {
            static const unsigned int axis = 2;
            Box<NDIM> side_bc_fill_box = SideGeometry<NDIM>::toSideBox(bc_fill_box, axis);
            cc_codim2_kernel(data.getPointer(axis, depth),
                             data_gcw,
                             location_index,
                             side_box[axis].lower(0),
                             side_box[axis].upper(0),
                             side_box[axis].lower(1),
                             side_box[axis].upper(1),
                             side_box[axis].lower(2),
                             side_box[axis].upper(2),
                             side_bc_fill_box.lower(0),
                             side_bc_fill_box.upper(0),
                             side_bc_fill_box.lower(1),
                             side_bc_fill_box.upper(1),
                             side_bc_fill_box.lower(2),
                             side_bc_fill_box.upper(2));
        }
#endif
    }
#if (NDIM > 2)
    else
    {
        sc_codim3_kernel(data.getPointer(0, depth),
                         data.getPointer(1, depth),
                         data.getPointer(2, depth),
                         data_gcw,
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
                         bc_fill_box.upper(2));
    }
#endif
}

// Linear interpolation of the Robin boundary condition. The scheme sets the first ghost cell or face from the
// first cell or face inward, and the rest of the ghost values by linear extrapolation along the normal.
class LinearRobinScheme
{
public:
    std::string name() const
    {
        return "LINEAR";
    }

    PhysicalBoundaryStencilWidths widths(const int /*smallest_ghost_width*/, const int /*largest_ghost_width*/) const
    {
        PhysicalBoundaryStencilWidths widths;
        widths.refine_op_stencil_width = 1;
        return widths;
    }

    bool usesCoefficients() const
    {
        return true;
    }

    GhostValueWeights ghostValueWeights(const double a, const double b, const double dx, const int ghost_layer) const
    {
        const double n = 1.0 + 2.0 * ghost_layer;
        GhostValueWeights w;
        w.num_interior_values = 1;
        w.interior_layers[0] = ghost_layer;
        w.interior_weights[0] = -(a * n * dx - 2.0 * b) / (a * n * dx + 2.0 * b);
        w.g_weight = 2.0 * n * dx / (a * n * dx + 2.0 * b);
        return w;
    }

    void complete(const BoundaryConditionCoefficients* const coefficients,
                  CellData<NDIM, double>& data,
                  const int depth,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        complete_cell(true, 0, coefficients, data, depth, boundary_fill_box);
    }

    void complete(const BoundaryConditionCoefficients* const coefficients,
                  SideData<NDIM, double>& data,
                  const int depth,
                  const int data_axis,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        complete_side(true, 0, coefficients, data, depth, data_axis, boundary_fill_box);
    }

    void compose(CellData<NDIM, double>& data, const int depth, const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        compose_cell(true, 0, data, depth, boundary_fill_box);
    }

    void compose(SideData<NDIM, double>& data, const int depth, const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        compose_side(true, 0, data, depth, boundary_fill_box);
    }

    void completeTranspose(const BoundaryConditionCoefficients* const coefficients,
                           CellData<NDIM, double>& data,
                           const int depth,
                           const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        complete_cell(true, 1, coefficients, data, depth, boundary_fill_box);
    }

    void completeTranspose(const BoundaryConditionCoefficients* const coefficients,
                           SideData<NDIM, double>& data,
                           const int depth,
                           const int data_axis,
                           const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        complete_side(true, 1, coefficients, data, depth, data_axis, boundary_fill_box);
    }

    void composeTranspose(CellData<NDIM, double>& data,
                          const int depth,
                          const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        compose_cell(true, 1, data, depth, boundary_fill_box);
    }

    void composeTranspose(SideData<NDIM, double>& data,
                          const int depth,
                          const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        compose_side(true, 1, data, depth, boundary_fill_box);
    }
};

// Quadratic interpolation of the Robin boundary condition. A fill of w layers uses w cells beyond the first, and for
// the normal component of side-centered data two faces inward where b = 0 and w faces elsewhere. The widths take w as
// the ghost width.
class QuadraticRobinScheme
{
public:
    std::string name() const
    {
        return "QUADRATIC";
    }

    PhysicalBoundaryStencilWidths widths(const int /*smallest_ghost_width*/, const int largest_ghost_width) const
    {
        PhysicalBoundaryStencilWidths widths;
        widths.refine_op_stencil_width = std::max(1, largest_ghost_width);
        widths.min_inward_layers = largest_ghost_width + 1;
        widths.min_normal_inward_layers = largest_ghost_width;
        widths.min_normal_dirichlet_inward_layers = 2;
        return widths;
    }

    bool usesCoefficients() const
    {
        return true;
    }

    void complete(const BoundaryConditionCoefficients* const coefficients,
                  CellData<NDIM, double>& data,
                  const int depth,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        complete_cell(false, 0, coefficients, data, depth, boundary_fill_box);
    }

    void complete(const BoundaryConditionCoefficients* const coefficients,
                  SideData<NDIM, double>& data,
                  const int depth,
                  const int data_axis,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        complete_side(false, 0, coefficients, data, depth, data_axis, boundary_fill_box);
    }

    void compose(CellData<NDIM, double>& data, const int depth, const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        compose_cell(false, 0, data, depth, boundary_fill_box);
    }

    void compose(SideData<NDIM, double>& data, const int depth, const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        compose_side(false, 0, data, depth, boundary_fill_box);
    }

    void completeTranspose(const BoundaryConditionCoefficients* const coefficients,
                           CellData<NDIM, double>& data,
                           const int depth,
                           const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        complete_cell(false, 1, coefficients, data, depth, boundary_fill_box);
    }

    void completeTranspose(const BoundaryConditionCoefficients* const coefficients,
                           SideData<NDIM, double>& data,
                           const int depth,
                           const int data_axis,
                           const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        complete_side(false, 1, coefficients, data, depth, data_axis, boundary_fill_box);
    }

    void composeTranspose(CellData<NDIM, double>& data,
                          const int depth,
                          const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        compose_cell(false, 1, data, depth, boundary_fill_box);
    }

    void composeTranspose(SideData<NDIM, double>& data,
                          const int depth,
                          const PhysicalBoundaryFillBox& boundary_fill_box) const
    {
        compose_side(false, 1, data, depth, boundary_fill_box);
    }
};
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

PhysicalBoundaryScheme
make_linear_robin_physical_boundary_scheme()
{
    static const PhysicalBoundaryScheme scheme(std::in_place_type<LinearRobinScheme>);
    return scheme;
}

PhysicalBoundaryScheme
make_quadratic_robin_physical_boundary_scheme()
{
    static const PhysicalBoundaryScheme scheme(std::in_place_type<QuadraticRobinScheme>);
    return scheme;
}

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
