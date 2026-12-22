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

#include <ibamr/StaggeredStokesBoxRelaxationFACOperator.h>
#include <ibamr/StaggeredStokesFACPreconditionerStrategy.h>

#include <ibtk/IBTK_CHKERRQ.h>
#include <ibtk/PhysicalBoundaryUtilities.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/CoarseFineGhostFill.h>

#include <tbox/Array.h>
#include <tbox/Database.h>
#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <petscksp.h>
#include <petscmat.h>
#include <petscpc.h>
#include <petscsys.h>
#include <petscvec.h>

#include <BasePatchLevel.h>
#include <BoundaryBox.h>
#include <Box.h>
#include <BoxList.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <CellIndex.h>
#include <Index.h>
#include <IntVector.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <PoissonSpecifications.h>
#include <SAMRAIVectorReal.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideIndex.h>

#include <algorithm>
#include <array>
#include <limits>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Number of ghosts cells used for each variable quantity.
static const int GHOSTS = 1;

inline int
compute_side_index(const hier::Index<NDIM>& i, const Box<NDIM>& box, const unsigned int axis)
{
    const Box<NDIM> side_box = SideGeometry<NDIM>::toSideBox(box, axis);
    if (!side_box.contains(i)) return -1;
    int offset = 0;
    for (unsigned int d = 0; d < axis; ++d)
    {
        offset += SideGeometry<NDIM>::toSideBox(box, d).size();
    }
    return offset + side_box.offset(i);
} // compute_side_index

inline int
compute_cell_index(const hier::Index<NDIM>& i, const Box<NDIM>& box)
{
    if (!box.contains(i)) return -1;
    int offset = 0;
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        offset += SideGeometry<NDIM>::toSideBox(box, axis).size();
    }
    return box.offset(i) + offset;
} // compute_cell_index

void
buildBoxOperator(Mat& A,
                 const PoissonSpecifications& U_problem_coefs,
                 const Box<NDIM>& box,
                 const Box<NDIM>& ghost_box,
                 const std::array<double, NDIM>& dx)
{
    int ierr;

    const double C = (U_problem_coefs.cIsZero() ? 0.0 : U_problem_coefs.getCConstant());
    const double D = U_problem_coefs.getDConstant();

    // Allocate a PETSc matrix for the box operator.
    std::array<Box<NDIM>, NDIM> side_boxes;
    std::array<BoxList<NDIM>, NDIM> side_ghost_boxes;
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        side_boxes[axis] = SideGeometry<NDIM>::toSideBox(box, axis);
        side_ghost_boxes[axis] = SideGeometry<NDIM>::toSideBox(ghost_box, axis);
        side_ghost_boxes[axis].removeIntersections(side_boxes[axis]);
    }
    BoxList<NDIM> cell_ghost_boxes(ghost_box);
    cell_ghost_boxes.removeIntersections(box);

    int size = 0;
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        size += SideGeometry<NDIM>::toSideBox(ghost_box, axis).size();
    }
    size += ghost_box.size();

    static const int U_stencil_sz = 2 * NDIM + 3;
    static const int P_stencil_sz = 2 * NDIM + 1;
    std::vector<int> nnz(size, 0);

    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        for (Box<NDIM>::Iterator b(side_boxes[axis]); b; b++)
        {
            nnz[compute_side_index(b(), ghost_box, axis)] = std::min(size, U_stencil_sz);
        }
        for (BoxList<NDIM>::Iterator bl(side_ghost_boxes[axis]); bl; bl++)
        {
            for (Box<NDIM>::Iterator b(bl()); b; b++)
            {
                nnz[compute_side_index(b(), ghost_box, axis)] = 1;
            }
        }
    }

    for (Box<NDIM>::Iterator b(box); b; b++)
    {
        nnz[compute_cell_index(b(), ghost_box)] = std::min(size, P_stencil_sz);
    }
    for (BoxList<NDIM>::Iterator bl(cell_ghost_boxes); bl; bl++)
    {
        for (Box<NDIM>::Iterator b(bl()); b; b++)
        {
            nnz[compute_cell_index(b(), ghost_box)] = 1;
        }
    }

    ierr = MatCreateSeqAIJ(PETSC_COMM_SELF, size, size, 0, get_data_or_null(nnz), &A);
    IBTK_CHKERRQ(ierr);

// Set some general matrix options.
#if !defined(NDEBUG)
    ierr = MatSetOption(A, MAT_NEW_NONZERO_LOCATION_ERR, PETSC_TRUE);
    IBTK_CHKERRQ(ierr);
    ierr = MatSetOption(A, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_TRUE);
    IBTK_CHKERRQ(ierr);
#endif

    // Set the matrix coefficients to correspond to the standard finite
    // difference approximation to the time-dependent incompressible Stokes
    // operator.
    //
    // Note that boundary conditions at both physical boundaries and at
    // coarse-fine interfaces are implicitly treated by setting ghost cell
    // values appropriately.  Thus the matrix coefficients are independent of
    // any boundary conditions.
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        for (Box<NDIM>::Iterator b(side_boxes[axis]); b; b++)
        {
            hier::Index<NDIM> i = b();
            const int mat_row = compute_side_index(i, ghost_box, axis);

            std::vector<int> mat_cols(U_stencil_sz, -1);
            std::vector<double> mat_vals(U_stencil_sz, 0.0);

            mat_cols[0] = mat_row;
            mat_vals[0] = C;

            for (unsigned int d = 0; d < NDIM; ++d)
            {
                hier::Index<NDIM> shift = 0;
                shift(d) = 1;
                const hier::Index<NDIM> u_left = i - shift;
                const hier::Index<NDIM> u_rght = i + shift;
                mat_cols[2 * d + 1] = compute_side_index(u_left, ghost_box, axis);
                mat_cols[2 * d + 2] = compute_side_index(u_rght, ghost_box, axis);

                mat_vals[0] -= 2.0 * D / (dx[d] * dx[d]);
                mat_vals[2 * d + 1] = D / (dx[d] * dx[d]);
                mat_vals[2 * d + 2] = D / (dx[d] * dx[d]);
            }

            hier::Index<NDIM> shift = 0;
            shift(axis) = 1;
            const hier::Index<NDIM> p_left = i - shift;
            const hier::Index<NDIM> p_rght = i;
            mat_cols[2 * NDIM + 1] = compute_cell_index(p_left, ghost_box);
            mat_cols[2 * NDIM + 2] = compute_cell_index(p_rght, ghost_box);

            mat_vals[2 * NDIM + 1] = -1.0 / dx[axis];
            mat_vals[2 * NDIM + 2] = 1.0 / dx[axis];

            static const int m = 1;
            static const int n = U_stencil_sz;
            ierr = MatSetValues(A, m, &mat_row, n, mat_cols.data(), mat_vals.data(), INSERT_VALUES);
            IBTK_CHKERRQ(ierr);
        }
    }

    for (Box<NDIM>::Iterator b(box); b; b++)
    {
        hier::Index<NDIM> i = b();
        const int mat_row = compute_cell_index(i, ghost_box);

        std::vector<int> mat_cols(P_stencil_sz, -1);
        std::vector<double> mat_vals(P_stencil_sz, 0.0);

        mat_cols[0] = mat_row;
        mat_vals[0] = 0.0;

        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            hier::Index<NDIM> shift = 0;
            shift(axis) = 1;
            const hier::Index<NDIM> u_left = i;
            const hier::Index<NDIM> u_rght = i + shift;
            mat_cols[2 * axis + 1] = compute_side_index(u_left, ghost_box, axis);
            mat_cols[2 * axis + 2] = compute_side_index(u_rght, ghost_box, axis);

            mat_vals[2 * axis + 1] = 1.0 / dx[axis];
            mat_vals[2 * axis + 2] = -1.0 / dx[axis];
        }

        static const int m = 1;
        static const int n = P_stencil_sz;
        ierr = MatSetValues(A, m, &mat_row, n, mat_cols.data(), mat_vals.data(), INSERT_VALUES);
        IBTK_CHKERRQ(ierr);
    }

    // Set the entries in the ghost cell region so that ghost cell values are
    // not modified by the smoother.
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        for (BoxList<NDIM>::Iterator bl(side_ghost_boxes[axis]); bl; bl++)
        {
            for (Box<NDIM>::Iterator b(bl()); b; b++)
            {
                const int i = compute_side_index(b(), ghost_box, axis);
                ierr = MatSetValue(A, i, i, 1.0, INSERT_VALUES);
                IBTK_CHKERRQ(ierr);
            }
        }
    }

    for (BoxList<NDIM>::Iterator bl(cell_ghost_boxes); bl; bl++)
    {
        for (Box<NDIM>::Iterator b(bl()); b; b++)
        {
            const int i = compute_cell_index(b(), ghost_box);
            ierr = MatSetValue(A, i, i, 1.0, INSERT_VALUES);
            IBTK_CHKERRQ(ierr);
        }
    }

    // Assemble the matrices.
    ierr = MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY);
    IBTK_CHKERRQ(ierr);
    ierr = MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY);
    IBTK_CHKERRQ(ierr);
    return;
} // buildBoxOperator

// Move the contributions of the values outside the box, including ghost values, to the right-hand side.
void
modifyRhsForBcs(Vec& v,
                const SideData<NDIM, double>& U_data,
                const CellData<NDIM, double>& P_data,
                const PoissonSpecifications& U_problem_coefs,
                const Box<NDIM>& box,
                const Box<NDIM>& ghost_box,
                const double* const dx)
{
    int ierr;

    const double D = U_problem_coefs.getDConstant();
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        const Box<NDIM> side_box = SideGeometry<NDIM>::toSideBox(box, axis);
        for (Box<NDIM>::Iterator b(side_box); b; b++)
        {
            hier::Index<NDIM> i = b();
            const int idx = compute_side_index(i, ghost_box, axis);

            for (unsigned int d = 0; d < NDIM; ++d)
            {
                hier::Index<NDIM> shift = 0;
                shift(d) = 1;
                const hier::Index<NDIM> u_left = i - shift;
                const hier::Index<NDIM> u_rght = i + shift;
                if (!side_box.contains(u_left))
                {
                    // Move the off-box neighbor's term, +D/dx^2 times its value, to the right-hand side.
                    ierr = VecSetValue(v,
                                       idx,
                                       -D * U_data(SideIndex<NDIM>(u_left, axis, SideIndex<NDIM>::Lower)) /
                                           (dx[d] * dx[d]),
                                       ADD_VALUES);
                    IBTK_CHKERRQ(ierr);
                }
                if (!side_box.contains(u_rght))
                {
                    ierr = VecSetValue(v,
                                       idx,
                                       -D * U_data(SideIndex<NDIM>(u_rght, axis, SideIndex<NDIM>::Lower)) /
                                           (dx[d] * dx[d]),
                                       ADD_VALUES);
                    IBTK_CHKERRQ(ierr);
                }
            }

            hier::Index<NDIM> shift = 0;
            shift(axis) = 1;
            const hier::Index<NDIM> p_left = i - shift;
            const hier::Index<NDIM> p_rght = i;
            if (!box.contains(p_left))
            {
                ierr = VecSetValue(v, idx, +P_data(p_left) / dx[axis], ADD_VALUES);
                IBTK_CHKERRQ(ierr);
            }
            if (!box.contains(p_rght))
            {
                ierr = VecSetValue(v, idx, -P_data(p_rght) / dx[axis], ADD_VALUES);
                IBTK_CHKERRQ(ierr);
            }
        }
    }

    ierr = VecAssemblyBegin(v);
    IBTK_CHKERRQ(ierr);
    ierr = VecAssemblyEnd(v);
    IBTK_CHKERRQ(ierr);
    return;
} // modifyRhsForBcs

// Subtract the correction of the right-hand side, which is nonzero only at faces on a physical boundary, from the faces
// of the box. The correction data cover only the cells next to the physical boundaries of the patch.
void
subtractBoundaryRhsCorrection(Vec& v,
                              const SideData<NDIM, double>& boundary_rhs_correction,
                              const Box<NDIM>& box,
                              const Box<NDIM>& ghost_box)
{
    int ierr;
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        const Box<NDIM> data_side_box = SideGeometry<NDIM>::toSideBox(boundary_rhs_correction.getBox(), axis);
        for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(box, axis) * data_side_box); b; b++)
        {
            const double value = boundary_rhs_correction(SideIndex<NDIM>(b(), axis, SideIndex<NDIM>::Lower));
            if (value != 0.0)
            {
                ierr = VecSetValue(v, compute_side_index(b(), ghost_box, axis), -value, ADD_VALUES);
                IBTK_CHKERRQ(ierr);
            }
        }
    }
    ierr = VecAssemblyBegin(v);
    IBTK_CHKERRQ(ierr);
    ierr = VecAssemblyEnd(v);
    IBTK_CHKERRQ(ierr);
    return;
} // subtractBoundaryRhsCorrection

inline void
copyToVec(Vec& v,
          const SideData<NDIM, double>& U_data,
          const CellData<NDIM, double>& P_data,
          const Box<NDIM>& box,
          const Box<NDIM>& ghost_box)
{
    int ierr;

    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        const Box<NDIM> side_box = SideGeometry<NDIM>::toSideBox(box, axis);
        for (Box<NDIM>::Iterator b(side_box); b; b++)
        {
            const hier::Index<NDIM>& i = b();
            const SideIndex<NDIM> s_i(i, axis, 0);
            const int idx = compute_side_index(i, ghost_box, axis);
            ierr = VecSetValue(v, idx, U_data(s_i), INSERT_VALUES);
            IBTK_CHKERRQ(ierr);
        }
    }

    for (Box<NDIM>::Iterator b(box); b; b++)
    {
        const hier::Index<NDIM>& i = b();
        const int idx = compute_cell_index(i, ghost_box);
        ierr = VecSetValue(v, idx, P_data(i), INSERT_VALUES);
        IBTK_CHKERRQ(ierr);
    }

    ierr = VecAssemblyBegin(v);
    IBTK_CHKERRQ(ierr);
    ierr = VecAssemblyEnd(v);
    IBTK_CHKERRQ(ierr);
    return;
} // copyToVec

// Copy the damped solution of the box to the data, except at the faces with fixed values.
inline void
copyFromVec(Vec& v,
            SideData<NDIM, double>& U_data,
            CellData<NDIM, double>& P_data,
            const Box<NDIM>& box,
            const Box<NDIM>& ghost_box,
            const std::vector<int>& fixed_rows)
{
    int ierr;

    const double omega = 0.65;

    double U;
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        const Box<NDIM> side_box = SideGeometry<NDIM>::toSideBox(box, axis);
        for (Box<NDIM>::Iterator b(side_box); b; b++)
        {
            const hier::Index<NDIM>& i = b();
            const SideIndex<NDIM> s_i(i, axis, SideIndex<NDIM>::Lower);
            const int idx = compute_side_index(i, ghost_box, axis);
            if (std::find(fixed_rows.begin(), fixed_rows.end(), idx) != fixed_rows.end()) continue;
            ierr = VecGetValues(v, 1, &idx, &U);
            IBTK_CHKERRQ(ierr);
            U_data(s_i) = (1.0 - omega) * U_data(s_i) + omega * U;
        }
    }

    double P;
    for (Box<NDIM>::Iterator b(box); b; b++)
    {
        const hier::Index<NDIM>& i = b();
        const int idx = compute_cell_index(i, ghost_box);
        ierr = VecGetValues(v, 1, &idx, &P);
        IBTK_CHKERRQ(ierr);
        P_data(i) = (1.0 - omega) * P_data(i) + omega * P;
    }
    return;
} // copyFromVec

// Return the index of the set of fixed faces of the cell i, the faces at which mask_data is nonzero: the sum over the
// fixed faces of 2^k, in which k = 2 * axis for the lower face and k = 2 * axis + 1 for the upper face.
int
get_fixed_faces_index(const SideData<NDIM, int>& mask_data, const hier::Index<NDIM>& i)
{
    int index = 0;
    int weight = 1;
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        for (int upper = 0; upper < 2; ++upper)
        {
            hier::Index<NDIM> i_face = i;
            i_face(axis) += upper;
            if (mask_data(SideIndex<NDIM>(i_face, axis, SideIndex<NDIM>::Lower))) index += weight;
            weight *= 2;
        }
    }
    return index;
} // get_fixed_faces_index

// Set data to zero at the faces of patch on the physical boundary.
void
zero_physical_boundary_faces(SideData<NDIM, double>& data, const Patch<NDIM>& patch)
{
    const Array<BoundaryBox<NDIM>> physical_codim1_boxes =
        PhysicalBoundaryUtilities::getPhysicalBoundaryCodim1Boxes(patch);
    for (int n = 0; n < physical_codim1_boxes.size(); ++n)
    {
        const unsigned int bdry_normal_axis = physical_codim1_boxes[n].getLocationIndex() / 2;
        const Box<NDIM> side_box = PhysicalBoundaryUtilities::makeSideBoundaryCodim1Box(
            PhysicalBoundaryUtilities::trimBoundaryCodim1Box(physical_codim1_boxes[n], patch));
        for (Box<NDIM>::Iterator it(side_box); it; it++)
        {
            data(SideIndex<NDIM>(it(), bdry_normal_axis, SideIndex<NDIM>::Lower)) = 0.0;
        }
    }
    return;
} // zero_physical_boundary_faces

// Create a KSP that solves with the box operator A by LU factorization.
KSP
create_box_ksp(Mat& A)
{
    int ierr;
    KSP ksp;
    ierr = KSPCreate(PETSC_COMM_SELF, &ksp);
    IBTK_CHKERRQ(ierr);
    ierr = KSPSetOperators(ksp, A, A);
    IBTK_CHKERRQ(ierr);
    ierr = KSPSetReusePreconditioner(ksp, PETSC_TRUE);
    IBTK_CHKERRQ(ierr);
    ierr = KSPSetType(ksp, KSPPREONLY);
    IBTK_CHKERRQ(ierr);
    PC box_pc;
    ierr = KSPGetPC(ksp, &box_pc);
    IBTK_CHKERRQ(ierr);
    ierr = PCSetType(box_pc, PCLU);
    IBTK_CHKERRQ(ierr);
    ierr = PCFactorReorderForNonzeroDiagonal(box_pc, std::numeric_limits<double>::epsilon());
    IBTK_CHKERRQ(ierr);
    ierr = KSPSetUp(ksp);
    IBTK_CHKERRQ(ierr);
    return ksp;
} // create_box_ksp
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

StaggeredStokesBoxRelaxationFACOperator::StaggeredStokesBoxRelaxationFACOperator(
    const std::string& object_name,
    const Pointer<Database> input_db,
    const std::string& default_options_prefix)
    : StaggeredStokesFACPreconditionerStrategy(object_name, GHOSTS, input_db, default_options_prefix)
{
    // intentionally blank
    return;
} // StaggeredStokesBoxRelaxationFACOperator

StaggeredStokesBoxRelaxationFACOperator::~StaggeredStokesBoxRelaxationFACOperator()
{
    if (d_is_initialized) deallocateOperatorState();
    return;
} // ~StaggeredStokesBoxRelaxationFACOperator

void
StaggeredStokesBoxRelaxationFACOperator::smoothError(SAMRAIVectorReal<NDIM, double>& error,
                                                     SAMRAIVectorReal<NDIM, double>& residual,
                                                     int level_num,
                                                     int num_sweeps,
                                                     bool performing_pre_sweeps,
                                                     bool /*performing_post_sweeps*/)
{
    if (num_sweeps == 0) return;

    int ierr;
    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(level_num);
    const int U_error_idx = error.getComponentDescriptorIndex(0);
    const int P_error_idx = error.getComponentDescriptorIndex(1);

    // The error is zero before the pre-smoothing sweeps, including its tangential values.
    if (performing_pre_sweeps)
    {
        d_cf_fill->zero({ U_error_idx, P_error_idx }, level_num);
    }

    // Mark the faces with a prescribed normal velocity from the current data of the helper. The helper caches its data
    // again at each time step, after initializeOperatorState(), so the mask is not set there.
    if (d_has_normal_stress_term && d_bc_helper)
    {
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            if (patch->getPatchGeometry()->getTouchesRegularBoundary())
            {
                d_bc_helper->setupMaskingFunction(d_fixed_face_mask[level_num][patch->getPatchNumber()], patch);
            }
        }
    }

    // Smooth the error by the specified number of sweeps.
    for (int isweep = 0; isweep < num_sweeps; ++isweep)
    {
        // Re-fill ghost cell data as needed.
        if (level_num > d_coarsest_ln)
        {
            if (isweep > 0)
            {
                // Synchronize the copies of the values on shared faces, which differ after a patch sweep.
                xeqScheduleDataSynch(U_error_idx, level_num);

                const std::pair<int, int> error_idxs = std::make_pair(U_error_idx, P_error_idx);
                xeqScheduleGhostFill(error_idxs, level_num);
            }
            else
            {
                d_cf_fill->computeValues({ U_error_idx, P_error_idx }, level_num);
            }
        }
        else if (isweep > 0)
        {
            xeqScheduleDataSynch(U_error_idx, level_num);
            const std::pair<int, int> error_idxs = std::make_pair(U_error_idx, P_error_idx);
            xeqScheduleGhostFillNoCoarse(error_idxs, level_num);
        }

        // Smooth the error on the patches.
        Vec& e = d_box_e[level_num];
        Vec& r = d_box_r[level_num];
        KSP& ksp = d_box_ksp[level_num];
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<SideData<NDIM, double>> U_error_data = error.getComponentPatchData(0, *patch);
            Pointer<SideData<NDIM, double>> U_residual_data = residual.getComponentPatchData(0, *patch);
#if !defined(NDEBUG)
            TBOX_ASSERT(U_error_data->getGhostCellWidth() >= d_gcw);
            TBOX_ASSERT(U_residual_data->getGhostCellWidth() >= d_gcw);
#endif
            Pointer<CellData<NDIM, double>> P_error_data = error.getComponentPatchData(1, *patch);
            Pointer<CellData<NDIM, double>> P_residual_data = residual.getComponentPatchData(1, *patch);
#if !defined(NDEBUG)
            TBOX_ASSERT(P_error_data->getGhostCellWidth() >= d_gcw);
            TBOX_ASSERT(P_residual_data->getGhostCellWidth() >= d_gcw);
#endif
            // Smooth the error on the patch.
            const Box<NDIM>& patch_box = patch->getBox();
            const Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            const double* const dx = pgeom->getDx();

            // Using the error before the sweep, add the viscous term that the box operator lacks at open faces. The
            // local solves fix the faces with a prescribed normal velocity at zero, as the operator's zero rows and
            // columns there require.
            Pointer<SideData<NDIM, double>> boundary_rhs_correction;
            Pointer<SideData<NDIM, int>> fixed_face_mask;
            if (d_has_normal_stress_term && d_bc_helper && pgeom->getTouchesRegularBoundary())
            {
                boundary_rhs_correction = d_boundary_rhs_correction[level_num][patch->getPatchNumber()];
                // The faces away from the physical boundary remain zero.
                zero_physical_boundary_faces(*boundary_rhs_correction, *patch);
                d_bc_helper->addNormalTractionViscousTerm(
                    boundary_rhs_correction, U_error_data, patch, d_U_problem_coefs.getDConstant(), d_U_bc_coefs);
                fixed_face_mask = d_fixed_face_mask[level_num][patch->getPatchNumber()];
            }
            for (Box<NDIM>::Iterator b(patch_box); b; b++)
            {
                const hier::Index<NDIM>& i = b();
                const Box<NDIM> box(i, i);
                // The data cover the cells next to the physical boundaries, the only cells with fixed faces.
                const int fixed_faces = fixed_face_mask && fixed_face_mask->getBox().contains(i) ?
                                            get_fixed_faces_index(*fixed_face_mask, i) :
                                            0;
                const std::vector<int>& fixed_rows = d_fixed_rows[fixed_faces];
                copyToVec(e, *U_error_data, *P_error_data, box, box);
                copyToVec(r, *U_residual_data, *P_residual_data, box, box);
                modifyRhsForBcs(r, *U_error_data, *P_error_data, d_U_problem_coefs, box, box, dx);
                if (boundary_rhs_correction)
                {
                    subtractBoundaryRhsCorrection(r, *boundary_rhs_correction, box, box);
                }
                if (!fixed_rows.empty())
                {
                    for (const int row : fixed_rows)
                    {
                        ierr = VecSetValue(r, row, 0.0, INSERT_VALUES);
                        IBTK_CHKERRQ(ierr);
                    }
                    ierr = VecAssemblyBegin(r);
                    IBTK_CHKERRQ(ierr);
                    ierr = VecAssemblyEnd(r);
                    IBTK_CHKERRQ(ierr);
                }
                ierr = KSPSolve(fixed_faces == 0 ? ksp : d_fixed_face_box_ksp[level_num][fixed_faces], r, e);
                IBTK_CHKERRQ(ierr);
                copyFromVec(e, *U_error_data, *P_error_data, box, box, fixed_rows);
            }
        }

        // Enforce the normal velocity boundary conditions after each sweep, because the box operator, which is the same
        // for every box, has no boundary rows.
        if (d_bc_helper)
        {
            StaggeredStokesPhysicalBoundaryHelper::setupBcCoefObjects(
                d_U_bc_coefs, d_P_bc_coef, U_error_idx, P_error_idx, /*homogeneous_bc*/ true);
            d_bc_helper->enforceNormalVelocityBoundaryConditions(U_error_idx,
                                                                 P_error_idx,
                                                                 d_U_bc_coefs,
                                                                 d_solution_time,
                                                                 /*homogeneous_bc*/ true,
                                                                 level_num,
                                                                 level_num);
            StaggeredStokesPhysicalBoundaryHelper::resetBcCoefObjects(d_U_bc_coefs, d_P_bc_coef);
        }
    }

    // Synchronize data along patch boundaries.
    xeqScheduleDataSynch(U_error_idx, level_num);
    return;
} // smoothError

/////////////////////////////// PROTECTED ////////////////////////////////////

void
StaggeredStokesBoxRelaxationFACOperator::initializeOperatorStateSpecialized(const SAMRAIVectorReal<NDIM, double>&
                                                                            /*solution*/,
                                                                            const SAMRAIVectorReal<NDIM, double>&
                                                                            /*rhs*/,
                                                                            const int coarsest_reset_ln,
                                                                            const int finest_reset_ln)
{
    // Physical boundary DOFs need correction after each sweep. Fully periodic
    // hierarchies do not require a boundary helper.
    if (!d_bc_helper)
    {
        for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                if (patch->getPatchGeometry()->getTouchesRegularBoundary())
                {
                    TBOX_ERROR(d_object_name
                               << "::initializeOperatorStateSpecialized():\n"
                               << "  no StaggeredStokesPhysicalBoundaryHelper is set for a level that touches a "
                                  "physical boundary\n"
                               << "  call setPhysicalBoundaryHelper()\n");
                }
            }
        }
    }

    // Allocate the data that smoothError() uses next to physical boundaries with a normal stress term. They cover the
    // cells next to the physical boundaries of each patch that touches one.
    d_boundary_rhs_correction.resize(d_finest_ln + 1);
    d_fixed_face_mask.resize(d_finest_ln + 1);
    if (d_has_normal_stress_term && d_bc_helper)
    {
        for (int ln = std::max(d_coarsest_ln, coarsest_reset_ln); ln <= finest_reset_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            d_boundary_rhs_correction[ln].clear();
            d_boundary_rhs_correction[ln].resize(level->getNumberOfPatches());
            d_fixed_face_mask[ln].clear();
            d_fixed_face_mask[ln].resize(level->getNumberOfPatches());
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                const Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
                if (!pgeom->getTouchesRegularBoundary())
                {
                    continue;
                }
                // The bounding box of the layers of cells that are next to the physical boundaries of the patch.
                const Box<NDIM>& patch_box = patch->getBox();
                Box<NDIM> layers_box;
                const Array<BoundaryBox<NDIM>>& codim1_boxes = pgeom->getCodimensionBoundaries(1);
                for (int n = 0; n < codim1_boxes.size(); ++n)
                {
                    const unsigned int location_index = codim1_boxes[n].getLocationIndex();
                    const unsigned int axis = location_index / 2;
                    Box<NDIM> layer = patch_box;
                    const int layer_index = location_index % 2 == 0 ? patch_box.lower(axis) : patch_box.upper(axis);
                    layer.lower(axis) = layer_index;
                    layer.upper(axis) = layer_index;
                    layers_box += layer;
                }
                Pointer<SideData<NDIM, double>> correction_data =
                    new SideData<NDIM, double>(layers_box, /*depth*/ 1, IntVector<NDIM>(0));
                correction_data->fillAll(0.0);
                d_boundary_rhs_correction[ln][patch->getPatchNumber()] = correction_data;
                Pointer<SideData<NDIM, int>> mask_data =
                    new SideData<NDIM, int>(layers_box, /*depth*/ 1, IntVector<NDIM>(0));
                d_fixed_face_mask[ln][patch->getPatchNumber()] = mask_data;
            }
        }
    }

    // Initialize the box relaxation data on each level of the patch hierarchy.
    d_box_op.resize(d_finest_ln + 1);
    d_box_e.resize(d_finest_ln + 1);
    d_box_r.resize(d_finest_ln + 1);
    d_box_ksp.resize(d_finest_ln + 1);
    d_fixed_face_box_op.resize(d_finest_ln + 1);
    d_fixed_face_box_ksp.resize(d_finest_ln + 1);
    const Box<NDIM> box(hier::Index<NDIM>(0), hier::Index<NDIM>(0));

    // The rows of the box operator of each set of fixed faces, indexed as in get_fixed_faces_index().
    int num_face_sets = 1;
    for (unsigned int k = 0; k < 2 * NDIM; ++k) num_face_sets *= 2;
    d_fixed_rows.assign(num_face_sets, std::vector<int>());
    for (int fixed_faces = 0; fixed_faces < num_face_sets; ++fixed_faces)
    {
        int weight = 1;
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            for (int upper = 0; upper < 2; ++upper)
            {
                if ((fixed_faces / weight) % 2 == 1)
                {
                    hier::Index<NDIM> i_face(0);
                    i_face(axis) += upper;
                    d_fixed_rows[fixed_faces].push_back(compute_side_index(i_face, box, axis));
                }
                weight *= 2;
            }
        }
    }
    Pointer<CartesianGridGeometry<NDIM>> geometry = d_hierarchy->getGridGeometry();
    const double* const dx_coarsest = geometry->getDx();
    std::array<double, NDIM> dx;
    for (int ln = coarsest_reset_ln; ln <= finest_reset_ln; ++ln)
    {
        const IntVector<NDIM>& ratio = d_hierarchy->getPatchLevel(ln)->getRatio();
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            dx[d] = dx_coarsest[d] / static_cast<double>(ratio(d));
        }
        buildBoxOperator(d_box_op[ln], d_U_problem_coefs, box, box, dx);
        int ierr;
        ierr = MatCreateVecs(d_box_op[ln], &d_box_e[ln], &d_box_r[ln]);
        IBTK_CHKERRQ(ierr);
        d_box_ksp[ln] = create_box_ksp(d_box_op[ln]);

        // A fixed face of a box has an identity row, a zero column, and a zero right-hand side.
        if (d_has_normal_stress_term && d_bc_helper)
        {
            d_fixed_face_box_op[ln].assign(num_face_sets, nullptr);
            d_fixed_face_box_ksp[ln].assign(num_face_sets, nullptr);
            for (int fixed_faces = 1; fixed_faces < num_face_sets; ++fixed_faces)
            {
                Mat& A = d_fixed_face_box_op[ln][fixed_faces];
                ierr = MatDuplicate(d_box_op[ln], MAT_COPY_VALUES, &A);
                IBTK_CHKERRQ(ierr);
                const std::vector<int>& rows = d_fixed_rows[fixed_faces];
                ierr = MatZeroRowsColumns(
                    A, static_cast<PetscInt>(rows.size()), rows.data(), 1.0, /*x*/ nullptr, /*b*/ nullptr);
                IBTK_CHKERRQ(ierr);
                d_fixed_face_box_ksp[ln][fixed_faces] = create_box_ksp(A);
            }
        }
    }
    return;
} // initializeOperatorStateSpecialized

void
StaggeredStokesBoxRelaxationFACOperator::deallocateOperatorStateSpecialized(const int coarsest_reset_ln,
                                                                            const int finest_reset_ln)
{
    if (!d_is_initialized) return;
    for (int ln = coarsest_reset_ln; ln <= std::min(d_finest_ln, finest_reset_ln); ++ln)
    {
        if (ln < static_cast<int>(d_boundary_rhs_correction.size())) d_boundary_rhs_correction[ln].clear();
        if (ln < static_cast<int>(d_fixed_face_mask.size())) d_fixed_face_mask[ln].clear();
        int ierr;
        ierr = MatDestroy(&d_box_op[ln]);
        IBTK_CHKERRQ(ierr);
        ierr = VecDestroy(&d_box_e[ln]);
        IBTK_CHKERRQ(ierr);
        ierr = VecDestroy(&d_box_r[ln]);
        IBTK_CHKERRQ(ierr);
        ierr = KSPDestroy(&d_box_ksp[ln]);
        IBTK_CHKERRQ(ierr);
        for (KSP& fixed_face_ksp : d_fixed_face_box_ksp[ln])
        {
            ierr = KSPDestroy(&fixed_face_ksp);
            IBTK_CHKERRQ(ierr);
        }
        d_fixed_face_box_ksp[ln].clear();
        for (Mat& fixed_face_op : d_fixed_face_box_op[ln])
        {
            ierr = MatDestroy(&fixed_face_op);
            IBTK_CHKERRQ(ierr);
        }
        d_fixed_face_box_op[ln].clear();
    }
    return;
} // deallocateOperatorStateSpecialized

/////////////////////////////// PRIVATE //////////////////////////////////////

//////////////////////////////////////////////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
