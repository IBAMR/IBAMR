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

#include <ibamr/StaggeredStokesPETScMatUtilities.h>
#include <ibamr/StokesBcCoefStrategy.h>
#include <ibamr/ibamr_enums.h>
#include <ibamr/private/ins_staggered_traction_stencil.h>
#include <ibamr/private/ins_velocity_bc.h>

#include <ibtk/ExtendedRobinBcCoefStrategy.h>
#include <ibtk/IBTK_CHKERRQ.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/IndexUtilities.h>
#include <ibtk/PETScMatUtilities.h>
#include <ibtk/PhysicalBoundaryScheme.h>
#include <ibtk/PhysicalBoundaryUtilities.h>
#include <ibtk/SideSynchCopyFillPattern.h>
#include <ibtk/compiler_hints.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/ScopedShiftedPatchGeometry.h>

#include <tbox/Array.h>
#include <tbox/MathUtilities.h>
#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <petsclog.h>
#include <petscmat.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <Box.h>
#include <BoxArray.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <CellGeometry.h>
#include <CellIndex.h>
#include <Index.h>
#include <IntVector.h>
#include <MultiblockDataTranslator.h>
#include <Patch.h>
#include <PatchGeometry.h>
#include <PatchLevel.h>
#include <PoissonSpecifications.h>
#include <ProcessorMapping.h>
#include <RefineAlgorithm.h>
#include <RefineOperator.h>
#include <RefineSchedule.h>
#include <RobinBcCoefStrategy.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideIndex.h>
#include <SideVariable.h>
#include <Variable.h>
#include <VariableDatabase.h>
#include <VariableFillPattern.h>

#include <algorithm>
#include <array>
#include <memory>
#include <numeric>
#include <ostream>
#include <set>
#include <vector>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
inline Box<NDIM>
compute_tangential_extension(const Box<NDIM>& box, const int data_axis)
{
    Box<NDIM> extended_box = box;
    extended_box.upper()(data_axis) += 1;
    return extended_box;
} // compute_tangential_extension

// A physical boundary of a patch with TRACTION faces for the tangential velocity component axis: the coefficients that
// identify the TRACTION faces and the stencils of their ghost values, both on bc_coef_box.
struct TractionBoundary
{
    unsigned int axis;
    unsigned int bdry_normal_axis;
    bool is_lower;
    Box<NDIM> bc_coef_box;
    Pointer<ArrayData<NDIM, double>> acoef_data, bcoef_data;
    std::vector<std::vector<std::pair<SideIndex<NDIM>, double>>> stencils;
};

// Return the physical boundaries of the patch with TRACTION faces for a tangential velocity component.
std::vector<TractionBoundary>
get_traction_boundaries(Patch<NDIM>& patch,
                        const std::vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
                        const double data_time)
{
    std::vector<TractionBoundary> traction_boundaries;
    if (!patch.getPatchGeometry()->getTouchesRegularBoundary())
    {
        return traction_boundaries;
    }
    const Box<NDIM> ghost_box = Box<NDIM>::grow(patch.getBox(), IntVector<NDIM>(1));
    const Array<BoundaryBox<NDIM>>& physical_codim1_boxes =
        PhysicalBoundaryUtilities::getPhysicalBoundaryCodim1Boxes(patch);
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        auto stokes_bc_coef = dynamic_cast<StokesBcCoefStrategy*>(u_bc_coefs[axis]);
        if (!stokes_bc_coef || stokes_bc_coef->getTractionBcType() != TRACTION)
        {
            continue;
        }
        for (int n = 0; n < physical_codim1_boxes.size(); ++n)
        {
            const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
            const unsigned int location_index = bdry_box.getLocationIndex();
            const unsigned int bdry_normal_axis = location_index / 2;
            if (bdry_normal_axis == axis)
            {
                continue;
            }
            const BoundaryBox<NDIM> trimmed_bdry_box =
                PhysicalBoundaryUtilities::trimBoundaryCodim1Box(bdry_box, patch);
            const Box<NDIM> bc_coef_box = compute_tangential_extension(
                PhysicalBoundaryUtilities::makeSideBoundaryCodim1Box(trimmed_bdry_box), axis);
            Pointer<ArrayData<NDIM, double>> acoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
            Pointer<ArrayData<NDIM, double>> bcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
            Pointer<ArrayData<NDIM, double>> gcoef_data;
            static const bool homogeneous_bc = true;
            stokes_bc_coef->clearTargetPatchDataIndex();
            stokes_bc_coef->setHomogeneousBc(homogeneous_bc);
            detail::set_component_bc_coefs(
                *stokes_bc_coef, axis, patch, trimmed_bdry_box, acoef_data, bcoef_data, gcoef_data, data_time);
            if (!detail::has_traction_face(*acoef_data, *bcoef_data))
            {
                continue;
            }
            traction_boundaries.push_back(
                { axis,
                  bdry_normal_axis,
                  location_index % 2 == 0,
                  bc_coef_box,
                  acoef_data,
                  bcoef_data,
                  stokes_bc_coef->getTractionStencils(patch, trimmed_bdry_box, bc_coef_box, ghost_box, data_time) });
        }
    }
    return traction_boundaries;
} // get_traction_boundaries

// Add value to the coupling of a row to column, which the row's couplings, from first_coupling on, may already have.
void
add_coupling(std::vector<int>& cols,
             std::vector<double>& vals,
             const std::size_t first_coupling,
             const int column,
             const double value)
{
    const auto it = std::find(cols.begin() + first_coupling, cols.end(), column);
    if (it == cols.end())
    {
        cols.push_back(column);
        vals.push_back(value);
    }
    else
    {
        vals[it - cols.begin()] += value;
    }
    return;
} // add_coupling

// Append to the row of the tangential velocity at is its couplings to the normal velocities on TRACTION boundaries: D/h
// times the derivative of gamma in u_G = u_I + h*gamma, with ghost value u_G, interior value u_I, and gamma the
// inhomogeneous coefficient of the TRACTION condition. The row's couplings start at first_coupling. A column that
// occurs more than once gets the sum of its coefficients. Coarse-fine ghost values have no column.
void
add_traction_couplings(std::vector<int>& cols,
                       std::vector<double>& vals,
                       const std::size_t first_coupling,
                       const SideIndex<NDIM>& is,
                       const std::vector<TractionBoundary>& traction_boundaries,
                       const double D,
                       const double* const dx,
                       const SideData<NDIM, int>& u_dof_index_data)
{
    for (const TractionBoundary& bdry : traction_boundaries)
    {
        if (bdry.axis != static_cast<unsigned int>(is.getAxis()))
        {
            continue;
        }
        // The face of the boundary next to the side of the row.
        hier::Index<NDIM> i = is;
        if (!bdry.is_lower)
        {
            i(bdry.bdry_normal_axis) += 1;
        }
        if (!bdry.bc_coef_box.contains(i) ||
            detail::classify_velocity_bc((*bdry.acoef_data)(i, 0), (*bdry.bcoef_data)(i, 0)) !=
                detail::VelocityBcType::TRACTION)
        {
            continue;
        }
        const double h = dx[bdry.bdry_normal_axis];
        for (const auto& entry : bdry.stencils[bdry.bc_coef_box.offset(i)])
        {
            const int column = u_dof_index_data(entry.first);
            if (column >= 0)
            {
                add_coupling(cols, vals, first_coupling, column, D / h * entry.second);
            }
        }
    }
    return;
} // add_traction_couplings

// A physical boundary of a patch with TRACTION faces for the normal velocity: the coefficients that identify those
// faces, and the conditions of the tangential components at the locations of their ghost values, with the dependence
// of their inhomogeneous coefficients on the normal velocities.
struct NormalStressBoundary
{
    struct TangentialBc
    {
        Pointer<ArrayData<NDIM, double>> acoef_data, bcoef_data;
        Box<NDIM> bc_coef_box;
        std::vector<std::vector<std::pair<SideIndex<NDIM>, double>>> stencils;
    };
    unsigned int bdry_normal_axis;
    bool is_lower;
    Box<NDIM> normal_bc_coef_box;
    Pointer<ArrayData<NDIM, double>> normal_acoef_data, normal_bcoef_data;
    std::array<TangentialBc, NDIM> tangential_bcs;
};

// Return the physical boundaries of the patch with TRACTION faces for the normal velocity.
std::vector<NormalStressBoundary>
get_normal_stress_boundaries(Patch<NDIM>& patch,
                             const std::vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
                             const double data_time)
{
    std::vector<NormalStressBoundary> normal_stress_boundaries;
    if (!patch.getPatchGeometry()->getTouchesRegularBoundary())
    {
        return normal_stress_boundaries;
    }
    const Box<NDIM> ghost_box = Box<NDIM>::grow(patch.getBox(), IntVector<NDIM>(1));
    const Array<BoundaryBox<NDIM>>& physical_codim1_boxes =
        PhysicalBoundaryUtilities::getPhysicalBoundaryCodim1Boxes(patch);
    for (int n = 0; n < physical_codim1_boxes.size(); ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
        const unsigned int location_index = bdry_box.getLocationIndex();
        const unsigned int bdry_normal_axis = location_index / 2;
        const auto normal_bc_coef = dynamic_cast<StokesBcCoefStrategy*>(u_bc_coefs[bdry_normal_axis]);
        if (!normal_bc_coef || normal_bc_coef->getTractionBcType() != TRACTION)
        {
            continue;
        }
        const BoundaryBox<NDIM> trimmed_bdry_box = PhysicalBoundaryUtilities::trimBoundaryCodim1Box(bdry_box, patch);
        NormalStressBoundary bdry;
        bdry.bdry_normal_axis = bdry_normal_axis;
        bdry.is_lower = location_index % 2 == 0;
        bdry.normal_bc_coef_box = PhysicalBoundaryUtilities::makeSideBoundaryCodim1Box(trimmed_bdry_box);
        bdry.normal_acoef_data = new ArrayData<NDIM, double>(bdry.normal_bc_coef_box, 1);
        bdry.normal_bcoef_data = new ArrayData<NDIM, double>(bdry.normal_bc_coef_box, 1);
        Pointer<ArrayData<NDIM, double>> normal_gcoef_data;
        normal_bc_coef->clearTargetPatchDataIndex();
        normal_bc_coef->setHomogeneousBc(true);
        normal_bc_coef->setBcCoefs(bdry.normal_acoef_data,
                                   bdry.normal_bcoef_data,
                                   normal_gcoef_data,
                                   nullptr,
                                   patch,
                                   trimmed_bdry_box,
                                   data_time);
        if (!detail::has_traction_face(*bdry.normal_acoef_data, *bdry.normal_bcoef_data))
        {
            continue;
        }
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            if (axis == bdry_normal_axis)
            {
                continue;
            }
            const Box<NDIM> bc_coef_box = compute_tangential_extension(bdry.normal_bc_coef_box, axis);
            NormalStressBoundary::TangentialBc& bc = bdry.tangential_bcs[axis];
            bc.bc_coef_box = bc_coef_box;
            bc.acoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
            bc.bcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
            Pointer<ArrayData<NDIM, double>> gcoef_data;
            auto extended_bc_coef = dynamic_cast<ExtendedRobinBcCoefStrategy*>(u_bc_coefs[axis]);
            if (extended_bc_coef)
            {
                extended_bc_coef->clearTargetPatchDataIndex();
                extended_bc_coef->setHomogeneousBc(true);
            }
            detail::set_component_bc_coefs(
                *u_bc_coefs[axis], axis, patch, trimmed_bdry_box, bc.acoef_data, bc.bcoef_data, gcoef_data, data_time);
            auto stokes_bc_coef = dynamic_cast<StokesBcCoefStrategy*>(u_bc_coefs[axis]);
            if (!stokes_bc_coef)
            {
                continue;
            }
            if (detail::has_traction_face(*bc.acoef_data, *bc.bcoef_data))
            {
                bc.stencils =
                    stokes_bc_coef->getTractionStencils(patch, trimmed_bdry_box, bc_coef_box, ghost_box, data_time);
            }
        }
        normal_stress_boundaries.push_back(std::move(bdry));
    }
    return normal_stress_boundaries;
} // get_normal_stress_boundaries

// Append to the row of the normal velocity at is on a TRACTION boundary D/h^2*(u_I - u_div)
// (get_normal_stress_stencil()), with the tangential ghost values of linear_robin_scheme. The row's couplings start at
// first_coupling. The matrix omits the velocities that are not DOFs and the boundary data in gamma, the inhomogeneous
// coefficient of a tangential ghost value. StaggeredStokesPETScLevelSolver adds their terms to the right-hand side.
void
add_normal_stress_couplings(std::vector<int>& cols,
                            std::vector<double>& vals,
                            const std::size_t first_coupling,
                            const SideIndex<NDIM>& is,
                            const std::vector<NormalStressBoundary>& normal_stress_boundaries,
                            const double D,
                            const double* const dx,
                            const SideData<NDIM, int>& u_dof_index_data,
                            const PhysicalBoundaryScheme& linear_robin_scheme)
{
    const auto add_term = [&](const SideIndex<NDIM>& i_s, const double value)
    {
        const int column = u_dof_index_data(i_s);
        if (column >= 0)
        {
            add_coupling(cols, vals, first_coupling, column, value);
        }
    };
    for (const NormalStressBoundary& bdry : normal_stress_boundaries)
    {
        const unsigned int bdry_normal_axis = bdry.bdry_normal_axis;
        const hier::Index<NDIM> i = is;
        if (bdry_normal_axis != static_cast<unsigned int>(is.getAxis()) || !bdry.normal_bc_coef_box.contains(i) ||
            detail::classify_velocity_bc((*bdry.normal_acoef_data)(i, 0), (*bdry.normal_bcoef_data)(i, 0)) !=
                detail::VelocityBcType::TRACTION)
        {
            continue;
        }
        const bool is_lower = bdry.is_lower;
        const double h = dx[bdry_normal_axis];
        const double coef = D / (h * h);
        for (const auto& entry : detail::get_normal_stress_stencil(i, bdry_normal_axis, is_lower, dx))
        {
            const SideIndex<NDIM>& i_s = entry.first;
            const unsigned int axis = i_s.getAxis();
            if (axis == bdry_normal_axis)
            {
                add_term(i_s, coef * entry.second);
                continue;
            }

            // The face is a ghost face of the tangential velocity: its ghost value is extrapolated from the adjacent
            // face inside the domain along the boundary-normal axis.
            hier::Index<NDIM> i_bc = i_s;
            SideIndex<NDIM> i_s_inside = i_s;
            if (is_lower)
            {
                i_bc(bdry_normal_axis) += 1;
                i_s_inside(bdry_normal_axis) += 1;
            }
            else
            {
                i_s_inside(bdry_normal_axis) -= 1;
            }
            const NormalStressBoundary::TangentialBc& bc = bdry.tangential_bcs[axis];
            const double a = (*bc.acoef_data)(i_bc, 0);
            const double b = (*bc.bcoef_data)(i_bc, 0);
            // The ghost value is w_I*u + w_g*gamma, with the weights of the linear ghost value of the Robin
            // condition, for both kinds of condition.
            // classify_velocity_bc() stops with an error for any other kind.
            const detail::VelocityBcType type = detail::classify_velocity_bc(a, b);
            const GhostValueWeights w = linear_robin_scheme.ghostValueWeights(a, b, h, /*ghost_layer*/ 0);
            add_term(i_s_inside, coef * entry.second * w.interior_weights[0]);
            if (type == detail::VelocityBcType::TRACTION && !bc.stencils.empty())
            {
                for (const auto& dgamma : bc.stencils[bc.bc_coef_box.offset(i_bc)])
                {
                    add_term(dgamma.first, coef * entry.second * w.g_weight * dgamma.second);
                }
            }
        }
    }
    return;
} // add_normal_stress_couplings
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

void
StaggeredStokesPETScMatUtilities::constructPatchLevelMACStokesOp(
    Mat& mat,
    const PoissonSpecifications& u_problem_coefs,
    const std::vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
    double data_time,
    const std::vector<int>& num_dofs_per_proc,
    int u_dof_index_idx,
    int p_dof_index_idx,
    Pointer<PatchLevel<NDIM>> patch_level)
{
    constructPatchLevelMACStokesOp(mat,
                                   u_problem_coefs,
                                   u_bc_coefs,
                                   data_time,
                                   num_dofs_per_proc,
                                   u_dof_index_idx,
                                   p_dof_index_idx,
                                   patch_level,
                                   nullptr);
    return;
} // constructPatchLevelMACStokesOp

void
StaggeredStokesPETScMatUtilities::constructPatchLevelMACStokesOp(
    Mat& mat,
    const PoissonSpecifications& u_problem_coefs,
    const std::vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
    double data_time,
    const std::vector<int>& num_dofs_per_proc,
    int u_dof_index_idx,
    int p_dof_index_idx,
    Pointer<PatchLevel<NDIM>> patch_level,
    RobinBcCoefStrategy<NDIM>* p_bc_coef)
{
    // The matrix requires constant C and D.
    if (u_problem_coefs.cIsVariable())
    {
        TBOX_ERROR("StaggeredStokesPETScMatUtilities::constructPatchLevelMACStokesOp():\n"
                   << "  the patch data for C cannot be used in StaggeredStokesPETScMatUtilities\n"
                   << "  C must be zero or constant, and D must be constant\n");
    }
    if (u_problem_coefs.dIsVariable())
    {
        TBOX_ERROR("StaggeredStokesPETScMatUtilities::constructPatchLevelMACStokesOp():\n"
                   << "  the patch data for D cannot be used in StaggeredStokesPETScMatUtilities\n"
                   << "  C must be zero or constant, and D must be constant\n");
    }
    int ierr;
    if (mat)
    {
        ierr = MatDestroy(&mat);
        IBTK_CHKERRQ(ierr);
    }

    // The weights of the linear ghost value of a Robin condition.
    const PhysicalBoundaryScheme linear_robin_scheme = make_linear_robin_physical_boundary_scheme();

    // Setup the finite difference stencils.
    static const int uu_stencil_sz = 2 * NDIM + 1;
    std::array<hier::Index<NDIM>, uu_stencil_sz> uu_stencil(
        array_constant<hier::Index<NDIM>, uu_stencil_sz>(hier::Index<NDIM>(0)));
    for (unsigned int axis = 0, uu_stencil_index = 1; axis < NDIM; ++axis)
    {
        for (int side = 0; side <= 1; ++side, ++uu_stencil_index)
        {
            uu_stencil[uu_stencil_index](axis) = (side == 0 ? -1 : +1);
        }
    }
    static const int up_stencil_sz = 2;
    std::array<std::array<hier::Index<NDIM>, up_stencil_sz>, NDIM> up_stencil(
        array_constant<std::array<hier::Index<NDIM>, up_stencil_sz>, NDIM>(
            array_constant<hier::Index<NDIM>, up_stencil_sz>(hier::Index<NDIM>(0))));
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        for (int side = 0; side <= 1; ++side)
        {
            up_stencil[axis][side](axis) = (side == 0 ? -1 : 0);
        }
    }
    static const int pu_stencil_sz = 2 * NDIM;
    std::array<hier::Index<NDIM>, pu_stencil_sz> pu_stencil(
        array_constant<hier::Index<NDIM>, pu_stencil_sz>(hier::Index<NDIM>(0)));
    for (unsigned int axis = 0, pu_stencil_index = 0; axis < NDIM; ++axis)
    {
        for (int side = 0; side <= 1; ++side, ++pu_stencil_index)
        {
            pu_stencil[pu_stencil_index](axis) = (side == 0 ? 0 : +1);
        }
    }

    // Determine the index ranges.
    const int mpi_rank = IBTK_MPI::getRank();
    const int nlocal = num_dofs_per_proc[mpi_rank];
    const int ilower = std::accumulate(num_dofs_per_proc.begin(), num_dofs_per_proc.begin() + mpi_rank, 0);
    const int iupper = ilower + nlocal;

    const double C = (u_problem_coefs.cIsZero() ? 0.0 : u_problem_coefs.getCConstant());
    const double D = u_problem_coefs.getDConstant();

    // Set the matrix coefficients in m, which is either a MATPREALLOCATOR matrix that determines the nonzero structure
    // or the matrix itself.
    const auto set_values = [&](Mat m)
    {
        for (PatchLevel<NDIM>::Iterator p(patch_level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = patch_level->getPatch(p());
            const std::vector<TractionBoundary> traction_boundaries =
                get_traction_boundaries(*patch, u_bc_coefs, data_time);
            const std::vector<NormalStressBoundary> normal_stress_boundaries =
                get_normal_stress_boundaries(*patch, u_bc_coefs, data_time);
            const Box<NDIM>& patch_box = patch->getBox();
            Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            const double* const dx = pgeom->getDx();

            const IntVector<NDIM> no_ghosts(0);
            SideData<NDIM, double> uu_matrix_coefs(patch_box, uu_stencil_sz, no_ghosts);
            SideData<NDIM, double> up_matrix_coefs(patch_box, up_stencil_sz, no_ghosts);
            CellData<NDIM, double> pu_matrix_coefs(patch_box, pu_stencil_sz, no_ghosts);
            // Whether the velocity of each side is prescribed.
            SideData<NDIM, int> velocity_rows(patch_box, 1, no_ghosts);
            velocity_rows.fillAll(0);

            // Compute all matrix coefficients, including those on the physical
            // boundary; however, do not yet take physical boundary conditions into
            // account.  Boundary conditions are handled subsequently.
            for (unsigned int axis = 0; axis < NDIM; ++axis)
            {
                std::vector<double> uu_mat_vals(uu_stencil_sz, 0.0);
                uu_mat_vals[0] = C; // diagonal
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    const double dx_sq = dx[d] * dx[d];
                    uu_mat_vals[0] -= 2 * D / dx_sq;    // diagonal
                    uu_mat_vals[2 * d + 1] = D / dx_sq; // lower off-diagonal
                    uu_mat_vals[2 * d + 2] = D / dx_sq; // upper off-diagonal
                }
                for (int uu_stencil_index = 0; uu_stencil_index < uu_stencil_sz; ++uu_stencil_index)
                {
                    uu_matrix_coefs.fill(uu_mat_vals[uu_stencil_index], uu_stencil_index);
                }

                // grad p
                for (int d = 0; d < NDIM; ++d)
                {
                    up_matrix_coefs.getArrayData(d).fill(-1.0 / dx[d], 0);
                    up_matrix_coefs.getArrayData(d).fill(+1.0 / dx[d], 1);
                }

                // -div u
                std::vector<double> pu_mat_vals(pu_stencil_sz, 0.0);
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    pu_matrix_coefs.fill(+1.0 / dx[d], 2 * d);
                    pu_matrix_coefs.fill(-1.0 / dx[d], 2 * d + 1);
                }
            }

            // Data structures required to set physical boundary conditions.
            const Array<BoundaryBox<NDIM>>& physical_codim1_boxes =
                PhysicalBoundaryUtilities::getPhysicalBoundaryCodim1Boxes(*patch);
            const int n_physical_codim1_boxes = physical_codim1_boxes.size();

            // Modify matrix coefficients to account for physical boundary
            // conditions along boundaries which ARE NOT aligned with the data axis.
            //
            // NOTE: It important to set these values first to avoid problems at
            // corners in the physical domain.  In particular, since Dirichlet
            // boundary conditions for values located on the physical boundary
            // override all other boundary conditions, we set those values last.
            for (unsigned int axis = 0; axis < NDIM; ++axis)
            {
                for (int n = 0; n < n_physical_codim1_boxes; ++n)
                {
                    const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
                    const unsigned int location_index = bdry_box.getLocationIndex();
                    const unsigned int bdry_normal_axis = location_index / 2;
                    const bool is_lower = location_index % 2 == 0;

                    if (bdry_normal_axis == axis) continue;

                    const Box<NDIM> bc_fill_box =
                        pgeom->getBoundaryFillBox(bdry_box, patch_box, /* ghost_width_to_fill */ IntVector<NDIM>(1));
                    const BoundaryBox<NDIM> trimmed_bdry_box =
                        PhysicalBoundaryUtilities::trimBoundaryCodim1Box(bdry_box, *patch);
                    const Box<NDIM> bc_coef_box = compute_tangential_extension(
                        PhysicalBoundaryUtilities::makeSideBoundaryCodim1Box(trimmed_bdry_box), axis);

                    Pointer<ArrayData<NDIM, double>> acoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                    Pointer<ArrayData<NDIM, double>> bcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                    Pointer<ArrayData<NDIM, double>> gcoef_data;

                    // Temporarily shift the patch geometry so that boundary conditions are set at the correct spatial
                    // locations.
                    std::array<double, NDIM> shift{};
                    shift[axis] = -0.5 * dx[axis];

                    // Set the boundary condition coefficients.
                    {
                        const IBTK::detail::ScopedShiftedPatchGeometry shifted_geometry(*patch, shift);
                        static const bool homogeneous_bc = true;
                        auto extended_bc_coef = dynamic_cast<ExtendedRobinBcCoefStrategy*>(u_bc_coefs[axis]);
                        if (extended_bc_coef)
                        {
                            extended_bc_coef->clearTargetPatchDataIndex();
                            extended_bc_coef->setHomogeneousBc(homogeneous_bc);
                        }
                        u_bc_coefs[axis]->setBcCoefs(
                            acoef_data, bcoef_data, gcoef_data, nullptr, *patch, trimmed_bdry_box, data_time);
                        if (gcoef_data && homogeneous_bc && !extended_bc_coef)
                        {
                            gcoef_data->fillAll(0.0);
                        }
                    }

                    // Modify the matrix coefficients to account for homogeneous
                    // boundary conditions.
                    for (Box<NDIM>::Iterator bc(bc_coef_box); bc; bc++)
                    {
                        const hier::Index<NDIM>& i = bc();
                        const double& a = (*acoef_data)(i, 0);
                        const double& b = (*bcoef_data)(i, 0);
                        hier::Index<NDIM> i_intr = i;
                        if (is_lower)
                        {
                            i_intr(bdry_normal_axis) += 0;
                        }
                        else
                        {
                            i_intr(bdry_normal_axis) -= 1;
                        }
                        const SideIndex<NDIM> i_s(i_intr, axis, SideIndex<NDIM>::Lower);

                        if (detail::classify_velocity_bc(a, b) == detail::VelocityBcType::VELOCITY)
                        {
                            if (is_lower)
                            {
                                uu_matrix_coefs(i_s, 0) -= uu_matrix_coefs(i_s, 2 * bdry_normal_axis + 1);
                                uu_matrix_coefs(i_s, 2 * bdry_normal_axis + 1) = 0.0;
                            }
                            else
                            {
                                uu_matrix_coefs(i_s, 0) -= uu_matrix_coefs(i_s, 2 * bdry_normal_axis + 2);
                                uu_matrix_coefs(i_s, 2 * bdry_normal_axis + 2) = 0.0;
                            }
                        }
                        else
                        {
                            // A traction condition prescribes the normal derivative of a tangential velocity
                            // component, so the ghost value is the interior value plus boundary data. Add the ghost
                            // coefficient to the diagonal.
                            if (is_lower)
                            {
                                uu_matrix_coefs(i_s, 0) += uu_matrix_coefs(i_s, 2 * bdry_normal_axis + 1);
                                uu_matrix_coefs(i_s, 2 * bdry_normal_axis + 1) = 0.0;
                            }
                            else
                            {
                                uu_matrix_coefs(i_s, 0) += uu_matrix_coefs(i_s, 2 * bdry_normal_axis + 2);
                                uu_matrix_coefs(i_s, 2 * bdry_normal_axis + 2) = 0.0;
                            }
                        }
                    }
                }
            }

            // Modify matrix coefficients to account for physical boundary
            // conditions along boundaries which ARE aligned with the data axis.
            //
            // NOTE: It important to set these values last to avoid problems at corners
            // in the physical domain.  In particular, since Dirichlet boundary
            // conditions for values located on the physical boundary override all other
            // boundary conditions, we set those values last.
            for (unsigned int axis = 0; axis < NDIM; ++axis)
            {
                for (int n = 0; n < n_physical_codim1_boxes; ++n)
                {
                    const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
                    const unsigned int location_index = bdry_box.getLocationIndex();
                    const unsigned int bdry_normal_axis = location_index / 2;
                    const bool is_lower = location_index % 2 == 0;

                    if (bdry_normal_axis != axis) continue;

                    const Box<NDIM> bc_fill_box =
                        pgeom->getBoundaryFillBox(bdry_box, patch_box, /* ghost_width_to_fill */ IntVector<NDIM>(1));
                    const BoundaryBox<NDIM> trimmed_bdry_box =
                        PhysicalBoundaryUtilities::trimBoundaryCodim1Box(bdry_box, *patch);
                    const Box<NDIM> bc_coef_box =
                        PhysicalBoundaryUtilities::makeSideBoundaryCodim1Box(trimmed_bdry_box);

                    Pointer<ArrayData<NDIM, double>> acoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                    Pointer<ArrayData<NDIM, double>> bcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                    Pointer<ArrayData<NDIM, double>> gcoef_data;

                    // Set the boundary condition coefficients.
                    static const bool homogeneous_bc = true;
                    auto extended_bc_coef = dynamic_cast<ExtendedRobinBcCoefStrategy*>(u_bc_coefs[axis]);
                    if (extended_bc_coef)
                    {
                        extended_bc_coef->clearTargetPatchDataIndex();
                        extended_bc_coef->setHomogeneousBc(homogeneous_bc);
                    }
                    u_bc_coefs[axis]->setBcCoefs(
                        acoef_data, bcoef_data, gcoef_data, nullptr, *patch, trimmed_bdry_box, data_time);
                    if (gcoef_data && homogeneous_bc && !extended_bc_coef) gcoef_data->fillAll(0.0);

                    Pointer<ArrayData<NDIM, double>> p_acoef_data, p_bcoef_data;
                    if (p_bc_coef)
                    {
                        p_acoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                        p_bcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                        Pointer<ArrayData<NDIM, double>> p_gcoef_data;
                        auto extended_p_bc_coef = dynamic_cast<ExtendedRobinBcCoefStrategy*>(p_bc_coef);
                        if (extended_p_bc_coef)
                        {
                            extended_p_bc_coef->clearTargetPatchDataIndex();
                            extended_p_bc_coef->setHomogeneousBc(homogeneous_bc);
                        }
                        p_bc_coef->setBcCoefs(
                            p_acoef_data, p_bcoef_data, p_gcoef_data, nullptr, *patch, trimmed_bdry_box, data_time);
                    }

                    // Modify the matrix coefficients to account for homogeneous
                    // boundary conditions.
                    for (Box<NDIM>::Iterator bc(bc_coef_box); bc; bc++)
                    {
                        const hier::Index<NDIM>& i = bc();
                        const SideIndex<NDIM> i_s(i, axis, SideIndex<NDIM>::Lower);
                        const double& a = (*acoef_data)(i, 0);
                        const double& b = (*bcoef_data)(i, 0);
                        if (detail::classify_velocity_bc(a, b) == detail::VelocityBcType::VELOCITY)
                        {
                            velocity_rows(i_s) = 1;
                            uu_matrix_coefs(i_s, 0) = 1.0;
                            for (int k = 1; k < uu_stencil_sz; ++k)
                            {
                                uu_matrix_coefs(i_s, k) = 0.0;
                            }
                            for (int k = 0; k < up_stencil_sz; ++k)
                            {
                                up_matrix_coefs(i_s, k) = 0.0;
                            }
                        }
                        else
                        {
                            if (is_lower)
                            {
                                uu_matrix_coefs(i_s, 2 * bdry_normal_axis + 2) +=
                                    uu_matrix_coefs(i_s, 2 * bdry_normal_axis + 1);
                                uu_matrix_coefs(i_s, 2 * bdry_normal_axis + 1) = 0.0;
                            }
                            else
                            {
                                uu_matrix_coefs(i_s, 2 * bdry_normal_axis + 1) +=
                                    uu_matrix_coefs(i_s, 2 * bdry_normal_axis + 2);
                                uu_matrix_coefs(i_s, 2 * bdry_normal_axis + 2) = 0.0;
                            }

                            if (p_bc_coef)
                            {
                                // Replace the ghost pressure p_G by interior_weight*p_I, with interior pressure p_I.
                                // The level solver moves the remaining term of p_G, which comes from the boundary data,
                                // to the right-hand side.
                                const double h = dx[bdry_normal_axis];
                                const double p_a = (*p_acoef_data)(i, 0);
                                const double p_b = (*p_bcoef_data)(i, 0);
                                const double interior_weight =
                                    linear_robin_scheme.ghostValueWeights(p_a, p_b, h, /*ghost_layer*/ 0)
                                        .interior_weights[0];
                                const int ghost_index = is_lower ? 0 : 1;
                                const int interior_index = is_lower ? 1 : 0;
                                up_matrix_coefs(i_s, interior_index) +=
                                    interior_weight * up_matrix_coefs(i_s, ghost_index);
                                up_matrix_coefs(i_s, ghost_index) = 0.0;
                            }
                        }
                    }
                }
            }

            // Set matrix coefficients.
            Pointer<SideData<NDIM, int>> u_dof_index_data = patch->getPatchData(u_dof_index_idx);
            Pointer<CellData<NDIM, int>> p_dof_index_data = patch->getPatchData(p_dof_index_idx);
            for (unsigned int axis = 0; axis < NDIM; ++axis)
            {
                for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch_box, axis)); b; b++)
                {
                    const CellIndex<NDIM>& ic = b();
                    const SideIndex<NDIM> is(ic, axis, SideIndex<NDIM>::Lower);
                    const int u_dof_index = (*u_dof_index_data)(is);
                    if (UNLIKELY(ilower > u_dof_index || u_dof_index >= iupper)) continue;

                    const int u_stencil_sz = uu_stencil_sz + up_stencil_sz;
                    std::vector<double> u_mat_vals(u_stencil_sz);
                    std::vector<int> u_mat_cols(u_stencil_sz);

                    u_mat_vals[0] = uu_matrix_coefs(is, 0);
                    u_mat_cols[0] = u_dof_index;
                    for (unsigned int d = 0, uu_stencil_index = 1; d < NDIM; ++d)
                    {
                        for (int side = 0; side <= 1; ++side, ++uu_stencil_index)
                        {
                            u_mat_vals[uu_stencil_index] = uu_matrix_coefs(is, uu_stencil_index);
                            u_mat_cols[uu_stencil_index] = (*u_dof_index_data)(is + uu_stencil[uu_stencil_index]);
                        }
                    }
                    for (int side = 0, up_stencil_index = 0; side <= 1; ++side, ++up_stencil_index)
                    {
                        u_mat_vals[uu_stencil_sz + side] = up_matrix_coefs(is, up_stencil_index);
                        u_mat_cols[uu_stencil_sz + side] = (*p_dof_index_data)(ic + up_stencil[axis][up_stencil_index]);
                    }
                    if (!velocity_rows(is))
                    {
                        const std::size_t num_stencil_cols = u_mat_cols.size();
                        add_traction_couplings(u_mat_cols,
                                               u_mat_vals,
                                               num_stencil_cols,
                                               is,
                                               traction_boundaries,
                                               D,
                                               dx,
                                               *u_dof_index_data);
                        add_normal_stress_couplings(u_mat_cols,
                                                    u_mat_vals,
                                                    num_stencil_cols,
                                                    is,
                                                    normal_stress_boundaries,
                                                    D,
                                                    dx,
                                                    *u_dof_index_data,
                                                    linear_robin_scheme);

                        // Add each coupling to its column in the stencil, or keep it after the stencil if the stencil
                        // lacks the column.
                        if (u_mat_cols.size() > num_stencil_cols)
                        {
                            const std::vector<int>::iterator stencil_end = u_mat_cols.begin() + num_stencil_cols;
                            std::size_t num_cols = num_stencil_cols;
                            for (std::size_t k = num_stencil_cols; k < u_mat_cols.size(); ++k)
                            {
                                const std::vector<int>::iterator column =
                                    std::find(u_mat_cols.begin(), stencil_end, u_mat_cols[k]);
                                if (column == stencil_end)
                                {
                                    u_mat_cols[num_cols] = u_mat_cols[k];
                                    u_mat_vals[num_cols] = u_mat_vals[k];
                                    ++num_cols;
                                }
                                else
                                {
                                    u_mat_vals[column - u_mat_cols.begin()] += u_mat_vals[k];
                                }
                            }
                            u_mat_cols.resize(num_cols);
                            u_mat_vals.resize(num_cols);
                        }
                    }

                    const int u_num_vals = static_cast<int>(u_mat_vals.size());
                    ierr = MatSetValues(
                        m, 1, &u_dof_index, u_num_vals, u_mat_cols.data(), u_mat_vals.data(), INSERT_VALUES);
                    IBTK_CHKERRQ(ierr);
                }
            }

            for (Box<NDIM>::Iterator b(CellGeometry<NDIM>::toCellBox(patch_box)); b; b++)
            {
                const CellIndex<NDIM>& ic = b();
                const int p_dof_index = (*p_dof_index_data)(ic);
                if (UNLIKELY(ilower > p_dof_index || p_dof_index >= iupper)) continue;

                const int p_stencil_sz = pu_stencil_sz + 1;
                std::vector<double> p_mat_vals(p_stencil_sz);
                std::vector<int> p_mat_cols(p_stencil_sz);

                for (unsigned int axis = 0, pu_stencil_index = 0; axis < NDIM; ++axis)
                {
                    for (int side = 0; side <= 1; ++side, ++pu_stencil_index)
                    {
                        p_mat_vals[pu_stencil_index] = pu_matrix_coefs(ic, pu_stencil_index);
                        p_mat_cols[pu_stencil_index] = (*u_dof_index_data)(
                            SideIndex<NDIM>(ic + pu_stencil[pu_stencil_index], axis, SideIndex<NDIM>::Lower));
                    }
                }
                p_mat_vals[pu_stencil_sz] = 0.0;
                p_mat_cols[pu_stencil_sz] = p_dof_index;

                ierr =
                    MatSetValues(m, 1, &p_dof_index, p_stencil_sz, p_mat_cols.data(), p_mat_vals.data(), INSERT_VALUES);
                IBTK_CHKERRQ(ierr);
            }
        }

        ierr = MatAssemblyBegin(m, MAT_FINAL_ASSEMBLY);
        IBTK_CHKERRQ(ierr);
        ierr = MatAssemblyEnd(m, MAT_FINAL_ASSEMBLY);
        IBTK_CHKERRQ(ierr);
    };

    // Determine the nonzero structure of the matrix, and create it.
    Mat preallocator;
    ierr = MatCreate(PETSC_COMM_WORLD, &preallocator);
    IBTK_CHKERRQ(ierr);
    ierr = MatSetSizes(preallocator, nlocal, nlocal, PETSC_DETERMINE, PETSC_DETERMINE);
    IBTK_CHKERRQ(ierr);
    ierr = MatSetType(preallocator, MATPREALLOCATOR);
    IBTK_CHKERRQ(ierr);
    ierr = MatSetUp(preallocator);
    IBTK_CHKERRQ(ierr);
    set_values(preallocator);
    ierr = MatCreate(PETSC_COMM_WORLD, &mat);
    IBTK_CHKERRQ(ierr);
    ierr = MatSetSizes(mat, nlocal, nlocal, PETSC_DETERMINE, PETSC_DETERMINE);
    IBTK_CHKERRQ(ierr);
    ierr = MatSetType(mat, MATAIJ);
    IBTK_CHKERRQ(ierr);
    ierr = MatPreallocatorPreallocate(preallocator, PETSC_FALSE, mat);
    IBTK_CHKERRQ(ierr);
    ierr = MatDestroy(&preallocator);
    IBTK_CHKERRQ(ierr);

// Set some general matrix options.
#if !defined(NDEBUG)
    ierr = MatSetOption(mat, MAT_NEW_NONZERO_LOCATION_ERR, PETSC_TRUE);
    IBTK_CHKERRQ(ierr);
    ierr = MatSetOption(mat, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_TRUE);
    IBTK_CHKERRQ(ierr);
#endif

    set_values(mat);
    return;
} // constructPatchLevelMACStokesOp

void
StaggeredStokesPETScMatUtilities::constructPatchLevelASMSubdomains(std::vector<std::set<int>>& is_overlap,
                                                                   std::vector<std::set<int>>& is_nonoverlap,
                                                                   const IntVector<NDIM>& box_size,
                                                                   const IntVector<NDIM>& overlap_size,
                                                                   const std::vector<int>& /*num_dofs_per_proc*/,
                                                                   int u_dof_index_idx,
                                                                   int p_dof_index_idx,
                                                                   Pointer<PatchLevel<NDIM>> patch_level,
                                                                   Pointer<CoarseFineBoundary<NDIM>> /*cf_boundary*/)
{
    // Clear previously stored index sets.
    for (auto& k : is_overlap)
    {
        k.clear();
    }
    is_overlap.clear();
    for (auto& k : is_nonoverlap)
    {
        k.clear();
    }
    is_nonoverlap.clear();

    // Create variables to keep track of whether a particular velocity location
    // is the "master" location.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<SideVariable<NDIM, int>> patch_num_var = new SideVariable<NDIM, int>(
        "StaggeredStokesPETScMatUtilities::constructPatchLevelASMSubdomains()::"
        "patch_num_var");
    static const int patch_num_idx = var_db->registerPatchDataIndex(patch_num_var);
    patch_level->allocatePatchData(patch_num_idx);
    Pointer<SideVariable<NDIM, bool>> u_mastr_loc_var = new SideVariable<NDIM, bool>(
        "StaggeredStokesPETScMatUtilities::"
        "constructPatchLevelASMSubdomains()::u_"
        "mastr_loc_var");
    static const int u_mastr_loc_idx = var_db->registerPatchDataIndex(u_mastr_loc_var);
    patch_level->allocatePatchData(u_mastr_loc_idx);
    for (PatchLevel<NDIM>::Iterator p(patch_level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = patch_level->getPatch(p());
        const int patch_num = patch->getPatchNumber();
        Pointer<SideData<NDIM, int>> patch_num_data = patch->getPatchData(patch_num_idx);
        Pointer<SideData<NDIM, bool>> u_mastr_loc_data = patch->getPatchData(u_mastr_loc_idx);
        patch_num_data->fillAll(patch_num);
        u_mastr_loc_data->fillAll(false);
    }

    // Synchronize the patch number at patch boundaries to determine which patch
    // owns a given DOF along patch boundaries.
    RefineAlgorithm<NDIM> bdry_synch_alg;
    bdry_synch_alg.registerRefine(patch_num_idx, patch_num_idx, patch_num_idx, nullptr, new SideSynchCopyFillPattern());
    bdry_synch_alg.createSchedule(patch_level)->fillData(0.0);

    // For a single patch in a periodic domain, the far side DOFs are not master.
    Pointer<CartesianGridGeometry<NDIM>> grid_geom = patch_level->getGridGeometry();
    IntVector<NDIM> periodic_shift = grid_geom->getPeriodicShift(patch_level->getRatio());
    const BoxArray<NDIM>& domain_boxes = patch_level->getPhysicalDomain();
#if !defined(NDEBUG)
    TBOX_ASSERT(domain_boxes.size() == 1);
#endif
    const hier::Index<NDIM>& domain_upper = domain_boxes[0].upper();

    // Determine the number of local DOFs.
    int local_dof_count = 0;
    for (PatchLevel<NDIM>::Iterator p(patch_level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = patch_level->getPatch(p());
        const int patch_num = patch->getPatchNumber();
        const Box<NDIM>& patch_box = patch->getBox();
        const IntVector<NDIM> patch_size = patch_box.numberCells();

        Pointer<SideData<NDIM, int>> u_dof_index_data = patch->getPatchData(u_dof_index_idx);
        Pointer<SideData<NDIM, int>> patch_num_data = patch->getPatchData(patch_num_idx);
        Pointer<SideData<NDIM, bool>> u_mastr_loc_data = patch->getPatchData(u_mastr_loc_idx);
        for (unsigned int component_axis = 0; component_axis < NDIM; ++component_axis)
        {
            const int upper_domain_side_idx = domain_upper(component_axis) + 1;
            for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch_box, component_axis)); b; b++)
            {
                const CellIndex<NDIM>& i = b();
                const SideIndex<NDIM> is(i, component_axis, SideIndex<NDIM>::Lower);
                bool fully_periodic_patch_in_axis =
                    periodic_shift(component_axis) && (patch_size(component_axis) == periodic_shift(component_axis));
                bool periodic_image = fully_periodic_patch_in_axis && (i(component_axis) == upper_domain_side_idx);
                if ((*patch_num_data)(is) == patch_num && !periodic_image)
                {
                    (*u_mastr_loc_data)(is) = true;
                    ++local_dof_count;
                }
            }
        }
        local_dof_count += CellGeometry<NDIM>::toCellBox(patch_box).size();
    }

    // Determine the subdomains associated with this processor.
    const int n_local_patches = patch_level->getProcessorMapping().getNumberOfLocalIndices();
    std::vector<std::vector<Box<NDIM>>> overlap_boxes(n_local_patches), nonoverlap_boxes(n_local_patches);
    int patch_counter = 0, subdomain_counter = 0;
    for (PatchLevel<NDIM>::Iterator p(patch_level); p; p++, ++patch_counter)
    {
        Pointer<Patch<NDIM>> patch = patch_level->getPatch(p());
        const Box<NDIM>& patch_box = patch->getBox();
        IndexUtilities::partitionPatchBox(
            overlap_boxes[patch_counter], nonoverlap_boxes[patch_counter], patch_box, box_size, overlap_size);
        subdomain_counter += overlap_boxes[patch_counter].size();
    }
    is_overlap.resize(subdomain_counter);
    is_nonoverlap.resize(subdomain_counter);

    // Fill in the IS'es.
    int nonoverlap_dof_counter = 0;
    subdomain_counter = 0, patch_counter = 0;
    for (PatchLevel<NDIM>::Iterator p(patch_level); p; p++, ++patch_counter)
    {
        Pointer<Patch<NDIM>> patch = patch_level->getPatch(p());
        const Box<NDIM>& patch_box = patch->getBox();
        Box<NDIM> side_patch_box[NDIM];
        for (int axis = 0; axis < NDIM; ++axis)
        {
            side_patch_box[axis] = SideGeometry<NDIM>::toSideBox(patch_box, axis);
        }
        Pointer<SideData<NDIM, bool>> u_mastr_loc_data = patch->getPatchData(u_mastr_loc_idx);
        Pointer<SideData<NDIM, int>> u_dof_data = patch->getPatchData(u_dof_index_idx);
        Pointer<CellData<NDIM, int>> p_dof_data = patch->getPatchData(p_dof_index_idx);
#if !defined(NDEBUG)
        {
            const int u_data_depth = u_dof_data->getDepth();
            const int p_data_depth = p_dof_data->getDepth();
            TBOX_ASSERT(u_data_depth == 1);
            TBOX_ASSERT(p_data_depth == 1);
            TBOX_ASSERT(u_dof_data->getGhostCellWidth().min() >= overlap_size.max());
            TBOX_ASSERT(p_dof_data->getGhostCellWidth().min() >= overlap_size.max());
        }
#endif
        int n_patch_subdomains = static_cast<int>(nonoverlap_boxes[patch_counter].size());
        for (int k = 0; k < n_patch_subdomains; ++k, ++subdomain_counter)
        {
            // The nonoverlapping subdomains.
            const Box<NDIM>& sub_box = nonoverlap_boxes[patch_counter][k];
            Box<NDIM> side_sub_box[NDIM];
            for (int axis = 0; axis < NDIM; ++axis)
            {
                side_sub_box[axis] = SideGeometry<NDIM>::toSideBox(sub_box, axis);
            }

            // Get the local DOFs.
            for (int axis = 0; axis < NDIM; ++axis)
            {
                for (Box<NDIM>::Iterator b(side_sub_box[axis]); b; b++)
                {
                    const SideIndex<NDIM> i_s(b(), axis, SideIndex<NDIM>::Lower);
                    const bool at_upper_subdomain_bdry = (i_s(axis) == side_sub_box[axis].upper(axis));
                    const bool at_upper_patch_bdry = (i_s(axis) == side_patch_box[axis].upper(axis));
                    if (!at_upper_subdomain_bdry || (at_upper_patch_bdry && (*u_mastr_loc_data)(i_s)))
                    {
                        const int dof_idx = (*u_dof_data)(i_s);
                        if (dof_idx >= 0) is_nonoverlap[subdomain_counter].insert(dof_idx);
                    }
                }
            }
            for (Box<NDIM>::Iterator b(sub_box); b; b++)
            {
                const CellIndex<NDIM>& i = b();
                const int dof_idx = (*p_dof_data)(i);
                if (dof_idx >= 0) is_nonoverlap[subdomain_counter].insert(dof_idx);
            }
            const int n_nonoverlap = static_cast<int>(is_nonoverlap[subdomain_counter].size());
            nonoverlap_dof_counter += n_nonoverlap;

            // The overlapping subdomains.
            const Box<NDIM>& overlap_sub_box = overlap_boxes[patch_counter][k];
            Box<NDIM> side_overlap_sub_box[NDIM];
            for (int axis = 0; axis < NDIM; ++axis)
            {
                side_overlap_sub_box[axis] = SideGeometry<NDIM>::toSideBox(overlap_sub_box, axis);
            }

            // Get the overlap DOFs.
            for (int axis = 0; axis < NDIM; ++axis)
            {
                for (Box<NDIM>::Iterator b(side_overlap_sub_box[axis]); b; b++)
                {
                    const SideIndex<NDIM> i_s(b(), axis, SideIndex<NDIM>::Lower);
                    const int dof_idx = (*u_dof_data)(i_s);
                    if (dof_idx >= 0) is_overlap[subdomain_counter].insert(dof_idx);
                }
            }
            for (Box<NDIM>::Iterator b(overlap_sub_box); b; b++)
            {
                const CellIndex<NDIM>& i = b();
                const int dof_idx = (*p_dof_data)(i);
                if (dof_idx >= 0) is_overlap[subdomain_counter].insert(dof_idx);
            }
        }
    }
#if !defined(NDEBUG)
    TBOX_ASSERT(local_dof_count == nonoverlap_dof_counter);
#else
    NULL_USE(local_dof_count);
    NULL_USE(nonoverlap_dof_counter);
#endif

    // Deallocate patch_num variable data.
    patch_level->deallocatePatchData(patch_num_idx);
    patch_level->deallocatePatchData(u_mastr_loc_idx);
    return;
} // constructPatchLevelASMSubdomains

void
StaggeredStokesPETScMatUtilities::constructPatchLevelFields(
    std::vector<std::set<int>>& is_field,
    std::vector<std::string>& is_field_name,
    const std::vector<int>& num_dofs_per_proc,
    int u_dof_index_idx,
    int p_dof_index_idx,
    SAMRAI::tbox::Pointer<SAMRAI::hier::PatchLevel<NDIM>> patch_level)
{
    // Destroy the previously stored IS'es
    for (auto& k : is_field)
    {
        k.clear();
    }
    is_field.clear();
    is_field_name.clear();

    // Resize vectors
    is_field.resize(2);
    is_field_name.resize(2);

    // Name of the fields.
    static const int U_FIELD_IDX = 0;
    static const int P_FIELD_IDX = 1;
    is_field_name[U_FIELD_IDX] = "velocity";
    is_field_name[P_FIELD_IDX] = "pressure";

    // DOFs on this processor.
    const int mpi_rank = IBTK_MPI::getRank();
    const int n_local_dofs = num_dofs_per_proc[mpi_rank];

    const int first_local_dof = std::accumulate(num_dofs_per_proc.begin(), num_dofs_per_proc.begin() + mpi_rank, 0);
    const int last_local_dof = first_local_dof + n_local_dofs;

    for (PatchLevel<NDIM>::Iterator p(patch_level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = patch_level->getPatch(p());
        const Box<NDIM>& patch_box = patch->getBox();
        Box<NDIM> side_patch_box[NDIM];
        for (int axis = 0; axis < NDIM; ++axis)
        {
            side_patch_box[axis] = SideGeometry<NDIM>::toSideBox(patch_box, axis);
        }

        Pointer<SideData<NDIM, int>> u_dof_data = patch->getPatchData(u_dof_index_idx);
        Pointer<CellData<NDIM, int>> p_dof_data = patch->getPatchData(p_dof_index_idx);
#if !defined(NDEBUG)
        const int u_data_depth = u_dof_data->getDepth();
        const int p_data_depth = p_dof_data->getDepth();
        TBOX_ASSERT(u_data_depth == 1);
        TBOX_ASSERT(p_data_depth == 1);
#endif

        // Get the local velocity DOFs.
        for (int axis = 0; axis < NDIM; ++axis)
        {
            for (Box<NDIM>::Iterator b(side_patch_box[axis]); b; b++)
            {
                const CellIndex<NDIM>& i = b();
                const SideIndex<NDIM> i_s(i, axis, SideIndex<NDIM>::Lower);
                const int dof_idx = (*u_dof_data)(i_s);
                if (dof_idx >= first_local_dof && dof_idx < last_local_dof)
                {
                    is_field[0].insert(dof_idx);
                }
            }
        }

        // Get the local pressure DOFs.
        for (Box<NDIM>::Iterator b(patch_box); b; b++)
        {
            const CellIndex<NDIM>& i = b();
            const int dof_idx = (*p_dof_data)(i);
            if (dof_idx >= first_local_dof && dof_idx < last_local_dof)
            {
                is_field[1].insert(dof_idx);
            }
        }
    }

    return;
} // constructPatchLevelFields

void
StaggeredStokesPETScMatUtilities::constructProlongationOp(Mat& mat,
                                                          const std::string& u_op_type,
                                                          const std::string& p_op_type,
                                                          int u_dof_index_idx,
                                                          int p_dof_index_idx,
                                                          const std::vector<int>& num_fine_dofs_per_proc,
                                                          const std::vector<int>& num_coarse_dofs_per_proc,
                                                          Pointer<PatchLevel<NDIM>> fine_patch_level,
                                                          Pointer<PatchLevel<NDIM>> coarse_patch_level,
                                                          const AO& coarse_level_ao,
                                                          const int u_coarse_ao_offset,
                                                          const int p_coarse_ao_offset)
{
    int ierr;
    Mat p_prolong_mat = nullptr;
    PETScMatUtilities::constructProlongationOp(mat,
                                               u_op_type,
                                               u_dof_index_idx,
                                               num_fine_dofs_per_proc,
                                               num_coarse_dofs_per_proc,
                                               fine_patch_level,
                                               coarse_patch_level,
                                               coarse_level_ao,
                                               u_coarse_ao_offset);

    PETScMatUtilities::constructProlongationOp(p_prolong_mat,
                                               p_op_type,
                                               p_dof_index_idx,
                                               num_fine_dofs_per_proc,
                                               num_coarse_dofs_per_proc,
                                               fine_patch_level,
                                               coarse_patch_level,
                                               coarse_level_ao,
                                               p_coarse_ao_offset);

    // P{u,p} = (P_u + P_p){u,p}
    ierr = MatAXPY(mat, 1.0, p_prolong_mat, DIFFERENT_NONZERO_PATTERN);
    IBTK_CHKERRQ(ierr);
    ierr = MatDestroy(&p_prolong_mat);
    IBTK_CHKERRQ(ierr);

} // constructPatchLevelProlongationOp

/////////////////////////////// PROTECTED ////////////////////////////////////

/////////////////////////////// PRIVATE //////////////////////////////////////

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
