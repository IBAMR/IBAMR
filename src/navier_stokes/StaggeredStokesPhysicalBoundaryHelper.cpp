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

#include <ibamr/StaggeredStokesPhysicalBoundaryHelper.h>
#include <ibamr/StokesBcCoefStrategy.h>
#include <ibamr/ibamr_enums.h>
#include <ibamr/private/ins_staggered_traction_stencil.h>
#include <ibamr/private/ins_velocity_bc.h>

#include <ibtk/ExtendedRobinBcCoefStrategy.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/StaggeredPhysicalBoundaryHelper.h>
#include <ibtk/ibtk_enums.h>

#include <tbox/Array.h>
#include <tbox/MathUtilities.h>
#include <tbox/Pointer.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <Box.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <CellIndex.h>
#include <EdgeData.h>
#include <Index.h>
#include <IntVector.h>
#include <NodeData.h>
#include <Patch.h>
#include <PatchGeometry.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <RobinBcCoefStrategy.h>
#include <SideData.h>
#include <SideIndex.h>
#include <Variable.h>

#include <array>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <ibamr/namespaces.h> // IWYU pragma: keep

// FORTRAN ROUTINES
#define H_AVG2_FC IBAMR_FC_FUNC_(h_avg2, H_AVG2)
#define H_AVG4_FC IBAMR_FC_FUNC_(h_avg4, H_AVG4)
#define H_AVG12_FC IBAMR_FC_FUNC_(h_avg12, H_AVG12)

extern "C"
{
    double H_AVG2_FC(const double&, const double&);

    double H_AVG4_FC(const double&, const double&, const double&, const double&);

    double H_AVG12_FC(const double&,
                      const double&,
                      const double&,
                      const double&,
                      const double&,
                      const double&,
                      const double&,
                      const double&,
                      const double&,
                      const double&,
                      const double&,
                      const double&);
}

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
namespace
{
#if (NDIM == 2)
using ViscousCoefData = NodeData<NDIM, double>;
constexpr int NUM_CELL_COEFS = 4;
#endif
#if (NDIM == 3)
using ViscousCoefData = EdgeData<NDIM, double>;
constexpr int NUM_CELL_COEFS = 12;
#endif

// Return the harmonic or arithmetic average of the first n entries of v, as the variable-coefficient viscous kernels
// compute it.
double
average_viscous_coefs(const std::array<double, NUM_CELL_COEFS>& v, const int n, const VCInterpType interp_type)
{
    if (interp_type == VC_HARMONIC_INTERP)
    {
        switch (n)
        {
        case 2:
            return H_AVG2_FC(v[0], v[1]);
        case 4:
            return H_AVG4_FC(v[0], v[1], v[2], v[3]);
#if (NDIM == 3)
        case 12:
            return H_AVG12_FC(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11]);
#endif
        default:
            TBOX_ERROR("average_viscous_coefs():\n"
                       << "  unsupported number of values: " << n << "\n");
        }
    }
    double sum = 0.0;
    for (int k = 0; k < n; ++k)
    {
        sum += v[k];
    }
    return sum / n;
} // average_viscous_coefs

// Return the average of the D coefficients on the cell i_c.
double
cell_viscous_coef(const ViscousCoefData& coef_data, const hier::Index<NDIM>& i_c, const VCInterpType interp_type)
{
    std::array<double, NUM_CELL_COEFS> values{};
    int n = 0;
#if (NDIM == 2)
    const ArrayData<NDIM, double>& coef_array = coef_data.getArrayData();
    for (int j = 0; j <= 1; ++j)
    {
        for (int i = 0; i <= 1; ++i)
        {
            values[n++] = coef_array(i_c + hier::Index<NDIM>(i, j), 0);
        }
    }
#endif
#if (NDIM == 3)
    for (unsigned int edge_axis = 0; edge_axis < NDIM; ++edge_axis)
    {
        const ArrayData<NDIM, double>& coef_array = coef_data.getArrayData(edge_axis);
        const unsigned int axis_1 = (edge_axis + 1) % NDIM;
        const unsigned int axis_2 = (edge_axis + 2) % NDIM;
        for (int j = 0; j <= 1; ++j)
        {
            for (int i = 0; i <= 1; ++i)
            {
                hier::Index<NDIM> i_e = i_c;
                i_e(axis_1) += i;
                i_e(axis_2) += j;
                values[n++] = coef_array(i_e, 0);
            }
        }
    }
#endif
    return average_viscous_coefs(values, n, interp_type);
} // cell_viscous_coef

// Return the average of the D coefficients on the face i_f normal to normal_axis.
double
face_viscous_coef(const ViscousCoefData& coef_data,
                  const hier::Index<NDIM>& i_f,
                  const unsigned int normal_axis,
                  const VCInterpType interp_type)
{
    std::array<double, NUM_CELL_COEFS> values{};
    int n = 0;
#if (NDIM == 2)
    const ArrayData<NDIM, double>& coef_array = coef_data.getArrayData();
    const unsigned int tangential_axis = (normal_axis + 1) % NDIM;
    for (int i = 0; i <= 1; ++i)
    {
        hier::Index<NDIM> i_n = i_f;
        i_n(tangential_axis) += i;
        values[n++] = coef_array(i_n, 0);
    }
#endif
#if (NDIM == 3)
    // The edges of the face that are parallel to one tangential axis are offset along the other.
    for (unsigned int k = 1; k < NDIM; ++k)
    {
        const unsigned int edge_axis = (normal_axis + k) % NDIM;
        const unsigned int offset_axis = (normal_axis + NDIM - k) % NDIM;
        const ArrayData<NDIM, double>& coef_array = coef_data.getArrayData(edge_axis);
        for (int i = 0; i <= 1; ++i)
        {
            hier::Index<NDIM> i_e = i_f;
            i_e(offset_axis) += i;
            values[n++] = coef_array(i_e, 0);
        }
    }
#endif
    return average_viscous_coefs(values, n, interp_type);
} // face_viscous_coef
} // namespace

/////////////////////////////// STATIC ///////////////////////////////////////

const short int StaggeredStokesPhysicalBoundaryHelper::NORMAL_TRACTION_BDRY = 0x100;
const short int StaggeredStokesPhysicalBoundaryHelper::NORMAL_VELOCITY_BDRY = 0x200;
const short int StaggeredStokesPhysicalBoundaryHelper::ALL_BDRY = 0x100 | 0x200;

/////////////////////////////// PUBLIC ///////////////////////////////////////

void
StaggeredStokesPhysicalBoundaryHelper::enforceNormalVelocityBoundaryConditions(
    const int u_data_idx,
    const int p_data_idx,
    const std::vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
    const double fill_time,
    const bool homogeneous_bc,
    const int coarsest_ln,
    const int finest_ln) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(u_bc_coefs.size() == NDIM);
    TBOX_ASSERT(d_hierarchy);
#endif
    StaggeredStokesPhysicalBoundaryHelper::setupBcCoefObjects(
        u_bc_coefs, /*p_bc_coef*/ nullptr, u_data_idx, p_data_idx, homogeneous_bc);
    const int finest_hier_level = d_hierarchy->getFinestLevelNumber();
    for (int ln = (coarsest_ln == IBTK::invalid_level_number ? 0 : coarsest_ln);
         ln <= (finest_ln == IBTK::invalid_level_number ? finest_hier_level : finest_ln);
         ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            const int patch_num = p();
            Pointer<Patch<NDIM>> patch = level->getPatch(patch_num);
            Pointer<PatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            if (pgeom->getTouchesRegularBoundary())
            {
                Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_data_idx);
                Box<NDIM> bc_coef_box;
                BoundaryBox<NDIM> trimmed_bdry_box;
                const Array<BoundaryBox<NDIM>>& physical_codim1_boxes =
                    d_physical_codim1_boxes[ln].find(patch_num)->second;
                const int n_physical_codim1_boxes = physical_codim1_boxes.size();
                for (int n = 0; n < n_physical_codim1_boxes; ++n)
                {
                    const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
                    StaggeredPhysicalBoundaryHelper::setupBcCoefBoxes(bc_coef_box, trimmed_bdry_box, bdry_box, patch);
                    const unsigned int bdry_normal_axis = bdry_box.getLocationIndex() / 2;
                    Pointer<ArrayData<NDIM, double>> acoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                    Pointer<ArrayData<NDIM, double>> bcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                    Pointer<ArrayData<NDIM, double>> gcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                    u_bc_coefs[bdry_normal_axis]->setBcCoefs(acoef_data,
                                                             bcoef_data,
                                                             gcoef_data,
                                                             Pointer<Variable<NDIM>>(),
                                                             *patch,
                                                             trimmed_bdry_box,
                                                             fill_time);
                    auto const extended_bc_coef =
                        dynamic_cast<ExtendedRobinBcCoefStrategy*>(u_bc_coefs[bdry_normal_axis]);
                    if (homogeneous_bc && !extended_bc_coef) gcoef_data->fillAll(0.0);
                    for (Box<NDIM>::Iterator it(bc_coef_box); it; it++)
                    {
                        const hier::Index<NDIM>& i = it();
                        const double& alpha = (*acoef_data)(i, 0);
                        const double& beta = (*bcoef_data)(i, 0);
                        const double gamma = homogeneous_bc && !extended_bc_coef ? 0.0 : (*gcoef_data)(i, 0);
                        if (detail::classify_velocity_bc(alpha, beta) == detail::VelocityBcType::VELOCITY)
                        {
                            (*u_data)(SideIndex<NDIM>(i, bdry_normal_axis, SideIndex<NDIM>::Lower)) = gamma;
                        }
                    }
                }
            }
        }
    }
    StaggeredStokesPhysicalBoundaryHelper::resetBcCoefObjects(u_bc_coefs, /*p_bc_coef*/ nullptr);
    return;
} // enforceNormalVelocityBoundaryConditions

double
StaggeredStokesPhysicalBoundaryHelper::computeNetBoundaryFlux(const std::vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
                                                              const int u_data_idx,
                                                              const double fill_time,
                                                              const int wgt_cc_idx) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(u_bc_coefs.size() == NDIM);
    TBOX_ASSERT(d_hierarchy);
#endif
    StaggeredStokesPhysicalBoundaryHelper::setupBcCoefObjects(
        u_bc_coefs, /*p_bc_coef*/ nullptr, u_data_idx, IBTK::invalid_index, /*homogeneous_bc*/ false);
    double flux = 0.0;
    const int finest_hier_level = d_hierarchy->getFinestLevelNumber();
    for (int ln = 0; ln <= finest_hier_level; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            const int patch_num = p();
            Pointer<Patch<NDIM>> patch = level->getPatch(patch_num);
            Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            if (pgeom->getTouchesRegularBoundary())
            {
                Pointer<CellData<NDIM, double>> wgt_data = patch->getPatchData(wgt_cc_idx);
                const double* const dx = pgeom->getDx();
                Box<NDIM> bc_coef_box;
                BoundaryBox<NDIM> trimmed_bdry_box;
                const Array<BoundaryBox<NDIM>>& physical_codim1_boxes =
                    d_physical_codim1_boxes[ln].find(patch_num)->second;
                const int n_physical_codim1_boxes = physical_codim1_boxes.size();
                for (int n = 0; n < n_physical_codim1_boxes; ++n)
                {
                    const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
                    StaggeredPhysicalBoundaryHelper::setupBcCoefBoxes(bc_coef_box, trimmed_bdry_box, bdry_box, patch);
                    const unsigned int location_index = bdry_box.getLocationIndex();
                    const unsigned int bdry_normal_axis = location_index / 2;
                    const bool is_lower = location_index % 2 == 0;
                    Pointer<ArrayData<NDIM, double>> acoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                    Pointer<ArrayData<NDIM, double>> bcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                    Pointer<ArrayData<NDIM, double>> gcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                    u_bc_coefs[bdry_normal_axis]->setBcCoefs(acoef_data,
                                                             bcoef_data,
                                                             gcoef_data,
                                                             Pointer<Variable<NDIM>>(),
                                                             *patch,
                                                             trimmed_bdry_box,
                                                             fill_time);
                    for (Box<NDIM>::Iterator it(bc_coef_box); it; it++)
                    {
                        const hier::Index<NDIM>& i = it();
                        if (detail::classify_velocity_bc((*acoef_data)(i, 0), (*bcoef_data)(i, 0)) ==
                            detail::VelocityBcType::VELOCITY)
                        {
                            // The face i borders the interior cell i (lower) or i - e_axis (upper).
                            hier::Index<NDIM> i_c = i;
                            if (!is_lower) i_c(bdry_normal_axis) -= 1;
                            flux += (is_lower ? -1.0 : +1.0) * (*gcoef_data)(i, 0) * (*wgt_data)(i_c) /
                                    dx[bdry_normal_axis];
                        }
                    }
                }
            }
        }
    }
    StaggeredStokesPhysicalBoundaryHelper::resetBcCoefObjects(u_bc_coefs, /*p_bc_coef*/ nullptr);
    return IBTK_MPI::sumReduction(flux);
} // computeNetBoundaryFlux

void
StaggeredStokesPhysicalBoundaryHelper::enforceDivergenceFreeConditionAtBoundary(const int u_data_idx,
                                                                                const int coarsest_ln,
                                                                                const int finest_ln,
                                                                                const short int bdry_tag) const
{
#if !defined(NDEBUG)
    TBOX_ASSERT(d_hierarchy);
#endif
    const int finest_hier_level = d_hierarchy->getFinestLevelNumber();
    for (int ln = (coarsest_ln == IBTK::invalid_level_number ? 0 : coarsest_ln);
         ln <= (finest_ln == IBTK::invalid_level_number ? finest_hier_level : finest_ln);
         ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            if (patch->getPatchGeometry()->getTouchesRegularBoundary())
            {
                Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_data_idx);
                enforceDivergenceFreeConditionAtBoundary(u_data, patch, bdry_tag);
            }
        }
    }
    return;
} // enforceDivergenceFreeConditionAtBoundary

void
StaggeredStokesPhysicalBoundaryHelper::enforceDivergenceFreeConditionAtBoundary(Pointer<SideData<NDIM, double>> u_data,
                                                                                Pointer<Patch<NDIM>> patch,
                                                                                const short int bdry_tag) const
{
    if (!patch->getPatchGeometry()->getTouchesRegularBoundary()) return;
    const int ln = patch->getPatchLevelNumber();
    const int patch_num = patch->getPatchNumber();
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
    const double* const dx = pgeom->getDx();
    const Array<BoundaryBox<NDIM>>& physical_codim1_boxes = d_physical_codim1_boxes[ln].find(patch_num)->second;
    const int n_physical_codim1_boxes = physical_codim1_boxes.size();
    const std::vector<Pointer<ArrayData<NDIM, bool>>>& dirichlet_bdry_locs =
        d_dirichlet_bdry_locs[ln].find(patch_num)->second;
    for (int n = 0; n < n_physical_codim1_boxes; ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
        const unsigned int location_index = bdry_box.getLocationIndex();
        const unsigned int bdry_normal_axis = location_index / 2;
        const bool is_lower = location_index % 2 == 0;
        const Box<NDIM>& bc_coef_box = dirichlet_bdry_locs[n]->getBox();
        const ArrayData<NDIM, bool>& bdry_locs_data = *dirichlet_bdry_locs[n];
        for (Box<NDIM>::Iterator it(bc_coef_box); it; it++)
        {
            const hier::Index<NDIM>& i = it();
            if ((bdry_locs_data(i, 0) == 0.0 && (bdry_tag & NORMAL_TRACTION_BDRY)) ||
                (bdry_locs_data(i, 0) == 1.0 && (bdry_tag & NORMAL_VELOCITY_BDRY)))
            {
                // Place i_g in the ghost cell abutting the boundary.
                hier::Index<NDIM> i_g = i;
                if (is_lower)
                {
                    i_g(bdry_normal_axis) -= 1;
                }
                else
                {
                    // intentionally blank
                }

                // Work out from the physical boundary to fill the ghost cell
                // values so that the velocity field satisfies the discrete
                // divergence-free condition.
                for (int k = 0; k < u_data->getGhostCellWidth()(bdry_normal_axis);
                     ++k, i_g(bdry_normal_axis) += (is_lower ? -1 : +1))
                {
                    // Determine the ghost cell value so that the divergence of
                    // the velocity field is zero in the ghost cell.
                    SideIndex<NDIM> i_g_s(
                        i_g, bdry_normal_axis, is_lower ? SideIndex<NDIM>::Lower : SideIndex<NDIM>::Upper);
                    (*u_data)(i_g_s) = 0.0;
                    double div_u_g = 0.0;
                    for (unsigned int axis = 0; axis < NDIM; ++axis)
                    {
                        const SideIndex<NDIM> i_g_s_upper(i_g, axis, SideIndex<NDIM>::Upper);
                        const SideIndex<NDIM> i_g_s_lower(i_g, axis, SideIndex<NDIM>::Lower);
                        div_u_g += ((*u_data)(i_g_s_upper) - (*u_data)(i_g_s_lower)) * dx[bdry_normal_axis] / dx[axis];
                    }
                    (*u_data)(i_g_s) = (is_lower ? +1.0 : -1.0) * div_u_g;
                }
            }
        }
    }
    return;
} // enforceDivergenceFreeConditionAtBoundary

void
StaggeredStokesPhysicalBoundaryHelper::addNormalTractionViscousTerm(
    const int f_data_idx,
    const int u_data_idx,
    const double viscous_coef,
    const std::vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
    const IBTK::BdryInterpType bdry_interp_type,
    const int coarsest_ln,
    const int finest_ln) const
{
    TBOX_ASSERT(d_hierarchy);
    TBOX_ASSERT(bdry_interp_type != IBTK::BdryInterpType::UNKNOWN_BDRY_INTERP_TYPE);
    const int finest_hier_level = d_hierarchy->getFinestLevelNumber();
    for (int ln = (coarsest_ln == IBTK::invalid_level_number ? 0 : coarsest_ln);
         ln <= (finest_ln == IBTK::invalid_level_number ? finest_hier_level : finest_ln);
         ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            if (patch->getPatchGeometry()->getTouchesRegularBoundary())
            {
                Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_data_idx);
                Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_data_idx);
                addNormalTractionViscousTerm(f_data, u_data, patch, viscous_coef, u_bc_coefs);
            }
        }
    }
    return;
} // addNormalTractionViscousTerm

void
StaggeredStokesPhysicalBoundaryHelper::checkNormalTractionBdryInterpType(
    const std::vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
    const IBTK::BdryInterpType bdry_interp_type,
    const bool viscous_coef_nonzero,
    const double fill_time,
    const Pointer<PatchHierarchy<NDIM>> hierarchy,
    const bool include_pseudo_traction) const
{
    TBOX_ASSERT(bdry_interp_type != IBTK::BdryInterpType::UNKNOWN_BDRY_INTERP_TYPE);
    if (bdry_interp_type != IBTK::BdryInterpType::QUADRATIC || !viscous_coef_nonzero)
    {
        return;
    }
    // Find the boundary faces without a prescribed normal velocity, leaving the cached data of this object unchanged.
    StaggeredStokesPhysicalBoundaryHelper bc_helper;
    bc_helper.cacheBcCoefData(u_bc_coefs, fill_time, hierarchy);
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            const int patch_num = p();
            const Array<BoundaryBox<NDIM>>& physical_codim1_boxes =
                bc_helper.d_physical_codim1_boxes[ln].find(patch_num)->second;
            const std::vector<Pointer<ArrayData<NDIM, bool>>>& dirichlet_bdry_locs =
                bc_helper.d_dirichlet_bdry_locs[ln].find(patch_num)->second;
            for (int n = 0; n < physical_codim1_boxes.size(); ++n)
            {
                const unsigned int bdry_normal_axis = physical_codim1_boxes[n].getLocationIndex() / 2;
                const auto stokes_u_bc_coef = dynamic_cast<const StokesBcCoefStrategy*>(u_bc_coefs[bdry_normal_axis]);
                if (!stokes_u_bc_coef)
                {
                    continue;
                }
                const TractionBcType traction_type = stokes_u_bc_coef->getTractionBcType();
                if (traction_type != TRACTION && !(include_pseudo_traction && traction_type == PSEUDO_TRACTION))
                {
                    continue;
                }
                const ArrayData<NDIM, bool>& bdry_locs_data = *dirichlet_bdry_locs[n];
                for (Box<NDIM>::Iterator it(bdry_locs_data.getBox()); it; it++)
                {
                    // The added term is exact only if the pressure ghost value is p_G = 2*p_b - p_I, in which p_b is
                    // the boundary value and p_I is the interior value.
                    if (bdry_locs_data(it(), 0) == 0.0)
                    {
                        TBOX_ERROR("StaggeredStokesPhysicalBoundaryHelper::checkNormalTractionBdryInterpType():\n"
                                   << "  " << enum_to_string<TractionBcType>(traction_type)
                                   << " conditions for the normal velocity require the boundary interpolation type "
                                      "\"LINEAR\"\n"
                                   << "  set bdry_interp_type of the Stokes operator or U_P_bdry_interp_type of the "
                                      "integrator to \"LINEAR\"\n");
                    }
                }
            }
        }
    }
    return;
} // checkNormalTractionBdryInterpType

void
StaggeredStokesPhysicalBoundaryHelper::addNormalTractionViscousTerm(
    Pointer<SideData<NDIM, double>> f_data,
    Pointer<SideData<NDIM, double>> u_data,
    Pointer<Patch<NDIM>> patch,
    const double viscous_coef,
    const std::vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs) const
{
    // Adding D*(u_I - u_div)/h^2 with p_b = -g is equivalent to using u_div with p_b = -D*(u_I - u_div)/h - g, in which
    // D = viscous_coef, u_I is the normal velocity at the next face inside the domain, and g is the normal traction.
    if (!patch->getPatchGeometry()->getTouchesRegularBoundary())
    {
        return;
    }
    const int ln = patch->getPatchLevelNumber();
    const int patch_num = patch->getPatchNumber();
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
    const double* const dx = pgeom->getDx();
    const Array<BoundaryBox<NDIM>>& physical_codim1_boxes = d_physical_codim1_boxes[ln].find(patch_num)->second;
    const int n_physical_codim1_boxes = physical_codim1_boxes.size();
    const std::vector<Pointer<ArrayData<NDIM, bool>>>& dirichlet_bdry_locs =
        d_dirichlet_bdry_locs[ln].find(patch_num)->second;
    for (int n = 0; n < n_physical_codim1_boxes; ++n)
    {
        const unsigned int location_index = physical_codim1_boxes[n].getLocationIndex();
        const unsigned int bdry_normal_axis = location_index / 2;
        const bool is_lower = location_index % 2 == 0;
        auto stokes_u_bc_coef = dynamic_cast<StokesBcCoefStrategy*>(u_bc_coefs[bdry_normal_axis]);
        if (!stokes_u_bc_coef || stokes_u_bc_coef->getTractionBcType() != TRACTION)
        {
            continue;
        }
        const double h = dx[bdry_normal_axis];
        const Box<NDIM>& bc_coef_box = dirichlet_bdry_locs[n]->getBox();
        const ArrayData<NDIM, bool>& bdry_locs_data = *dirichlet_bdry_locs[n];
        for (Box<NDIM>::Iterator it(bc_coef_box); it; it++)
        {
            const hier::Index<NDIM>& i = it();
            if (bdry_locs_data(i, 0) == 0.0)
            {
                // i_g is the ghost cell abutting the boundary. i_s_inside is the next face inside the domain.
                hier::Index<NDIM> i_g = i;
                if (is_lower)
                {
                    i_g(bdry_normal_axis) -= 1;
                }
                const SideIndex<NDIM> i_s_boundary(i, bdry_normal_axis, SideIndex<NDIM>::Lower);
                SideIndex<NDIM> i_s_inside = i_s_boundary;
                i_s_inside(bdry_normal_axis) += is_lower ? 1 : -1;
                const double u_inside = (*u_data)(i_s_inside);
                const double u_div =
                    detail::get_divergence_free_ghost_value(*u_data, i_g, bdry_normal_axis, is_lower, dx);
                (*f_data)(i_s_boundary) += viscous_coef * (u_inside - u_div) / (h * h);
            }
        }
    }
    return;
} // addNormalTractionViscousTerm

void
StaggeredStokesPhysicalBoundaryHelper::addNormalTractionViscousTerm(
    const int f_data_idx,
    const int u_data_idx,
    const int viscous_coef_data_idx,
    const VCInterpType viscous_coef_interp_type,
    const std::vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
    const IBTK::BdryInterpType bdry_interp_type,
    const int coarsest_ln,
    const int finest_ln) const
{
    // With the added term, the normal part of vc_laplace() is 4*D_I*(u_I - u_B)/h^2, with no ghost value and a zero
    // viscous normal stress at the boundary, so p_b = -g gives the traction g. For PSEUDO_TRACTION, the added term also
    // includes -D_B*(u_I - u_div)/h^2, as in the overload above. I and B denote interior and boundary values of u and
    // of the D coefficient (the viscosity times a scale factor); u_div is the divergence-free ghost value.
    TBOX_ASSERT(d_hierarchy);
    TBOX_ASSERT(bdry_interp_type != IBTK::BdryInterpType::UNKNOWN_BDRY_INTERP_TYPE);
    const int finest_hier_level = d_hierarchy->getFinestLevelNumber();
    for (int ln = (coarsest_ln == IBTK::invalid_level_number ? 0 : coarsest_ln);
         ln <= (finest_ln == IBTK::invalid_level_number ? finest_hier_level : finest_ln);
         ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            if (!patch->getPatchGeometry()->getTouchesRegularBoundary())
            {
                continue;
            }
            Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_data_idx);
            Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_data_idx);
            Pointer<ViscousCoefData> coef_data = patch->getPatchData(viscous_coef_data_idx);
            TBOX_ASSERT(f_data);
            TBOX_ASSERT(u_data);
            TBOX_ASSERT(coef_data);
            const int patch_num = patch->getPatchNumber();
            Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            const double* const dx = pgeom->getDx();
            const Array<BoundaryBox<NDIM>>& physical_codim1_boxes = d_physical_codim1_boxes[ln].find(patch_num)->second;
            const int n_physical_codim1_boxes = physical_codim1_boxes.size();
            const std::vector<Pointer<ArrayData<NDIM, bool>>>& dirichlet_bdry_locs =
                d_dirichlet_bdry_locs[ln].find(patch_num)->second;
            for (int n = 0; n < n_physical_codim1_boxes; ++n)
            {
                const unsigned int location_index = physical_codim1_boxes[n].getLocationIndex();
                const unsigned int bdry_normal_axis = location_index / 2;
                const bool is_lower = location_index % 2 == 0;
                auto stokes_u_bc_coef = dynamic_cast<StokesBcCoefStrategy*>(u_bc_coefs[bdry_normal_axis]);
                if (!stokes_u_bc_coef)
                {
                    continue;
                }
                const bool pseudo_traction = stokes_u_bc_coef->getTractionBcType() == PSEUDO_TRACTION;
                const double h = dx[bdry_normal_axis];
                const Box<NDIM>& bc_coef_box = dirichlet_bdry_locs[n]->getBox();
                const ArrayData<NDIM, bool>& bdry_locs_data = *dirichlet_bdry_locs[n];
                for (Box<NDIM>::Iterator it(bc_coef_box); it; it++)
                {
                    const hier::Index<NDIM>& i = it();
                    if (bdry_locs_data(i, 0) != 0.0)
                    {
                        continue;
                    }
                    // i_g and i_c are the cells abutting the boundary outside and inside the domain.
                    hier::Index<NDIM> i_g = i, i_c = i;
                    (is_lower ? i_g : i_c)(bdry_normal_axis) -= 1;
                    const SideIndex<NDIM> i_s_boundary(i, bdry_normal_axis, SideIndex<NDIM>::Lower);
                    SideIndex<NDIM> i_s_inside = i_s_boundary, i_s_outside = i_s_boundary;
                    i_s_inside(bdry_normal_axis) += is_lower ? 1 : -1;
                    i_s_outside(bdry_normal_axis) += is_lower ? -1 : 1;
                    const double u_boundary = (*u_data)(i_s_boundary);
                    const double u_inside = (*u_data)(i_s_inside);
                    const double u_outside = (*u_data)(i_s_outside);
                    const double coef_inside = cell_viscous_coef(*coef_data, i_c, viscous_coef_interp_type);
                    const double coef_outside = cell_viscous_coef(*coef_data, i_g, viscous_coef_interp_type);
                    double term =
                        2.0 * (coef_inside * (u_inside - u_boundary) + coef_outside * (u_boundary - u_outside));
                    if (pseudo_traction)
                    {
                        const double coef_boundary =
                            face_viscous_coef(*coef_data, i, bdry_normal_axis, viscous_coef_interp_type);
                        const double u_div =
                            detail::get_divergence_free_ghost_value(*u_data, i_g, bdry_normal_axis, is_lower, dx);
                        term -= coef_boundary * (u_inside - u_div);
                    }
                    (*f_data)(i_s_boundary) += term / (h * h);
                }
            }
        }
    }
    return;
} // addNormalTractionViscousTerm

void
StaggeredStokesPhysicalBoundaryHelper::setResidualAtDirichletBoundaries(const int r_data_idx,
                                                                        const int f_data_idx,
                                                                        const int u_data_idx,
                                                                        const int coarsest_ln,
                                                                        const int finest_ln) const
{
    TBOX_ASSERT(d_hierarchy);
    const int finest_hier_level = d_hierarchy->getFinestLevelNumber();
    for (int ln = (coarsest_ln == IBTK::invalid_level_number ? 0 : coarsest_ln);
         ln <= (finest_ln == IBTK::invalid_level_number ? finest_hier_level : finest_ln);
         ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            if (!patch->getPatchGeometry()->getTouchesRegularBoundary())
            {
                continue;
            }
            Pointer<SideData<NDIM, double>> r_data = patch->getPatchData(r_data_idx);
            Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_data_idx);
            Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_data_idx);
            const Array<BoundaryBox<NDIM>>& physical_codim1_boxes =
                d_physical_codim1_boxes[ln].find(patch->getPatchNumber())->second;
            const std::vector<Pointer<ArrayData<NDIM, bool>>>& dirichlet_bdry_locs =
                d_dirichlet_bdry_locs[ln].find(patch->getPatchNumber())->second;
            for (int n = 0; n < physical_codim1_boxes.size(); ++n)
            {
                const unsigned int bdry_normal_axis = physical_codim1_boxes[n].getLocationIndex() / 2;
                const ArrayData<NDIM, bool>& bdry_locs_data = *dirichlet_bdry_locs[n];
                for (Box<NDIM>::Iterator it(bdry_locs_data.getBox()); it; it++)
                {
                    const hier::Index<NDIM>& i = it();
                    if (bdry_locs_data(i, 0))
                    {
                        const SideIndex<NDIM> i_s(i, bdry_normal_axis, SideIndex<NDIM>::Lower);
                        (*r_data)(i_s) = (*f_data)(i_s) - (*u_data)(i_s);
                    }
                }
            }
        }
    }
} // setResidualAtDirichletBoundaries

void
StaggeredStokesPhysicalBoundaryHelper::setMinusMomentumAtDirichletBoundaries(Pointer<SideData<NDIM, double>> f_data,
                                                                             Pointer<SideData<NDIM, double>> u_data,
                                                                             Pointer<CellData<NDIM, double>> p_data,
                                                                             Pointer<Patch<NDIM>> patch,
                                                                             const double viscous_coef,
                                                                             const double damping_coef) const
{
    if (!patch->getPatchGeometry()->getTouchesRegularBoundary())
    {
        return;
    }
    const int ln = patch->getPatchLevelNumber();
    const int patch_num = patch->getPatchNumber();
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
    const double* const dx = pgeom->getDx();
    const Array<BoundaryBox<NDIM>>& physical_codim1_boxes = d_physical_codim1_boxes[ln].find(patch_num)->second;
    const std::vector<Pointer<ArrayData<NDIM, bool>>>& dirichlet_bdry_locs =
        d_dirichlet_bdry_locs[ln].find(patch_num)->second;
    for (int n = 0; n < physical_codim1_boxes.size(); ++n)
    {
        const unsigned int bdry_normal_axis = physical_codim1_boxes[n].getLocationIndex() / 2;
        const ArrayData<NDIM, bool>& bdry_locs_data = *dirichlet_bdry_locs[n];
        for (Box<NDIM>::Iterator it(bdry_locs_data.getBox()); it; it++)
        {
            const hier::Index<NDIM>& i = it();
            const SideIndex<NDIM> i_s(i, bdry_normal_axis, SideIndex<NDIM>::Lower);
            if (!bdry_locs_data(i, 0))
            {
                (*f_data)(i_s) = 0.0;
                continue;
            }
            // The same stencil and order of operations as IBTK::PatchMathOps::grad() and laplace().
            hier::Index<NDIM> i_p = i;
            i_p(bdry_normal_axis) -= 1;
            const double pressure_gradient =
                (1.0 / dx[bdry_normal_axis]) * ((*p_data)(CellIndex<NDIM>(i)) - (*p_data)(CellIndex<NDIM>(i_p)));
            double laplacian = 0.0;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                SideIndex<NDIM> i_s_lower = i_s, i_s_upper = i_s;
                i_s_lower(d) -= 1;
                i_s_upper(d) += 1;
                const double fac = viscous_coef / (dx[d] * dx[d]);
                laplacian += fac * ((*u_data)(i_s_lower) + (*u_data)(i_s_upper)-2.0 * (*u_data)(i_s));
            }
            if (damping_coef != 0.0)
            {
                laplacian += damping_coef * (*u_data)(i_s);
            }
            (*f_data)(i_s) = -(laplacian + pressure_gradient);
        }
    }
    return;
} // setMinusMomentumAtDirichletBoundaries

void
StaggeredStokesPhysicalBoundaryHelper::setupBcCoefObjects(const std::vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
                                                          RobinBcCoefStrategy<NDIM>* p_bc_coef,
                                                          int u_target_data_idx,
                                                          int p_target_data_idx,
                                                          bool homogeneous_bc)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(u_bc_coefs.size() == NDIM);
#endif
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        auto extended_u_bc_coef = dynamic_cast<ExtendedRobinBcCoefStrategy*>(u_bc_coefs[d]);
        if (extended_u_bc_coef)
        {
            extended_u_bc_coef->clearTargetPatchDataIndex();
            extended_u_bc_coef->setHomogeneousBc(homogeneous_bc);
        }
        auto stokes_u_bc_coef = dynamic_cast<StokesBcCoefStrategy*>(u_bc_coefs[d]);
        if (stokes_u_bc_coef)
        {
            stokes_u_bc_coef->setTargetVelocityPatchDataIndex(u_target_data_idx);
            stokes_u_bc_coef->setTargetPressurePatchDataIndex(p_target_data_idx);
        }
    }
    auto extended_p_bc_coef = dynamic_cast<ExtendedRobinBcCoefStrategy*>(p_bc_coef);
    if (extended_p_bc_coef)
    {
        extended_p_bc_coef->clearTargetPatchDataIndex();
        extended_p_bc_coef->setHomogeneousBc(homogeneous_bc);
    }
    auto stokes_p_bc_coef = dynamic_cast<StokesBcCoefStrategy*>(p_bc_coef);
    if (stokes_p_bc_coef)
    {
        stokes_p_bc_coef->setTargetVelocityPatchDataIndex(u_target_data_idx);
        stokes_p_bc_coef->setTargetPressurePatchDataIndex(p_target_data_idx);
    }
    return;
} // setupBcCoefObjects

void
StaggeredStokesPhysicalBoundaryHelper::resetBcCoefObjects(const std::vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
                                                          RobinBcCoefStrategy<NDIM>* p_bc_coef)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(u_bc_coefs.size() == NDIM);
#endif
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        auto stokes_u_bc_coef = dynamic_cast<StokesBcCoefStrategy*>(u_bc_coefs[d]);
        if (stokes_u_bc_coef)
        {
            stokes_u_bc_coef->clearTargetVelocityPatchDataIndex();
            stokes_u_bc_coef->clearTargetPressurePatchDataIndex();
        }
    }
    auto stokes_p_bc_coef = dynamic_cast<StokesBcCoefStrategy*>(p_bc_coef);
    if (stokes_p_bc_coef)
    {
        stokes_p_bc_coef->clearTargetVelocityPatchDataIndex();
        stokes_p_bc_coef->clearTargetPressurePatchDataIndex();
    }
    return;
} // resetBcCoefObjects

/////////////////////////////// PROTECTED ////////////////////////////////////

/////////////////////////////// PRIVATE //////////////////////////////////////

//////////////////////////////////////////////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
