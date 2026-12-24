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

#include <ibtk/ExtendedRobinBcCoefStrategy.h>
#include <ibtk/PhysicalBoundaryUtilities.h>
#include <ibtk/private/PhysicalBoundarySchemeBoxwise.h>
#include <ibtk/private/ScopedShiftedPatchGeometry.h>
#include <ibtk/private/depends_on_target_patch_data.h>
#include <ibtk/private/physical_boundary_geometry.h>

#include <tbox/Array.h>
#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <EdgeData.h>
#include <FaceData.h>
#include <NodeData.h>
#include <PatchGeometry.h>
#include <SideData.h>
#include <SideIndex.h>
#include <Variable.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <array>
#include <optional>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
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

// Evaluate the boundary condition coefficients of bc_coef on trimmed_bdry_box.
void
set_bc_coefs(RobinBcCoefStrategy<NDIM>* const bc_coef,
             const int patch_data_idx,
             const bool homogeneous_bc,
             const Pointer<Variable<NDIM>>& var,
             Patch<NDIM>& patch,
             const BoundaryBox<NDIM>& trimmed_bdry_box,
             const double fill_time,
             Pointer<ArrayData<NDIM, double>>& acoef_data,
             Pointer<ArrayData<NDIM, double>>& bcoef_data,
             Pointer<ArrayData<NDIM, double>>& gcoef_data)
{
    auto const extended_bc_coef = dynamic_cast<ExtendedRobinBcCoefStrategy*>(bc_coef);
    if (extended_bc_coef)
    {
        extended_bc_coef->setTargetPatchDataIndex(patch_data_idx);
        extended_bc_coef->setHomogeneousBc(homogeneous_bc);
    }
    bc_coef->setBcCoefs(acoef_data, bcoef_data, gcoef_data, var, patch, trimmed_bdry_box, fill_time);
    if (homogeneous_bc && !extended_bc_coef)
    {
        gcoef_data->fillAll(0.0);
    }
    if (extended_bc_coef)
    {
        extended_bc_coef->clearTargetPatchDataIndex();
    }
} // set_bc_coefs

PhysicalBoundaryPatchGeometry
make_patch_geometry(const Patch<NDIM>& patch, const int max_stencil_width)
{
    PhysicalBoundaryPatchGeometry patch_geometry{ patch.getBox(), {}, max_stencil_width };
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    if (pgeom)
    {
        const double* const dx = pgeom->getDx();
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            patch_geometry.dx[axis] = dx[axis];
        }
    }
    return patch_geometry;
}

// Return the arrays of patch data of one of the standard double-precision centerings, each with its axis, or no arrays
// for patch data of another type.
std::vector<std::pair<ArrayData<NDIM, double>*, std::optional<int>>>
get_arrays(PatchData<NDIM>& patch_data)
{
    std::vector<std::pair<ArrayData<NDIM, double>*, std::optional<int>>> arrays;
    if (auto cell_data = dynamic_cast<CellData<NDIM, double>*>(&patch_data))
    {
        arrays.emplace_back(&cell_data->getArrayData(), std::nullopt);
    }
    else if (auto node_data = dynamic_cast<NodeData<NDIM, double>*>(&patch_data))
    {
        arrays.emplace_back(&node_data->getArrayData(), std::nullopt);
    }
    else if (auto side_data = dynamic_cast<SideData<NDIM, double>*>(&patch_data))
    {
        for (int axis = 0; axis < NDIM; ++axis)
        {
            arrays.emplace_back(&side_data->getArrayData(axis), axis);
        }
    }
    else if (auto edge_data = dynamic_cast<EdgeData<NDIM, double>*>(&patch_data))
    {
        for (int axis = 0; axis < NDIM; ++axis)
        {
            arrays.emplace_back(&edge_data->getArrayData(axis), axis);
        }
    }
    else if (auto face_data = dynamic_cast<FaceData<NDIM, double>*>(&patch_data))
    {
        for (int axis = 0; axis < NDIM; ++axis)
        {
            arrays.emplace_back(&face_data->getArrayData(axis), axis);
        }
    }
    return arrays;
}
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

void
PhysicalBoundarySchemeBoxwise::setGhostValues(Patch<NDIM>& patch,
                                              const int data_idx,
                                              const PhysicalBoundaryConditions& conditions,
                                              const IntVector<NDIM>& ghost_width_to_fill) const
{
    if (usesCoefficients())
    {
        fillUsingCoefficients(patch, data_idx, conditions, ghost_width_to_fill, /*transpose*/ false);
    }
    else
    {
        fillWithoutCoefficients(patch, data_idx, conditions, ghost_width_to_fill, /*transpose*/ false);
    }
    return;
} // setGhostValues

void
PhysicalBoundarySchemeBoxwise::setGhostValuesTranspose(Patch<NDIM>& patch,
                                                       const int data_idx,
                                                       const PhysicalBoundaryConditions& conditions,
                                                       const IntVector<NDIM>& ghost_width_to_fill) const
{
    if (usesCoefficients())
    {
        // The kernels transpose the fill with boundary data that do not depend on the patch data.
        const std::optional<BoundaryBox<NDIM>> dependent_bdry_box =
            find_patch_data_dependent_boundary_box(conditions.bc_coefs, patch, conditions.fill_time);
        if (dependent_bdry_box)
        {
            Pointer<Variable<NDIM>> var;
            VariableDatabase<NDIM>::getDatabase()->mapIndexToVariable(data_idx, var);
            TBOX_ERROR("PhysicalBoundarySchemeBoxwise::setGhostValuesTranspose():\n"
                       << "  the boundary data of a boundary condition object of variable " << var->getName()
                       << " depend on the patch data on the boundary box " << dependent_bdry_box->getBox()
                       << " of the patch\n"
                       << "  for TRACTION conditions, use INSStaggeredPhysicalBoundaryOperatorDivergenceFree; "
                          "otherwise use boundary data that do not depend on the patch data\n");
        }
        fillUsingCoefficients(patch, data_idx, conditions, ghost_width_to_fill, /*transpose*/ true);
    }
    else
    {
        fillWithoutCoefficients(patch, data_idx, conditions, ghost_width_to_fill, /*transpose*/ true);
    }
    return;
} // setGhostValuesTranspose

void
set_side_data_at_dirichlet_boundaries(Patch<NDIM>& patch,
                                      const int data_idx,
                                      const PhysicalBoundaryConditions& conditions)
{
    Pointer<SideData<NDIM, double>> side_data = patch.getPatchData(data_idx);
    if (NDIM * side_data->getDepth() != static_cast<int>(conditions.bc_coefs.size()))
    {
        TBOX_ERROR("set_side_data_at_dirichlet_boundaries():\n"
                   << "  data depth for patch data index " << data_idx << " is " << side_data->getDepth() << "\n"
                   << "  but " << conditions.bc_coefs.size()
                   << " boundary condition coefficient objects were provided to the class constructor.\n");
    }
    const Box<NDIM>& patch_box = patch.getBox();
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    const Array<BoundaryBox<NDIM>>& physical_codim1_boxes =
        PhysicalBoundaryUtilities::getPhysicalBoundaryCodim1Boxes(patch);
    Pointer<Variable<NDIM>> var;
    VariableDatabase<NDIM>::getDatabase()->mapIndexToVariable(data_idx, var);
    for (int n = 0; n < physical_codim1_boxes.size(); ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
        const unsigned int location_index = bdry_box.getLocationIndex();
        const unsigned int bdry_normal_axis = location_index / 2;
        const Box<NDIM> bc_fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, side_data->getGhostCellWidth());
        const BoundaryBox<NDIM> trimmed_bdry_box(
            bdry_box.getBox() * bc_fill_box, bdry_box.getBoundaryType(), location_index);
        const Box<NDIM> bc_coef_box = PhysicalBoundaryUtilities::makeSideBoundaryCodim1Box(trimmed_bdry_box);
        Pointer<ArrayData<NDIM, double>> acoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
        Pointer<ArrayData<NDIM, double>> bcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
        Pointer<ArrayData<NDIM, double>> gcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
        for (int d = 0; d < side_data->getDepth(); ++d)
        {
            set_bc_coefs(conditions.bc_coefs[NDIM * d + bdry_normal_axis],
                         data_idx,
                         conditions.homogeneous_bc,
                         var,
                         patch,
                         trimmed_bdry_box,
                         conditions.fill_time,
                         acoef_data,
                         bcoef_data,
                         gcoef_data);
            for (Box<NDIM>::Iterator it(bc_coef_box); it; it++)
            {
                const hier::Index<NDIM>& i = it();
                if ((*bcoef_data)(i, 0) == 0.0)
                {
                    (*side_data)(SideIndex<NDIM>(i, bdry_normal_axis, SideIndex<NDIM>::Lower), d) =
                        (*gcoef_data)(i, 0) / (*acoef_data)(i, 0);
                }
            }
        }
    }
    return;
} // set_side_data_at_dirichlet_boundaries

/////////////////////////////// PROTECTED ////////////////////////////////////

void
PhysicalBoundarySchemeBoxwise::computeGhostValuesTranspose(
    ArrayData<NDIM, double>& /*data*/,
    const std::optional<int> /*axis*/,
    const BoundaryBox<NDIM>& /*boundary_fill_box*/,
    const int /*depth*/,
    const BoundaryConditionCoefficients* const /*coefficients*/,
    const PhysicalBoundaryPatchGeometry& /*patch_geometry*/) const
{
    TBOX_ERROR("PhysicalBoundarySchemeBoxwise::computeGhostValuesTranspose():\n"
               << "  accumulating from physical boundaries is not supported by the " << getName() << " scheme\n");
} // computeGhostValuesTranspose

void
PhysicalBoundarySchemeBoxwise::computeEdgeAndCornerGhostValuesTranspose(
    ArrayData<NDIM, double>& /*data*/,
    const std::optional<int> /*axis*/,
    const BoundaryBox<NDIM>& /*boundary_fill_box*/,
    const int /*depth*/,
    const PhysicalBoundaryPatchGeometry& /*patch_geometry*/) const
{
    TBOX_ERROR("PhysicalBoundarySchemeBoxwise::computeEdgeAndCornerGhostValuesTranspose():\n"
               << "  accumulating from physical boundaries is not supported by the " << getName() << " scheme\n");
} // computeEdgeAndCornerGhostValuesTranspose

/////////////////////////////// PRIVATE //////////////////////////////////////

void
PhysicalBoundarySchemeBoxwise::fillUsingCoefficients(Patch<NDIM>& patch,
                                                     const int data_idx,
                                                     const PhysicalBoundaryConditions& conditions,
                                                     const IntVector<NDIM>& ghost_width_to_fill,
                                                     const bool transpose) const
{
    // Cell-centered data has one coefficient object for each depth, and side-centered data has NDIM for each depth.
    Pointer<PatchData<NDIM>> patch_data = patch.getPatchData(data_idx);
    Pointer<CellData<NDIM, double>> cell_data = patch_data;
    Pointer<SideData<NDIM, double>> side_data = patch_data;
    if (cell_data || side_data)
    {
        const int n_coefs_per_depth = cell_data ? 1 : NDIM;
        const int depth = cell_data ? cell_data->getDepth() : side_data->getDepth();
        if (n_coefs_per_depth * depth != static_cast<int>(conditions.bc_coefs.size()))
        {
            TBOX_ERROR("PhysicalBoundarySchemeBoxwise::fillUsingCoefficients():\n"
                       << "  data depth for patch data index " << data_idx << " is " << depth << "\n"
                       << "  but " << conditions.bc_coefs.size()
                       << " boundary condition coefficient objects were provided to the class constructor.\n");
        }
    }

    // Set the boundary conditions along the co-dimension one boundary boxes, then extrapolate those values to the
    // co-dimension two and three boundary boxes. The transpose visits the boundary boxes in the opposite order.
    const Array<BoundaryBox<NDIM>>& physical_codim1_boxes =
        PhysicalBoundaryUtilities::getPhysicalBoundaryCodim1Boxes(patch);
    const Array<BoundaryBox<NDIM>>& physical_codim2_boxes =
        PhysicalBoundaryUtilities::getPhysicalBoundaryCodim2Boxes(patch);
#if (NDIM > 2)
    const Array<BoundaryBox<NDIM>>& physical_codim3_boxes =
        PhysicalBoundaryUtilities::getPhysicalBoundaryCodim3Boxes(patch);
#endif
    if (!transpose)
    {
        fillCodim1Normal(data_idx, physical_codim1_boxes, conditions, ghost_width_to_fill, patch, transpose);
        fillCodim1Transverse(data_idx, physical_codim1_boxes, conditions, ghost_width_to_fill, patch, transpose);
        fillCodim2Or3(data_idx, physical_codim2_boxes, conditions, ghost_width_to_fill, patch, transpose);
#if (NDIM > 2)
        fillCodim2Or3(data_idx, physical_codim3_boxes, conditions, ghost_width_to_fill, patch, transpose);
#endif
    }
    else
    {
#if (NDIM > 2)
        fillCodim2Or3(data_idx, physical_codim3_boxes, conditions, ghost_width_to_fill, patch, transpose);
#endif
        fillCodim2Or3(data_idx, physical_codim2_boxes, conditions, ghost_width_to_fill, patch, transpose);
        fillCodim1Transverse(data_idx, physical_codim1_boxes, conditions, ghost_width_to_fill, patch, transpose);
        fillCodim1Normal(data_idx, physical_codim1_boxes, conditions, ghost_width_to_fill, patch, transpose);
    }
    return;
} // fillUsingCoefficients

void
PhysicalBoundarySchemeBoxwise::fillWithoutCoefficients(Patch<NDIM>& patch,
                                                       const int data_idx,
                                                       const PhysicalBoundaryConditions& conditions,
                                                       const IntVector<NDIM>& ghost_width_to_fill,
                                                       const bool transpose) const
{
    Pointer<PatchData<NDIM>> patch_data = patch.getPatchData(data_idx);
    if (!patch_data)
    {
        return;
    }
    const std::vector<std::pair<ArrayData<NDIM, double>*, std::optional<int>>> arrays = get_arrays(*patch_data);
    if (arrays.empty())
    {
        return;
    }
    const int depth = arrays.front().first->getDepth();

    // The check is made here because SAMRAI's temporary coarse patches exist only during the fill.
    check_patch_width_between_boundaries(patch,
                                         getMinInwardLayers(patch_data->getGhostCellWidth().max(),
                                                            /*normal_component*/ false,
                                                            conditions.max_stencil_width));

    // On a temporary patch of a refine schedule, SAMRAI sets only max_stencil_width cells beyond the patch, which can
    // be fewer than the scheme uses. The scheme then uses the order that the width supports.
    const PhysicalBoundaryPatchGeometry patch_geometry = make_patch_geometry(patch, conditions.max_stencil_width);
    Pointer<PatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    const Box<NDIM>& patch_box = patch.getBox();

    std::vector<BoundaryBox<NDIM>> boundary_fill_boxes;

    // Compute the boundary fill boxes in order of increasing co-dimension; see the quadratic extrapolation.
    const Array<BoundaryBox<NDIM>>& physical_codim1_boxes =
        PhysicalBoundaryUtilities::getPhysicalBoundaryCodim1Boxes(patch);
    const int n_physical_codim1_boxes = physical_codim1_boxes.size();
    for (int n = 0; n < n_physical_codim1_boxes; ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
        const Box<NDIM> bdry_fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, ghost_width_to_fill);
        const unsigned int location_index = bdry_box.getLocationIndex();
        const BoundaryBox<NDIM> boundary_fill_box(bdry_fill_box, 1, location_index);
        boundary_fill_boxes.push_back(boundary_fill_box);
    }
    const Array<BoundaryBox<NDIM>>& physical_codim2_boxes =
        PhysicalBoundaryUtilities::getPhysicalBoundaryCodim2Boxes(patch);
    const int n_physical_codim2_boxes = physical_codim2_boxes.size();
    for (int n = 0; n < n_physical_codim2_boxes; ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_codim2_boxes[n];
        const Box<NDIM> bdry_fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, ghost_width_to_fill);
        boundary_fill_boxes.emplace_back(bdry_fill_box, 2, bdry_box.getLocationIndex());
    }
#if (NDIM > 2)
    const Array<BoundaryBox<NDIM>>& physical_codim3_boxes =
        PhysicalBoundaryUtilities::getPhysicalBoundaryCodim3Boxes(patch);
    const int n_physical_codim3_boxes = physical_codim3_boxes.size();
    for (int n = 0; n < n_physical_codim3_boxes; ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_codim3_boxes[n];
        const Box<NDIM> bdry_fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, ghost_width_to_fill);
        boundary_fill_boxes.emplace_back(bdry_fill_box, 3, bdry_box.getLocationIndex());
    }
#endif

    // Set the boundary values. The transpose applies the transposes of the steps in the reverse order.
    auto fill_boundary_box = [&](const BoundaryBox<NDIM>& boundary_fill_box)
    {
        for (int d = 0; d < depth; ++d)
        {
            for (const auto& array : arrays)
            {
                if (boundary_fill_box.getBoundaryType() == 1)
                {
                    if (transpose)
                    {
                        computeGhostValuesTranspose(
                            *array.first, array.second, boundary_fill_box, d, nullptr, patch_geometry);
                    }
                    else
                    {
                        computeGhostValues(*array.first, array.second, boundary_fill_box, d, nullptr, patch_geometry);
                    }
                }
                else
                {
                    if (transpose)
                    {
                        computeEdgeAndCornerGhostValuesTranspose(
                            *array.first, array.second, boundary_fill_box, d, patch_geometry);
                    }
                    else
                    {
                        computeEdgeAndCornerGhostValues(
                            *array.first, array.second, boundary_fill_box, d, patch_geometry);
                    }
                }
            }
        }
    };
    if (transpose)
    {
        std::for_each(boundary_fill_boxes.rbegin(), boundary_fill_boxes.rend(), fill_boundary_box);
    }
    else
    {
        std::for_each(boundary_fill_boxes.begin(), boundary_fill_boxes.end(), fill_boundary_box);
    }
    return;
} // fillWithoutCoefficients

void
PhysicalBoundarySchemeBoxwise::fillCodim1Normal(const int data_idx,
                                                const Array<BoundaryBox<NDIM>>& physical_codim1_boxes,
                                                const PhysicalBoundaryConditions& conditions,
                                                const IntVector<NDIM>& ghost_width_to_fill,
                                                Patch<NDIM>& patch,
                                                const bool transpose) const
{
    const int n_physical_codim1_boxes = physical_codim1_boxes.size();
    if (n_physical_codim1_boxes == 0)
    {
        return;
    }

    const Box<NDIM>& patch_box = patch.getBox();
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    const PhysicalBoundaryPatchGeometry patch_geometry = make_patch_geometry(patch, conditions.max_stencil_width);
    Pointer<PatchData<NDIM>> patch_data = patch.getPatchData(data_idx);
    Pointer<CellData<NDIM, double>> cell_data = patch_data;
    Pointer<SideData<NDIM, double>> side_data = patch_data;
    if (!cell_data && !side_data)
    {
        return;
    }
    const bool is_side = static_cast<bool>(side_data);
    const IntVector<NDIM>& data_gcw_vec = is_side ? side_data->getGhostCellWidth() : cell_data->getGhostCellWidth();
    const int patch_data_depth = is_side ? side_data->getDepth() : cell_data->getDepth();
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<Variable<NDIM>> var;
    var_db->mapIndexToVariable(data_idx, var);
    const IntVector<NDIM> gcw_to_fill = IntVector<NDIM>::min(data_gcw_vec, ghost_width_to_fill);

    // The check is made here because SAMRAI's temporary coarse patches exist only during the fill.
    check_patch_width_between_boundaries(patch,
                                         getMinInwardLayers(data_gcw_vec.max(),
                                                            /*normal_component*/ is_side,
                                                            conditions.max_stencil_width));

    // Set the boundary condition coefficients and then set the ghost cell values.
    for (int n = 0; n < n_physical_codim1_boxes; ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
        const unsigned int location_index = bdry_box.getLocationIndex();
        const unsigned int bdry_normal_axis = location_index / 2;
        const Box<NDIM> bc_fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, gcw_to_fill);
        const BoundaryBox<NDIM> boundary_fill_box(bc_fill_box, 1, location_index);
        const BoundaryBox<NDIM> trimmed_bdry_box(
            bdry_box.getBox() * bc_fill_box, bdry_box.getBoundaryType(), location_index);
        const Box<NDIM> bc_coef_box = PhysicalBoundaryUtilities::makeSideBoundaryCodim1Box(trimmed_bdry_box);
        Pointer<ArrayData<NDIM, double>> acoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
        Pointer<ArrayData<NDIM, double>> bcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
        Pointer<ArrayData<NDIM, double>> gcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
        const BoundaryConditionCoefficients coefficients{ *acoef_data, *bcoef_data, *gcoef_data };
        ArrayData<NDIM, double>& data = is_side ? side_data->getArrayData(bdry_normal_axis) : cell_data->getArrayData();
        const std::optional<int> axis = is_side ? std::optional<int>(bdry_normal_axis) : std::nullopt;
        for (int d = 0; d < patch_data_depth; ++d)
        {
            RobinBcCoefStrategy<NDIM>* const bc_coef =
                is_side ? conditions.bc_coefs[NDIM * d + bdry_normal_axis] : conditions.bc_coefs[d];
            set_bc_coefs(bc_coef,
                         data_idx,
                         conditions.homogeneous_bc,
                         var,
                         patch,
                         trimmed_bdry_box,
                         conditions.fill_time,
                         acoef_data,
                         bcoef_data,
                         gcoef_data);
            applyGhostValueStep(data, axis, boundary_fill_box, d, coefficients, patch_geometry, transpose);
        }
    }
    return;
} // fillCodim1Normal

void
PhysicalBoundarySchemeBoxwise::fillCodim1Transverse(const int data_idx,
                                                    const Array<BoundaryBox<NDIM>>& physical_codim1_boxes,
                                                    const PhysicalBoundaryConditions& conditions,
                                                    const IntVector<NDIM>& ghost_width_to_fill,
                                                    Patch<NDIM>& patch,
                                                    const bool transpose) const
{
    const int n_physical_codim1_boxes = physical_codim1_boxes.size();
    if (n_physical_codim1_boxes == 0)
    {
        return;
    }

    Pointer<SideData<NDIM, double>> patch_data = patch.getPatchData(data_idx);
    if (!patch_data)
    {
        return;
    }

    const Box<NDIM>& patch_box = patch.getBox();
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    const double* const dx = pgeom->getDx();
    const PhysicalBoundaryPatchGeometry patch_geometry = make_patch_geometry(patch, conditions.max_stencil_width);
    const int patch_data_depth = patch_data->getDepth();
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<Variable<NDIM>> var;
    var_db->mapIndexToVariable(data_idx, var);
    const IntVector<NDIM> gcw_to_fill = IntVector<NDIM>::min(patch_data->getGhostCellWidth(), ghost_width_to_fill);

    // The check is made here because SAMRAI's temporary coarse patches exist only during the fill.
    check_patch_width_between_boundaries(patch,
                                         getMinInwardLayers(patch_data->getGhostCellWidth().max(),
                                                            /*normal_component*/ false,
                                                            conditions.max_stencil_width));

    // Set the boundary condition coefficients and then set the ghost cell
    // values.
    for (int n = 0; n < n_physical_codim1_boxes; ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
        const unsigned int location_index = bdry_box.getLocationIndex();
        const unsigned int bdry_normal_axis = location_index / 2;
        const Box<NDIM> bc_fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, gcw_to_fill);
        const BoundaryBox<NDIM> trimmed_bdry_box(
            bdry_box.getBox() * bc_fill_box, bdry_box.getBoundaryType(), location_index);
        const BoundaryBox<NDIM> boundary_fill_box(bc_fill_box, 1, location_index);
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            if (axis != bdry_normal_axis)
            {
                ArrayData<NDIM, double>& data = patch_data->getArrayData(axis);
                const Box<NDIM> bc_coef_box = compute_tangential_extension(
                    PhysicalBoundaryUtilities::makeSideBoundaryCodim1Box(trimmed_bdry_box), axis);
                Pointer<ArrayData<NDIM, double>> acoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                Pointer<ArrayData<NDIM, double>> bcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                Pointer<ArrayData<NDIM, double>> gcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                const BoundaryConditionCoefficients coefficients{ *acoef_data, *bcoef_data, *gcoef_data };

                // Temporarily shift the patch geometry so that boundary conditions are set at the correct spatial
                // locations.
                std::array<double, NDIM> shift{};
                shift[axis] = -0.5 * dx[axis];

                // Set the boundary condition coefficients.
                for (int d = 0; d < patch_data_depth; ++d)
                {
                    {
                        const IBTK::detail::ScopedShiftedPatchGeometry shifted_geometry(patch, shift);
                        set_bc_coefs(conditions.bc_coefs[NDIM * d + axis],
                                     data_idx,
                                     conditions.homogeneous_bc,
                                     var,
                                     patch,
                                     trimmed_bdry_box,
                                     conditions.fill_time,
                                     acoef_data,
                                     bcoef_data,
                                     gcoef_data);
                    }

                    // Set the boundary values.
                    applyGhostValueStep(data, axis, boundary_fill_box, d, coefficients, patch_geometry, transpose);
                }
            }
        }
    }
    return;
} // fillCodim1Transverse

void
PhysicalBoundarySchemeBoxwise::applyGhostValueStep(ArrayData<NDIM, double>& data,
                                                   const std::optional<int> axis,
                                                   const BoundaryBox<NDIM>& boundary_fill_box,
                                                   const int depth,
                                                   const BoundaryConditionCoefficients& coefficients,
                                                   const PhysicalBoundaryPatchGeometry& patch_geometry,
                                                   const bool transpose) const
{
    if (transpose)
    {
        computeGhostValuesTranspose(data, axis, boundary_fill_box, depth, &coefficients, patch_geometry);
    }
    else
    {
        computeGhostValues(data, axis, boundary_fill_box, depth, &coefficients, patch_geometry);
    }
    return;
} // applyGhostValueStep

void
PhysicalBoundarySchemeBoxwise::fillCodim2Or3(const int data_idx,
                                             const Array<BoundaryBox<NDIM>>& physical_boxes,
                                             const PhysicalBoundaryConditions& conditions,
                                             const IntVector<NDIM>& ghost_width_to_fill,
                                             Patch<NDIM>& patch,
                                             const bool transpose) const
{
    const int n_physical_boxes = physical_boxes.size();
    if (n_physical_boxes == 0)
    {
        return;
    }

    const Box<NDIM>& patch_box = patch.getBox();
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    const PhysicalBoundaryPatchGeometry patch_geometry = make_patch_geometry(patch, conditions.max_stencil_width);
    Pointer<PatchData<NDIM>> patch_data = patch.getPatchData(data_idx);
    Pointer<CellData<NDIM, double>> cell_data = patch_data;
    Pointer<SideData<NDIM, double>> side_data = patch_data;
    if (!cell_data && !side_data)
    {
        return;
    }
    const IntVector<NDIM>& data_gcw_vec = side_data ? side_data->getGhostCellWidth() : cell_data->getGhostCellWidth();
    const int patch_data_depth = side_data ? side_data->getDepth() : cell_data->getDepth();
    const IntVector<NDIM> gcw_to_fill = IntVector<NDIM>::min(data_gcw_vec, ghost_width_to_fill);

    auto fill_array = [&](ArrayData<NDIM, double>& data,
                          const std::optional<int> axis,
                          const BoundaryBox<NDIM>& boundary_fill_box,
                          const int d)
    {
        if (transpose)
        {
            computeEdgeAndCornerGhostValuesTranspose(data, axis, boundary_fill_box, d, patch_geometry);
        }
        else
        {
            computeEdgeAndCornerGhostValues(data, axis, boundary_fill_box, d, patch_geometry);
        }
    };
    for (int n = 0; n < n_physical_boxes; ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_boxes[n];
        const Box<NDIM> bc_fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, gcw_to_fill);
        const BoundaryBox<NDIM> boundary_fill_box(bc_fill_box, bdry_box.getBoundaryType(), bdry_box.getLocationIndex());
        for (int d = 0; d < patch_data_depth; ++d)
        {
            if (side_data)
            {
                for (int axis = 0; axis < NDIM; ++axis)
                {
                    fill_array(side_data->getArrayData(axis), axis, boundary_fill_box, d);
                }
            }
            else
            {
                fill_array(cell_data->getArrayData(), std::nullopt, boundary_fill_box, d);
            }
        }
    }
    return;
} // fillCodim2Or3

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
