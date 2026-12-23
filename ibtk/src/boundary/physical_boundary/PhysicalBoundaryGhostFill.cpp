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
#include <ibtk/private/PhysicalBoundaryGhostFill.h>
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
#include <CellIterator.h>
#include <EdgeData.h>
#include <FaceData.h>
#include <NodeData.h>
#include <PatchDataFactory.h>
#include <PatchDescriptor.h>
#include <PatchGeometry.h>
#include <SideData.h>
#include <SideIndex.h>
#include <Variable.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <ostream>
#include <set>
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

// Stop with an error if the patch and its filled ghost cells contain fewer than min_inward_layers cells inward from the
// boundary along axis. If opposite_face_is_set, the face on the opposite boundary of the patch is not one of them.
void
check_inward_layers_available(const std::string& object_name,
                              const char* const function_name,
                              const std::string& scheme_name,
                              const Box<NDIM>& patch_box,
                              const unsigned int axis,
                              const int min_inward_layers,
                              const int filled_width,
                              const bool opposite_face_is_set = false)
{
    const int opposite_width = opposite_face_is_set ? 1 : 0;
    if (patch_box.numberCells(axis) + filled_width - opposite_width < min_inward_layers)
    {
        TBOX_ERROR(
            object_name << "::" << function_name << "():\n"
                        << "  " << scheme_name << " interpolation along axis " << axis << " uses " << min_inward_layers
                        << " cells inward from the boundary, more than the patch width (" << patch_box.numberCells(axis)
                        << ") plus the filled ghost width (" << filled_width << ")"
                        << (opposite_face_is_set ? ", less the Dirichlet face of the opposite boundary" : "") << "\n"
                        << "  the domain must be at least " << min_inward_layers + opposite_width
                        << " cells wide along axis " << axis << "\n");
    }
}

// Stop with an error if a patch that touches both boundaries along axis contains fewer than min_inward_layers cells
// between them.
void
check_inward_layers_between_boundaries(const std::string& object_name,
                                       const char* const function_name,
                                       const Box<NDIM>& patch_box,
                                       const unsigned int axis,
                                       const int min_inward_layers)
{
    if (patch_box.numberCells(axis) < min_inward_layers)
    {
        TBOX_ERROR(object_name << "::" << function_name << "():\n"
                               << "  the extrapolation along axis " << axis << " uses " << min_inward_layers
                               << " cells inward from the boundary, more than the patch width ("
                               << patch_box.numberCells(axis) << ") between the two boundaries\n"
                               << "  the domain must be at least " << min_inward_layers << " cells wide along axis "
                               << axis << "\n");
    }
}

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

// Return whether the patch data with index patch_data_idx is cell-centered double precision data.
bool
is_cell_data(const Patch<NDIM>& patch, const int patch_data_idx)
{
    Pointer<CellData<NDIM, double>> cell_data = patch.getPatchData(patch_data_idx);
    return static_cast<bool>(cell_data);
}

PhysicalBoundaryFillBox
make_boundary_fill_box(const Box<NDIM>& box, const BoundaryBox<NDIM>& bdry_box, const int codim, const double* const dx)
{
    PhysicalBoundaryFillBox boundary_fill_box{ box, static_cast<int>(bdry_box.getLocationIndex()), codim, {}, INT_MAX };
    if (dx)
    {
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            boundary_fill_box.dx[axis] = dx[axis];
        }
    }
    return boundary_fill_box;
}

// Set the values of data of any centering other than side in one boundary fill box without coefficients.
template <class D>
void
fill_without_coefficients(const PhysicalBoundaryScheme& scheme,
                          D& data,
                          const int depth,
                          const PhysicalBoundaryFillBox& boundary_fill_box)
{
    if (boundary_fill_box.codim == 1)
    {
        scheme.complete(nullptr, data, depth, boundary_fill_box);
    }
    else
    {
        scheme.compose(data, depth, boundary_fill_box);
    }
}

void
fill_without_coefficients(const PhysicalBoundaryScheme& scheme,
                          SideData<NDIM, double>& data,
                          const int depth,
                          const PhysicalBoundaryFillBox& boundary_fill_box)
{
    if (boundary_fill_box.codim == 1)
    {
        scheme.complete(nullptr, data, depth, -1, boundary_fill_box);
    }
    else
    {
        scheme.compose(data, depth, boundary_fill_box);
    }
}

template <class D>
void
fill_data_without_coefficients(const PhysicalBoundaryScheme& scheme,
                               Patch<NDIM>& patch,
                               const int patch_data_idx,
                               const std::vector<PhysicalBoundaryFillBox>& boundary_fill_boxes)
{
    Pointer<D> data = patch.getPatchData(patch_data_idx);
    if (!data)
    {
        return;
    }
    for (const auto& boundary_fill_box : boundary_fill_boxes)
    {
        for (int depth = 0; depth < data->getDepth(); ++depth)
        {
            fill_without_coefficients(scheme, *data, depth, boundary_fill_box);
        }
    }
}
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

PhysicalBoundaryGhostFill::PhysicalBoundaryGhostFill(std::string object_name,
                                                     PhysicalBoundaryScheme scheme,
                                                     const CoefficientDataCentering centering)
    : d_object_name(std::move(object_name)), d_scheme(std::move(scheme)), d_centering(centering)
{
    // intentionally blank
    return;
} // PhysicalBoundaryGhostFill

void
PhysicalBoundaryGhostFill::setScheme(PhysicalBoundaryScheme scheme)
{
    d_scheme = std::move(scheme);
    return;
} // setScheme

void
PhysicalBoundaryGhostFill::setPatchDataIndex(const int patch_data_index)
{
    d_patch_data_indices.clear();
    d_patch_data_indices.insert(patch_data_index);
    return;
} // setPatchDataIndex

void
PhysicalBoundaryGhostFill::setPatchDataIndices(const std::set<int>& patch_data_indices)
{
    d_patch_data_indices = patch_data_indices;
    return;
} // setPatchDataIndices

void
PhysicalBoundaryGhostFill::setPhysicalBcCoefs(const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs)
{
#if !defined(NDEBUG)
    for (const auto* const bc_coef : bc_coefs)
    {
        TBOX_ASSERT(bc_coef);
    }
#endif
    d_bc_coefs = bc_coefs;
    return;
} // setPhysicalBcCoefs

void
PhysicalBoundaryGhostFill::setHomogeneousBc(const bool homogeneous_bc)
{
    d_homogeneous_bc = homogeneous_bc;
    return;
} // setHomogeneousBc

void
PhysicalBoundaryGhostFill::setBoundGhostValuesBelowByHalfReference(
    const bool bound_ghost_values_below_by_half_reference)
{
    d_bound_ghost_values_below_by_half_reference = bound_ghost_values_below_by_half_reference;
    return;
} // setBoundGhostValuesBelowByHalfReference

void
PhysicalBoundaryGhostFill::setState(const std::set<int>& patch_data_indices,
                                    const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                    const bool homogeneous_bc)
{
    setPatchDataIndices(patch_data_indices);
    setPhysicalBcCoefs(bc_coefs);
    setHomogeneousBc(homogeneous_bc);
    return;
} // setState

void
PhysicalBoundaryGhostFill::setPhysicalBoundaryConditions(Patch<NDIM>& patch,
                                                         const double fill_time,
                                                         const IntVector<NDIM>& ghost_width_to_fill)
{
    if (ghost_width_to_fill == IntVector<NDIM>(0))
    {
        return;
    }
    if (d_scheme.usesCoefficients())
    {
        checkPatchData("setPhysicalBoundaryConditions", patch);
        fillUsingCoefficients(patch, fill_time, ghost_width_to_fill, /*transpose*/ false);
    }
    else
    {
        fillWithoutCoefficients(patch, ghost_width_to_fill);
    }
    return;
} // setPhysicalBoundaryConditions

IntVector<NDIM>
PhysicalBoundaryGhostFill::getRefineOpStencilWidth() const
{
    const PatchDescriptor<NDIM>& patch_descriptor = *VariableDatabase<NDIM>::getDatabase()->getPatchDescriptor();
    int smallest_ghost_width = INT_MAX;
    int largest_ghost_width = 0;
    for (const int patch_data_idx : d_patch_data_indices)
    {
        const IntVector<NDIM>& ghost_width = patch_descriptor.getPatchDataFactory(patch_data_idx)->getGhostCellWidth();
        smallest_ghost_width = std::min(smallest_ghost_width, ghost_width.min());
        largest_ghost_width = std::max(largest_ghost_width, ghost_width.max());
    }
    return IntVector<NDIM>(d_scheme.widths(smallest_ghost_width, largest_ghost_width).refine_op_stencil_width);
} // getRefineOpStencilWidth

void
PhysicalBoundaryGhostFill::preprocessRefine(Patch<NDIM>& /*fine*/,
                                            const Patch<NDIM>& /*coarse*/,
                                            const Box<NDIM>& /*fine_box*/,
                                            const IntVector<NDIM>& /*ratio*/)
{
    // intentionally blank
    return;
} // preprocessRefine

void
PhysicalBoundaryGhostFill::postprocessRefine(Patch<NDIM>& /*fine*/,
                                             const Patch<NDIM>& /*coarse*/,
                                             const Box<NDIM>& /*fine_box*/,
                                             const IntVector<NDIM>& /*ratio*/)
{
    // intentionally blank
    return;
} // postprocessRefine

void
PhysicalBoundaryGhostFill::accumulateFromPhysicalBoundaryData(Patch<NDIM>& patch,
                                                              const double fill_time,
                                                              const IntVector<NDIM>& ghost_width_to_fill)
{
    if (ghost_width_to_fill == IntVector<NDIM>(0))
    {
        return;
    }
    if (!d_scheme.usesCoefficients() || !d_scheme.hasTranspose())
    {
        TBOX_ERROR(d_object_name << "::accumulateFromPhysicalBoundaryData():\n"
                                 << "  accumulating from physical boundaries is not supported for " << d_scheme.name()
                                 << " interpolation\n");
    }
    checkPatchData("accumulateFromPhysicalBoundaryData", patch);
    // The kernels transpose the fill with boundary data that do not depend on the patch data.
    check_boundary_data_do_not_depend_on_patch_data(
        d_bc_coefs, patch, fill_time, d_object_name + "::accumulateFromPhysicalBoundaryData()");
    fillUsingCoefficients(patch, fill_time, ghost_width_to_fill, /*transpose*/ true);
    return;
} // accumulateFromPhysicalBoundaryData

void
PhysicalBoundaryGhostFill::setDataAtDirichletBoundaries(Patch<NDIM>& patch, const double fill_time)
{
    if (!d_scheme.usesCoefficients() || d_centering == CoefficientDataCentering::CELL)
    {
        return;
    }
    checkPatchData("setDataAtDirichletBoundaries", patch);
    const Box<NDIM>& patch_box = patch.getBox();
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    const Array<BoundaryBox<NDIM>>& physical_codim1_boxes =
        PhysicalBoundaryUtilities::getPhysicalBoundaryCodim1Boxes(patch);
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    for (const int patch_data_idx : d_patch_data_indices)
    {
        Pointer<SideData<NDIM, double>> side_data = patch.getPatchData(patch_data_idx);
        if (!side_data)
        {
            continue;
        }
        Pointer<Variable<NDIM>> var;
        var_db->mapIndexToVariable(patch_data_idx, var);
        for (int n = 0; n < physical_codim1_boxes.size(); ++n)
        {
            const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
            const unsigned int location_index = bdry_box.getLocationIndex();
            const unsigned int bdry_normal_axis = location_index / 2;
            const Box<NDIM> bc_fill_box =
                pgeom->getBoundaryFillBox(bdry_box, patch_box, side_data->getGhostCellWidth());
            const BoundaryBox<NDIM> trimmed_bdry_box(
                bdry_box.getBox() * bc_fill_box, bdry_box.getBoundaryType(), location_index);
            const Box<NDIM> bc_coef_box = PhysicalBoundaryUtilities::makeSideBoundaryCodim1Box(trimmed_bdry_box);
            Pointer<ArrayData<NDIM, double>> acoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
            Pointer<ArrayData<NDIM, double>> bcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
            Pointer<ArrayData<NDIM, double>> gcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
            for (int d = 0; d < side_data->getDepth(); ++d)
            {
                set_bc_coefs(d_bc_coefs[NDIM * d + bdry_normal_axis],
                             patch_data_idx,
                             d_homogeneous_bc,
                             var,
                             patch,
                             trimmed_bdry_box,
                             fill_time,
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
    }
    return;
} // setDataAtDirichletBoundaries

/////////////////////////////// PRIVATE //////////////////////////////////////

void
PhysicalBoundaryGhostFill::checkPatchData(const char* const function_name, const Patch<NDIM>& patch) const
{
    // Ensure the target patch data has the centering of the component and that the proper number of boundary condition
    // objects have been provided.
    const bool cell_allowed = d_centering != CoefficientDataCentering::SIDE;
    const bool side_allowed = d_centering != CoefficientDataCentering::CELL;
    for (const auto& patch_data_idx : d_patch_data_indices)
    {
        Pointer<PatchData<NDIM>> patch_data = patch.getPatchData(patch_data_idx);
        Pointer<CellData<NDIM, double>> cell_data;
        Pointer<SideData<NDIM, double>> side_data;
        if (cell_allowed)
        {
            cell_data = patch_data;
        }
        if (side_allowed)
        {
            side_data = patch_data;
        }
        if (!cell_data && !side_data)
        {
            TBOX_ERROR(d_object_name << "::" << function_name << "():\n"
                                     << "  patch data index " << patch_data_idx << " does not correspond to a "
                                     << (cell_allowed && side_allowed ? "cell-centered or side-centered" :
                                         cell_allowed                 ? "cell-centered" :
                                                                        "side-centered")
                                     << " double precision variable.\n");
        }
        const int n_coefs_per_depth = cell_data ? 1 : NDIM;
        const int depth = cell_data ? cell_data->getDepth() : side_data->getDepth();
        if (n_coefs_per_depth * depth != static_cast<int>(d_bc_coefs.size()))
        {
            TBOX_ERROR(d_object_name << "::" << function_name << "():\n"
                                     << "  data depth for patch data index " << patch_data_idx << " is " << depth
                                     << "\n"
                                     << "  but " << d_bc_coefs.size()
                                     << " boundary condition coefficient objects were provided to the class "
                                        "constructor.\n");
        }
    }
    return;
} // checkPatchData

void
PhysicalBoundaryGhostFill::fillUsingCoefficients(Patch<NDIM>& patch,
                                                 const double fill_time,
                                                 const IntVector<NDIM>& ghost_width_to_fill,
                                                 const bool transpose)
{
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
        // The Dirichlet boundary values that the bound uses as reference values, for each patch data index of
        // cell-centered data.
        std::map<int, std::vector<DirichletFaceValues>> dirichlet_face_values;
        for (const auto& patch_data_idx : d_patch_data_indices)
        {
            const bool bound_ghost_values =
                d_bound_ghost_values_below_by_half_reference && is_cell_data(patch, patch_data_idx);
            fillCodim1Normal(patch_data_idx,
                             physical_codim1_boxes,
                             fill_time,
                             ghost_width_to_fill,
                             patch,
                             transpose,
                             bound_ghost_values ? &dirichlet_face_values[patch_data_idx] : nullptr);
        }
        for (const auto& patch_data_idx : d_patch_data_indices)
        {
            fillCodim1Transverse(
                patch_data_idx, physical_codim1_boxes, fill_time, ghost_width_to_fill, patch, transpose);
        }
        for (const auto& patch_data_idx : d_patch_data_indices)
        {
            fillCodim2Or3(patch_data_idx, physical_codim2_boxes, 2, ghost_width_to_fill, patch, transpose);
        }
#if (NDIM > 2)
        for (const auto& patch_data_idx : d_patch_data_indices)
        {
            fillCodim2Or3(patch_data_idx, physical_codim3_boxes, 3, ghost_width_to_fill, patch, transpose);
        }
#endif
        // Bound the ghost values after all fills, because the fills of higher codimension use the values of the fills
        // of lower codimension.
        for (const auto& patch_data_idx_and_face_values : dirichlet_face_values)
        {
            const int patch_data_idx = patch_data_idx_and_face_values.first;
            Pointer<CellData<NDIM, double>> cell_data = patch.getPatchData(patch_data_idx);
            const IntVector<NDIM> gcw_to_fill =
                IntVector<NDIM>::min(cell_data->getGhostCellWidth(), ghost_width_to_fill);
            std::vector<PhysicalBoundaryFillBox> boundary_fill_boxes;
            const auto add_boundary_fill_boxes = [&](const Array<BoundaryBox<NDIM>>& boxes, const int codim)
            {
                for (int n = 0; n < boxes.size(); ++n)
                {
                    boundary_fill_boxes.push_back(make_boundary_fill_box(
                        patch.getPatchGeometry()->getBoundaryFillBox(boxes[n], patch.getBox(), gcw_to_fill),
                        boxes[n],
                        codim,
                        nullptr));
                }
            };
            add_boundary_fill_boxes(physical_codim2_boxes, 2);
#if (NDIM > 2)
            add_boundary_fill_boxes(physical_codim3_boxes, 3);
#endif
            boundGhostValuesBelowByHalfReference(
                patch_data_idx, patch_data_idx_and_face_values.second, boundary_fill_boxes, patch);
        }
    }
    else
    {
#if (NDIM > 2)
        for (const auto& patch_data_idx : d_patch_data_indices)
        {
            fillCodim2Or3(patch_data_idx, physical_codim3_boxes, 3, ghost_width_to_fill, patch, transpose);
        }
#endif
        for (const auto& patch_data_idx : d_patch_data_indices)
        {
            fillCodim2Or3(patch_data_idx, physical_codim2_boxes, 2, ghost_width_to_fill, patch, transpose);
        }
        for (const auto& patch_data_idx : d_patch_data_indices)
        {
            fillCodim1Transverse(
                patch_data_idx, physical_codim1_boxes, fill_time, ghost_width_to_fill, patch, transpose);
        }
        for (const auto& patch_data_idx : d_patch_data_indices)
        {
            fillCodim1Normal(patch_data_idx, physical_codim1_boxes, fill_time, ghost_width_to_fill, patch, transpose);
        }
    }
    return;
} // fillUsingCoefficients

void
PhysicalBoundaryGhostFill::fillWithoutCoefficients(Patch<NDIM>& patch, const IntVector<NDIM>& ghost_width_to_fill)
{
    // On a temporary patch of a refine schedule, SAMRAI sets only getRefineOpStencilWidth() cells beyond the patch,
    // which can be fewer than the scheme uses. The scheme then uses the order that the width supports.
    const int max_stencil_width = patch.inHierarchy() ? INT_MAX : getRefineOpStencilWidth().min();
    const PhysicalBoundaryStencilWidths widths = d_scheme.widths(max_stencil_width, max_stencil_width);

    Pointer<PatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    Pointer<CartesianPatchGeometry<NDIM>> cart_pgeom = pgeom;
    const double* const dx = cart_pgeom ? cart_pgeom->getDx() : nullptr;
    const Box<NDIM>& patch_box = patch.getBox();

    std::vector<PhysicalBoundaryFillBox> boundary_fill_boxes;

    // Compute the boundary fill boxes in order of increasing co-dimension; see the quadratic extrapolation.
    const Array<BoundaryBox<NDIM>>& physical_codim1_boxes =
        PhysicalBoundaryUtilities::getPhysicalBoundaryCodim1Boxes(patch);
    const int n_physical_codim1_boxes = physical_codim1_boxes.size();
    for (int n = 0; n < n_physical_codim1_boxes; ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
        const Box<NDIM> bdry_fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, ghost_width_to_fill);
        const unsigned int location_index = bdry_box.getLocationIndex();
        const unsigned int axis = location_index / 2;
        // The cells used must lie in the patch or in the ghost cells set before the scheme runs. On temporary patches,
        // SAMRAI sets them through the stencil width, except where the patch touches the opposite boundary. The check
        // runs in the fill, not at set-up, because SAMRAI's temporary coarse patches are private to the refine
        // schedule and exist only during the fill.
        if (widths.min_inward_layers > 0 && widths.check_only_patches_touching_opposite_boundary &&
            detail::touches_opposite_boundary(physical_codim1_boxes, location_index))
        {
            check_inward_layers_between_boundaries(
                d_object_name, "setPhysicalBoundaryConditions", patch_box, axis, widths.min_inward_layers);
        }
        boundary_fill_boxes.push_back(make_boundary_fill_box(bdry_fill_box, bdry_box, 1, dx));
    }
    const Array<BoundaryBox<NDIM>>& physical_codim2_boxes =
        PhysicalBoundaryUtilities::getPhysicalBoundaryCodim2Boxes(patch);
    const int n_physical_codim2_boxes = physical_codim2_boxes.size();
    for (int n = 0; n < n_physical_codim2_boxes; ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_codim2_boxes[n];
        const Box<NDIM> bdry_fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, ghost_width_to_fill);
        boundary_fill_boxes.push_back(make_boundary_fill_box(bdry_fill_box, bdry_box, 2, dx));
    }
#if (NDIM > 2)
    const Array<BoundaryBox<NDIM>>& physical_codim3_boxes =
        PhysicalBoundaryUtilities::getPhysicalBoundaryCodim3Boxes(patch);
    const int n_physical_codim3_boxes = physical_codim3_boxes.size();
    for (int n = 0; n < n_physical_codim3_boxes; ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_codim3_boxes[n];
        const Box<NDIM> bdry_fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, ghost_width_to_fill);
        boundary_fill_boxes.push_back(make_boundary_fill_box(bdry_fill_box, bdry_box, 3, dx));
    }
#endif
    for (PhysicalBoundaryFillBox& boundary_fill_box : boundary_fill_boxes)
    {
        boundary_fill_box.max_stencil_width = max_stencil_width;
    }

    // Set the boundary values.
    for (const int patch_data_idx : d_patch_data_indices)
    {
        fill_data_without_coefficients<CellData<NDIM, double>>(d_scheme, patch, patch_data_idx, boundary_fill_boxes);
        fill_data_without_coefficients<EdgeData<NDIM, double>>(d_scheme, patch, patch_data_idx, boundary_fill_boxes);
        fill_data_without_coefficients<FaceData<NDIM, double>>(d_scheme, patch, patch_data_idx, boundary_fill_boxes);
        fill_data_without_coefficients<NodeData<NDIM, double>>(d_scheme, patch, patch_data_idx, boundary_fill_boxes);
        fill_data_without_coefficients<SideData<NDIM, double>>(d_scheme, patch, patch_data_idx, boundary_fill_boxes);
        if (d_bound_ghost_values_below_by_half_reference && is_cell_data(patch, patch_data_idx))
        {
            // Bound the ghost values after all fills, because the fills of higher codimension use the values of the
            // fills of lower codimension.
            boundGhostValuesBelowByHalfReference(patch_data_idx, {}, boundary_fill_boxes, patch);
        }
    }
    return;
} // fillWithoutCoefficients

void
PhysicalBoundaryGhostFill::fillCodim1Normal(const int patch_data_idx,
                                            const Array<BoundaryBox<NDIM>>& physical_codim1_boxes,
                                            const double fill_time,
                                            const IntVector<NDIM>& ghost_width_to_fill,
                                            Patch<NDIM>& patch,
                                            const bool transpose,
                                            std::vector<DirichletFaceValues>* const dirichlet_face_values)
{
    const int n_physical_codim1_boxes = physical_codim1_boxes.size();
    if (n_physical_codim1_boxes == 0)
    {
        return;
    }

    const char* const function_name =
        transpose ? "accumulateFromPhysicalBoundaryData" : "setPhysicalBoundaryConditions";
    const Box<NDIM>& patch_box = patch.getBox();
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    const double* const dx = pgeom->getDx();
    Pointer<PatchData<NDIM>> patch_data = patch.getPatchData(patch_data_idx);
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
    var_db->mapIndexToVariable(patch_data_idx, var);
    const IntVector<NDIM> gcw_to_fill = IntVector<NDIM>::min(data_gcw_vec, ghost_width_to_fill);

    auto trim_bdry_box = [&](const BoundaryBox<NDIM>& bdry_box)
    {
        const Box<NDIM> bc_fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, gcw_to_fill);
        return BoundaryBox<NDIM>(
            bdry_box.getBox() * bc_fill_box, bdry_box.getBoundaryType(), bdry_box.getLocationIndex());
    };
    // Set the boundary condition coefficients of depth d on a boundary box.
    auto evaluate_bc_coefs = [&](const BoundaryBox<NDIM>& trimmed_bdry_box,
                                 const int d,
                                 Pointer<ArrayData<NDIM, double>>& acoef_data,
                                 Pointer<ArrayData<NDIM, double>>& bcoef_data,
                                 Pointer<ArrayData<NDIM, double>>& gcoef_data)
    {
        RobinBcCoefStrategy<NDIM>* bc_coef =
            is_side ? d_bc_coefs[NDIM * d + trimmed_bdry_box.getLocationIndex() / 2] : d_bc_coefs[d];
        set_bc_coefs(bc_coef,
                     patch_data_idx,
                     d_homogeneous_bc,
                     var,
                     patch,
                     trimmed_bdry_box,
                     fill_time,
                     acoef_data,
                     bcoef_data,
                     gcoef_data);
    };
    // Return whether the patch touches the boundary with location index opposite_location_index and the boundary
    // condition of depth d is Dirichlet on one of its faces.
    auto opposite_has_dirichlet_face = [&](const int opposite_location_index, const int d)
    {
        for (int n = 0; n < n_physical_codim1_boxes; ++n)
        {
            if (physical_codim1_boxes[n].getLocationIndex() == opposite_location_index)
            {
                const BoundaryBox<NDIM> trimmed_bdry_box = trim_bdry_box(physical_codim1_boxes[n]);
                const Box<NDIM> bc_coef_box = PhysicalBoundaryUtilities::makeSideBoundaryCodim1Box(trimmed_bdry_box);
                Pointer<ArrayData<NDIM, double>> acoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                Pointer<ArrayData<NDIM, double>> bcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                Pointer<ArrayData<NDIM, double>> gcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
                evaluate_bc_coefs(trimmed_bdry_box, d, acoef_data, bcoef_data, gcoef_data);
                const double* const b = bcoef_data->getPointer();
                const double* const b_end = b + bcoef_data->getBox().size();
                return std::find(b, b_end, 0.0) != b_end;
            }
        }
        return false;
    };

    // Set the boundary condition coefficients and then set the ghost cell values.
    for (int n = 0; n < n_physical_codim1_boxes; ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
        const unsigned int location_index = bdry_box.getLocationIndex();
        const unsigned int bdry_normal_axis = location_index / 2;
        const int opposite_location_index = location_index % 2 == 0 ? location_index + 1 : location_index - 1;
        const bool touches_opposite_bdry = detail::touches_opposite_boundary(physical_codim1_boxes, location_index);
        // The scheme sets the layers of the fill box, and the cells inward that it reads depend on their number.
        const int n_fill = gcw_to_fill(bdry_normal_axis);
        const PhysicalBoundaryStencilWidths widths = d_scheme.widths(n_fill, n_fill);
        const int filled_width = touches_opposite_bdry ? 0 : n_fill;
        if (!is_side && widths.min_inward_layers > 0)
        {
            // The cells that the scheme uses must lie in the patch or in the filled ghost cells. The check runs in the
            // fill, not at set-up, because SAMRAI's temporary coarse patches are private to the refine schedule and
            // exist only during the fill.
            check_inward_layers_available(d_object_name,
                                          function_name,
                                          d_scheme.name(),
                                          patch_box,
                                          bdry_normal_axis,
                                          widths.min_inward_layers,
                                          filled_width);
        }
        const Box<NDIM> bc_fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, gcw_to_fill);
        const BoundaryBox<NDIM> trimmed_bdry_box = trim_bdry_box(bdry_box);
        const Box<NDIM> bc_coef_box = PhysicalBoundaryUtilities::makeSideBoundaryCodim1Box(trimmed_bdry_box);
        Pointer<ArrayData<NDIM, double>> acoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
        Pointer<ArrayData<NDIM, double>> bcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
        Pointer<ArrayData<NDIM, double>> gcoef_data = new ArrayData<NDIM, double>(bc_coef_box, 1);
        const PhysicalBoundaryFillBox boundary_fill_box = make_boundary_fill_box(bc_fill_box, bdry_box, 1, dx);
        const BoundaryConditionCoefficients coefficients{ *acoef_data, *bcoef_data, *gcoef_data };
        for (int d = 0; d < patch_data_depth; ++d)
        {
            evaluate_bc_coefs(trimmed_bdry_box, d, acoef_data, bcoef_data, gcoef_data);
            if (!is_side)
            {
                if (dirichlet_face_values)
                {
                    DirichletFaceValues& face_values = dirichlet_face_values->emplace_back();
                    face_values.depth = d;
                    face_values.location_index = location_index;
                    face_values.fill_box = bc_fill_box;
                    face_values.face_box = bc_coef_box;
                    face_values.values.resize(bc_coef_box.size());
                    for (Box<NDIM>::Iterator b(bc_coef_box); b; b++)
                    {
                        const double a = (*acoef_data)(b(), 0);
                        const double g = (*gcoef_data)(b(), 0);
                        face_values.values[bc_coef_box.offset(b())] = ((*bcoef_data)(b(), 0) == 0.0 && a != 0.0) ?
                                                                          g / a :
                                                                          std::numeric_limits<double>::quiet_NaN();
                    }
                }
                if (transpose)
                {
                    d_scheme.completeTranspose(&coefficients, *cell_data, d, boundary_fill_box);
                }
                else
                {
                    d_scheme.complete(&coefficients, *cell_data, d, boundary_fill_box);
                }
                continue;
            }
            // The check can stop only if the patch and its filled ghost cells have fewer cells inward than the largest
            // number of layers that the scheme reads, at faces with b = 0 or elsewhere. It runs in the fill, not at
            // set-up, because SAMRAI's temporary coarse patches are private to the refine schedule and exist only
            // during the fill, and because it depends on the boundary coefficients, which are evaluated in the fill.
            const int normal_inward_layers_needed =
                std::max(widths.min_normal_inward_layers, widths.min_normal_dirichlet_inward_layers);
            if (normal_inward_layers_needed > 0 &&
                patch_box.numberCells(bdry_normal_axis) + filled_width - 1 < normal_inward_layers_needed)
            {
                // A boundary box whose faces all have b = 0 (Dirichlet) needs the Dirichlet layers, a box without such
                // faces the other layers, and a box with both kinds of faces the larger of the two.
                const double* const b = bcoef_data->getPointer();
                const double* const b_end = b + bcoef_data->getBox().size();
                const bool has_dirichlet = std::find(b, b_end, 0.0) != b_end;
                const bool has_robin = std::any_of(b, b_end, [](const double b_i) { return b_i != 0.0; });
                const int layers_needed = !has_robin    ? widths.min_normal_dirichlet_inward_layers :
                                          has_dirichlet ? normal_inward_layers_needed :
                                                          widths.min_normal_inward_layers;

                // The face on the opposite boundary is not an interior value if the opposite boundary has a
                // Dirichlet face, because the fill of that boundary sets it.
                const bool opposite_face_is_set = opposite_has_dirichlet_face(opposite_location_index, d);
                check_inward_layers_available(d_object_name,
                                              function_name,
                                              d_scheme.name(),
                                              patch_box,
                                              bdry_normal_axis,
                                              layers_needed,
                                              filled_width,
                                              opposite_face_is_set);
            }
            if (transpose)
            {
                d_scheme.completeTranspose(&coefficients, *side_data, d, bdry_normal_axis, boundary_fill_box);
            }
            else
            {
                d_scheme.complete(&coefficients, *side_data, d, bdry_normal_axis, boundary_fill_box);
            }
        }
    }
    return;
} // fillCodim1Normal

void
PhysicalBoundaryGhostFill::fillCodim1Transverse(const int patch_data_idx,
                                                const Array<BoundaryBox<NDIM>>& physical_codim1_boxes,
                                                const double fill_time,
                                                const IntVector<NDIM>& ghost_width_to_fill,
                                                Patch<NDIM>& patch,
                                                const bool transpose)
{
    const int n_physical_codim1_boxes = physical_codim1_boxes.size();
    if (n_physical_codim1_boxes == 0)
    {
        return;
    }

    Pointer<SideData<NDIM, double>> patch_data = patch.getPatchData(patch_data_idx);
    if (!patch_data)
    {
        return;
    }

    const char* const function_name =
        transpose ? "accumulateFromPhysicalBoundaryData" : "setPhysicalBoundaryConditions";
    const Box<NDIM>& patch_box = patch.getBox();
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    const double* const dx = pgeom->getDx();
    const int patch_data_depth = patch_data->getDepth();
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<Variable<NDIM>> var;
    var_db->mapIndexToVariable(patch_data_idx, var);
    const IntVector<NDIM> gcw_to_fill = IntVector<NDIM>::min(patch_data->getGhostCellWidth(), ghost_width_to_fill);

    // Set the boundary condition coefficients and then set the ghost cell
    // values.
    for (int n = 0; n < n_physical_codim1_boxes; ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_codim1_boxes[n];
        const unsigned int location_index = bdry_box.getLocationIndex();
        const unsigned int bdry_normal_axis = location_index / 2;
        // The scheme sets the layers of the fill box, and the cells inward that it reads depend on their number.
        const PhysicalBoundaryStencilWidths widths =
            d_scheme.widths(gcw_to_fill(bdry_normal_axis), gcw_to_fill(bdry_normal_axis));
        if (widths.min_inward_layers > 0)
        {
            // The check runs in the fill, not at set-up, because SAMRAI's temporary coarse patches are private to the
            // refine schedule and exist only during the fill.
            check_inward_layers_available(d_object_name,
                                          function_name,
                                          d_scheme.name(),
                                          patch_box,
                                          bdry_normal_axis,
                                          widths.min_inward_layers,
                                          detail::touches_opposite_boundary(physical_codim1_boxes, location_index) ?
                                              0 :
                                              gcw_to_fill(bdry_normal_axis));
        }
        const Box<NDIM> bc_fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, gcw_to_fill);
        const BoundaryBox<NDIM> trimmed_bdry_box(
            bdry_box.getBox() * bc_fill_box, bdry_box.getBoundaryType(), location_index);
        const PhysicalBoundaryFillBox boundary_fill_box = make_boundary_fill_box(bc_fill_box, bdry_box, 1, dx);
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            if (axis != bdry_normal_axis)
            {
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
                        set_bc_coefs(d_bc_coefs[NDIM * d + axis],
                                     patch_data_idx,
                                     d_homogeneous_bc,
                                     var,
                                     patch,
                                     trimmed_bdry_box,
                                     fill_time,
                                     acoef_data,
                                     bcoef_data,
                                     gcoef_data);
                    }

                    // Set the boundary values.
                    if (transpose)
                    {
                        d_scheme.completeTranspose(&coefficients, *patch_data, d, axis, boundary_fill_box);
                    }
                    else
                    {
                        d_scheme.complete(&coefficients, *patch_data, d, axis, boundary_fill_box);
                    }
                }
            }
        }
    }
    return;
} // fillCodim1Transverse

void
PhysicalBoundaryGhostFill::fillCodim2Or3(const int patch_data_idx,
                                         const Array<BoundaryBox<NDIM>>& physical_boxes,
                                         const int codim,
                                         const IntVector<NDIM>& ghost_width_to_fill,
                                         Patch<NDIM>& patch,
                                         const bool transpose)
{
    const int n_physical_boxes = physical_boxes.size();
    if (n_physical_boxes == 0)
    {
        return;
    }

    const Box<NDIM>& patch_box = patch.getBox();
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    Pointer<PatchData<NDIM>> patch_data = patch.getPatchData(patch_data_idx);
    Pointer<CellData<NDIM, double>> cell_data = patch_data;
    Pointer<SideData<NDIM, double>> side_data = patch_data;
    if (!cell_data && !side_data)
    {
        return;
    }
    const IntVector<NDIM>& data_gcw_vec = side_data ? side_data->getGhostCellWidth() : cell_data->getGhostCellWidth();
    const int patch_data_depth = side_data ? side_data->getDepth() : cell_data->getDepth();
    const IntVector<NDIM> gcw_to_fill = IntVector<NDIM>::min(data_gcw_vec, ghost_width_to_fill);

    for (int n = 0; n < n_physical_boxes; ++n)
    {
        const BoundaryBox<NDIM>& bdry_box = physical_boxes[n];
        const Box<NDIM> bc_fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, gcw_to_fill);
        const PhysicalBoundaryFillBox boundary_fill_box =
            make_boundary_fill_box(bc_fill_box, bdry_box, codim, pgeom->getDx());
        for (int d = 0; d < patch_data_depth; ++d)
        {
            if (side_data)
            {
                if (transpose)
                {
                    d_scheme.composeTranspose(*side_data, d, boundary_fill_box);
                }
                else
                {
                    d_scheme.compose(*side_data, d, boundary_fill_box);
                }
            }
            else
            {
                if (transpose)
                {
                    d_scheme.composeTranspose(*cell_data, d, boundary_fill_box);
                }
                else
                {
                    d_scheme.compose(*cell_data, d, boundary_fill_box);
                }
            }
        }
    }
    return;
} // fillCodim2Or3

void
PhysicalBoundaryGhostFill::boundGhostValuesBelowByHalfReference(
    const int patch_data_idx,
    const std::vector<DirichletFaceValues>& dirichlet_face_values,
    const std::vector<PhysicalBoundaryFillBox>& boundary_fill_boxes,
    Patch<NDIM>& patch) const
{
    const Box<NDIM>& patch_box = patch.getBox();
    Pointer<CellData<NDIM, double>> patch_data = patch.getPatchData(patch_data_idx);
    const Box<NDIM>& ghost_box = patch_data->getGhostBox();

    // Ghost cells outside a codimension one boundary box with coefficients: the reference value is g/a on a Dirichlet
    // face and otherwise the value of the cell at the index that clamp_to_patch_box_along_normal_axes() returns.
    for (const DirichletFaceValues& face_values : dirichlet_face_values)
    {
        const unsigned int axis = face_values.location_index / 2;
        for (CellIterator<NDIM> b(face_values.fill_box * ghost_box); b; b++)
        {
            const CellIndex<NDIM>& i = b();
            hier::Index<NDIM> i_face = i;
            i_face(axis) = face_values.face_box.lower(axis);
            double reference = std::numeric_limits<double>::quiet_NaN();
            if (face_values.face_box.contains(i_face))
            {
                reference = face_values.values[face_values.face_box.offset(i_face)];
            }
            if (std::isnan(reference))
            {
                const CellIndex<NDIM> i_ref(
                    detail::clamp_to_patch_box_along_normal_axes(i, patch_box, face_values.location_index, 1));
                reference = (*patch_data)(i_ref, face_values.depth);
            }
            double& value = (*patch_data)(i, face_values.depth);
            value = std::max(value, 0.5 * reference);
        }
    }

    // Ghost cells outside the other boundary boxes: the reference value is the value of the cell at the index
    // that clamp_to_patch_box_along_normal_axes() returns.
    for (const PhysicalBoundaryFillBox& boundary_fill_box : boundary_fill_boxes)
    {
        for (int depth = 0; depth < patch_data->getDepth(); ++depth)
        {
            for (CellIterator<NDIM> b(boundary_fill_box.box * ghost_box); b; b++)
            {
                const CellIndex<NDIM>& i = b();
                const CellIndex<NDIM> i_ref(detail::clamp_to_patch_box_along_normal_axes(
                    i, patch_box, boundary_fill_box.location_index, boundary_fill_box.codim));
                double& value = (*patch_data)(i, depth);
                value = std::max(value, 0.5 * (*patch_data)(i_ref, depth));
            }
        }
    }
    return;
} // boundGhostValuesBelowByHalfReference

std::unique_ptr<PhysicalBoundaryGhostFill>
make_robin_ghost_fill(std::string object_name, const std::string& type, const CoefficientDataCentering centering)
{
    return std::make_unique<PhysicalBoundaryGhostFill>(
        std::move(object_name), make_robin_physical_boundary_scheme(type), centering);
}

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
