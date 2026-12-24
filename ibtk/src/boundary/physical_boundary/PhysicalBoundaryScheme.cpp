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

#include <ibtk/private/PhysicalBoundaryScheme.h>
#include <ibtk/private/PhysicalBoundarySchemeBoxwise.h>
#include <ibtk/private/PhysicalBoundarySchemeExtrapolation.h>
#include <ibtk/private/PhysicalBoundarySchemeRobinLinearCell.h>
#include <ibtk/private/PhysicalBoundarySchemeRobinLinearSide.h>
#include <ibtk/private/PhysicalBoundarySchemeRobinQuadraticCell.h>
#include <ibtk/private/PhysicalBoundarySchemeRobinQuadraticSide.h>
#include <ibtk/private/physical_boundary_geometry.h>

#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <Patch.h>
#include <PatchData.h>
#include <PatchDataFactory.h>
#include <PatchDescriptor.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <climits>
#include <limits>
#include <memory>
#include <ostream>
#include <set>
#include <string>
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
// Return the scheme that applies to the patch data of patch_data_idx on the patch, or nullptr if there is none, as for
// unallocated data. A scheme that uses coefficients requires that one applies.
const PhysicalBoundaryScheme*
get_scheme(const Patch<NDIM>& patch,
           const int patch_data_idx,
           const std::vector<std::unique_ptr<const PhysicalBoundaryScheme>>& schemes)
{
    Pointer<PatchData<NDIM>> patch_data = patch.getPatchData(patch_data_idx);
    for (const auto& scheme : schemes)
    {
        if (patch_data && scheme->appliesTo(*patch_data))
        {
            return scheme.get();
        }
    }
    for (const auto& scheme : schemes)
    {
        if (scheme->usesCoefficients())
        {
            TBOX_ERROR("IBTK::detail::get_scheme():\n"
                       << "  patch data index " << patch_data_idx
                       << " does not correspond to a double precision variable of the centering that the Robin "
                          "boundary scheme fills.\n");
        }
    }
    return nullptr;
} // get_scheme

// Return the boundary conditions and settings of a fill of patch_data_indices on the patch. The object refers to
// bc_coefs.
PhysicalBoundaryConditions
make_physical_boundary_conditions(const Patch<NDIM>& patch,
                                  const std::set<int>& patch_data_indices,
                                  const std::vector<std::unique_ptr<const PhysicalBoundaryScheme>>& schemes,
                                  const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                  const bool homogeneous_bc,
                                  const double fill_time,
                                  const int max_temporary_patch_stencil_width)
{
    // On a temporary patch of a refine schedule, SAMRAI sets only the refine operator stencil width of cells beyond the
    // patch, which can be fewer than a scheme uses. The scheme then uses the order that the width supports.
    const int max_stencil_width = patch.inHierarchy() ?
                                      INT_MAX :
                                      get_physical_boundary_refine_op_stencil_width(
                                          patch_data_indices, schemes, max_temporary_patch_stencil_width)
                                          .min();
    return { bc_coefs, homogeneous_bc, fill_time, max_stencil_width };
} // make_physical_boundary_conditions

// Set the ghost values of each patch data index with the scheme that applies to its data, or with transpose, accumulate
// them into the interior values.
void
apply_schemes(Patch<NDIM>& patch,
              const std::set<int>& patch_data_indices,
              const std::vector<std::unique_ptr<const PhysicalBoundaryScheme>>& schemes,
              const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
              const bool homogeneous_bc,
              const double fill_time,
              const IntVector<NDIM>& ghost_width_to_fill,
              const bool transpose,
              const int max_temporary_patch_stencil_width)
{
    if (ghost_width_to_fill == IntVector<NDIM>(0))
    {
        return;
    }
    const PhysicalBoundaryConditions conditions = make_physical_boundary_conditions(
        patch, patch_data_indices, schemes, bc_coefs, homogeneous_bc, fill_time, max_temporary_patch_stencil_width);
    for (const int patch_data_idx : patch_data_indices)
    {
        const PhysicalBoundaryScheme* const scheme = get_scheme(patch, patch_data_idx, schemes);
        if (!scheme)
        {
            continue;
        }
        if (transpose)
        {
            scheme->setGhostValuesTranspose(patch, patch_data_idx, conditions, ghost_width_to_fill);
        }
        else
        {
            scheme->setGhostValues(patch, patch_data_idx, conditions, ghost_width_to_fill);
        }
    }
    return;
} // apply_schemes
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

std::unique_ptr<const PhysicalBoundaryScheme>
make_robin_scheme(const std::string& type, const bool side_centered)
{
    if (type == "LINEAR")
    {
        if (side_centered)
        {
            return std::make_unique<PhysicalBoundarySchemeRobinLinearSide>();
        }
        return std::make_unique<PhysicalBoundarySchemeRobinLinearCell>();
    }
    if (type == "QUADRATIC")
    {
        if (side_centered)
        {
            return std::make_unique<PhysicalBoundarySchemeRobinQuadraticSide>();
        }
        return std::make_unique<PhysicalBoundarySchemeRobinQuadraticCell>();
    }
    TBOX_ERROR("IBTK::detail::make_robin_scheme():\n"
               << "  unknown Robin interpolation type: " << type << "\n"
               << "  valid selections are: LINEAR or QUADRATIC\n");
    return nullptr;
} // make_robin_scheme

std::vector<std::unique_ptr<const PhysicalBoundaryScheme>>
make_extrapolation_schemes(const std::string& type)
{
    const int order = get_extrapolation_stencil_width(type);
    std::vector<std::unique_ptr<const PhysicalBoundaryScheme>> schemes;
    schemes.push_back(std::make_unique<PhysicalBoundarySchemeExtrapolationCell>(order));
    schemes.push_back(std::make_unique<PhysicalBoundarySchemeExtrapolationNode>(order));
    schemes.push_back(std::make_unique<PhysicalBoundarySchemeExtrapolationSide>(order));
    schemes.push_back(std::make_unique<PhysicalBoundarySchemeExtrapolationEdge>(order));
    schemes.push_back(std::make_unique<PhysicalBoundarySchemeExtrapolationFace>(order));
    return schemes;
} // make_extrapolation_schemes

IntVector<NDIM>
get_physical_boundary_refine_op_stencil_width(const std::set<int>& patch_data_indices,
                                              const std::vector<std::unique_ptr<const PhysicalBoundaryScheme>>& schemes,
                                              const int max_stencil_width)
{
    const PatchDescriptor<NDIM>& patch_descriptor = *VariableDatabase<NDIM>::getDatabase()->getPatchDescriptor();
    int smallest_ghost_width = INT_MAX;
    int largest_ghost_width = 0;
    for (const int patch_data_idx : patch_data_indices)
    {
        const IntVector<NDIM>& ghost_width = patch_descriptor.getPatchDataFactory(patch_data_idx)->getGhostCellWidth();
        smallest_ghost_width = std::min(smallest_ghost_width, ghost_width.min());
        largest_ghost_width = std::max(largest_ghost_width, ghost_width.max());
    }
    int stencil_width = 0;
    for (const auto& scheme : schemes)
    {
        stencil_width =
            std::max(stencil_width, scheme->getRefineOpStencilWidth(smallest_ghost_width, largest_ghost_width));
    }
    return IntVector<NDIM>(std::min(stencil_width, max_stencil_width));
} // get_physical_boundary_refine_op_stencil_width

void
set_physical_boundary_ghost_values(Patch<NDIM>& patch,
                                   const std::set<int>& patch_data_indices,
                                   const std::vector<std::unique_ptr<const PhysicalBoundaryScheme>>& schemes,
                                   const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                   const bool homogeneous_bc,
                                   const double fill_time,
                                   const IntVector<NDIM>& ghost_width_to_fill,
                                   const int max_stencil_width)
{
    apply_schemes(patch,
                  patch_data_indices,
                  schemes,
                  bc_coefs,
                  homogeneous_bc,
                  fill_time,
                  ghost_width_to_fill,
                  /*transpose*/ false,
                  max_stencil_width);
    return;
} // set_physical_boundary_ghost_values

void
accumulate_physical_boundary_ghost_values(Patch<NDIM>& patch,
                                          const std::set<int>& patch_data_indices,
                                          const std::vector<std::unique_ptr<const PhysicalBoundaryScheme>>& schemes,
                                          const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                          const bool homogeneous_bc,
                                          const double fill_time,
                                          const IntVector<NDIM>& ghost_width_to_fill)
{
    apply_schemes(patch,
                  patch_data_indices,
                  schemes,
                  bc_coefs,
                  homogeneous_bc,
                  fill_time,
                  ghost_width_to_fill,
                  /*transpose*/ true,
                  std::numeric_limits<int>::max());
    return;
} // accumulate_physical_boundary_ghost_values

void
set_side_data_at_dirichlet_boundaries(Patch<NDIM>& patch,
                                      const int data_idx,
                                      const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                      const bool homogeneous_bc,
                                      const double fill_time)
{
    // The faces set here do not depend on a stencil width.
    const PhysicalBoundaryConditions conditions{ bc_coefs, homogeneous_bc, fill_time, INT_MAX };
    set_side_data_at_dirichlet_boundaries(patch, data_idx, conditions);
    return;
} // set_side_data_at_dirichlet_boundaries

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
