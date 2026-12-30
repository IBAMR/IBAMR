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

#include <ibamr/PETScKrylovStaggeredStokesSolver.h>

#include <tbox/Database.h>
#include <tbox/Pointer.h>

#include <HierarchyDataOpsManager.h>
#include <HierarchyDataOpsReal.h>
#include <PatchHierarchy.h>
#include <SAMRAIVectorReal.h>
#include <Variable.h>

#include <vector>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Return true if the velocity of the vector is zero and its pressure is constant, on the levels of the vector.
bool
is_constant_pressure_with_zero_velocity(SAMRAIVectorReal<NDIM, double>& vec)
{
    if (vec.getNumberOfComponents() < 2)
    {
        return false;
    }
    Pointer<PatchHierarchy<NDIM>> hierarchy = vec.getPatchHierarchy();
    const int coarsest_ln = vec.getCoarsestLevelNumber();
    const int finest_ln = vec.getFinestLevelNumber();
    HierarchyDataOpsManager<NDIM>* hier_ops_manager = HierarchyDataOpsManager<NDIM>::getManager();
    Pointer<HierarchyDataOpsReal<NDIM, double>> u_ops =
        hier_ops_manager->getOperationsDouble(vec.getComponentVariable(0), hierarchy, true);
    Pointer<HierarchyDataOpsReal<NDIM, double>> p_ops =
        hier_ops_manager->getOperationsDouble(vec.getComponentVariable(1), hierarchy, true);
    u_ops->resetLevels(coarsest_ln, finest_ln);
    p_ops->resetLevels(coarsest_ln, finest_ln);
    const int p_idx = vec.getComponentDescriptorIndex(1);
    return u_ops->maxNorm(vec.getComponentDescriptorIndex(0)) == 0.0 &&
           p_ops->min(p_idx, /*interior_only*/ true) == p_ops->max(p_idx, /*interior_only*/ true);
}
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

PETScKrylovStaggeredStokesSolver::PETScKrylovStaggeredStokesSolver(const std::string& object_name,
                                                                   Pointer<Database> input_db,
                                                                   const std::string& default_options_prefix)
    : PETScKrylovLinearSolver(object_name, input_db, default_options_prefix)
{
    // intentionally blank
    return;
} // PETScKrylovStaggeredStokesSolver()

/////////////////////////////// PROTECTED ////////////////////////////////////

bool
PETScKrylovStaggeredStokesSolver::nullSpaceIsLeftNullSpace() const
{
    if (!d_has_pressure_nullspace || d_has_velocity_nullspace)
    {
        return false;
    }

    // The check communicates, so repeat it only for different vector objects.
    const bool contains_constant_vec = getNullSpaceContainsConstantVector();
    const std::vector<Pointer<SAMRAIVectorReal<NDIM, double>>>& null_space_basis_vecs = getNullSpaceBasisVectors();
    if (contains_constant_vec != d_checked_contains_constant_vec ||
        null_space_basis_vecs != d_checked_null_space_basis_vecs)
    {
        d_null_space_is_left_null_space = !contains_constant_vec && !null_space_basis_vecs.empty();
        for (const auto& vec : null_space_basis_vecs)
        {
            if (!d_null_space_is_left_null_space)
            {
                break;
            }
            d_null_space_is_left_null_space = is_constant_pressure_with_zero_velocity(*vec);
        }
        d_checked_contains_constant_vec = contains_constant_vec;
        d_checked_null_space_basis_vecs = null_space_basis_vecs;
    }
    return d_null_space_is_left_null_space;
} // nullSpaceIsLeftNullSpace

/////////////////////////////// PRIVATE //////////////////////////////////////

//////////////////////////////////////////////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
