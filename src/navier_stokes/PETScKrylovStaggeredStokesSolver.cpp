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
#include <ibamr/private/stokes_null_space_vectors.h>

#include <ibtk/ibtk_utilities.h>

#include <tbox/Database.h>
#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <BoxArray.h>
#include <HierarchyDataOpsManager.h>
#include <HierarchyDataOpsReal.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <SAMRAIVectorReal.h>
#include <Variable.h>

#include <algorithm>
#include <string>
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

// Return true if the level covers the entire domain. All processes have every box of a level, so the comparison of
// the numbers of cells requires no communication.
bool
level_covers_entire_domain(Pointer<PatchHierarchy<NDIM>> hierarchy, const int ln)
{
    Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
    const BoxArray<NDIM>& level_boxes = level->getBoxes();
    const BoxArray<NDIM>& domain_boxes = level->getPhysicalDomain();
    long n_level_cells = 0;
    long n_domain_cells = 0;
    for (int k = 0; k < level_boxes.size(); ++k)
    {
        n_level_cells += level_boxes[k].size();
    }
    for (int k = 0; k < domain_boxes.size(); ++k)
    {
        n_domain_cells += domain_boxes[k].size();
    }
    return n_level_cells == n_domain_cells;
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

PETScKrylovStaggeredStokesSolver::~PETScKrylovStaggeredStokesSolver()
{
    if (d_is_initialized)
    {
        deallocateSolverState();
    }
    deallocateNullSpace();
    return;
} // ~PETScKrylovStaggeredStokesSolver

void
PETScKrylovStaggeredStokesSolver::initializeSolverState(const SAMRAIVectorReal<NDIM, double>& x,
                                                        const SAMRAIVectorReal<NDIM, double>& b)
{
    // Update the null space first, so that the base class wraps only current vectors.
    initializeNullSpace(x);
    PETScKrylovLinearSolver::initializeSolverState(x, b);
    return;
} // initializeSolverState

void
PETScKrylovStaggeredStokesSolver::deallocateSolverState()
{
    PETScKrylovLinearSolver::deallocateSolverState();
    if (d_nul_vecs.empty())
    {
        return;
    }

    // Release the vectors if a level they were built for is replaced or removed. This compares pointers only.
    Pointer<PatchHierarchy<NDIM>> hierarchy = d_nul_vecs.front()->getPatchHierarchy();
    for (int k = 0; k < static_cast<int>(d_nul_vecs_levels.size()); ++k)
    {
        const int ln = d_nul_vecs_coarsest_ln + k;
        if (ln > hierarchy->getFinestLevelNumber() ||
            hierarchy->getPatchLevel(ln).getPointer() != d_nul_vecs_levels[k].getPointer())
        {
            deallocateNullSpace();
            break;
        }
    }
    return;
} // deallocateSolverState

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

void
PETScKrylovStaggeredStokesSolver::initializeNullSpace(const SAMRAIVectorReal<NDIM, double>& x)
{
    // A null space set by a caller takes precedence over the flags.
    const bool has_own_null_space =
        !d_nul_vecs.empty() && !getNullSpaceContainsConstantVector() && getNullSpaceBasisVectors() == d_nul_vecs;
    if (!has_own_null_space && (getNullSpaceContainsConstantVector() || !getNullSpaceBasisVectors().empty()))
    {
        deallocateNullSpace();
        return;
    }
    if (!d_has_velocity_nullspace && !d_has_pressure_nullspace)
    {
        deallocateNullSpace();
        return;
    }

    // Declare no null space unless the coarsest level of x covers the domain, as StaggeredStokesPETScLevelSolver does.
    Pointer<PatchHierarchy<NDIM>> hierarchy = x.getPatchHierarchy();
    const int coarsest_ln = x.getCoarsestLevelNumber();
    const int finest_ln = x.getFinestLevelNumber();
    if (!level_covers_entire_domain(hierarchy, coarsest_ln))
    {
        deallocateNullSpace();
        return;
    }

    // Rebuild only if the flags, the level range, or a level changed; a regrid replaces levels even if their layout
    // does not.
    bool rebuild = d_nul_vecs.empty() || d_nul_vecs_have_velocity != d_has_velocity_nullspace ||
                   d_nul_vecs_have_pressure != d_has_pressure_nullspace || d_nul_vecs_coarsest_ln != coarsest_ln ||
                   d_nul_vecs_finest_ln != finest_ln;
    for (int ln = coarsest_ln; !rebuild && ln <= finest_ln; ++ln)
    {
        rebuild = d_nul_vecs_levels[ln - coarsest_ln].getPointer() != hierarchy->getPatchLevel(ln).getPointer();
    }
    if (rebuild)
    {
        if (finest_ln > coarsest_ln)
        {
            for (int comp = 0; comp < std::min(x.getNumberOfComponents(), 2); ++comp)
            {
                const bool comp_has_null_space = comp == 0 ? d_has_velocity_nullspace : d_has_pressure_nullspace;
                if (comp_has_null_space && x.getControlVolumeIndex(comp) < 0)
                {
                    TBOX_ERROR(d_object_name << "::initializeSolverState():\n"
                                             << "  component " << comp << " of vector " << x.getName()
                                             << " has no control volumes on levels " << coarsest_ln << " to "
                                             << finest_ln << "\n"
                                             << "  give component " << comp
                                             << " of the vector control volumes, or declare no null space for it\n");
                }
            }
        }
        deallocateNullSpace();
        d_nul_vecs = detail::construct_stokes_null_space_vectors(
            x, d_object_name + "::nul_vec_", /*time*/ 0.0, d_has_velocity_nullspace, d_has_pressure_nullspace);
        d_nul_vecs_have_velocity = d_has_velocity_nullspace;
        d_nul_vecs_have_pressure = d_has_pressure_nullspace;
        d_nul_vecs_coarsest_ln = coarsest_ln;
        d_nul_vecs_finest_ln = finest_ln;
        d_nul_vecs_levels.clear();
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            d_nul_vecs_levels.push_back(hierarchy->getPatchLevel(ln));
        }
    }

    // After a reuse, the null space is already set.
    if (rebuild || getNullSpaceContainsConstantVector() || getNullSpaceBasisVectors() != d_nul_vecs)
    {
        setNullSpace(false, d_nul_vecs);
    }
    return;
} // initializeNullSpace

void
PETScKrylovStaggeredStokesSolver::deallocateNullSpace()
{
    if (d_nul_vecs.empty())
    {
        return;
    }
    if (!getNullSpaceContainsConstantVector() && getNullSpaceBasisVectors() == d_nul_vecs)
    {
        setNullSpace(false);
    }
    for (const auto& nul_vec : d_nul_vecs)
    {
        deallocate_vector_data(*nul_vec);
        free_vector_components(*nul_vec);
    }
    d_nul_vecs.clear();
    d_nul_vecs_levels.clear();
    return;
} // deallocateNullSpace

//////////////////////////////////////////////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
