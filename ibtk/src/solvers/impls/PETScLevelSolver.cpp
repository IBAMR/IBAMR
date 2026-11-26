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

#include <ibtk/IBTK_CHKERRQ.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/PETScLevelSolver.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/Database.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>
#include <tbox/Timer.h>
#include <tbox/TimerManager.h>
#include <tbox/Utilities.h>

#include <petscis.h>
#include <petscistypes.h>
#include <petsclog.h>
#include <petscmat.h>
#include <petscpc.h>
#include <petscpctypes.h>
#include <petscsys.h>
#include <petscvec.h>
#include <petscversion.h>

#include <CoarseFineBoundary.h>
#include <IntVector.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <SAMRAIVectorReal.h>

#include <algorithm>
#include <limits>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Timers.
static Timer* t_solve_system;
static Timer* t_initialize_solver_state;
static Timer* t_deallocate_solver_state;

void
generate_petsc_is_from_std_is(std::vector<std::set<int>>& overlap_std,
                              std::vector<std::set<int>>& nonoverlap_std,
                              std::vector<IS>& overlap_petsc,
                              std::vector<IS>& nonoverlap_petsc)
{
    // Destroy old IS'es and generate new ones.
    int ierr;
    for (auto& is : overlap_petsc)
    {
        ierr = ISDestroy(&is);
        IBTK_CHKERRQ(ierr);
    }
    overlap_petsc.clear();
    for (auto& is : nonoverlap_petsc)
    {
        ierr = ISDestroy(&is);
        IBTK_CHKERRQ(ierr);
    }
    nonoverlap_petsc.clear();

    const int n_overlap_subdomains = static_cast<int>(overlap_std.size());
    overlap_petsc.resize(n_overlap_subdomains);
    for (int k = 0; k < n_overlap_subdomains; ++k)
    {
        PetscInt* overlap_dof_arr;
        const int n_overlap_dofs = static_cast<int>(overlap_std[k].size());
        ierr = PetscMalloc1(n_overlap_dofs, &overlap_dof_arr);
        IBTK_CHKERRQ(ierr);
        std::copy(overlap_std[k].begin(), overlap_std[k].end(), overlap_dof_arr);
        ierr = ISCreateGeneral(PETSC_COMM_SELF, n_overlap_dofs, overlap_dof_arr, PETSC_OWN_POINTER, &overlap_petsc[k]);
        IBTK_CHKERRQ(ierr);
    }

    const int n_nonoverlap_subdomains = static_cast<int>(nonoverlap_std.size());
    nonoverlap_petsc.resize(n_nonoverlap_subdomains);
    for (int k = 0; k < n_nonoverlap_subdomains; ++k)
    {
        PetscInt* nonoverlap_dof_arr;
        const int n_nonoverlap_dofs = static_cast<int>(nonoverlap_std[k].size());
        ierr = PetscMalloc1(n_nonoverlap_dofs, &nonoverlap_dof_arr);
        IBTK_CHKERRQ(ierr);
        std::copy(nonoverlap_std[k].begin(), nonoverlap_std[k].end(), nonoverlap_dof_arr);
        ierr = ISCreateGeneral(
            PETSC_COMM_SELF, n_nonoverlap_dofs, nonoverlap_dof_arr, PETSC_OWN_POINTER, &nonoverlap_petsc[k]);
        IBTK_CHKERRQ(ierr);
    }

    return;
} // generate_petsc_is_from_std_is

// Return true if the local indices of an index set equal the given indices, in order.
template <class Indices>
bool
has_indices(IS is, const Indices& indices)
{
    PetscInt size;
    int ierr = ISGetLocalSize(is, &size);
    IBTK_CHKERRQ(ierr);
    if (static_cast<std::size_t>(size) != indices.size())
    {
        return false;
    }
    const PetscInt* is_indices;
    ierr = ISGetIndices(is, &is_indices);
    IBTK_CHKERRQ(ierr);
    const bool equal = std::equal(indices.begin(), indices.end(), is_indices);
    ierr = ISRestoreIndices(is, &is_indices);
    IBTK_CHKERRQ(ierr);
    return equal;
} // has_indices

// Return true if two lists of index sets have the same local indices.
bool
have_same_indices(const std::vector<IS>& a, const std::vector<IS>& b)
{
    if (a.size() != b.size())
    {
        return false;
    }
    for (std::size_t k = 0; k < a.size(); ++k)
    {
        PetscInt a_size, b_size;
        int ierr = ISGetLocalSize(a[k], &a_size);
        IBTK_CHKERRQ(ierr);
        ierr = ISGetLocalSize(b[k], &b_size);
        IBTK_CHKERRQ(ierr);
        if (a_size != b_size)
        {
            return false;
        }
        const PetscInt *a_indices, *b_indices;
        ierr = ISGetIndices(a[k], &a_indices);
        IBTK_CHKERRQ(ierr);
        ierr = ISGetIndices(b[k], &b_indices);
        IBTK_CHKERRQ(ierr);
        const bool equal = std::equal(a_indices, a_indices + a_size, b_indices);
        ierr = ISRestoreIndices(a[k], &a_indices);
        IBTK_CHKERRQ(ierr);
        ierr = ISRestoreIndices(b[k], &b_indices);
        IBTK_CHKERRQ(ierr);
        if (!equal)
        {
            return false;
        }
    }
    return true;
} // have_same_indices

// Destroy the index sets of a list and clear it.
void
destroy_index_sets(std::vector<IS>& index_sets)
{
    for (IS& is : index_sets)
    {
        const int ierr = ISDestroy(&is);
        IBTK_CHKERRQ(ierr);
    }
    index_sets.clear();
} // destroy_index_sets
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

PETScLevelSolver::PETScLevelSolver()
{
    // Set up default options.
    d_max_iterations = 10000;
    d_abs_residual_tol = 1.0e-50;
    d_rel_residual_tol = 1.0e-5;
    d_initial_guess_nonzero = false;
    d_enable_logging = false;
    d_box_size = 2;
    d_overlap_size = 1;

    // Setup Timers.
    IBTK_DO_ONCE(t_solve_system = TimerManager::getManager()->getTimer("IBTK::PETScLevelSolver::solveSystem()");
                 t_initialize_solver_state =
                     TimerManager::getManager()->getTimer("IBTK::PETScLevelSolver::initializeSolverState()");
                 t_deallocate_solver_state =
                     TimerManager::getManager()->getTimer("IBTK::PETScLevelSolver::deallocateSolverState()"););
    return;
} // PETScLevelSolver

PETScLevelSolver::~PETScLevelSolver()
{
    if (d_is_initialized)
    {
        TBOX_ERROR(d_object_name << "::~PETScLevelSolver()\n"
                                 << "  subclass must call deallocateSolverState in subclass destructor" << std::endl);
    }
    return;
} // ~PETScLevelSolver

void
PETScLevelSolver::setKSPType(const std::string& ksp_type)
{
    d_ksp_type = ksp_type;
    return;
} // setKSPType

void
PETScLevelSolver::setKSPNormType(const KSPNormType ksp_norm_type)
{
    d_ksp_norm_type = ksp_norm_type;
    return;
} // setKSPNormType

void
PETScLevelSolver::setOptionsPrefix(const std::string& options_prefix)
{
    d_options_prefix = options_prefix;
    return;
} // setOptionsPrefix

const KSP&
PETScLevelSolver::getPETScKSP() const
{
    return d_petsc_ksp;
} // getPETScKSP

void
PETScLevelSolver::getASMSubdomains(std::vector<IS>** nonoverlapping_subdomains,
                                   std::vector<IS>** overlapping_subdomains)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(d_is_initialized);
#endif
    *nonoverlapping_subdomains = &d_nonoverlap_is;
    *overlapping_subdomains = &d_overlap_is;
    return;
} // getASMSubdomains

void
PETScLevelSolver::setNullSpace(bool contains_constant_vec,
                               const std::vector<Pointer<SAMRAIVectorReal<NDIM, double>>>& nullspace_basis_vecs)
{
    LinearSolver::setNullSpace(contains_constant_vec, nullspace_basis_vecs);
    if (d_is_initialized) setupNullSpace();
    return;
} // setNullSpace

bool
PETScLevelSolver::solveSystem(SAMRAIVectorReal<NDIM, double>& x, SAMRAIVectorReal<NDIM, double>& b)
{
    IBTK_TIMER_START(t_solve_system);

    int ierr;

    if (d_enable_logging) plog << d_object_name << "::solveSystem():" << std::endl;

    // Initialize the solver, when necessary.
    const bool deallocate_after_solve = !d_is_initialized;
    if (deallocate_after_solve) initializeSolverState(x, b);

    // Configure solver.
    ierr = KSPSetTolerances(d_petsc_ksp, d_rel_residual_tol, d_abs_residual_tol, PETSC_DEFAULT, d_max_iterations);
    IBTK_CHKERRQ(ierr);
    resetKSPNormType();
    ierr = KSPSetInitialGuessNonzero(d_petsc_ksp, d_initial_guess_nonzero ? PETSC_TRUE : PETSC_FALSE);
    IBTK_CHKERRQ(ierr);

    // Solve the system.
    setupKSPVecs(d_petsc_x, d_petsc_b, x, b);
    ierr = KSPSolve(d_petsc_ksp, d_petsc_b, d_petsc_x);
    IBTK_CHKERRQ(ierr);
    copyFromPETScVec(d_petsc_x, x);

    // Get iterations count and residual norm.
    ierr = KSPGetIterationNumber(d_petsc_ksp, &d_current_iterations);
    IBTK_CHKERRQ(ierr);
    ierr = KSPGetResidualNorm(d_petsc_ksp, &d_current_residual_norm);
    IBTK_CHKERRQ(ierr);

    // Log solver info.
    KSPConvergedReason reason;
    ierr = KSPGetConvergedReason(d_petsc_ksp, &reason);
    IBTK_CHKERRQ(ierr);
    const bool converged = reason > 0;
    if (d_enable_logging)
    {
        plog << d_object_name << "::solveSystem(): solver " << (converged ? "converged" : "diverged") << "\n"
             << "iterations = " << d_current_iterations << "\n"
             << "residual norm = " << d_current_residual_norm << std::endl;
    }

    // Deallocate the solver, when necessary.
    if (deallocate_after_solve) deallocateSolverState();

    IBTK_TIMER_STOP(t_solve_system);
    return converged;
} // solveSystem

void
PETScLevelSolver::initializeSolverState(const SAMRAIVectorReal<NDIM, double>& x,
                                        const SAMRAIVectorReal<NDIM, double>& b)
{
    IBTK_TIMER_START(t_initialize_solver_state);

// Rudimentary error checking.
#if !defined(NDEBUG)
    if (x.getNumberOfComponents() != b.getNumberOfComponents())
    {
        TBOX_ERROR(d_object_name << "::initializeSolverState()\n"
                                 << "  vectors must have the same number of components" << std::endl);
    }

    const Pointer<PatchHierarchy<NDIM>>& patch_hierarchy = x.getPatchHierarchy();
    if (patch_hierarchy != b.getPatchHierarchy())
    {
        TBOX_ERROR(d_object_name << "::initializeSolverState()\n"
                                 << "  vectors must have the same hierarchy" << std::endl);
    }

    const int coarsest_ln = x.getCoarsestLevelNumber();
    if (coarsest_ln < 0)
    {
        TBOX_ERROR(d_object_name << "::initializeSolverState()\n"
                                 << "  coarsest level number must not be negative" << std::endl);
    }
    if (coarsest_ln != b.getCoarsestLevelNumber())
    {
        TBOX_ERROR(d_object_name << "::initializeSolverState()\n"
                                 << "  vectors must have same coarsest level number" << std::endl);
    }

    const int finest_ln = x.getFinestLevelNumber();
    if (finest_ln < coarsest_ln)
    {
        TBOX_ERROR(d_object_name << "::initializeSolverState()\n"
                                 << "  finest level number must be >= coarsest level number" << std::endl);
    }
    if (finest_ln != b.getFinestLevelNumber())
    {
        TBOX_ERROR(d_object_name << "::initializeSolverState()\n"
                                 << "  vectors must have same finest level number" << std::endl);
    }

    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!patch_hierarchy->getPatchLevel(ln))
        {
            TBOX_ERROR(d_object_name << "::initializeSolverState()\n"
                                     << "  hierarchy level " << ln << " does not exist" << std::endl);
        }
    }

    if (coarsest_ln != finest_ln)
    {
        TBOX_ERROR(d_object_name << "::initializeSolverState()\n"
                                 << "  coarsest_ln != finest_ln in PETScLevelSolver" << std::endl);
    }
#endif
    // Reuse the data computed from the layout if the solver is already initialized and its level, level 0, and the
    // inputs of those data are unchanged. Otherwise, deallocate the solver state if it is initialized.
    bool reuse_layout = false;
    LayoutInputs layout_inputs;
    const bool layout_is_reusable = getLayoutInputs(x, b, layout_inputs);
    if (d_is_initialized)
    {
        const int ln = x.getCoarsestLevelNumber();
        const bool level_changed = d_level_identity.changed(*x.getPatchHierarchy(), ln, ln);
        const bool level_0_changed = d_level_0_identity.changed(*x.getPatchHierarchy(), 0, 0);
        const bool levels_changed = level_changed || level_0_changed;
        reuse_layout = layout_is_reusable && !levels_changed && layout_inputs == d_layout_inputs &&
                       d_nullspace_contains_constant_vec == d_layout_nullspace_contains_constant_vec &&
                       d_nullspace_basis_vecs.size() == d_layout_n_nullspace_basis_vecs;
        if (!reuse_layout)
        {
            deallocateSolverState();
        }
    }
    if (!reuse_layout && layout_is_reusable)
    {
        d_level_identity.changed(*x.getPatchHierarchy(), x.getCoarsestLevelNumber(), x.getCoarsestLevelNumber());
        d_level_0_identity.changed(*x.getPatchHierarchy(), 0, 0);
        d_layout_inputs = layout_inputs;
    }

    // Get the hierarchy information.
    d_hierarchy = x.getPatchHierarchy();
    d_level_num = x.getCoarsestLevelNumber();
    TBOX_ASSERT(d_level_num == x.getFinestLevelNumber());
    d_level = d_hierarchy->getPatchLevel(d_level_num);
    if (d_level_num > 0 && !reuse_layout)
    {
        d_cf_boundary =
            d_coarse_fine_boundary_cache.getCoarseFineBoundary(*d_hierarchy, d_level_num, IntVector<NDIM>(1));
    }

    // Setup data cache.
    d_cached_eulerian_data.setPatchHierarchy(d_hierarchy);
    d_cached_eulerian_data.resetLevels(d_level_num, d_level_num);

    // Perform specialized operations to initialize solver state();
    if (reuse_layout)
    {
        // As in deallocateSolverState(), the deallocation hook runs before the PETSc objects are destroyed.
        d_reusing_layout = true;
        d_reusing_layout_called = false;
        deallocateSolverStateSpecialized();
        checkReusingLayoutCalled("deallocateSolverStateSpecialized()");
        deallocateCoefficientState();
        zeroLayoutVectors();
        d_reusing_layout_called = false;
        initializeSolverStateSpecialized(x, b);
        checkReusingLayoutCalled("initializeSolverStateSpecialized()");
        d_reusing_layout = false;
    }
    else
    {
        initializeSolverStateSpecialized(x, b);
    }
    d_layout_nullspace_contains_constant_vec = d_nullspace_contains_constant_vec;
    d_layout_n_nullspace_basis_vecs = d_nullspace_basis_vecs.size();

    // Setup PETSc objects.
    int ierr;
    ierr = KSPCreate(PETSC_COMM_WORLD, &d_petsc_ksp);
    IBTK_CHKERRQ(ierr);
    ierr = KSPSetOperators(d_petsc_ksp, d_petsc_mat, d_petsc_pc);
    IBTK_CHKERRQ(ierr);
    ierr = KSPSetReusePreconditioner(d_petsc_ksp, PETSC_TRUE);
    IBTK_CHKERRQ(ierr);
    ierr = KSPSetType(d_petsc_ksp, d_ksp_type.c_str());
    IBTK_CHKERRQ(ierr);
    PetscBool initial_guess_nonzero = d_initial_guess_nonzero ? PETSC_TRUE : PETSC_FALSE;
    ierr = KSPSetInitialGuessNonzero(d_petsc_ksp, initial_guess_nonzero);
    IBTK_CHKERRQ(ierr);
    ierr = KSPSetTolerances(d_petsc_ksp, d_rel_residual_tol, d_abs_residual_tol, PETSC_DEFAULT, d_max_iterations);
    IBTK_CHKERRQ(ierr);

    // Setup KSP PC.
    PC ksp_pc;
    ierr = KSPGetPC(d_petsc_ksp, &ksp_pc);
    IBTK_CHKERRQ(ierr);
    PCType pc_type = d_pc_type.c_str();
    if (d_pc_type.empty())
    {
        // PETSc provides no ILU for matrices distributed over several processes.
        PetscMPIInt num_procs = 1;
        MPI_Comm_size(PetscObjectComm(reinterpret_cast<PetscObject>(d_petsc_mat)), &num_procs);
        pc_type = num_procs > 1 ? PCBJACOBI : PCILU;
    }
    ierr = PCSetType(ksp_pc, pc_type);
    IBTK_CHKERRQ(ierr);
    if (d_options_prefix != "")
    {
        ierr = KSPSetOptionsPrefix(d_petsc_ksp, d_options_prefix.c_str());
        IBTK_CHKERRQ(ierr);
    }
    ierr = KSPSetFromOptions(d_petsc_ksp);
    IBTK_CHKERRQ(ierr);

    // Reset class data structure to correspond to command-line options.
    ierr = KSPGetTolerances(d_petsc_ksp, &d_rel_residual_tol, &d_abs_residual_tol, nullptr, &d_max_iterations);
    IBTK_CHKERRQ(ierr);
    ierr = PCGetType(ksp_pc, &pc_type);
    IBTK_CHKERRQ(ierr);
    if (reuse_layout && d_pc_type != pc_type)
    {
        // The reused data belong to the previous preconditioner type. Deallocate them and initialize in full.
        IBTK_TIMER_STOP(t_initialize_solver_state);
        deallocateSolverState();
        initializeSolverState(x, b);
        return;
    }
    d_pc_type = pc_type;
    if (reuse_layout && !subdomainsAreUnchanged())
    {
        // The subclass generates other subdomains or fields than those of the reused index sets.
        IBTK_TIMER_STOP(t_initialize_solver_state);
        deallocateSolverState();
        initializeSolverState(x, b);
        return;
    }

    // Set the nullspace.
    if (d_nullspace_contains_constant_vec || !d_nullspace_basis_vecs.empty()) setupNullSpace();

    // Setup the preconditioner.
    if (!reuse_layout)
    {
        generatePreconditionerLayout();
    }
    if (d_pc_type == PCASM)
    {
        int num_subdomains = static_cast<int>(d_overlap_is.size());
        if (num_subdomains == 0)
        {
            IS is;
            ierr = ISCreateGeneral(PETSC_COMM_SELF, 0, nullptr, PETSC_OWN_POINTER, &is);
            IBTK_CHKERRQ(ierr);
            ierr = PCASMSetLocalSubdomains(ksp_pc, 1, &is, &is);
            IBTK_CHKERRQ(ierr);
            ierr = ISDestroy(&is);
            IBTK_CHKERRQ(ierr);
        }
        else
        {
            ierr = PCASMSetLocalSubdomains(ksp_pc, num_subdomains, d_overlap_is.data(), d_nonoverlap_is.data());
            IBTK_CHKERRQ(ierr);
        }
    }

    if (d_pc_type == PCFIELDSPLIT)
    {
        for (std::size_t k = 0; k < d_field_is.size(); ++k)
        {
            ierr = PCFieldSplitSetIS(ksp_pc, d_field_name[k].c_str(), d_field_is[k]);
            IBTK_CHKERRQ(ierr);
        }
    }

    if (d_pc_type == PCSHELL)
    {
        // Get the local submatrices.
        ierr = MatCreateSubMatrices(d_petsc_mat,
                                    d_n_local_subdomains,
                                    d_overlap_is.data(),
                                    d_overlap_is.data(),
                                    MAT_INITIAL_MATRIX,
                                    &d_sub_mat);
        IBTK_CHKERRQ(ierr);

        if (d_shell_pc_type == "multiplicative")
        {
            PetscInt n_lo, n_hi;
            ierr = VecGetOwnershipRange(d_petsc_x, &n_lo, &n_hi);
            IBTK_CHKERRQ(ierr);
            IS local_idx;
            ierr = ISCreateStride(PETSC_COMM_WORLD, n_hi - n_lo, n_lo, 1, &local_idx);
            IBTK_CHKERRQ(ierr);
            std::vector<IS> local_idxs(d_n_local_subdomains, local_idx);
            ierr = MatCreateSubMatrices(d_petsc_mat,
                                        d_n_local_subdomains,
                                        get_data_or_null(d_overlap_is),
                                        get_data_or_null(local_idxs),
                                        MAT_INITIAL_MATRIX,
                                        &d_sub_bc_mat);
            IBTK_CHKERRQ(ierr);
            for (int i = 0; i < d_n_local_subdomains; ++i)
            {
                ierr = MatScale(d_sub_bc_mat[i], -1.0);
                IBTK_CHKERRQ(ierr);
            }
            ierr = ISDestroy(&local_idx);
            IBTK_CHKERRQ(ierr);
        }

        // Set up subdomain KSPs
        d_sub_ksp.resize(d_n_local_subdomains);
        for (int i = 0; i < d_n_local_subdomains; ++i)
        {
            KSP& sub_ksp = d_sub_ksp[i];
            Mat& sub_mat = d_sub_mat[i];
            ierr = KSPCreate(PETSC_COMM_SELF, &sub_ksp);
            IBTK_CHKERRQ(ierr);
            std::string sub_prefix = d_options_prefix + "_sub";
            ierr = KSPSetOptionsPrefix(sub_ksp, sub_prefix.c_str());
            IBTK_CHKERRQ(ierr);
            ierr = KSPSetOperators(sub_ksp, sub_mat, sub_mat);
            IBTK_CHKERRQ(ierr);

            // Set default configuraiton.
            ierr = KSPSetReusePreconditioner(sub_ksp, PETSC_TRUE);
            IBTK_CHKERRQ(ierr);
            ierr = KSPSetType(sub_ksp, KSPPREONLY);
            IBTK_CHKERRQ(ierr);
            PC sub_pc;
            ierr = KSPGetPC(sub_ksp, &sub_pc);
            IBTK_CHKERRQ(ierr);
            ierr = PCSetType(sub_pc, PCLU);
            IBTK_CHKERRQ(ierr);
            ierr = PCFactorReorderForNonzeroDiagonal(sub_pc, std::numeric_limits<double>::epsilon());
            IBTK_CHKERRQ(ierr);

            // Set from options.
            ierr = KSPSetFromOptions(sub_ksp);
            IBTK_CHKERRQ(ierr);

            // Always use a zero initial guess.
            ierr = KSPSetInitialGuessNonzero(sub_ksp, PETSC_FALSE);
            IBTK_CHKERRQ(ierr);
        }
        ierr = PCSetType(ksp_pc, PCSHELL);
        IBTK_CHKERRQ(ierr);
        ierr = PCShellSetContext(ksp_pc, static_cast<void*>(this));
        IBTK_CHKERRQ(ierr);
        if (d_shell_pc_type == "additive")
        {
            ierr = PCShellSetApply(ksp_pc, PETScLevelSolver::PCApply_Additive);
            IBTK_CHKERRQ(ierr);
            std::string pc_name = d_options_prefix + "PC_Additive";
            ierr = PCShellSetName(ksp_pc, pc_name.c_str());
            IBTK_CHKERRQ(ierr);
        }
        else if (d_shell_pc_type == "multiplicative")
        {
            ierr = PCShellSetApply(ksp_pc, PETScLevelSolver::PCApply_Multiplicative);
            IBTK_CHKERRQ(ierr);
            std::string pc_name = d_options_prefix + "PC_Multiplicative";
            ierr = PCShellSetName(ksp_pc, pc_name.c_str());
            IBTK_CHKERRQ(ierr);
        }
        else
        {
            TBOX_ERROR(d_object_name << " " << d_options_prefix << " PETScLevelSolver::initializeSolverState()\n"
                                     << "Unknown PCSHELL specified. Supported PCSHELL types are additive and "
                                        "multiplicative."
                                     << std::endl);
        }
    }

    // Indicate that the solver is initialized.
    d_is_initialized = true;

    IBTK_TIMER_STOP(t_initialize_solver_state);
    return;
} // initializeSolverState

void
PETScLevelSolver::deallocateSolverState()
{
    if (!d_is_initialized) return;

    IBTK_TIMER_START(t_deallocate_solver_state);

    // Perform specialized operations to deallocate solver state.
    deallocateSolverStateSpecialized();

    // Deallocate PETSc objects.
    deallocateCoefficientState();
    int ierr;
    ierr = VecDestroy(&d_petsc_x);
    IBTK_CHKERRQ(ierr);
    ierr = VecDestroy(&d_petsc_b);
    IBTK_CHKERRQ(ierr);

    // Deallocate PETSc objects for shell preconditioner.
    if (d_pc_type == PCSHELL)
    {
        for (int i = 0; i < d_n_subdomains_max; ++i)
        {
            ierr = ISDestroy(&d_local_overlap_is[i]);
            IBTK_CHKERRQ(ierr);
            ierr = ISDestroy(&d_local_nonoverlap_is[i]);
            IBTK_CHKERRQ(ierr);
            ierr = VecScatterDestroy(&d_prolongation[i]);
            IBTK_CHKERRQ(ierr);
            ierr = VecScatterDestroy(&d_restriction[i]);
            IBTK_CHKERRQ(ierr);
            ierr = VecDestroy(&d_sub_x[i]);
            IBTK_CHKERRQ(ierr);
            ierr = VecDestroy(&d_sub_y[i]);
            IBTK_CHKERRQ(ierr);
        }
        ierr = VecDestroy(&d_local_x);
        IBTK_CHKERRQ(ierr);
        d_local_x = nullptr;
        ierr = VecDestroy(&d_local_y);
        IBTK_CHKERRQ(ierr);
        d_local_y = nullptr;
        d_n_local_subdomains = 0;
        d_n_subdomains_max = 0;

        d_local_overlap_is.clear();
        d_local_nonoverlap_is.clear();
        d_restriction.clear();
        d_prolongation.clear();
        d_sub_x.clear();
        d_sub_y.clear();
    }

    // Destroy the subdomain index sets, which the next initialization generates again.
    for (IS& is : d_nonoverlap_is)
    {
        ierr = ISDestroy(&is);
        IBTK_CHKERRQ(ierr);
    }
    for (IS& is : d_overlap_is)
    {
        ierr = ISDestroy(&is);
        IBTK_CHKERRQ(ierr);
    }
    d_nonoverlap_is.clear();
    d_overlap_is.clear();

    // Clear the record of the layout data.
    d_level_identity = IBTK::detail::HierarchyLevelsIdentity();
    d_level_0_identity = IBTK::detail::HierarchyLevelsIdentity();
    d_layout_inputs = LayoutInputs();

    d_petsc_ksp = nullptr;
    d_petsc_mat = nullptr;
    d_petsc_x = nullptr;
    d_petsc_b = nullptr;

    // Indicate that the solver is NOT initialized.
    d_is_initialized = false;

    IBTK_TIMER_STOP(t_deallocate_solver_state);
    return;
} // deallocateSolverState

/////////////////////////////// PROTECTED ////////////////////////////////////

void
PETScLevelSolver::init(Pointer<Database> input_db, const std::string& default_options_prefix)
{
    d_options_prefix = default_options_prefix;
    if (input_db)
    {
        if (input_db->keyExists("options_prefix")) d_options_prefix = input_db->getString("options_prefix");
        if (input_db->keyExists("enable_logging")) d_enable_logging = input_db->getBool("enable_logging");
        if (input_db->keyExists("max_iterations")) d_max_iterations = input_db->getInteger("max_iterations");
        if (input_db->keyExists("abs_residual_tol")) d_abs_residual_tol = input_db->getDouble("abs_residual_tol");
        if (input_db->keyExists("rel_residual_tol")) d_rel_residual_tol = input_db->getDouble("rel_residual_tol");
        if (input_db->keyExists("ksp_type")) d_ksp_type = input_db->getString("ksp_type");
        if (input_db->keyExists("pc_type")) d_pc_type = input_db->getString("pc_type");
        if (input_db->keyExists("shell_pc_type")) d_shell_pc_type = input_db->getString("shell_pc_type");
        if (input_db->keyExists("initial_guess_nonzero"))
            d_initial_guess_nonzero = input_db->getBool("initial_guess_nonzero");
        if (input_db->keyExists("subdomain_box_size"))
            input_db->getIntegerArray("subdomain_box_size", d_box_size, NDIM);
        if (input_db->keyExists("subdomain_overlap_size"))
            input_db->getIntegerArray("subdomain_overlap_size", d_overlap_size, NDIM);
    }
    return;
} // init

void
PETScLevelSolver::generateASMSubdomains(std::vector<std::set<int>>& /*overlap_is*/,
                                        std::vector<std::set<int>>& /*nonoverlap_is*/)
{
    TBOX_ERROR("PETScLevelSolver::generateASMSubdomains(): Subclasses need to generate ASM subdomains. \n");

    return;
} // generateASMSubdomains

void
PETScLevelSolver::generateFieldSplitSubdomains(std::vector<std::string>& /*field_names*/,
                                               std::vector<std::set<int>>& /*field_is*/)
{
    TBOX_ERROR(
        "PETScLevelSolver::generateFieldSplitSubdomains(): Subclasses need to generate FieldSplit subdomains. \n");

    return;
} // generateFieldSplitSubdomains

void
PETScLevelSolver::getLayoutKeySpecialized(std::vector<int>& /*key*/) const
{
    return;
} // getLayoutKeySpecialized

bool
PETScLevelSolver::reusingLayout()
{
    d_reusing_layout_called = true;
    return d_reusing_layout;
} // reusingLayout

void
PETScLevelSolver::setupNullSpace()
{
    int ierr;
    std::vector<Vec> petsc_nullspace_basis_vecs(d_nullspace_basis_vecs.size());
    for (unsigned k = 0; k < d_nullspace_basis_vecs.size(); ++k)
    {
        Vec& petsc_nullspace_vec = petsc_nullspace_basis_vecs[k];
        ierr = MatCreateVecs(d_petsc_mat, nullptr, &petsc_nullspace_vec);
        IBTK_CHKERRQ(ierr);
        copyToPETScVec(petsc_nullspace_vec, *d_nullspace_basis_vecs[k]);
        double norm;
        ierr = VecNorm(petsc_nullspace_vec, NORM_2, &norm);
        IBTK_CHKERRQ(ierr);
        ierr = VecScale(petsc_nullspace_vec, 1.0 / norm);
        IBTK_CHKERRQ(ierr);
    }
    ierr = MatNullSpaceCreate(PETSC_COMM_WORLD,
                              d_nullspace_contains_constant_vec ? PETSC_TRUE : PETSC_FALSE,
                              static_cast<int>(petsc_nullspace_basis_vecs.size()),
                              get_data_or_null(petsc_nullspace_basis_vecs),
                              &d_petsc_nullsp);
    IBTK_CHKERRQ(ierr);
    ierr = MatSetNullSpace(d_petsc_mat, d_petsc_nullsp);
    IBTK_CHKERRQ(ierr);
    for (unsigned k = 0; k < d_nullspace_basis_vecs.size(); ++k)
    {
        ierr = VecDestroy(&petsc_nullspace_basis_vecs[k]);
        IBTK_CHKERRQ(ierr);
    }
    return;
} // setupNullSpace

/////////////////////////////// PRIVATE //////////////////////////////////////

void
PETScLevelSolver::generatePreconditionerLayout()
{
    int ierr;
    if (d_pc_type == PCASM)
    {
        // Generate user-defined subdomains.
        std::vector<std::set<int>> overlap_is, nonoverlap_is;
        generateASMSubdomains(overlap_is, nonoverlap_is);

        // Generate PETSc IS in cases where they have not been generated directly.
        if (!d_overlap_is.size())
        {
            generate_petsc_is_from_std_is(overlap_is, nonoverlap_is, d_overlap_is, d_nonoverlap_is);
        }
    }

    if (d_pc_type == PCFIELDSPLIT)
    {
        std::vector<std::set<int>> field_is;
        std::vector<std::string> field_name;
        generateFieldSplitSubdomains(field_name, field_is);
        d_field_name = field_name;
        const int n_fields = static_cast<int>(field_is.size());

        // Destroy old IS'es and generate new ones.
        for (auto& is : d_field_is)
        {
            ierr = ISDestroy(&is);
            IBTK_CHKERRQ(ierr);
        }
        d_field_is.clear();

        d_field_is.resize(n_fields);
        for (int k = 0; k < n_fields; ++k)
        {
            PetscInt* field_dof_arr;
            const int n_field_dofs = static_cast<int>(field_is[k].size());
            ierr = PetscMalloc1(n_field_dofs, &field_dof_arr);
            IBTK_CHKERRQ(ierr);
            std::copy(field_is[k].begin(), field_is[k].end(), field_dof_arr);
            ierr = ISCreateGeneral(PETSC_COMM_WORLD, n_field_dofs, field_dof_arr, PETSC_OWN_POINTER, &d_field_is[k]);
            IBTK_CHKERRQ(ierr);
        }
    }

    if (d_pc_type == PCSHELL)
    {
        Mat diagonal_mat_block;
        ierr = MatGetDiagonalBlock(d_petsc_mat, &diagonal_mat_block);
        IBTK_CHKERRQ(ierr);
        ierr = MatCreateVecs(diagonal_mat_block, &d_local_x, &d_local_y);
        IBTK_CHKERRQ(ierr);

        // Generate user-defined subdomains.
        std::vector<std::set<int>> overlap_is, nonoverlap_is;
        generateASMSubdomains(overlap_is, nonoverlap_is);

        // Generate PETSc IS in cases where they have not been generated directly.
        if (!d_overlap_is.size())
        {
            generate_petsc_is_from_std_is(overlap_is, nonoverlap_is, d_overlap_is, d_nonoverlap_is);
        }
        d_n_local_subdomains = static_cast<int>(d_overlap_is.size());
        d_n_subdomains_max = IBTK_MPI::maxReduction(d_n_local_subdomains);

        // Setup data for communicating values between local and global representations.
        d_local_overlap_is.resize(d_n_subdomains_max);
        d_local_nonoverlap_is.resize(d_n_subdomains_max);
        d_restriction.resize(d_n_subdomains_max);
        d_prolongation.resize(d_n_subdomains_max);
        d_sub_x.resize(d_n_subdomains_max);
        d_sub_y.resize(d_n_subdomains_max);
#if !defined(NDEBUG)
        std::set<int> idxs;
#endif
        for (int i = 0; i < d_n_subdomains_max; ++i)
        {
            int overlap_is_size = 0, nonoverlap_is_size = 0;
            PetscInt *overlap_indices = nullptr, *nonoverlap_indices = nullptr;
            if (i < d_n_local_subdomains)
            {
                ierr = ISGetLocalSize(d_overlap_is[i], &overlap_is_size);
                IBTK_CHKERRQ(ierr);
                const int* overlap_is_arr;
                ierr = ISGetIndices(d_overlap_is[i], &overlap_is_arr);

                ierr = ISGetLocalSize(d_nonoverlap_is[i], &nonoverlap_is_size);
                IBTK_CHKERRQ(ierr);
                const int* nonoverlap_is_arr;
                ierr = ISGetIndices(d_nonoverlap_is[i], &nonoverlap_is_arr);

                PetscMalloc(overlap_is_size * sizeof(PetscInt), &overlap_indices);
                PetscMalloc(nonoverlap_is_size * sizeof(PetscInt), &nonoverlap_indices);
                int ii = 0, jj = 0;
                for (; ii < overlap_is_size; ++ii)
                {
                    overlap_indices[ii] = ii;

                    // Keep the local indices of nonoverlap DOFs in an array.
                    // Since we have sorted IS'es, it is easier to locate contigous nonoverlap DOFs.
                    if (jj < nonoverlap_is_size && overlap_is_arr[ii] == nonoverlap_is_arr[jj])
                    {
#if !defined(NDEBUG)
                        TBOX_ASSERT(idxs.find(overlap_is_arr[ii]) == idxs.end());
                        idxs.insert(overlap_is_arr[ii]);
#endif
                        nonoverlap_indices[jj] = ii;
                        ++jj;
                    }
                }
                TBOX_ASSERT(ii == overlap_is_size);
                TBOX_ASSERT(jj == nonoverlap_is_size);

                ierr = ISRestoreIndices(d_overlap_is[i], &overlap_is_arr);
                IBTK_CHKERRQ(ierr);
                ierr = ISRestoreIndices(d_nonoverlap_is[i], &nonoverlap_is_arr);
                IBTK_CHKERRQ(ierr);
                ierr = VecCreateSeq(PETSC_COMM_SELF, overlap_is_size, &d_sub_x[i]);
                IBTK_CHKERRQ(ierr);
                ierr = VecCreateSeq(PETSC_COMM_SELF, overlap_is_size, &d_sub_y[i]);
                IBTK_CHKERRQ(ierr);
            }
            else
            {
                ierr = VecCreateSeq(PETSC_COMM_SELF, 0, &d_sub_x[i]);
                IBTK_CHKERRQ(ierr);
                ierr = VecCreateSeq(PETSC_COMM_SELF, 0, &d_sub_y[i]);
                IBTK_CHKERRQ(ierr);
            }

            ierr = ISCreateGeneral(
                PETSC_COMM_WORLD, overlap_is_size, overlap_indices, PETSC_OWN_POINTER, &d_local_overlap_is[i]);
            IBTK_CHKERRQ(ierr);
            ierr = ISCreateGeneral(
                PETSC_COMM_WORLD, nonoverlap_is_size, nonoverlap_indices, PETSC_OWN_POINTER, &d_local_nonoverlap_is[i]);
            IBTK_CHKERRQ(ierr);

            IS& overlap_is = (i < d_n_local_subdomains ? d_overlap_is[i] : d_local_overlap_is[i]);
            IS& nonoverlap_is = (i < d_n_local_subdomains ? d_nonoverlap_is[i] : d_local_nonoverlap_is[i]);
            ierr = VecScatterCreate(d_petsc_x, overlap_is, d_sub_x[i], d_local_overlap_is[i], &d_restriction[i]);
            IBTK_CHKERRQ(ierr);
            ierr = VecScatterCreate(d_sub_y[i], d_local_nonoverlap_is[i], d_petsc_b, nonoverlap_is, &d_prolongation[i]);
            IBTK_CHKERRQ(ierr);
        }
#if !defined(NDEBUG)
        int n_local_dofs;
        VecGetSize(d_local_x, &n_local_dofs);
        TBOX_ASSERT(n_local_dofs == static_cast<int>(idxs.size()));
#endif
    }
    return;
} // generatePreconditionerLayout

bool
PETScLevelSolver::LayoutInputs::operator==(const LayoutInputs& other) const
{
    return x == other.x && b == other.b && shell_pc_type == other.shell_pc_type && box_size == other.box_size &&
           overlap_size == other.overlap_size && specialized == other.specialized;
} // LayoutInputs::operator==

bool
PETScLevelSolver::getLayoutInputs(const SAMRAIVectorReal<NDIM, double>& x,
                                  const SAMRAIVectorReal<NDIM, double>& b,
                                  LayoutInputs& inputs) const
{
    if (!d_reuse_layout)
    {
        return false;
    }
    getLayoutKeySpecialized(inputs.specialized);
    inputs.x = IBTK::detail::VectorSignature(x);
    inputs.b = IBTK::detail::VectorSignature(b);
    inputs.shell_pc_type = d_shell_pc_type;
    inputs.box_size = d_box_size;
    inputs.overlap_size = d_overlap_size;
    return true;
} // getLayoutInputs

void
PETScLevelSolver::deallocateCoefficientState()
{
    int ierr;
    ierr = KSPDestroy(&d_petsc_ksp);
    IBTK_CHKERRQ(ierr);
    if (d_petsc_mat != d_petsc_pc)
    {
        ierr = MatDestroy(&d_petsc_pc);
        IBTK_CHKERRQ(ierr);
    }
    ierr = MatDestroy(&d_petsc_mat);
    IBTK_CHKERRQ(ierr);
    d_petsc_pc = nullptr;
    if (d_nullspace_contains_constant_vec || !d_nullspace_basis_vecs.empty())
    {
        ierr = MatNullSpaceDestroy(&d_petsc_nullsp);
        IBTK_CHKERRQ(ierr);
    }
    if (d_pc_type == PCSHELL)
    {
        for (KSP& sub_ksp : d_sub_ksp)
        {
            ierr = KSPDestroy(&sub_ksp);
            IBTK_CHKERRQ(ierr);
        }
        ierr = MatDestroyMatrices(d_n_local_subdomains, &d_sub_mat);
        IBTK_CHKERRQ(ierr);
        if (d_shell_pc_type == "multiplicative" && d_n_local_subdomains > 0)
        {
            ierr = MatDestroyMatrices(d_n_local_subdomains, &d_sub_bc_mat);
            IBTK_CHKERRQ(ierr);
        }
        d_sub_mat = nullptr;
        d_sub_ksp.clear();
    }
    return;
} // deallocateCoefficientState

bool
PETScLevelSolver::subdomainsAreUnchanged()
{
    // Other preconditioner types have no subdomains. All ranks have the same type and take the same branch.
    if (d_pc_type != PCASM && d_pc_type != PCSHELL && d_pc_type != PCFIELDSPLIT) return true;
    bool unchanged = true;
    if (d_pc_type == PCASM || d_pc_type == PCSHELL)
    {
        // Generate the subdomains into empty lists, compare them with the reused index sets, and restore the latter.
        std::vector<IS> reused_overlap_is, reused_nonoverlap_is;
        reused_overlap_is.swap(d_overlap_is);
        reused_nonoverlap_is.swap(d_nonoverlap_is);
        std::vector<std::set<int>> overlap_is, nonoverlap_is;
        generateASMSubdomains(overlap_is, nonoverlap_is);
        if (d_overlap_is.empty())
        {
            generate_petsc_is_from_std_is(overlap_is, nonoverlap_is, d_overlap_is, d_nonoverlap_is);
        }
        unchanged = have_same_indices(d_overlap_is, reused_overlap_is) &&
                    have_same_indices(d_nonoverlap_is, reused_nonoverlap_is);
        destroy_index_sets(d_overlap_is);
        destroy_index_sets(d_nonoverlap_is);
        d_overlap_is.swap(reused_overlap_is);
        d_nonoverlap_is.swap(reused_nonoverlap_is);
    }
    if (d_pc_type == PCFIELDSPLIT)
    {
        std::vector<std::set<int>> field_is;
        std::vector<std::string> field_name;
        generateFieldSplitSubdomains(field_name, field_is);
        unchanged = field_name == d_field_name && field_is.size() == d_field_is.size();
        for (std::size_t k = 0; unchanged && k < field_is.size(); ++k)
        {
            unchanged = has_indices(d_field_is[k], field_is[k]);
        }
    }
    return IBTK_MPI::minReduction(unchanged ? 1 : 0) == 1;
} // subdomainsAreUnchanged

void
PETScLevelSolver::checkReusingLayoutCalled(const std::string& function_name) const
{
    if (!d_reusing_layout_called)
    {
        TBOX_ERROR(d_object_name << "::initializeSolverState():\n"
                                 << "  " << function_name << " did not call reusingLayout() on reused layout data\n"
                                 << "  an override must call the function it overrides or reusingLayout(), or the\n"
                                 << "  subclass constructor must set d_reuse_layout to false\n");
    }
    return;
} // checkReusingLayoutCalled

void
PETScLevelSolver::zeroLayoutVectors()
{
    int ierr;
    ierr = VecZeroEntries(d_petsc_x);
    IBTK_CHKERRQ(ierr);
    ierr = VecZeroEntries(d_petsc_b);
    IBTK_CHKERRQ(ierr);
    if (d_pc_type == PCSHELL)
    {
        ierr = VecZeroEntries(d_local_x);
        IBTK_CHKERRQ(ierr);
        ierr = VecZeroEntries(d_local_y);
        IBTK_CHKERRQ(ierr);
        for (int i = 0; i < d_n_subdomains_max; ++i)
        {
            ierr = VecZeroEntries(d_sub_x[i]);
            IBTK_CHKERRQ(ierr);
            ierr = VecZeroEntries(d_sub_y[i]);
            IBTK_CHKERRQ(ierr);
        }
    }
    return;
} // zeroLayoutVectors

void
PETScLevelSolver::resetKSPNormType()
{
    // A norm type selected through the PETSc options database takes precedence.
    PetscBool norm_type_in_options = PETSC_FALSE;
    int ierr = PetscOptionsHasName(nullptr, d_options_prefix.c_str(), "-ksp_norm_type", &norm_type_in_options);
    IBTK_CHKERRQ(ierr);
    if (norm_type_in_options)
    {
        return;
    }

    // Use d_ksp_norm_type only with the KSP type of this class, because not every KSP type supports every norm type.
    PetscBool ksp_type_in_options = PETSC_FALSE;
    ierr = PetscOptionsHasName(nullptr, d_options_prefix.c_str(), "-ksp_type", &ksp_type_in_options);
    IBTK_CHKERRQ(ierr);
    KSPNormType ksp_norm_type = KSP_NORM_DEFAULT;
    if (!ksp_type_in_options)
    {
        ksp_norm_type = d_ksp_norm_type;
    }

    // Skip the convergence test of a one-iteration Richardson solve.
    KSPType ksp_type;
    ierr = KSPGetType(d_petsc_ksp, &ksp_type);
    IBTK_CHKERRQ(ierr);
    if (std::string(ksp_type) == KSPRICHARDSON && d_max_iterations == 1)
    {
        ksp_norm_type = KSP_NORM_NONE;
    }
    ierr = KSPSetNormType(d_petsc_ksp, ksp_norm_type);
    IBTK_CHKERRQ(ierr);
    return;
} // resetKSPNormType

PetscErrorCode
PETScLevelSolver::PCApply_Additive(PC pc, Vec x, Vec y)
{
    PetscFunctionBeginUser;
    int ierr;
    void* ctx;
    ierr = PCShellGetContext(pc, &ctx);
    CHKERRQ(ierr);
    auto solver = static_cast<PETScLevelSolver*>(ctx);
#if !defined(NDEBUG)
    TBOX_ASSERT(solver);
#endif
    const int n_local_subdomains = solver->d_n_local_subdomains;
    const int n_subdomains_max = solver->d_n_subdomains_max;
    std::vector<VecScatter>& restriction = solver->d_restriction;
    std::vector<VecScatter>& prolongation = solver->d_prolongation;
    std::vector<KSP>& sub_ksp = solver->d_sub_ksp;
    std::vector<Vec>& sub_x = solver->d_sub_x;
    std::vector<Vec>& sub_y = solver->d_sub_y;

    // Restrict the global vector to the local vectors, solve the local systems, and
    // prolong the data back into the global vector.
    for (int i = 0; i < n_subdomains_max; ++i)
    {
        ierr = VecScatterBegin(restriction[i], x, sub_x[i], INSERT_VALUES, SCATTER_FORWARD);
        CHKERRQ(ierr);
    }
    for (int i = 0; i < n_subdomains_max; ++i)
    {
        ierr = VecScatterEnd(restriction[i], x, sub_x[i], INSERT_VALUES, SCATTER_FORWARD);
        CHKERRQ(ierr);
        if (i < n_local_subdomains)
        {
            ierr = KSPSolve(sub_ksp[i], sub_x[i], sub_y[i]);
            CHKERRQ(ierr);
        }
        ierr = VecScatterBegin(prolongation[i], sub_y[i], y, INSERT_VALUES, SCATTER_FORWARD_LOCAL);
        CHKERRQ(ierr);
        // Complete this write to the common destination before starting another.
        ierr = VecScatterEnd(prolongation[i], sub_y[i], y, INSERT_VALUES, SCATTER_FORWARD_LOCAL);
        CHKERRQ(ierr);
    }
    PetscFunctionReturn(0);
} // PCApply_Additive

PetscErrorCode
PETScLevelSolver::PCApply_Multiplicative(PC pc, Vec x, Vec y)
{
    PetscFunctionBeginUser;
    int ierr;
    void* ctx;
    ierr = PCShellGetContext(pc, &ctx);
    CHKERRQ(ierr);
    auto solver = static_cast<PETScLevelSolver*>(ctx);
#if !defined(NDEBUG)
    TBOX_ASSERT(solver);
#endif
    ierr = VecZeroEntries(y);
    CHKERRQ(ierr);
    Vec local_y = solver->d_local_y;
    const int n_local_subdomains = solver->d_n_local_subdomains;
    const int n_subdomains_max = solver->d_n_subdomains_max;
    std::vector<VecScatter>& restriction = solver->d_restriction;
    std::vector<VecScatter>& prolongation = solver->d_prolongation;
    std::vector<KSP>& sub_ksp = solver->d_sub_ksp;
    Mat* sub_bc_mat = solver->d_sub_bc_mat;
    std::vector<Vec>& sub_x = solver->d_sub_x;
    std::vector<Vec>& sub_y = solver->d_sub_y;

    // Restrict the global vector to the local vectors, solve the local systems, and
    // prolong the data back into the global vector.
    for (int i = 0; i < n_subdomains_max; ++i)
    {
        ierr = VecScatterBegin(restriction[i], x, sub_x[i], INSERT_VALUES, SCATTER_FORWARD);
        CHKERRQ(ierr);
    }
    for (int i = 0; i < n_subdomains_max; ++i)
    {
        ierr = VecScatterEnd(restriction[i], x, sub_x[i], INSERT_VALUES, SCATTER_FORWARD);
        CHKERRQ(ierr);
        if (i < n_local_subdomains)
        {
            if (i > 0)
            {
                ierr = VecGetLocalVectorRead(y, local_y);
                CHKERRQ(ierr);
                ierr = MatMultAdd(sub_bc_mat[i], local_y, sub_x[i], sub_x[i]);
                CHKERRQ(ierr);
                ierr = VecRestoreLocalVectorRead(y, local_y);
                CHKERRQ(ierr);
            }
            ierr = KSPSolve(sub_ksp[i], sub_x[i], sub_y[i]);
            CHKERRQ(ierr);
        }
        ierr = VecScatterBegin(prolongation[i], sub_y[i], y, INSERT_VALUES, SCATTER_FORWARD_LOCAL);
        CHKERRQ(ierr);
        ierr = VecScatterEnd(prolongation[i], sub_y[i], y, INSERT_VALUES, SCATTER_FORWARD_LOCAL);
        CHKERRQ(ierr);
    }
    PetscFunctionReturn(0);
} // PCApply_Multiplicative

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
