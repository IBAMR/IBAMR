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

/////////////////////////////// INCLUDE GUARD ////////////////////////////////

#ifndef included_IBTK_remove_null_space_from_solution
#define included_IBTK_remove_null_space_from_solution

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <petscksp.h>

namespace IBTK
{
namespace detail
{
/*!
 * \brief KSPSetPostSolve hook that removes the null space of the operator from \a x.
 *
 * PETSc removes the null space from the iterates only for left preconditioning, and never from an initial guess that
 * the user supplies.
 */
PetscErrorCode remove_null_space_from_solution(KSP ksp, Vec b, Vec x, void* ctx);

/*!
 * \brief KSPSetPreSolve hook that removes the null space of the operator from a nonzero initial guess \a x.
 *
 * PETSc calls the hook before it zeroes \a x for a zero initial guess, so the hook does not read \a x then.
 */
PetscErrorCode remove_null_space_from_initial_guess(KSP ksp, Vec b, Vec x, void* ctx);
} // namespace detail
} // namespace IBTK

#endif // #ifndef included_IBTK_remove_null_space_from_solution
