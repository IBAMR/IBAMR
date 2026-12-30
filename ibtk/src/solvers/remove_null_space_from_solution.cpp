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

#include <ibtk/private/remove_null_space_from_solution.h>

#include <petscmat.h>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/////////////////////////////// PUBLIC ///////////////////////////////////////

PetscErrorCode
remove_null_space_from_solution(KSP ksp, Vec, Vec x, void*)
{
    PetscFunctionBeginUser;
    int ierr;
    Mat A;
    ierr = KSPGetOperators(ksp, &A, nullptr);
    CHKERRQ(ierr);
    MatNullSpace nullsp;
    ierr = MatGetNullSpace(A, &nullsp);
    CHKERRQ(ierr);
    if (nullsp)
    {
        ierr = MatNullSpaceRemove(nullsp, x);
        CHKERRQ(ierr);
    }
    PetscFunctionReturn(0);
} // remove_null_space_from_solution

//////////////////////////////////////////////////////////////////////////////

} // namespace detail
} // namespace IBTK
