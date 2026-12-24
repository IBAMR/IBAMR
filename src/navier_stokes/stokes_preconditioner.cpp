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

#include <ibamr/StaggeredStokesBlockPreconditioner.h>
#include <ibamr/StaggeredStokesFACPreconditioner.h>
#include <ibamr/StaggeredStokesSolver.h>
#include <ibamr/private/stokes_preconditioner.h>

#include <ibtk/KrylovLinearSolver.h>
#include <ibtk/LinearSolver.h>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
namespace detail
{
/////////////////////////////// PUBLIC ///////////////////////////////////////

StaggeredStokesSolver*
get_stokes_preconditioner(IBTK::LinearSolver* const stokes_solver)
{
    if (dynamic_cast<StaggeredStokesBlockPreconditioner*>(stokes_solver) ||
        dynamic_cast<StaggeredStokesFACPreconditioner*>(stokes_solver))
    {
        return dynamic_cast<StaggeredStokesSolver*>(stokes_solver);
    }
    auto krylov_solver = dynamic_cast<IBTK::KrylovLinearSolver*>(stokes_solver);
    if (!krylov_solver) return nullptr;
    IBTK::LinearSolver* preconditioner = krylov_solver->getPreconditioner().getPointer();
    while (auto krylov_preconditioner = dynamic_cast<IBTK::KrylovLinearSolver*>(preconditioner))
    {
        preconditioner = krylov_preconditioner->getPreconditioner().getPointer();
    }
    return dynamic_cast<StaggeredStokesSolver*>(preconditioner);
} // get_stokes_preconditioner

//////////////////////////////////////////////////////////////////////////////

} // namespace detail
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
