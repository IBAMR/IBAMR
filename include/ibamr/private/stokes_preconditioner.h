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

#ifndef included_IBAMR_stokes_preconditioner
#define included_IBAMR_stokes_preconditioner

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

/////////////////////////////// FORWARD DECLARATIONS /////////////////////////

namespace IBTK
{
class LinearSolver;
} // namespace IBTK

namespace IBAMR
{
class StaggeredStokesSolver;
} // namespace IBAMR

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
namespace detail
{
/*!
 * \brief Return the Stokes preconditioner of a Stokes solver, which gets the boundary conditions of the intermediate
 * velocity: the solver itself if it is a block or FAC preconditioner, otherwise the innermost preconditioner of its
 * nested Krylov solvers if that is a Stokes solver, and otherwise nullptr.
 */
StaggeredStokesSolver* get_stokes_preconditioner(IBTK::LinearSolver* stokes_solver);
} // namespace detail
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_stokes_preconditioner
