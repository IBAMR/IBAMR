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

#include <ibtk/IBTK_CHKERRQ.h>

#include <tbox/Database.h>
#include <tbox/Utilities.h>

#include <petscksp.h>

#include <string>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// STATIC ///////////////////////////////////////

/////////////////////////////// PUBLIC ///////////////////////////////////////

PETScKrylovStaggeredStokesSolver::PETScKrylovStaggeredStokesSolver(const std::string& object_name,
                                                                   Pointer<Database> input_db,
                                                                   const std::string& default_options_prefix)
    : PETScKrylovLinearSolver(object_name, input_db, default_options_prefix)
{
    // The Stokes operator of the solver reads the same database.
    if (input_db)
    {
        d_bdry_interp_type = input_db->getStringWithDefault("bdry_interp_type", d_bdry_interp_type);
    }
    return;
} // PETScKrylovStaggeredStokesSolver()

void
PETScKrylovStaggeredStokesSolver::initializeSolverState(const SAMRAIVectorReal<NDIM, double>& x,
                                                        const SAMRAIVectorReal<NDIM, double>& b)
{
    PETScKrylovLinearSolver::initializeSolverState(x, b);
    if (d_bdry_interp_type == "QUADRATIC")
    {
        KSPType ksp_type;
        const int ierr = KSPGetType(getPETScKSP(), &ksp_type);
        IBTK_CHKERRQ(ierr);
        if (std::string(ksp_type) == KSPPREONLY)
        {
            TBOX_ERROR(d_object_name << "::initializeSolverState():\n"
                                     << "  bdry_interp_type = QUADRATIC is not supported with ksp_type = " << KSPPREONLY
                                     << "\n"
                                     << "  use a Krylov method or bdry_interp_type = LINEAR\n");
        }
    }
    return;
} // initializeSolverState

/////////////////////////////// PRIVATE //////////////////////////////////////

//////////////////////////////////////////////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
