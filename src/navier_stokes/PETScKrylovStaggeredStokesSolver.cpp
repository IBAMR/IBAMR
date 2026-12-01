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
#include <tbox/Utilities.h>

#include <SAMRAIVectorReal.h>

#include <algorithm>
#include <string>
#include <vector>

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
    // intentionally blank
    return;
} // PETScKrylovStaggeredStokesSolver()

PETScKrylovStaggeredStokesSolver::~PETScKrylovStaggeredStokesSolver()
{
    if (d_is_initialized) deallocateSolverState();
    return;
} // ~PETScKrylovStaggeredStokesSolver

void
PETScKrylovStaggeredStokesSolver::initializeSolverState(const SAMRAIVectorReal<NDIM, double>& x,
                                                        const SAMRAIVectorReal<NDIM, double>& b)
{
    // Re-initializing an initialized solver calls deallocateSolverState(), which frees the null space, so build the
    // null space afterward. The first solve attaches it to the KSP.
    PETScKrylovLinearSolver::initializeSolverState(x, b);
    initializeNullSpace(x);
    return;
} // initializeSolverState

void
PETScKrylovStaggeredStokesSolver::deallocateSolverState()
{
    PETScKrylovLinearSolver::deallocateSolverState();
    deallocateNullSpace();
    return;
} // deallocateSolverState

/////////////////////////////// PRIVATE //////////////////////////////////////

void
PETScKrylovStaggeredStokesSolver::initializeNullSpace(const SAMRAIVectorReal<NDIM, double>& x)
{
    deallocateNullSpace();
    if (!d_has_velocity_nullspace && !d_has_pressure_nullspace)
    {
        return;
    }
    if (getNullSpaceContainsConstantVector() || !getNullSpaceBasisVectors().empty())
    {
        return;
    }
    if (x.getFinestLevelNumber() > x.getCoarsestLevelNumber())
    {
        for (int comp = 0; comp < std::min(x.getNumberOfComponents(), 2); ++comp)
        {
            const bool comp_has_nullspace = comp == 0 ? d_has_velocity_nullspace : d_has_pressure_nullspace;
            if (comp_has_nullspace && x.getControlVolumeIndex(comp) < 0)
            {
                TBOX_ERROR(d_object_name << "::initializeSolverState()\n"
                                         << "  component " << comp << " of vector " << x.getName()
                                         << " has no control volumes on levels " << x.getCoarsestLevelNumber() << " to "
                                         << x.getFinestLevelNumber() << "\n"
                                         << "  a null space declared by setComponentsHaveNullSpace() requires "
                                            "control volumes on more than one level\n");
            }
        }
    }
    d_nul_vecs = detail::construct_stokes_null_space_vectors(
        x, d_object_name + "::nul_vec_", /*time*/ 0.0, d_has_velocity_nullspace, d_has_pressure_nullspace);
    setNullSpace(false, d_nul_vecs);
    return;
} // initializeNullSpace

void
PETScKrylovStaggeredStokesSolver::deallocateNullSpace()
{
    if (d_nul_vecs.empty())
    {
        return;
    }
    if (getNullSpaceBasisVectors() == d_nul_vecs)
    {
        setNullSpace(false);
    }
    for (const auto& nul_vec : d_nul_vecs)
    {
        deallocate_vector_data(*nul_vec);
        free_vector_components(*nul_vec);
    }
    d_nul_vecs.clear();
    return;
} // deallocateNullSpace

//////////////////////////////////////////////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
