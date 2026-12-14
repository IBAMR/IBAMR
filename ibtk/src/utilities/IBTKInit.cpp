// ---------------------------------------------------------------------
//
// Copyright (c) 2014 - 2024 by the IBAMR developers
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

#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>

#include <tbox/SAMRAIManager.h>
#include <tbox/SAMRAI_MPI.h>

#include <petscsys.h>

#include <ibtk/app_namespaces.h>

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////
bool IBTKInit::s_initialized = false;

namespace
{
// A null communicator, e.g., PETSC_COMM_WORLD before PETSc is initialized, stands for MPI_COMM_WORLD.
MPI_Comm
replace_null_communicator(const MPI_Comm communicator)
{
    return communicator == MPI_COMM_NULL ? MPI_COMM_WORLD : communicator;
}
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////
IBTKInit::IBTKInit(int argc, char** argv, MPI_Comm communicator, char* petsc_file, char* petsc_help)
#ifdef IBTK_HAVE_LIBMESH
    : d_libmesh_init(argc, argv, replace_null_communicator(communicator))
#endif
{
    if (s_initialized) TBOX_ERROR("IBAMR has already been initialized.\n");
#ifdef IBTK_HAVE_LIBMESH
    libMesh::ReferenceCounter::disable_print_counter_info();
    NULL_USE(petsc_file);
    NULL_USE(petsc_help);
#else
    // We need to initialize PETSc.
    PetscInitialize(&argc, &argv, petsc_file, petsc_help);
#endif
    const MPI_Comm world_communicator = replace_null_communicator(communicator);
    SAMRAIManager::setMaxNumberPatchDataEntries(2048);
    // SAMRAIManager::startup() replaces the communicator by MPI_COMM_WORLD unless SAMRAI_MPI is already initialized.
    SAMRAI_MPI::initialize();
    SAMRAI_MPI::setCommunicator(world_communicator);
    SAMRAI_MPI::setCallAbortInSerialInsteadOfExit();
    SAMRAIManager::startup();
    IBTK_MPI::setCommunicator(world_communicator);
    s_initialized = true;
}

IBTKInit::~IBTKInit()
{
    SAMRAIManager::shutdown();
#ifndef IBTK_HAVE_LIBMESH
    PetscFinalize();
#endif
    s_initialized = false;
}
} // namespace IBTK
