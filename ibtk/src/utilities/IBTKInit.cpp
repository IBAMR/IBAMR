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

/////////////////////////////// PUBLIC ///////////////////////////////////////
IBTKInit::IBTKInit(int argc, char** argv, MPI_Comm communicator, char* petsc_file, char* petsc_help)
#ifdef IBTK_HAVE_LIBMESH
    : d_libmesh_init(argc, argv, communicator)
#endif
{
    if (s_initialized) TBOX_ERROR("IBAMR has already been initialized.\n");
#ifdef IBTK_HAVE_LIBMESH
    libMesh::ReferenceCounter::disable_print_counter_info();
    NULL_USE(petsc_file);
    NULL_USE(petsc_help);
#else
    // We need to initialize PETSc.
    // PETSC_COMM_WORLD may be set only once MPI runs. Otherwise, PETSc starts MPI and uses MPI_COMM_WORLD.
    int mpi_initialized = 0;
    MPI_Initialized(&mpi_initialized);
    if (mpi_initialized) PETSC_COMM_WORLD = communicator;
    PetscInitialize(&argc, &argv, petsc_file, petsc_help);
#endif
    SAMRAIManager::setMaxNumberPatchDataEntries(2048);
    SAMRAI_MPI::setCommunicator(communicator);
    SAMRAI_MPI::setCallAbortInSerialInsteadOfExit();
    SAMRAIManager::startup();
    IBTK_MPI::setCommunicator(communicator);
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
