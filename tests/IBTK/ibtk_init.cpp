// ---------------------------------------------------------------------
//
// Copyright (c) 2017 - 2021 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

// Headers for application-specific algorithm/data structure objects
#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>

#include <tbox/Utilities.h>

#ifdef IBTK_HAVE_LIBMESH
#include <libmesh/parallel.h>
#endif

// Headers for basic PETSc objects
#include <petscsys.h>

// Set up application namespace declarations
#include <ibtk/app_namespaces.h>

/*******************************************************************************
 * For each run, the input filename must be given on the command line.  In all *
 * cases, the command line is:                                                 *
 *                                                                             *
 *    executable <input file name>                                             *
 *                                                                             *
 *******************************************************************************/
int
main(int argc, char* argv[])
{
    // Initialize IBTK
    IBTKInit ibtkInit(argc, argv, PETSC_COMM_WORLD);

#ifdef IBTK_HAVE_LIBMESH
    const LibMeshInit& libmesh_init = ibtkInit.getLibMeshInit();
    // Check if libMesh is initialized.
    TBOX_ASSERT(libMesh::initialized());
    // PETSC_COMM_WORLD is null before PETSc is initialized, so libMesh must use MPI_COMM_WORLD.
    int num_processes = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &num_processes);
    if (static_cast<int>(libmesh_init.comm().size()) != num_processes)
    {
        TBOX_ERROR("libMesh does not use MPI_COMM_WORLD.\n");
    }
#endif
    Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "ibtk_init.output");
    // Check whether MPI is initialized
    int test;
    MPI_Initialized(&test);
    pout << "MPI " << (test ? "is " : "is not ") << "initialized.\n";
} // main
