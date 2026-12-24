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

#include <tbox/SAMRAI_MPI.h>
#include <tbox/Utilities.h>

#include <BergerRigoutsos.h>
#include <BoxList.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <CellIterator.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <StandardTagAndInitialize.h>

// Headers for basic PETSc objects
#include <petscsys.h>

// Set up application namespace declarations
#include <ibtk/app_namespaces.h>

namespace
{
// On level ln, tag the cells whose centers lie within a distance of 0.25 / 2^ln of (0.5, 0.5).
class CircleTagger : public StandardTagAndInitStrategy<NDIM>
{
public:
    void initializeLevelData(const Pointer<BasePatchHierarchy<NDIM>> /*hierarchy*/,
                             const int /*level_number*/,
                             const double /*init_data_time*/,
                             const bool /*can_be_refined*/,
                             const bool /*initial_time*/,
                             const Pointer<BasePatchLevel<NDIM>> /*old_level*/ = nullptr,
                             const bool /*allocate_data*/ = true) override
    {
    }

    void resetHierarchyConfiguration(const Pointer<BasePatchHierarchy<NDIM>> /*hierarchy*/,
                                     const int /*coarsest_level*/,
                                     const int /*finest_level*/) override
    {
    }

    void applyGradientDetector(const Pointer<BasePatchHierarchy<NDIM>> hierarchy,
                               const int level_number,
                               const double /*error_data_time*/,
                               const int tag_index,
                               const bool /*initial_time*/,
                               const bool /*uses_richardson_extrapolation_too*/) override
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(level_number);
        const double radius = 0.25 / (1 << level_number);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<CartesianPatchGeometry<NDIM>> geometry = patch->getPatchGeometry();
            Pointer<CellData<NDIM, int>> tags = patch->getPatchData(tag_index);
            const Box<NDIM>& box = patch->getBox();
            for (CellIterator<NDIM> c(box); c; c++)
            {
                double r2 = 0.0;
                for (int d = 0; d < NDIM; ++d)
                {
                    const double x = geometry->getXLower()[d] + geometry->getDx()[d] * (c()(d) - box.lower()(d) + 0.5);
                    r2 += (x - 0.5) * (x - 0.5);
                }
                if (r2 < radius * radius) (*tags)(c()) = 1;
            }
        }
    }
};

void
run(int argc, char* argv[], MPI_Comm communicator)
{
    IBTKInit ibtkInit(argc, argv, communicator);
    int comparison = MPI_UNEQUAL;
    MPI_Comm_compare(SAMRAI_MPI::getCommunicator(), communicator, &comparison);
    if (comparison != MPI_IDENT) TBOX_ERROR("SAMRAI does not use the communicator given to IBTKInit.\n");

#ifdef IBTK_HAVE_LIBMESH
    const LibMeshInit& libmesh_init = ibtkInit.getLibMeshInit();
    NULL_USE(libmesh_init);
    // Check if libMesh is initialized.
    TBOX_ASSERT(libMesh::initialized());
#endif
    Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "ibtk_init.output");
    // Check whether MPI is initialized
    int test;
    MPI_Initialized(&test);
    pout << "MPI " << (test ? "is " : "is not ") << "initialized.\n";

    // Build a refined hierarchy, which communicates in the clustering of tagged cells.
    Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
        "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
    Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
    CircleTagger tagger;
    Pointer<StandardTagAndInitialize<NDIM>> error_detector = new StandardTagAndInitialize<NDIM>(
        "StandardTagAndInitialize", &tagger, app_initializer->getComponentDatabase("StandardTagAndInitialize"));
    Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
    Pointer<LoadBalancer<NDIM>> load_balancer =
        new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
    Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
        new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                    app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                    error_detector,
                                    box_generator,
                                    load_balancer);
    gridding_algorithm->makeCoarsestLevel(patch_hierarchy, 0.0);
    for (int ln = 0; gridding_algorithm->levelCanBeRefined(ln); ++ln)
    {
        gridding_algorithm->makeFinerLevel(patch_hierarchy, 0.0, true, 0);
    }
    for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
        const BoxList<NDIM> boxes(level->getBoxes());
        pout << "level " << ln << ": " << boxes.getTotalSizeOfBoxes() << " cells\n";
    }
} // run
} // namespace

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
    // Run IBAMR on the upper half of the processes, so that SAMRAI must use a communicator other than MPI_COMM_WORLD.
    MPI_Init(&argc, &argv);
    int rank = 0;
    int n_processes = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &n_processes);
    const bool runs_ibamr = rank >= n_processes / 2;
    MPI_Comm communicator = MPI_COMM_NULL;
    MPI_Comm_split(MPI_COMM_WORLD, runs_ibamr ? 1 : 0, rank, &communicator);
    if (runs_ibamr) run(argc, argv, communicator);
    MPI_Comm_free(&communicator);
    MPI_Finalize();
} // main
