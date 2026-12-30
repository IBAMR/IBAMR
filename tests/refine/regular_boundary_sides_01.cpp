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

// Print, for each patch of a two-level hierarchy, whether the patch touches a regular boundary on its lower and upper
// side in each direction. Level 0 is the physical domain, and level 1 has the boxes listed in the input.

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>

#include <tbox/Database.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>

#include <BoxArray.h>
#include <CartesianGridGeometry.h>
#include <CellVariable.h>
#include <IntVector.h>
#include <Patch.h>
#include <PatchGeometry.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <ProcessorMapping.h>
#include <VariableDatabase.h>

#include <array>

#include <ibtk/app_namespaces.h>

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);
        Pointer<Database> test_db = app_initializer->getInputDatabase()->getDatabase("test");
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));

        // The physical boundary boxes extend through the largest ghost width of the patch descriptor.
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<CellVariable<NDIM, double>> u_var = new CellVariable<NDIM, double>("u");
        var_db->registerVariableAndContext(
            u_var, var_db->getContext("context"), IntVector<NDIM>(test_db->getInteger("ghost_width")));

        Pointer<PatchHierarchy<NDIM>> hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        const std::array<BoxArray<NDIM>, 2> level_boxes = {
            { grid_geometry->getPhysicalDomain(), BoxArray<NDIM>(test_db->getDatabaseBoxArray("level_1_boxes")) }
        };
        for (int ln = 0; ln < 2; ++ln)
        {
            ProcessorMapping mapping(level_boxes[ln].size());
            for (int k = 0; k < level_boxes[ln].size(); ++k)
            {
                mapping.setProcessorAssignment(k, 0);
            }
            hierarchy->makeNewPatchLevel(ln, IntVector<NDIM>(ln == 0 ? 1 : 2), level_boxes[ln], mapping);
        }

        for (int ln = 0; ln < 2; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<PatchGeometry<NDIM>> patch_geometry = patch->getPatchGeometry();
                plog << "level " << ln << " patch " << patch->getBox() << " regular boundary sides:";
                for (int d = 0; d < NDIM; ++d)
                {
                    plog << ' ' << patch_geometry->getTouchesRegularBoundary(d, 0)
                         << patch_geometry->getTouchesRegularBoundary(d, 1);
                }
                plog << '\n';
            }
        }
    }
}
