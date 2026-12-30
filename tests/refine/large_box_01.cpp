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

// Load balance a box of 2^32 cells, more than an int can count, together with a small box. The load balancer must
// split the large box.

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>

#include <tbox/Database.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>

#include <Box.h>
#include <BoxArray.h>
#include <BoxList.h>
#include <CartesianGridGeometry.h>
#include <IntVector.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <ProcessorMapping.h>

#include <algorithm>
#include <cstdint>

#include <ibtk/app_namespaces.h>

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);

        Pointer<Database> test_db = app_initializer->getInputDatabase()->getDatabase("test");
        const Box<NDIM> large = test_db->getDatabaseBox("large_box");
        const Box<NDIM> small = test_db->getDatabaseBox("small_box");
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        LoadBalancer<NDIM> load_balancer("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
        BoxList<NDIM> boxes;
        boxes.appendItem(large);
        boxes.appendItem(small);
        BoxArray<NDIM> balanced;
        ProcessorMapping mapping;
        load_balancer.loadBalanceBoxes(balanced,
                                       mapping,
                                       boxes,
                                       hierarchy,
                                       1,
                                       grid_geometry->getPhysicalDomain(),
                                       IntVector<NDIM>(4),
                                       IntVector<NDIM>(8),
                                       IntVector<NDIM>(2048),
                                       IntVector<NDIM>(4),
                                       IntVector<NDIM>(4));
        std::int64_t total = 0, largest = 0;
        for (int k = 0; k < balanced.size(); ++k)
        {
            total += balanced[k].size64();
            largest = std::max(largest, balanced[k].size64());
        }
        plog << "load balanced boxes: " << balanced.size() << '\n';
        plog << "cells: " << total << " of " << large.size64() + small.size64() << '\n';
        plog << "largest box: " << largest << " cells\n";
    }
}
