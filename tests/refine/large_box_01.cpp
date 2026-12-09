// ---------------------------------------------------------------------
//
// Copyright (c) 2026 - 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

// Boxes with more cells than an int can count. mode = "load_balance" load balances a box of 2^32 cells with a small
// box; the load balancer must split the large box. mode = "size" calls Box::size() on the large box, which must stop.

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>

#include <tbox/Database.h>
#include <tbox/Logger.h>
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

#include <cstdint>
#include <string>

#include "../tests.h"

#include <ibtk/app_namespaces.h>

namespace
{
std::int64_t
cells(const Box<NDIM>& box)
{
    std::int64_t n = 1;
    for (int d = 0; d < NDIM; ++d) n *= box.numberCells(d);
    return n;
}
} // namespace

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);
        Pointer<Database> test_db = app_initializer->getInputDatabase()->getDatabase("test");
        const std::string mode = test_db->getString("mode");

        const Box<NDIM> large(hier::Index<NDIM>(0, 0, 0), hier::Index<NDIM>(2047, 2047, 1023));
        const Box<NDIM> small(hier::Index<NDIM>(2048, 2048, 2048), hier::Index<NDIM>(2111, 2111, 2111));
        if (mode == "load_balance")
        {
            Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
                "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
            Pointer<PatchHierarchy<NDIM>> hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
            LoadBalancer<NDIM> load_balancer("LoadBalancer", Pointer<Database>());
            load_balancer.setMaxWorkloadFactor(1.0 / 64.0);
            BoxList<NDIM> boxes;
            boxes.appendItem(large);
            boxes.appendItem(small);
            BoxArray<NDIM> physical_domain(1);
            physical_domain[0] = Box<NDIM>(hier::Index<NDIM>(0, 0, 0), hier::Index<NDIM>(4095, 4095, 4095));
            BoxArray<NDIM> balanced;
            ProcessorMapping mapping;
            load_balancer.loadBalanceBoxes(balanced,
                                           mapping,
                                           boxes,
                                           hierarchy,
                                           1,
                                           physical_domain,
                                           IntVector<NDIM>(4),
                                           IntVector<NDIM>(8),
                                           IntVector<NDIM>(2048),
                                           IntVector<NDIM>(4),
                                           IntVector<NDIM>(4));
            std::int64_t total = 0, largest = 0;
            for (int k = 0; k < balanced.size(); ++k)
            {
                total += cells(balanced[k]);
                if (cells(balanced[k]) > largest) largest = cells(balanced[k]);
            }
            plog << "load balanced boxes: " << balanced.size() << '\n';
            plog << "cells: " << total << " of " << cells(large) + cells(small) << '\n';
            plog << "largest box: " << largest << " cells\n";
        }
        else if (mode == "size")
        {
            plog << "Box::size() of a box of " << cells(large) << " cells returns " << large.size() << '\n';
        }
    }
}
