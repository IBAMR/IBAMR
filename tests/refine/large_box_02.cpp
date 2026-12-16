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

// Box::size() of a box of 2^32 cells, more than an int can count, must stop and name size64().

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>

#include <tbox/Logger.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>

#include <Box.h>

#include "../tests.h"

#include <ibtk/app_namespaces.h>

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);
        const Box<NDIM> large(hier::Index<NDIM>(0, 0, 0), hier::Index<NDIM>(2047, 2047, 1023));
        plog << "Box::size() returns " << large.size() << '\n';
    }
}
