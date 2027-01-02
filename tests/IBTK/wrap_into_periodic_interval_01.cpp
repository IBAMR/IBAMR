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

// Test that IBTK::detail::wrap_into_periodic_interval() maps a position shifted by whole periods into the interval, and
// stops with an error if it cannot.

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/wrap_into_periodic_interval.h>

#include <tbox/Array.h>
#include <tbox/Database.h>
#include <tbox/Logger.h>
#include <tbox/Pointer.h>

#include <iomanip>

#include "../tests.h"

#include <ibtk/app_namespaces.h>

int
main(int argc, char** argv)
{
    IBTK::IBTKInit ibtk_init(argc, argv);
    Logger::getInstance()->setAbortAppender(Pointer<Logger::Appender>(new TestAppender()));
    Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);
    Pointer<Database> test_db = app_initializer->getInputDatabase()->getDatabase("test");
    const double x_lo = test_db->getDouble("x_lo");
    const double x_up = test_db->getDouble("x_up");
    const double x = test_db->getDouble("x");
    const tbox::Array<int> num_periods = test_db->getIntegerArray("num_periods");

    const double length = x_up - x_lo;
    pout << std::setprecision(10);
    for (int i = 0; i < num_periods.size(); ++i)
    {
        const double wrapped = IBTK::detail::wrap_into_periodic_interval(x + num_periods[i] * length, x_lo, x_up);
        if (!(wrapped >= x_lo && wrapped < x_up))
        {
            TBOX_ERROR("wrap_into_periodic_interval_01:\n"
                       << "  the position shifted by " << num_periods[i] << " periods is wrapped to " << wrapped
                       << ", which is outside [" << x_lo << ", " << x_up << ")\n");
        }
        pout << "x = " << x << ", num_periods = " << num_periods[i] << ": wrapped = " << wrapped << "\n";
    }
    return 0;
}
