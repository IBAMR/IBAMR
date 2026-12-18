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

// Config files
#include <SAMRAI_config.h>

// Headers for basic SAMRAI objects
#include <tbox/List.h>

#include <Box.h>
#include <BoxList.h>
#include <LocallyActiveDataFillBox.h>
#include <LocallyActiveDataFillBoxSet.h>
#include <RefineClasses.h>

// Headers for application-specific algorithm/data structure objects
#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>

// Set up application namespace declarations
#include <ibtk/app_namespaces.h>

namespace
{
Box<NDIM>
make_box(const int lower, const int upper)
{
    Box<NDIM> box;
    for (int d = 0; d < NDIM; ++d)
    {
        box.lower(d) = lower;
        box.upper(d) = upper;
    }
    return box;
}

// Each locally active fill box points to a box. Count those that point to a box in the set's own box list.
int
count_own_boxes(const LocallyActiveDataFillBoxSet<NDIM>& fill_box_set)
{
    int count = 0;
    const BoxList<NDIM>& boxes = fill_box_set.getBoxList();
    for (tbox::List<LocallyActiveDataFillBox<NDIM>>::Iterator it(fill_box_set.getLocallyActiveDataBoxes()); it; it++)
    {
        for (BoxList<NDIM>::Iterator b(boxes); b; b++)
        {
            if (&it().getBox() == &b()) ++count;
        }
    }
    return count;
}
} // namespace

// Assign one locally active fill box set to another and check that the assigned set refers to its own boxes.
int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "fill_box_set.log");

    tbox::List<const RefineClasses<NDIM>::Data*> no_data;

    LocallyActiveDataFillBoxSet<NDIM> source;
    source.addLocallyActiveFillBox(make_box(0, 3), no_data);
    source.addLocallyActiveFillBox(make_box(10, 13), no_data);
    source.addLocallyActiveFillBox(make_box(20, 23), no_data);

    LocallyActiveDataFillBoxSet<NDIM> assigned;
    assigned = source;

    plog << "boxes in source: " << source.getNumberOfBoxes() << "\n";
    plog << "boxes in assigned set: " << assigned.getNumberOfBoxes() << "\n";
    plog << "source boxes that refer to the source's own boxes: " << count_own_boxes(source) << "\n";
    plog << "assigned boxes that refer to the assigned set's own boxes: " << count_own_boxes(assigned) << "\n";

    // Resetting the source frees its old boxes, so an assigned set that still pointed to them would print freed
    // memory here.
    source.resetLocallyActiveFillBoxes(make_box(40, 43), no_data);
    plog << "after the source is reset:\n";
    for (tbox::List<LocallyActiveDataFillBox<NDIM>>::Iterator it(assigned.getLocallyActiveDataBoxes()); it; it++)
    {
        plog << "   assigned box: " << it().getBox() << "\n";
    }
    return 0;
}
