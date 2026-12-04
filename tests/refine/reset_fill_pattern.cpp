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

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/SideNoCornersFillPattern.h>

#include <tbox/Logger.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>

#include <Box.h>
#include <BoxArray.h>
#include <BoxGeometryFillPattern.h>
#include <CartesianGridGeometry.h>
#include <IntVector.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <ProcessorMapping.h>
#include <RefineAlgorithm.h>
#include <RefineSchedule.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideIndex.h>
#include <SideVariable.h>
#include <VariableDatabase.h>

#include "../tests.h"

#include <ibtk/app_namespaces.h>

// Reset a refine schedule directly, without RefineAlgorithm::resetSchedule(),
// to an item whose fill pattern is of another type (key "same_pattern_type"
// of the test database FALSE, an error in every build) or of the same type
// (TRUE: the reset is accepted and the fill sets the ghost values).

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);
    Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);
    Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
        "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
    Pointer<Database> input_db = app_initializer->getInputDatabase();
    Pointer<Database> test_db = input_db->keyExists("test") ? input_db->getDatabase("test") : nullptr;
    const bool same_pattern_type = test_db && test_db->getBoolWithDefault("same_pattern_type", false);

    auto* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<SideVariable<NDIM, double>> var = new SideVariable<NDIM, double>("u");
    const int u_idx = var_db->registerVariableAndContext(var, var_db->getContext("u"), IntVector<NDIM>(1));

    // Two patches split in the first direction.
    Pointer<PatchHierarchy<NDIM>> hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
    const Box<NDIM> domain = grid_geometry->getPhysicalDomain()[0];
    BoxArray<NDIM> boxes(2);
    boxes[0] = domain;
    boxes[0].upper(0) = (domain.lower(0) + domain.upper(0)) / 2;
    boxes[1] = domain;
    boxes[1].lower(0) = boxes[0].upper(0) + 1;
    ProcessorMapping mapping(2);
    for (int k = 0; k < 2; ++k)
    {
        mapping.setProcessorAssignment(k, k % IBTK_MPI::getNodes());
    }
    hierarchy->makeNewPatchLevel(0, IntVector<NDIM>(1), boxes, mapping);
    Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(0);
    level->allocatePatchData(u_idx, 0.0);
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<SideData<NDIM, double>> u_data = level->getPatch(p())->getPatchData(u_idx);
        u_data->fillAll(-1.0);
        for (int axis = 0; axis < NDIM; ++axis)
        {
            u_data->getArrayData(axis).fill(p() + 1.0, SideGeometry<NDIM>::toSideBox(boxes[p()], axis));
        }
    }

    RefineAlgorithm<NDIM> box_geometry_alg;
    box_geometry_alg.registerRefine(u_idx, u_idx, u_idx, nullptr, new BoxGeometryFillPattern<NDIM>());
    Pointer<RefineSchedule<NDIM>> schedule = box_geometry_alg.createSchedule(level);

    RefineAlgorithm<NDIM> other_alg;
    Pointer<VariableFillPattern<NDIM>> other_pattern;
    if (same_pattern_type)
    {
        other_pattern = new BoxGeometryFillPattern<NDIM>();
    }
    else
    {
        other_pattern = new IBTK::SideNoCornersFillPattern(1, /*overwrite_interior*/ false);
    }
    other_alg.registerRefine(u_idx, u_idx, u_idx, nullptr, other_pattern);
    schedule->reset(other_alg.getEquivalenceClasses());
    schedule->fillData(0.0);

    // Count the ghost values inside the domain that the fill set from the
    // other patch.
    int values = 0, values_set = 0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<SideData<NDIM, double>> u_data = level->getPatch(p())->getPatchData(u_idx);
        const double other = (1 - p()) + 1.0;
        for (int axis = 0; axis < NDIM; ++axis)
        {
            const Box<NDIM> ghosts = SideGeometry<NDIM>::toSideBox(u_data->getGhostBox() * domain, axis);
            const Box<NDIM> interior = SideGeometry<NDIM>::toSideBox(boxes[p()], axis);
            for (Box<NDIM>::Iterator i(ghosts); i; i++)
            {
                if (interior.contains(i())) continue;
                ++values;
                values_set += (*u_data)(SideIndex<NDIM>(i(), axis, SideIndex<NDIM>::Lower)) == other;
            }
        }
    }
    values = IBTK_MPI::sumReduction(values);
    values_set = IBTK_MPI::sumReduction(values_set);
    plog << "reset accepted; ghost values set from the other patch " << values_set << " of " << values << '\n';
}
