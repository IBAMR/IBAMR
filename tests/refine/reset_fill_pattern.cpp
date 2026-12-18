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
#include <ibtk/CellNoCornersFillPattern.h>
#include <ibtk/IBTKInit.h>

#include <tbox/Logger.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>

#include <BoxArray.h>
#include <CartesianGridGeometry.h>
#include <CellVariable.h>
#include <IntVector.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <ProcessorMapping.h>
#include <RefineAlgorithm.h>
#include <RefineSchedule.h>
#include <VariableDatabase.h>

#include "../tests.h"

#include <ibtk/app_namespaces.h>

// A refine schedule computes its overlaps with the fill patterns of its items,
// so resetting a schedule built with CellNoCornersFillPattern of stencil width 1
// with an item whose pattern has stencil width 2 must stop.

int
main(int argc, char** argv)
{
    IBTK::IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    tbox::Logger::getInstance()->setAbortAppender(new TestAppender());
    tbox::Pointer<IBTK::AppInitializer> app_initializer = new IBTK::AppInitializer(argc, argv);
    tbox::Pointer<geom::CartesianGridGeometry<NDIM>> grid_geometry = new geom::CartesianGridGeometry<NDIM>(
        "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));

    auto* var_db = hier::VariableDatabase<NDIM>::getDatabase();
    tbox::Pointer<pdat::CellVariable<NDIM, double>> var = new pdat::CellVariable<NDIM, double>("u");
    const int u_idx = var_db->registerVariableAndContext(var, var_db->getContext("u"), hier::IntVector<NDIM>(2));

    tbox::Pointer<hier::PatchHierarchy<NDIM>> hierarchy =
        new hier::PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
    const hier::BoxArray<NDIM>& boxes = grid_geometry->getPhysicalDomain();
    hier::ProcessorMapping mapping(boxes.size());
    mapping.setProcessorAssignment(0, 0);
    hierarchy->makeNewPatchLevel(0, hier::IntVector<NDIM>(1), boxes, mapping);
    tbox::Pointer<hier::PatchLevel<NDIM>> level = hierarchy->getPatchLevel(0);
    level->allocatePatchData(u_idx, 0.0);

    xfer::RefineAlgorithm<NDIM> width_1_alg;
    width_1_alg.registerRefine(u_idx, u_idx, u_idx, nullptr, new IBTK::CellNoCornersFillPattern(1, false));
    tbox::Pointer<xfer::RefineSchedule<NDIM>> schedule = width_1_alg.createSchedule(level);
    xfer::RefineAlgorithm<NDIM> width_2_alg;
    width_2_alg.registerRefine(u_idx, u_idx, u_idx, nullptr, new IBTK::CellNoCornersFillPattern(2, false));
    width_2_alg.resetSchedule(schedule);
    tbox::plog << "reset to another stencil width accepted\n";
}
