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

#include <tbox/Database.h>
#include <tbox/Logger.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>

#include <BoundaryBox.h>
#include <Box.h>
#include <BoxArray.h>
#include <BoxList.h>
#include <CartesianGridGeometry.h>
#include <CellData.h>
#include <CellIterator.h>
#include <CellVariable.h>
#include <IntVector.h>
#include <Patch.h>
#include <PatchGeometry.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <ProcessorMapping.h>
#include <RefineAlgorithm.h>
#include <RefineOperator.h>
#include <RefinePatchStrategy.h>
#include <RefineSchedule.h>
#include <VariableDatabase.h>

#include <string>

#include "../tests.h"

#include <ibtk/app_namespaces.h>

// Fill the ghost cells of a hand-built level 1 from level 0 and count the ghost cells outside the domain that the
// physical boundary condition sets and does not set.

namespace
{
const double boundary_value = -7.0;

// Set every ghost cell in the boundary fill boxes of a patch to boundary_value.
class ConstantBoundary : public RefinePatchStrategy<NDIM>
{
public:
    ConstantBoundary(int idx) : d_idx(idx)
    {
    }

    void setPhysicalBoundaryConditions(Patch<NDIM>& patch,
                                       double /*fill_time*/,
                                       const IntVector<NDIM>& ghost_width_to_fill) override
    {
        Pointer<CellData<NDIM, double>> data = patch.getPatchData(d_idx);
        Pointer<PatchGeometry<NDIM>> geometry = patch.getPatchGeometry();
        for (int codim = 1; codim <= NDIM; ++codim)
        {
            const tbox::Array<BoundaryBox<NDIM>>& boxes = geometry->getCodimensionBoundaries(codim);
            for (int k = 0; k < boxes.size(); ++k)
            {
                const Box<NDIM> fill_box =
                    geometry->getBoundaryFillBox(boxes[k], patch.getBox(), ghost_width_to_fill) * data->getGhostBox();
                for (CellIterator<NDIM> c(fill_box); c; c++)
                {
                    (*data)(c()) = boundary_value;
                }
            }
        }
    }

    IntVector<NDIM> getRefineOpStencilWidth() const override
    {
        return IntVector<NDIM>(1);
    }

    void preprocessRefine(Patch<NDIM>& /*fine*/,
                          const Patch<NDIM>& /*coarse*/,
                          const Box<NDIM>& /*fine_box*/,
                          const IntVector<NDIM>& /*ratio*/) override
    {
    }

    void postprocessRefine(Patch<NDIM>& /*fine*/,
                           const Patch<NDIM>& /*coarse*/,
                           const Box<NDIM>& /*fine_box*/,
                           const IntVector<NDIM>& /*ratio*/) override
    {
    }

private:
    int d_idx;
};
} // namespace

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);
    Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);
    Pointer<Database> test_db = app_initializer->getInputDatabase()->getDatabase("test");
    Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
        "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
    Pointer<PatchHierarchy<NDIM>> hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);

    // Register the data before making levels: the grid geometry fixes its largest ghost width then.
    auto* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<CellVariable<NDIM, double>> var = new CellVariable<NDIM, double>("q");
    const int idx = var_db->registerVariableAndContext(
        var, var_db->getContext("ctx"), IntVector<NDIM>(test_db->getInteger("ghost_width")));

    // Levels from the boxes in the input, ratio 2.
    IntVector<NDIM> ratio(1);
    for (int ln = 0; test_db->keyExists("level_" + std::to_string(ln)); ++ln)
    {
        const BoxArray<NDIM> boxes = test_db->getDatabaseBoxArray("level_" + std::to_string(ln));
        ProcessorMapping mapping(boxes.size());
        for (int k = 0; k < boxes.size(); ++k)
        {
            mapping.setProcessorAssignment(k, k % IBTK_MPI::getNodes());
        }
        hierarchy->makeNewPatchLevel(ln, ratio, boxes, mapping);
        ratio *= 2;
    }

    const double not_set = 1.0e10;
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        level->allocatePatchData(idx);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<CellData<NDIM, double>> data = level->getPatch(p())->getPatchData(idx);
            data->fillAll(not_set);
            data->fill(1.0, level->getPatch(p())->getBox());
        }
    }

    // Fill level 1 in place: from itself and level 0 (default), or from itself alone with a level-form schedule.
    ConstantBoundary boundary(idx);
    RefineAlgorithm<NDIM> algorithm;
    algorithm.registerRefine(idx, idx, idx, grid_geometry->lookupRefineOperator(var, "CONSERVATIVE_LINEAR_REFINE"));
    Pointer<PatchLevel<NDIM>> fine_level = hierarchy->getPatchLevel(1);
    const std::string schedule_form = test_db->getStringWithDefault("schedule_form", "hierarchy");
    if (schedule_form == "level")
    {
        algorithm.createSchedule(fine_level, &boundary)->fillData(0.0);
    }
    else if (schedule_form == "level_pair")
    {
        algorithm.createSchedule(fine_level, fine_level, &boundary)->fillData(0.0);
    }
    else
    {
        algorithm.createSchedule(fine_level, 0, hierarchy, &boundary)->fillData(0.0);
    }

    Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(1);
    BoxList<NDIM> domain(level->getPhysicalDomain());
    int set_by_boundary = 0, not_set_by_boundary = 0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<CellData<NDIM, double>> data = level->getPatch(p())->getPatchData(idx);
        BoxList<NDIM> outside(data->getGhostBox());
        outside.removeIntersections(domain);
        for (BoxList<NDIM>::Iterator b(outside); b; b++)
        {
            for (CellIterator<NDIM> c(b()); c; c++)
            {
                if ((*data)(c()) == boundary_value)
                {
                    ++set_by_boundary;
                }
                else
                {
                    ++not_set_by_boundary;
                }
            }
        }
    }
    set_by_boundary = IBTK_MPI::sumReduction(set_by_boundary);
    not_set_by_boundary = IBTK_MPI::sumReduction(not_set_by_boundary);
    plog << "ghost cells outside the domain set by the boundary condition: " << set_by_boundary << '\n'
         << "ghost cells outside the domain not set by it: " << not_set_by_boundary << '\n';
}
