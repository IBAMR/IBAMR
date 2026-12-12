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

#include <tbox/Array.h>
#include <tbox/Database.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>

#include <BergerRigoutsos.h>
#include <Box.h>
#include <BoxArray.h>
#include <BoxList.h>
#include <CartesianGridGeometry.h>
#include <CellData.h>
#include <GriddingAlgorithm.h>
#include <Index.h>
#include <IntVector.h>
#include <LoadBalancer.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <ProcessorMapping.h>
#include <StandardTagAndInitStrategy.h>
#include <StandardTagAndInitialize.h>

#include <vector>

#include <ibtk/app_namespaces.h>

// Tag a few cells of a coarsest level with a given patch layout, buffer the tags, and check that the next finer level
// covers exactly the cells within the tag buffer of a tag. The efficiency tolerance is so close to 1 that the finer
// level covers exactly the buffered tags, so the result shows whether buffering depends on the patch layout.

namespace
{
// Count the cells of the union of the boxes.
int
union_size(const BoxList<NDIM>& boxes)
{
    BoxList<NDIM> disjoint;
    for (BoxList<NDIM>::Iterator b(boxes); b; b++)
    {
        BoxList<NDIM> piece(b());
        piece.removeIntersections(disjoint);
        disjoint.catenateItems(piece);
    }
    return disjoint.getTotalSizeOfBoxes();
}

// Tag the given cells of the coarsest level.
class TagCells : public StandardTagAndInitStrategy<NDIM>
{
public:
    TagCells(std::vector<hier::Index<NDIM>> cells) : d_cells(std::move(cells))
    {
    }

    void initializeLevelData(Pointer<BasePatchHierarchy<NDIM>> /*hierarchy*/,
                             int /*level_number*/,
                             double /*init_data_time*/,
                             bool /*can_be_refined*/,
                             bool /*initial_time*/,
                             Pointer<BasePatchLevel<NDIM>> /*old_level*/,
                             bool /*allocate_data*/) override
    {
    }

    void resetHierarchyConfiguration(Pointer<BasePatchHierarchy<NDIM>> /*hierarchy*/,
                                     int /*coarsest_level*/,
                                     int /*finest_level*/) override
    {
    }

    void applyGradientDetector(Pointer<BasePatchHierarchy<NDIM>> hierarchy,
                               int level_number,
                               double /*error_data_time*/,
                               int tag_index,
                               bool /*initial_time*/,
                               bool /*uses_richardson_extrapolation_too*/) override
    {
        if (level_number != 0) return;
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(level_number);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<CellData<NDIM, int>> tag_data = patch->getPatchData(tag_index);
            for (const hier::Index<NDIM>& cell : d_cells)
            {
                if (patch->getBox().contains(cell)) (*tag_data)(cell) = 1;
            }
        }
    }

private:
    std::vector<hier::Index<NDIM>> d_cells;
};
} // namespace

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);
    Pointer<Database> input_db = app_initializer->getInputDatabase();
    Pointer<Database> test_db = input_db->getDatabase("test");
    const int tag_buffer = test_db->getInteger("tag_buffer");
    const tbox::Array<int> cell_indices = test_db->getIntegerArray("tagged_cells");
    std::vector<hier::Index<NDIM>> tagged_cells(cell_indices.size() / NDIM);
    for (unsigned int k = 0; k < tagged_cells.size(); ++k)
    {
        for (int d = 0; d < NDIM; ++d) tagged_cells[k](d) = cell_indices[NDIM * k + d];
    }

    Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
        "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
    Pointer<PatchHierarchy<NDIM>> hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);

    TagCells tag_cells(tagged_cells);
    Pointer<StandardTagAndInitialize<NDIM>> tagger = new StandardTagAndInitialize<NDIM>(
        "StandardTagAndInitialize", &tag_cells, app_initializer->getComponentDatabase("StandardTagAndInitialize"));
    Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
    Pointer<LoadBalancer<NDIM>> load_balancer =
        new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
    Pointer<GriddingAlgorithm<NDIM>> gridding =
        new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                    app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                    tagger,
                                    box_generator,
                                    load_balancer);

    // The cells of the coarsest level within the tag buffer of the given cells, counting periodic images.
    const BoxList<NDIM> domain(grid_geometry->getPhysicalDomain());
    const IntVector<NDIM> periodic_shift = grid_geometry->getPeriodicShift(IntVector<NDIM>(1));
    auto buffer_cells = [&](const BoxList<NDIM>& cells)
    {
        BoxList<NDIM> buffered(cells);
        buffered.grow(IntVector<NDIM>(tag_buffer));
        for (int d = 0; d < NDIM; ++d)
        {
            if (periodic_shift(d) == 0) continue;
            IntVector<NDIM> shift(0);
            shift(d) = periodic_shift(d);
            BoxList<NDIM> images;
            for (BoxList<NDIM>::Iterator b(buffered); b; b++)
            {
                images.appendItem(Box<NDIM>::shift(b(), shift));
                images.appendItem(Box<NDIM>::shift(b(), -shift));
            }
            buffered.catenateItems(images);
        }
        buffered.intersectBoxes(domain);
        return buffered;
    };
    BoxList<NDIM> tag_boxes;
    for (const hier::Index<NDIM>& cell : tagged_cells) tag_boxes.appendItem(Box<NDIM>(cell, cell));

    // The coarsened finer level.
    auto finer_level_cells = [&]()
    {
        BoxList<NDIM> cells;
        if (hierarchy->getFinestLevelNumber() >= 1)
        {
            Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(1);
            cells = BoxList<NDIM>(level->getBoxes());
            cells.coarsen(level->getRatioToCoarserLevel());
        }
        return cells;
    };

    auto report = [&](const char* stage, const BoxList<NDIM>& buffered)
    {
        plog << stage << ":\n";
        for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
            const BoxArray<NDIM>& boxes = level->getBoxes();
            plog << "level " << ln << ":";
            for (int k = 0; k < boxes.size(); ++k) plog << ' ' << boxes[k];
            plog << '\n';
        }
        const BoxList<NDIM> covered = finer_level_cells();
        BoxList<NDIM> missing(buffered);
        missing.removeIntersections(covered);
        BoxList<NDIM> extra(covered);
        extra.removeIntersections(buffered);
        plog << "cells within the tag buffer: " << union_size(buffered) << '\n';
        plog << "of these, cells level 1 does not cover: " << union_size(missing) << '\n';
        plog << "cells level 1 covers outside the tag buffer: " << union_size(extra) << '\n';
    };

    // The patch layout of the coarsest level comes from the input, one patch for each box.
    const BoxArray<NDIM> level_0_boxes = test_db->getDatabaseBoxArray("level_0_boxes");
    ProcessorMapping mapping(level_0_boxes.size());
    for (int k = 0; k < level_0_boxes.size(); ++k) mapping.setProcessorAssignment(k, k % IBTK_MPI::getNodes());

    gridding->resetTagBufferingData(tag_buffer);
    gridding->makeCoarsestLevel(hierarchy, 0.0, level_0_boxes, mapping);
    gridding->makeFinerLevel(hierarchy, 0.0, true, tag_buffer);
    report("initial gridding", buffer_cells(tag_boxes));

    tbox::Array<int> tag_buffers(gridding->getMaxLevels());
    for (int ln = 0; ln < tag_buffers.size(); ++ln) tag_buffers[ln] = tag_buffer;
    // A regrid also tags the cells under the finer level before buffering.
    BoxList<NDIM> regrid_tag_boxes(tag_boxes);
    BoxList<NDIM> covered_before_regrid = finer_level_cells();
    regrid_tag_boxes.catenateItems(covered_before_regrid);
    gridding->regridAllFinerLevels(hierarchy, 0, 1.0, tag_buffers);
    report("after one regrid", buffer_cells(regrid_tag_boxes));
}
