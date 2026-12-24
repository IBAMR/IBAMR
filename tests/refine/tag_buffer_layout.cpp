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
#include <ibtk/HierarchyIntegrator.h>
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
#include <LoadBalanceStrategy.h>
#include <LoadBalancer.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <ProcessorMapping.h>
#include <StandardTagAndInitialize.h>

#include <string>
#include <vector>

#include <ibtk/app_namespaces.h>

// Tag a few cells of a coarsest level with a given patch layout, let a HierarchyIntegrator build and regrid the
// hierarchy, and check that the next finer level covers exactly the cells within the tag buffer of a tag. The
// efficiency tolerance is so close to 1 that the finer level covers exactly the buffered tags, so the result shows
// whether buffering depends on the patch layout.

namespace
{
// Count the cells of the union of the boxes.
int
union_size(const BoxList<NDIM>& boxes)
{
    BoxList<NDIM> disjoint;
    for (BoxList<NDIM>::Iterator b(boxes); b; b++)
    {
        BoxList<NDIM> box(b());
        box.removeIntersections(disjoint);
        disjoint.catenateItems(box);
    }
    return disjoint.getTotalSizeOfBoxes();
}

// An integrator with no data that tags the given cells of the coarsest level.
class TagCellsIntegrator : public HierarchyIntegrator
{
public:
    TagCellsIntegrator(const std::string& object_name,
                       Pointer<Database> input_db,
                       const std::vector<hier::Index<NDIM>>& cells)
        : HierarchyIntegrator(object_name, input_db, /*register_for_restart*/ false), d_cells(cells)
    {
    }

    void initializeHierarchyIntegrator(Pointer<PatchHierarchy<NDIM>> /*hierarchy*/,
                                       Pointer<GriddingAlgorithm<NDIM>> /*gridding_alg*/) override
    {
    }

protected:
    void integrateHierarchySpecialized(double /*current_time*/, double /*new_time*/, int /*cycle_num*/) override
    {
    }

    void applyGradientDetectorSpecialized(Pointer<BasePatchHierarchy<NDIM>> hierarchy,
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

// Give the coarsest level one patch for each of the given boxes, and balance finer levels with a LoadBalancer.
class FixedCoarsestLayout : public LoadBalanceStrategy<NDIM>
{
public:
    FixedCoarsestLayout(const BoxArray<NDIM>& level_0_boxes, Pointer<LoadBalancer<NDIM>> load_balancer)
        : d_level_0_boxes(level_0_boxes), d_load_balancer(load_balancer)
    {
    }

    bool getLoadBalanceDependsOnPatchData(int level_number) const override
    {
        return d_load_balancer->getLoadBalanceDependsOnPatchData(level_number);
    }

    void loadBalanceBoxes(BoxArray<NDIM>& out_boxes,
                          ProcessorMapping& mapping,
                          const BoxList<NDIM>& in_boxes,
                          const Pointer<PatchHierarchy<NDIM>> hierarchy,
                          const int level_number,
                          const BoxArray<NDIM>& physical_domain,
                          const IntVector<NDIM>& ratio_to_hierarchy_level_zero,
                          const IntVector<NDIM>& min_size,
                          const IntVector<NDIM>& max_size,
                          const IntVector<NDIM>& cut_factor,
                          const IntVector<NDIM>& bad_interval) const override
    {
        if (level_number == 0)
        {
            out_boxes = d_level_0_boxes;
            mapping.setMappingSize(d_level_0_boxes.size());
            for (int k = 0; k < d_level_0_boxes.size(); ++k)
            {
                mapping.setProcessorAssignment(k, k % IBTK_MPI::getNodes());
            }
            return;
        }
        d_load_balancer->loadBalanceBoxes(out_boxes,
                                          mapping,
                                          in_boxes,
                                          hierarchy,
                                          level_number,
                                          physical_domain,
                                          ratio_to_hierarchy_level_zero,
                                          min_size,
                                          max_size,
                                          cut_factor,
                                          bad_interval);
    }

private:
    BoxArray<NDIM> d_level_0_boxes;
    Pointer<LoadBalancer<NDIM>> d_load_balancer;
};
} // namespace

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);
    Pointer<Database> input_db = app_initializer->getInputDatabase();
    Pointer<Database> test_db = input_db->getDatabase("test");
    const tbox::Array<int> cell_indices = test_db->getIntegerArray("tagged_cells");
    std::vector<hier::Index<NDIM>> tagged_cells(cell_indices.size() / NDIM);
    for (unsigned int k = 0; k < tagged_cells.size(); ++k)
    {
        for (int d = 0; d < NDIM; ++d) tagged_cells[k](d) = cell_indices[NDIM * k + d];
    }

    Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
        "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
    Pointer<PatchHierarchy<NDIM>> hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);

    Pointer<Database> integrator_db = app_initializer->getComponentDatabase("TagCellsIntegrator");
    const int tag_buffer = integrator_db->getIntegerArray("tag_buffer")[0];
    Pointer<TagCellsIntegrator> integrator = new TagCellsIntegrator("TagCellsIntegrator", integrator_db, tagged_cells);
    Pointer<StandardTagAndInitialize<NDIM>> tagger = new StandardTagAndInitialize<NDIM>(
        "StandardTagAndInitialize", integrator, app_initializer->getComponentDatabase("StandardTagAndInitialize"));
    Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
    // The patch layout of the coarsest level comes from the input, one patch for each box.
    Pointer<LoadBalancer<NDIM>> load_balancer =
        new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
    Pointer<FixedCoarsestLayout> layout =
        new FixedCoarsestLayout(test_db->getDatabaseBoxArray("level_0_boxes"), load_balancer);
    Pointer<GriddingAlgorithm<NDIM>> gridding = new GriddingAlgorithm<NDIM>(
        "GriddingAlgorithm", app_initializer->getComponentDatabase("GriddingAlgorithm"), tagger, box_generator, layout);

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

    integrator->initializePatchHierarchy(hierarchy, gridding);
    report("initial gridding", buffer_cells(tag_boxes));

    // HierarchyIntegrator clears the tags before tagging, so a regrid buffers only the tagged cells.
    integrator->regridHierarchy();
    report("after one regrid", buffer_cells(tag_boxes));
}
