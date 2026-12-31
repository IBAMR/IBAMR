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
#include <tbox/List.h>
#include <tbox/Logger.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <BergerRigoutsos.h>
#include <BoundaryBox.h>
#include <Box.h>
#include <BoxArray.h>
#include <BoxList.h>
#include <CartesianGridGeometry.h>
#include <CellData.h>
#include <CellIterator.h>
#include <CellVariable.h>
#include <GriddingAlgorithm.h>
#include <IntVector.h>
#include <LoadBalancer.h>
#include <Patch.h>
#include <PatchGeometry.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <RefineAlgorithm.h>
#include <RefineOperator.h>
#include <RefinePatchStrategy.h>
#include <RefineSchedule.h>
#include <StandardTagAndInitStrategy.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <string>
#include <utility>
#include <vector>

#include "../tests.h"

#include <ibtk/app_namespaces.h>

// Generate patches from tagged cells, regrid once, and check the patch layout and a ghost fill.

namespace
{
// Reports a refine stencil width, so that fills read as far into coarser levels as an operator of that width.
class StencilWidthStrategy : public RefinePatchStrategy<NDIM>
{
public:
    explicit StencilWidthStrategy(const IntVector<NDIM>& width) : d_width(width)
    {
    }

    IntVector<NDIM> getRefineOpStencilWidth() const override
    {
        return d_width;
    }

    void setPhysicalBoundaryConditions(Patch<NDIM>& /*patch*/,
                                       double /*fill_time*/,
                                       const IntVector<NDIM>& /*ghost_width_to_fill*/) override
    {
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
    IntVector<NDIM> d_width;
};

// Count the cells of the union of the boxes.
int
union_size(const BoxList<NDIM>& boxes)
{
    BoxList<NDIM> disjoint;
    for (BoxList<NDIM>::Iterator b(boxes); b; b++)
    {
        BoxList<NDIM> new_cells(b());
        new_cells.removeIntersections(disjoint);
        disjoint.catenateItems(new_cells);
    }
    return disjoint.getTotalSizeOfBoxes();
}

// Return the boxes and their periodic images by the given shift.
BoxList<NDIM>
with_periodic_images(const BoxList<NDIM>& boxes, const IntVector<NDIM>& periodic_shift)
{
    BoxList<NDIM> result(boxes);
    for (int d = 0; d < NDIM; ++d)
    {
        if (periodic_shift(d) == 0) continue;
        IntVector<NDIM> shift(0);
        shift(d) = periodic_shift(d);
        BoxList<NDIM> images;
        for (BoxList<NDIM>::Iterator b(result); b; b++)
        {
            images.appendItem(Box<NDIM>::shift(b(), shift));
            images.appendItem(Box<NDIM>::shift(b(), -shift));
        }
        result.catenateItems(images);
    }
    return result;
}

// Tag no cells. Inputs that list REFINE_BOXES also list GRADIENT_DETECTOR, so the gridding algorithm clusters the
// refine-box tags instead of using the boxes as patches.
class NoTags : public StandardTagAndInitStrategy<NDIM>
{
public:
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

    void applyGradientDetector(Pointer<BasePatchHierarchy<NDIM>> /*hierarchy*/,
                               int /*level_number*/,
                               double /*error_data_time*/,
                               int /*tag_index*/,
                               bool /*initial_time*/,
                               bool /*uses_richardson_extrapolation_too*/) override
    {
    }
};
} // namespace

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);
    Logger::getInstance()->setWarning(false);
    Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);
    Pointer<Database> input_db = app_initializer->getInputDatabase();
    Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
        "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
    Pointer<PatchHierarchy<NDIM>> hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);

    auto* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<Database> test_db = input_db->getDatabase("test");
    const IntVector<NDIM> ghosts(test_db->getInteger("ghost_width"));
    StencilWidthStrategy refine_strategy(IntVector<NDIM>(test_db->getIntegerWithDefault("refine_stencil_width", 0)));
    Pointer<CellVariable<NDIM, double>> var = new CellVariable<NDIM, double>("q");
    const int src_idx = var_db->registerVariableAndContext(var, var_db->getContext("src"), IntVector<NDIM>(0));
    const int dst_idx = var_db->registerVariableAndContext(var, var_db->getContext("dst"), ghosts);

    NoTags no_tags;
    Pointer<StandardTagAndInitialize<NDIM>> tagger = new StandardTagAndInitialize<NDIM>(
        "StandardTagAndInitialize", &no_tags, app_initializer->getComponentDatabase("StandardTagAndInitialize"));
    Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
    Pointer<LoadBalancer<NDIM>> load_balancer =
        new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
    Pointer<GriddingAlgorithm<NDIM>> gridding =
        new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                    app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                    tagger,
                                    box_generator,
                                    load_balancer);

    gridding->makeCoarsestLevel(hierarchy, 0.0);
    for (int ln = 0; gridding->levelCanBeRefined(ln); ++ln)
    {
        gridding->makeFinerLevel(hierarchy, 0.0, true, 0);
        if (!hierarchy->finerLevelExists(ln))
        {
            break;
        }
    }
    // Check the layout after the initial gridding and again after one regrid.
    auto check_layout = [&](const char* stage)
    {
        plog << stage << ":\n";
        int too_narrow = 0, outside = 0, uncovered = 0, overlapping_pairs = 0, missing_shifts = 0;
        for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
            BoxList<NDIM> domain(level->getPhysicalDomain());
            const BoxArray<NDIM>& boxes = level->getBoxes();
            plog << "level " << ln << ":";
            for (int k = 0; k < boxes.size(); ++k)
            {
                plog << ' ' << boxes[k];
                for (int d = 0; d < NDIM; ++d)
                {
                    if (boxes[k].numberCells(d) < ghosts(d))
                    {
                        ++too_narrow;
                    }
                }
                BoxList<NDIM> outside_cells(boxes[k]);
                outside_cells.removeIntersections(domain);
                outside += outside_cells.getTotalSizeOfBoxes();
                for (int j = k + 1; j < boxes.size(); ++j)
                {
                    if (boxes[k].intersects(boxes[j]))
                    {
                        ++overlapping_pairs;
                    }
                }
            }
            plog << '\n';

            // A patch within the ghost width of a periodic boundary requires the periodic shift across it, so that the
            // ghost cells on the other side are filled from its image.
            const IntVector<NDIM> periodic_shift = grid_geometry->getPeriodicShift(level->getRatio());
            const Box<NDIM> domain_box = domain.getBoundingBox();
            for (int k = 0; k < boxes.size(); ++k)
            {
                for (int d = 0; d < NDIM; ++d)
                {
                    if (periodic_shift(d) == 0) continue;
                    const bool near_lower = boxes[k].lower(d) - ghosts(d) < domain_box.lower(d);
                    const bool near_upper = boxes[k].upper(d) + ghosts(d) > domain_box.upper(d);
                    bool has_lower_shift = false, has_upper_shift = false;
                    for (tbox::List<IntVector<NDIM>>::Iterator shift(level->getShiftsForPatch(k)); shift; shift++)
                    {
                        if (shift()(d) > 0) has_lower_shift = true;
                        if (shift()(d) < 0) has_upper_shift = true;
                    }
                    if (near_lower && !has_lower_shift) ++missing_shifts;
                    if (near_upper && !has_upper_shift) ++missing_shifts;
                }
            }

            // Ghost cells beyond a periodic boundary need no boundary fill box.
            const BoxList<NDIM> image_domain = with_periodic_images(domain, periodic_shift);

            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<PatchGeometry<NDIM>> patch_geometry = patch->getPatchGeometry();
                BoxList<NDIM> exterior(Box<NDIM>::grow(patch->getBox(), ghosts));
                exterior.removeIntersections(image_domain);
                for (int codim = 1; codim <= NDIM; ++codim)
                {
                    const tbox::Array<BoundaryBox<NDIM>>& bdry_boxes = patch_geometry->getCodimensionBoundaries(codim);
                    for (int k = 0; k < bdry_boxes.size(); ++k)
                    {
                        exterior.removeIntersections(
                            patch_geometry->getBoundaryFillBox(bdry_boxes[k], patch->getBox(), ghosts));
                    }
                }
                uncovered += exterior.getTotalSizeOfBoxes();
            }
        }
        if (too_narrow > 0)
        {
            plog << "patch directions narrower than the ghost width: " << too_narrow << '\n';
        }

        // Each level must cover the next finer level, coarsened, and its proper nesting buffer inside the domain,
        // with periodic images across periodic boundaries.
        int not_covered = 0, buffer_not_covered = 0;
        for (int ln = 1; ln <= hierarchy->getFinestLevelNumber(); ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
            Pointer<PatchLevel<NDIM>> coarser_level = hierarchy->getPatchLevel(ln - 1);
            const BoxList<NDIM> coarser_boxes(coarser_level->getBoxes());
            BoxList<NDIM> under(level->getBoxes());
            under.coarsen(level->getRatioToCoarserLevel());
            BoxList<NDIM> buffer(under);
            buffer.grow(IntVector<NDIM>(gridding->getProperNestingBuffer(ln - 1)));
            buffer = with_periodic_images(buffer, grid_geometry->getPeriodicShift(coarser_level->getRatio()));
            buffer.intersectBoxes(BoxList<NDIM>(coarser_level->getPhysicalDomain()));
            under.removeIntersections(coarser_boxes);
            buffer.removeIntersections(coarser_boxes);
            not_covered += union_size(under);
            buffer_not_covered += union_size(buffer);
        }
        const std::vector<std::pair<std::string, int>> counts = {
            { "patch cells outside the domain", outside },
            { "overlapping patch pairs", overlapping_pairs },
            { "patch sides within the ghost width of a periodic boundary without a shift across it", missing_shifts },
            { "patch cells, coarsened, that the next coarser level does not cover", not_covered },
            { "proper nesting buffer cells that the next coarser level does not cover", buffer_not_covered },
            { "ghost cells outside the domain that no boundary fill box covers", IBTK_MPI::sumReduction(uncovered) }
        };
        for (const auto& [name, count] : counts)
        {
            if (count != 0)
            {
                TBOX_ERROR("main():\n"
                           << "  " << stage << ": " << name << ": " << count << "\n");
            }
        }

        // Allocate data only for the ghost fill, after the checks above accept the patches.
        const double src_value = 1.0, not_set = -1.0e3;
        for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
            level->allocatePatchData(src_idx);
            level->allocatePatchData(dst_idx);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<CellData<NDIM, double>> src_data = patch->getPatchData(src_idx);
                Pointer<CellData<NDIM, double>> dst_data = patch->getPatchData(dst_idx);
                src_data->fillAll(src_value);
                dst_data->fillAll(not_set);
            }
        }

        Pointer<RefineOperator<NDIM>> refine_op = grid_geometry->lookupRefineOperator(var, "CONSTANT_REFINE");
        int cells_not_set = 0;
        for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
            RefineAlgorithm<NDIM> refine_alg;
            refine_alg.registerRefine(dst_idx, src_idx, dst_idx, ln > 0 ? refine_op : Pointer<RefineOperator<NDIM>>());
            refine_alg.createSchedule(level, level, ln - 1, hierarchy, &refine_strategy)->fillData(0.0);

            // Ghost cells beyond a periodic boundary are filled from periodic images.
            const BoxList<NDIM> image_domain = with_periodic_images(BoxList<NDIM>(level->getPhysicalDomain()),
                                                                    grid_geometry->getPeriodicShift(level->getRatio()));
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<CellData<NDIM, double>> dst_data = patch->getPatchData(dst_idx);
                for (CellIterator<NDIM> c(dst_data->getGhostBox()); c; c++)
                {
                    if (image_domain.contains(c()) && (*dst_data)(c()) == not_set)
                    {
                        ++cells_not_set;
                    }
                }
            }
        }
        cells_not_set = IBTK_MPI::sumReduction(cells_not_set);
        if (cells_not_set != 0)
        {
            TBOX_ERROR("main():\n"
                       << "  " << stage << ": cells in the domain or its periodic images that the fill did not set: "
                       << cells_not_set << "\n");
        }
        for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
        {
            hierarchy->getPatchLevel(ln)->deallocatePatchData(src_idx);
            hierarchy->getPatchLevel(ln)->deallocatePatchData(dst_idx);
        }
    };
    check_layout("initial gridding");
    // Buffer the tags by one cell, so the regrid grows the layout.
    tbox::Array<int> tag_buffer(gridding->getMaxLevels());
    for (int ln = 0; ln < tag_buffer.size(); ++ln)
    {
        tag_buffer[ln] = 1;
    }
    gridding->regridAllFinerLevels(hierarchy, 0, 1.0, tag_buffer);
    check_layout("after one regrid");
}
