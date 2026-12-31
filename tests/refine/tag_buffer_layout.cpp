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

#include <tbox/Database.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>

#include <BergerRigoutsos.h>
#include <BoxArray.h>
#include <CartesianGridGeometry.h>
#include <CellData.h>
#include <GriddingAlgorithm.h>
#include <Index.h>
#include <IntVector.h>
#include <LoadBalancer.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <StandardTagAndInitialize.h>

#include <string>

#include <ibtk/app_namespaces.h>

// Tag one cell of the coarsest level, let a HierarchyIntegrator build and regrid the hierarchy, and print the patch
// layouts. The efficiency tolerance is so close to 1 that level 1 covers exactly the cells within the tag buffer of the
// tagged cell, whatever the patches of the coarsest level are.

namespace
{
// An integrator with no data that tags the given cell of the coarsest level.
class TagCellIntegrator : public HierarchyIntegrator
{
public:
    TagCellIntegrator(const std::string& object_name, Pointer<Database> input_db, const hier::Index<NDIM>& cell)
        : HierarchyIntegrator(object_name, input_db, /*register_for_restart*/ false), d_cell(cell)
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
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(level_number);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<CellData<NDIM, int>> tag_data = patch->getPatchData(tag_index);
            if (patch->getBox().contains(d_cell)) (*tag_data)(d_cell) = 1;
        }
    }

private:
    hier::Index<NDIM> d_cell;
};
} // namespace

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);
    Pointer<Database> input_db = app_initializer->getInputDatabase();
    hier::Index<NDIM> tagged_cell;
    input_db->getDatabase("test")->getIntegerArray("tagged_cell", &tagged_cell(0), NDIM);

    Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
        "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
    Pointer<PatchHierarchy<NDIM>> hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
    Pointer<TagCellIntegrator> integrator = new TagCellIntegrator(
        "TagCellIntegrator", app_initializer->getComponentDatabase("TagCellIntegrator"), tagged_cell);
    Pointer<StandardTagAndInitialize<NDIM>> tagger = new StandardTagAndInitialize<NDIM>(
        "StandardTagAndInitialize", integrator, app_initializer->getComponentDatabase("StandardTagAndInitialize"));
    Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
    Pointer<LoadBalancer<NDIM>> load_balancer =
        new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
    Pointer<GriddingAlgorithm<NDIM>> gridding =
        new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                    app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                    tagger,
                                    box_generator,
                                    load_balancer);

    auto print_layout = [&](const char* stage)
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
    };

    integrator->initializePatchHierarchy(hierarchy, gridding);
    print_layout("initial gridding");
    integrator->regridHierarchy();
    print_layout("after one regrid");
}
