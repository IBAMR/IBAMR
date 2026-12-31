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

#include <ibamr/IBInstrumentPanel.h>
#include <ibamr/IBRedundantInitializer.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/LDataManager.h>

#include <tbox/MemoryDatabase.h>
#include <tbox/Pointer.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CellData.h>
#include <CellVariable.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <SideData.h>
#include <SideVariable.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <map>
#include <string>
#include <utility>
#include <vector>

#include <ibamr/app_namespaces.h>

// Read two square flow meters in the lower and upper boundaries of the domain, for a uniform velocity normal to the
// meters and a uniform pressure. Both meters must report the same flow and the same pressures.

namespace
{
constexpr int N_CORNERS = 4;

void
init_structure(const unsigned int& /*strct_num*/,
               const int& level_number,
               int& num_vertices,
               std::vector<IBTK::Point>& vertex_posn,
               void* ctx)
{
    num_vertices = 0;
    vertex_posn.clear();
    if (level_number != 0) return;
    const auto* const grid_geometry = static_cast<const CartesianGridGeometry<NDIM>*>(ctx);
    for (const double z : { grid_geometry->getXLower()[2], grid_geometry->getXUpper()[2] })
    {
        vertex_posn.emplace_back(0.25, 0.25, z);
        vertex_posn.emplace_back(0.75, 0.25, z);
        vertex_posn.emplace_back(0.75, 0.75, z);
        vertex_posn.emplace_back(0.25, 0.75, z);
    }
    num_vertices = static_cast<int>(vertex_posn.size());
}

void
init_instrumentation(const unsigned int& /*strct_num*/,
                     const int& /*level_number*/,
                     std::vector<std::string>& instrument_names,
                     std::map<int, std::pair<int, int>>& instrument_spec,
                     void* /*ctx*/)
{
    instrument_names = { "lower", "upper" };
    for (int k = 0; k < 2 * N_CORNERS; ++k)
    {
        instrument_spec[k] = std::make_pair(k / N_CORNERS, k % N_CORNERS);
    }
}
} // namespace

int
main(int argc, char** argv)
{
    IBTK::IBTKInit ibtk_init(argc, argv);
    Logger::getInstance()->setWarning(false);
    Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);

    Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
        "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
    Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
    Pointer<StandardTagAndInitialize<NDIM>> error_detector = new StandardTagAndInitialize<NDIM>(
        "StandardTagAndInitialize", nullptr, app_initializer->getComponentDatabase("StandardTagAndInitialize"));
    Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
    Pointer<LoadBalancer<NDIM>> load_balancer =
        new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
    Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
        new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                    app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                    error_detector,
                                    box_generator,
                                    load_balancer);

    // Create the variables before the levels, since the levels depend on the ghost cell widths.
    auto* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> ctx = var_db->getContext("context");
    const IntVector<NDIM> ghosts(1);
    const int u_idx = var_db->registerVariableAndContext(new SideVariable<NDIM, double>("u"), ctx, ghosts);
    const int p_idx = var_db->registerVariableAndContext(new CellVariable<NDIM, double>("p"), ctx, ghosts);
    IBTK::LDataManager* const l_data_manager = IBTK::LDataManager::getManager("LDataManager", "IB_4", "IB_4");

    gridding_algorithm->makeCoarsestLevel(patch_hierarchy, 0.0);
    for (int ln = 0; gridding_algorithm->levelCanBeRefined(ln); ++ln)
    {
        gridding_algorithm->makeFinerLevel(patch_hierarchy, 0.0, /*initial_time*/ true, /*tag_buffer*/ 0);
    }
    const int finest_ln = patch_hierarchy->getFinestLevelNumber();

    Pointer<Database> initializer_db = new MemoryDatabase("initializer_db");
    initializer_db->putInteger("max_levels", finest_ln + 1);
    Pointer<IBAMR::IBRedundantInitializer> ib_initializer =
        new IBAMR::IBRedundantInitializer("IBRedundantInitializer", initializer_db);
    ib_initializer->setStructureNamesOnLevel(0, { "meters" });
    ib_initializer->registerInitStructureFunction(init_structure, grid_geometry.getPointer());
    ib_initializer->registerInitInstrumentationFunction(init_instrumentation);
    ib_initializer->init();
    l_data_manager->registerLInitStrategy(ib_initializer);
    l_data_manager->setPatchHierarchy(patch_hierarchy);
    l_data_manager->setPatchLevels(0, finest_ln);
    for (int ln = 0; ln <= finest_ln; ++ln)
    {
        l_data_manager->initializeLevelData(
            patch_hierarchy, ln, 0.0, gridding_algorithm->levelCanBeRefined(ln), /*initial_time*/ true);
    }
    l_data_manager->resetHierarchyConfiguration(patch_hierarchy, 0, finest_ln);

    for (int ln = 0; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
        level->allocatePatchData(u_idx, 0.0);
        level->allocatePatchData(p_idx, 0.0);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_idx);
            u_data->fillAll(0.0);
            u_data->getArrayData(2).fillAll(1.0);
            Pointer<CellData<NDIM, double>> p_data = patch->getPatchData(p_idx);
            p_data->fillAll(1.0);
        }
    }

    // readInstrumentData() writes the values of the meters to the log file.
    IBAMR::IBInstrumentPanel instrument_panel("IBInstrumentPanel", new MemoryDatabase("instrument_panel_db"));
    instrument_panel.initializeHierarchyDependentData(patch_hierarchy, l_data_manager, 0, 0.0);
    instrument_panel.readInstrumentData(u_idx, p_idx, patch_hierarchy, l_data_manager, 0, 0.0);
}
