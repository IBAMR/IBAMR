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
#include <ibtk/IndexUtilities.h>
#include <ibtk/LData.h>
#include <ibtk/LDataManager.h>
#include <ibtk/LInitStrategy.h>
#include <ibtk/LMesh.h>
#include <ibtk/LNode.h>
#include <ibtk/LNodeSetData.h>

#include <tbox/Pointer.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <StandardTagAndInitialize.h>

#include <array>
#include <sstream>
#include <vector>

#include "../tests.h"

#include <ibtk/app_namespaces.h>

// Move one-node structures with LDataManager::displaceLagrangianStructure() or
// LDataManager::reinitLagrangianStructure() after a redistribution, redistribute again, and print how many local
// copies of each node exist on all ranks, its owner, and its position.

namespace
{
constexpr int N_MARKERS = 4;

std::array<IBTK::Point, N_MARKERS>
get_initial_positions()
{
    return { IBTK::Point(0.49, 0.49), IBTK::Point(0.51, 0.49), IBTK::Point(0.49, 0.51), IBTK::Point(0.51, 0.51) };
}

// Each marker is its own structure.
class FourPointInitializer : public IBTK::LInitStrategy
{
public:
    bool getLevelHasLagrangianData(int level_number, bool /*can_be_refined*/) const override
    {
        return level_number == 0;
    }

    bool getIsAllLagrangianDataInDomain(Pointer<PatchHierarchy<NDIM>> /*hierarchy*/) const override
    {
        return true;
    }

    unsigned int computeGlobalNodeCountOnPatchLevel(Pointer<PatchHierarchy<NDIM>> /*hierarchy*/,
                                                    int level_number,
                                                    double /*init_data_time*/,
                                                    bool /*can_be_refined*/,
                                                    bool /*initial_time*/) override
    {
        return level_number == 0 ? N_MARKERS : 0;
    }

    unsigned int computeLocalNodeCountOnPatchLevel(Pointer<PatchHierarchy<NDIM>> hierarchy,
                                                   int level_number,
                                                   double /*init_data_time*/,
                                                   bool /*can_be_refined*/,
                                                   bool /*initial_time*/) override
    {
        if (level_number != 0)
        {
            return 0;
        }
        unsigned int count = 0;
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(level_number);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            const Box<NDIM>& patch_box = level->getPatch(p())->getBox();
            for (const IBTK::Point& X : d_X)
            {
                if (patch_box.contains(
                        IndexUtilities::getAssignedCellIndex(X, hierarchy->getGridGeometry(), level->getRatio())))
                {
                    ++count;
                }
            }
        }
        return count;
    }

    void initializeStructureIndexingOnPatchLevel(std::map<int, std::string>& strct_id_to_strct_name_map,
                                                 std::map<int, std::pair<int, int>>& strct_id_to_lag_idx_range_map,
                                                 int level_number,
                                                 double /*init_data_time*/,
                                                 bool /*can_be_refined*/,
                                                 bool /*initial_time*/,
                                                 IBTK::LDataManager* /*l_data_manager*/) override
    {
        if (level_number != 0)
        {
            return;
        }
        for (int k = 0; k < N_MARKERS; ++k)
        {
            strct_id_to_strct_name_map[k] = "marker_" + std::to_string(k);
            strct_id_to_lag_idx_range_map[k] = std::make_pair(k, k + 1);
        }
    }

    unsigned int initializeDataOnPatchLevel(int lag_node_index_idx,
                                            unsigned int global_index_offset,
                                            unsigned int local_index_offset,
                                            Pointer<IBTK::LData> X_data,
                                            Pointer<IBTK::LData> /*U_data*/,
                                            Pointer<PatchHierarchy<NDIM>> hierarchy,
                                            int level_number,
                                            double /*init_data_time*/,
                                            bool /*can_be_refined*/,
                                            bool /*initial_time*/,
                                            IBTK::LDataManager* /*l_data_manager*/) override
    {
        if (level_number != 0)
        {
            return 0;
        }
        boost::multi_array_ref<double, 2>& X_array = *X_data->getLocalFormVecArray();
        unsigned int local_node_count = 0;
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(level_number);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<IBTK::LNodeSetData> index_data = patch->getPatchData(lag_node_index_idx);
            for (int k = 0; k < N_MARKERS; ++k)
            {
                const CellIndex<NDIM> cell_idx =
                    IndexUtilities::getAssignedCellIndex(d_X[k], hierarchy->getGridGeometry(), level->getRatio());
                if (!patch->getBox().contains(cell_idx))
                {
                    continue;
                }
                const int local_petsc_idx = static_cast<int>(local_index_offset + local_node_count);
                const int global_petsc_idx = static_cast<int>(global_index_offset + local_node_count);
                ++local_node_count;
                for (int d = 0; d < NDIM; ++d)
                {
                    X_array[local_petsc_idx][d] = d_X[k][d];
                }
                if (!index_data->isElement(cell_idx))
                {
                    index_data->appendItemPointer(cell_idx, new IBTK::LNodeSet());
                }
                index_data->getItem(cell_idx)->push_back(new IBTK::LNode(k, global_petsc_idx, local_petsc_idx));
            }
        }
        X_data->restoreArrays();
        return local_node_count;
    }

private:
    const std::array<IBTK::Point, N_MARKERS> d_X = get_initial_positions();
};

// Print the number of local copies of each marker summed over all ranks, the rank that owns it, and its position.
void
print_marker_data(IBTK::LDataManager* l_data_manager, const std::string& label)
{
    std::array<int, N_MARKERS> counts{};
    std::array<double, 3 * N_MARKERS> data{};
    Pointer<IBTK::LData> X_data = l_data_manager->getLData(IBTK::LDataManager::POSN_DATA_NAME, 0);
    boost::multi_array_ref<double, 2>& X_array = *X_data->getLocalFormVecArray();
    for (IBTK::LNode* node : l_data_manager->getLMesh(0)->getLocalNodes())
    {
        const int idx = node->getLagrangianIndex();
        const int local_idx = node->getLocalPETScIndex();
        for (int d = 0; d < NDIM; ++d)
        {
            data[3 * idx + d] += X_array[local_idx][d];
        }
        data[3 * idx + 2] += IBTK_MPI::getRank();
        ++counts[idx];
    }
    X_data->restoreArrays();
    IBTK_MPI::sumReduction(counts.data(), N_MARKERS);
    IBTK_MPI::sumReduction(data.data(), 3 * N_MARKERS);

    std::ostringstream out;
    out << label << '\n';
    for (int k = 0; k < N_MARKERS; ++k)
    {
        out << "  index = " << k << " count = " << counts[k] << " rank = " << data[3 * k + 2] << " X = " << data[3 * k]
            << ", " << data[3 * k + 1] << '\n';
    }
    plog << out.str();
}
} // namespace

int
main(int argc, char** argv)
{
    IBTK::IBTKInit ibtk_init(argc, argv);
    Logger::getInstance()->setWarning(false);
    Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);
    const bool reinitialize = app_initializer->getInputDatabase()->getDatabase("test")->getBool("reinitialize");
    if (IBTK_MPI::getNodes() != 2)
    {
        TBOX_ERROR("This test must be run with exactly 2 MPI processes.\n");
    }

    Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
        "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
    Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
    Pointer<StandardTagAndInitialize<NDIM>> error_detector =
        new StandardTagAndInitialize<NDIM>("StandardTagAndInitialize", nullptr, Pointer<Database>(nullptr));
    Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
    Pointer<LoadBalancer<NDIM>> load_balancer =
        new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
    Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
        new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                    app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                    error_detector,
                                    box_generator,
                                    load_balancer);
    gridding_algorithm->makeCoarsestLevel(patch_hierarchy, 0.0);

    IBTK::LDataManager* const l_data_manager =
        IBTK::LDataManager::getManager("LDataManagerMoveStructures01", "IB_4", "IB_4");
    l_data_manager->registerLInitStrategy(new FourPointInitializer());
    l_data_manager->setPatchHierarchy(patch_hierarchy);
    l_data_manager->setPatchLevels(0, 0);
    l_data_manager->initializeLevelData(patch_hierarchy, 0, 0.0, false, true);
    l_data_manager->resetHierarchyConfiguration(patch_hierarchy, 0, 0);

    // Redistribute first, so that the ghost regions of the index data contain copies of the nodes, as after a regrid.
    l_data_manager->beginDataRedistribution(0, 0);
    l_data_manager->endDataRedistribution(0, 0);
    auto X_exact = get_initial_positions();
    print_marker_data(l_data_manager, "before moving");

    // Move the markers left of x = 0.5: marker 0 to another patch of the same rank, and marker 2 to the other rank.
    for (int k = 0; k < N_MARKERS; ++k)
    {
        if (X_exact[k][0] > 0.5)
        {
            continue;
        }
        const IBTK::Vector dX = (k == 0) ? IBTK::Vector(0.0, 0.04) : IBTK::Vector(0.04, 0.0);
        X_exact[k] += dX;
        if (reinitialize)
        {
            l_data_manager->reinitLagrangianStructure(X_exact[k], k, 0);
        }
        else
        {
            l_data_manager->displaceLagrangianStructure(dX, k, 0);
        }
    }
    l_data_manager->beginDataRedistribution(0, 0);
    l_data_manager->endDataRedistribution(0, 0);
    print_marker_data(l_data_manager, "after moving");
}
