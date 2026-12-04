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

// Spreads a force from fixed Lagrangian points through LDataManager on a two-level, doubly periodic hierarchy. The
// index ghost box of one level-1 patch crosses a periodic boundary that the patch does not touch. Compares the result
// with the same kernel applied to the points and their periodic images. All points lie next to one boundary, because
// IBSAMRAI2 fills the matching ghost cells at the opposite boundary only if the source patch touches that boundary.

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/IndexUtilities.h>
#include <ibtk/LData.h>
#include <ibtk/LDataManager.h>
#include <ibtk/LEInteractor.h>
#include <ibtk/LInitStrategy.h>
#include <ibtk/LMesh.h>
#include <ibtk/LNode.h>
#include <ibtk/LNodeSet.h>
#include <ibtk/LNodeSetData.h>
#include <ibtk/RobinPhysBdryPatchStrategy.h>

#include <tbox/Logger.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>

#include <BergerRigoutsos.h>
#include <BoxList.h>
#include <CartesianGridGeometry.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideIndex.h>
#include <SideVariable.h>
#include <StandardTagAndInitStrategy.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include <ibtk/app_namespaces.h>

static_assert(NDIM == 2, "two-dimensional test");

namespace
{
// Points on one level, read from the input.
class PointInitializer : public LInitStrategy
{
public:
    PointInitializer(std::vector<IBTK::Point> points, const int lag_ln) : d_points(std::move(points)), d_lag_ln(lag_ln)
    {
    }

    bool getLevelHasLagrangianData(const int level_number, const bool /*can_be_refined*/) const override
    {
        return level_number == d_lag_ln;
    }

    bool getIsAllLagrangianDataInDomain(Pointer<PatchHierarchy<NDIM>> /*hierarchy*/) const override
    {
        return true;
    }

    unsigned int computeGlobalNodeCountOnPatchLevel(Pointer<PatchHierarchy<NDIM>> /*hierarchy*/,
                                                    const int level_number,
                                                    const double /*init_data_time*/,
                                                    const bool /*can_be_refined*/,
                                                    const bool /*initial_time*/) override
    {
        return level_number == d_lag_ln ? static_cast<unsigned int>(d_points.size()) : 0;
    }

    unsigned int computeLocalNodeCountOnPatchLevel(Pointer<PatchHierarchy<NDIM>> hierarchy,
                                                   const int level_number,
                                                   const double /*init_data_time*/,
                                                   const bool /*can_be_refined*/,
                                                   const bool /*initial_time*/) override
    {
        if (level_number != d_lag_ln) return 0;
        unsigned int count = 0;
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(level_number);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            const Box<NDIM>& patch_box = level->getPatch(p())->getBox();
            for (const IBTK::Point& X : d_points)
            {
                const CellIndex<NDIM> cell_idx =
                    IndexUtilities::getAssignedCellIndex(X, hierarchy->getGridGeometry(), level->getRatio());
                if (patch_box.contains(cell_idx)) ++count;
            }
        }
        return count;
    }

    void initializeStructureIndexingOnPatchLevel(std::map<int, std::string>& strct_id_to_strct_name_map,
                                                 std::map<int, std::pair<int, int>>& strct_id_to_lag_idx_range_map,
                                                 const int level_number,
                                                 const double /*init_data_time*/,
                                                 const bool /*can_be_refined*/,
                                                 const bool /*initial_time*/,
                                                 LDataManager* /*l_data_manager*/) override
    {
        if (level_number != d_lag_ln) return;
        strct_id_to_strct_name_map[0] = "points";
        strct_id_to_lag_idx_range_map[0] = std::make_pair(0, static_cast<int>(d_points.size()));
    }

    unsigned int initializeDataOnPatchLevel(const int lag_node_index_idx,
                                            const unsigned int global_index_offset,
                                            const unsigned int local_index_offset,
                                            Pointer<LData> X_data,
                                            Pointer<LData> U_data,
                                            Pointer<PatchHierarchy<NDIM>> hierarchy,
                                            const int level_number,
                                            const double /*init_data_time*/,
                                            const bool /*can_be_refined*/,
                                            const bool /*initial_time*/,
                                            LDataManager* /*l_data_manager*/) override
    {
        if (level_number != d_lag_ln) return 0;
        boost::multi_array_ref<double, 2>& X_array = *X_data->getLocalFormVecArray();
        boost::multi_array_ref<double, 2>& U_array = *U_data->getLocalFormVecArray();
        unsigned int local_node_count = 0;
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(level_number);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<LNodeSetData> index_data = patch->getPatchData(lag_node_index_idx);
            const Box<NDIM>& patch_box = patch->getBox();
            for (std::size_t k = 0; k < d_points.size(); ++k)
            {
                const CellIndex<NDIM> cell_idx =
                    IndexUtilities::getAssignedCellIndex(d_points[k], hierarchy->getGridGeometry(), level->getRatio());
                if (!patch_box.contains(cell_idx)) continue;
                const int local_petsc_idx = static_cast<int>(local_node_count + local_index_offset);
                const int global_petsc_idx = local_petsc_idx + static_cast<int>(global_index_offset);
                ++local_node_count;
                for (int d = 0; d < NDIM; ++d)
                {
                    X_array[local_petsc_idx][d] = d_points[k][d];
                    U_array[local_petsc_idx][d] = 0.0;
                }
                if (!index_data->isElement(cell_idx)) index_data->appendItemPointer(cell_idx, new LNodeSet());
                LNodeSet* const node_set = index_data->getItem(cell_idx);
                node_set->push_back(new LNode(static_cast<int>(k), global_petsc_idx, local_petsc_idx));
            }
        }
        X_data->restoreArrays();
        U_data->restoreArrays();
        return local_node_count;
    }

    void tagCellsForInitialRefinement(Pointer<PatchHierarchy<NDIM>> /*hierarchy*/,
                                      const int /*level_number*/,
                                      const double /*error_data_time*/,
                                      const int /*tag_index*/) override
    {
    }

private:
    std::vector<IBTK::Point> d_points;
    int d_lag_ln;
};

// Forwards level initialization to LDataManager as IBMethod does; sets no tags, so the input's refine boxes are the
// only tags.
class LDataStrategy : public StandardTagAndInitStrategy<NDIM>
{
public:
    explicit LDataStrategy(LDataManager* l_data_manager) : d_l_data_manager(l_data_manager)
    {
    }

    void initializeLevelData(Pointer<BasePatchHierarchy<NDIM>> hierarchy,
                             const int level_number,
                             const double init_data_time,
                             const bool can_be_refined,
                             const bool initial_time,
                             Pointer<BasePatchLevel<NDIM>> old_level,
                             const bool allocate_data) override
    {
        d_l_data_manager->setPatchHierarchy(hierarchy);
        d_l_data_manager->setPatchLevels(0, hierarchy->getFinestLevelNumber());
        d_l_data_manager->initializeLevelData(
            hierarchy, level_number, init_data_time, can_be_refined, initial_time, old_level, allocate_data);
    }

    void resetHierarchyConfiguration(Pointer<BasePatchHierarchy<NDIM>> hierarchy,
                                     const int coarsest_level,
                                     const int finest_level) override
    {
        d_l_data_manager->setPatchHierarchy(hierarchy);
        d_l_data_manager->setPatchLevels(0, hierarchy->getFinestLevelNumber());
        d_l_data_manager->resetHierarchyConfiguration(hierarchy, coarsest_level, finest_level);
    }

    void applyGradientDetector(Pointer<BasePatchHierarchy<NDIM>> /*hierarchy*/,
                               const int /*level_number*/,
                               const double /*error_data_time*/,
                               const int /*tag_index*/,
                               const bool /*initial_time*/,
                               const bool /*uses_richardson_extrapolation_too*/) override
    {
    }

private:
    LDataManager* d_l_data_manager;
};

double
force_value(const int k, const int d)
{
    return d == 0 ? 1.0 + 0.125 * k : 2.0 - 0.0625 * k;
}

// Integer counts, summed over patches and ranks.
enum
{
    COL_EXPECTED,
    COL_FOUND,
    COL_MATCHED,
    COL_BAD_CACHED,
    COL_BAD_OFFSET,
    COL_N_INT_FIELDS
};
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    Logger::getInstance()->setWarning(false);
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        Pointer<Database> test_db = input_db->getDatabase("test");
        const std::string kernel = test_db->getString("kernel");
        const int gcw = test_db->getInteger("ghost_width");
        const int tag_buffer = test_db->getInteger("tag_buffer");
        const int n_points = test_db->getArraySize("points_x");
        if (test_db->getArraySize("points_y") != n_points) TBOX_ERROR("points_x and points_y differ in length\n");
        std::vector<double> px(n_points), py(n_points);
        test_db->getDoubleArray("points_x", px.data(), n_points);
        test_db->getDoubleArray("points_y", py.data(), n_points);
        std::vector<IBTK::Point> points(n_points);
        for (int k = 0; k < n_points; ++k) points[k] = IBTK::Point(px[k], py[k]);

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);

        // The test registers the Lagrangian data and the force variable before gridding, so that the descriptor's
        // largest ghost width includes theirs.
        LDataManager* const l_data_manager =
            LDataManager::getManager("LDataManager", kernel, kernel, false, IntVector<NDIM>(gcw), false);
        l_data_manager->registerLInitStrategy(new PointInitializer(points, 1));
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<VariableContext> ctx = var_db->getContext("l_data_manager_periodic_spread_01");
        Pointer<hier::Variable<NDIM>> f_var = new SideVariable<NDIM, double>("f");
        const int f_idx = var_db->registerVariableAndContext(f_var, ctx, IntVector<NDIM>(gcw));

        LDataStrategy strategy(l_data_manager);
        Pointer<StandardTagAndInitialize<NDIM>> error_detector = new StandardTagAndInitialize<NDIM>(
            "StandardTagAndInitialize", &strategy, app_initializer->getComponentDatabase("StandardTagAndInitialize"));
        Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
        Pointer<LoadBalancer<NDIM>> load_balancer =
            new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
        Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
            new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                        app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                        error_detector,
                                        box_generator,
                                        load_balancer,
                                        false);

        gridding_algorithm->makeCoarsestLevel(patch_hierarchy, 0.0);
        for (int ln = 0; gridding_algorithm->levelCanBeRefined(ln); ++ln)
        {
            gridding_algorithm->makeFinerLevel(patch_hierarchy, 0.0, true, tag_buffer);
            if (!patch_hierarchy->finerLevelExists(ln)) break;
        }
        const int ln = patch_hierarchy->getFinestLevelNumber();
        if (ln != 1) TBOX_ERROR("expected two levels, found " << ln + 1 << "\n");
        for (int k = 0; k <= ln; ++k) patch_hierarchy->getPatchLevel(k)->allocatePatchData(f_idx, 0.0);

        // As IBHierarchyIntegrator does after the initial gridding: this fills the ghost cells of the Lagrangian
        // index data and caches the periodic shifts.
        l_data_manager->beginDataRedistribution();
        l_data_manager->endDataRedistribution();

        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
        const int n_patches = level->getNumberOfPatches();
        const IntVector<NDIM>& ratio = level->getRatio();
        const IntVector<NDIM> period = grid_geometry->getPeriodicShift(ratio);
        const Box<NDIM> domain = BoxList<NDIM>(level->getPhysicalDomain()).getBoundingBox();
        const double* const x_lo = grid_geometry->getXLower();
        const double* const x_up = grid_geometry->getXUpper();
        double h[NDIM], length[NDIM];
        for (int d = 0; d < NDIM; ++d)
        {
            h[d] = grid_geometry->getDx()[d] / ratio(d);
            length[d] = x_up[d] - x_lo[d];
        }
        const int lnode_idx = l_data_manager->getLNodePatchDescriptorIndex();

        // The shift, in cells, that a ghost cell's index implies.
        auto implied_offset = [&](const hier::Index<NDIM>& i)
        {
            IntVector<NDIM> o(0);
            for (int d = 0; d < NDIM; ++d)
            {
                if (i(d) < domain.lower(d)) o(d) = -period(d);
                if (i(d) > domain.upper(d)) o(d) = period(d);
            }
            return o;
        };

        // Every point and its eight periodic images, with the force of the point.
        std::vector<double> X_img, Q_img;
        std::vector<std::vector<int>> image_cells;
        for (int k = 0; k < n_points; ++k)
        {
            for (int s0 = -1; s0 <= 1; ++s0)
            {
                for (int s1 = -1; s1 <= 1; ++s1)
                {
                    const int s[NDIM] = { s0, s1 };
                    std::vector<int> key(1 + NDIM);
                    key[0] = k;
                    for (int d = 0; d < NDIM; ++d)
                    {
                        const double Y = points[k][d] + s[d] * length[d];
                        X_img.push_back(Y);
                        Q_img.push_back(force_value(k, d));
                        key[1 + d] = domain.lower(d) + static_cast<int>(std::floor((Y - x_lo[d]) / h[d]));
                    }
                    if (s0 != 0 || s1 != 0) image_cells.push_back(key);
                }
            }
        }

        // Count the node entries across the boundary in each patch's ghost cells.
        std::vector<int> ints(COL_N_INT_FIELDS, 0);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<LNodeSetData> idx_data = patch->getPatchData(lnode_idx);
            const Box<NDIM>& ghost_box = idx_data->getGhostBox();
            int* const row = ints.data();

            std::set<std::vector<int>> expected;
            for (const std::vector<int>& key : image_cells)
            {
                const hier::Index<NDIM> c(key[1], key[2]);
                if (ghost_box.contains(c) && !domain.contains(c)) expected.insert(key);
            }
            row[COL_EXPECTED] += static_cast<int>(expected.size());

            // The order of this loop is the order of LIndexSetData::cacheLocalIndices().
            const std::vector<double>& cached = idx_data->getPeriodicShifts();
            std::size_t n = 0;
            for (LNodeSetData::SetIterator it(*idx_data); it; it++)
            {
                const hier::Index<NDIM>& i = it.getIndex();
                const LNodeSet& node_set = *it;
                const IntVector<NDIM> implied = implied_offset(i);
                const bool across = !domain.contains(i);
                for (const auto& node : node_set)
                {
                    if (across)
                    {
                        ++row[COL_FOUND];
                        const std::vector<int> key = { node->getLagrangianIndex(), i(0), i(1) };
                        if (expected.count(key)) ++row[COL_MATCHED];
                        if (node_set.getPeriodicOffset() != implied) ++row[COL_BAD_OFFSET];
                    }
                    if (NDIM * (n + 1) > cached.size()) TBOX_ERROR("fewer cached shifts than node entries\n");
                    for (int d = 0; d < NDIM; ++d)
                    {
                        if (std::abs(cached[NDIM * n + d] - implied(d) * h[d]) > 1.0e-12 * length[d])
                        {
                            ++row[COL_BAD_CACHED];
                            break;
                        }
                    }
                    ++n;
                }
            }
            if (NDIM * n != cached.size()) TBOX_ERROR("cached shifts and node entries differ in number\n");
        }

        IBTK_MPI::sumReduction(ints.data(), static_cast<int>(ints.size()));
        plog << "kernel " << kernel << " level " << ln << " patches " << n_patches << '\n'
             << "entries across the periodic boundary expected: " << ints[COL_EXPECTED] << '\n'
             << "entries across the periodic boundary found: " << ints[COL_FOUND] << '\n'
             << "found entries that are expected: " << ints[COL_MATCHED] << '\n'
             << "cached shifts that differ from the implied shift: " << ints[COL_BAD_CACHED] << '\n'
             << "recorded offsets that differ from the implied shift: " << ints[COL_BAD_OFFSET] << '\n';
        plog.flush();

        // Spread through LDataManager.
        for (int k = 0; k <= ln; ++k)
        {
            Pointer<PatchLevel<NDIM>> lev = patch_hierarchy->getPatchLevel(k);
            for (PatchLevel<NDIM>::Iterator p(lev); p; p++)
            {
                Pointer<Patch<NDIM>> patch = lev->getPatch(p());
                Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_idx);
                f_data->fillAll(0.0);
            }
        }
        Pointer<LData> X_data = l_data_manager->getLData(LDataManager::POSN_DATA_NAME, ln);
        Pointer<LData> F_data = l_data_manager->createLData("F", ln, NDIM);
        {
            boost::multi_array_ref<double, 2>& F_array = *F_data->getLocalFormVecArray();
            for (const LNode* const node : l_data_manager->getLMesh(ln)->getLocalNodes())
            {
                for (int d = 0; d < NDIM; ++d)
                {
                    F_array[node->getLocalPETScIndex()][d] = force_value(node->getLagrangianIndex(), d);
                }
            }
            F_data->restoreArrays();
        }
        RobinPhysBdryPatchStrategy* const no_bdry_op = nullptr;
        l_data_manager->spread(f_idx, F_data, X_data, no_bdry_op, ln);

        // Compare with the reference on the patch interiors.
        double max_ref_level = 0.0;
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            Pointer<LNodeSetData> idx_data = patch->getPatchData(lnode_idx);
            double max_ref = 0.0, max_diff = 0.0;
            Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_idx);
            Pointer<SideData<NDIM, double>> ref_data =
                new SideData<NDIM, double>(patch_box, 1, f_data->getGhostCellWidth());
            ref_data->fillAll(0.0);
            LEInteractor::spread(ref_data, Q_img, NDIM, X_img, NDIM, patch, idx_data->getGhostBox(), kernel);
            for (int axis = 0; axis < NDIM; ++axis)
            {
                for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch_box, axis)); b; b++)
                {
                    const SideIndex<NDIM> si(b(), axis, SideIndex<NDIM>::Lower);
                    max_ref = std::max(max_ref, std::abs((*ref_data)(si)));
                    max_diff = std::max(max_diff, std::abs((*f_data)(si) - (*ref_data)(si)));
                }
            }
            if (max_diff > 1.0e-12 * max_ref)
            {
                TBOX_ERROR("the spread force differs from the reference on the patch with box "
                           << patch_box << ": largest difference " << max_diff << ", largest reference value "
                           << max_ref << "\n");
            }
            max_ref_level = std::max(max_ref_level, max_ref);
        }
        IBTK_MPI::maxReduction(&max_ref_level, 1);
        if (max_ref_level == 0.0) TBOX_ERROR("the reference spread force is zero on the level\n");
        if (ints[COL_FOUND] != ints[COL_EXPECTED] || ints[COL_MATCHED] != ints[COL_FOUND] ||
            ints[COL_BAD_CACHED] != 0 || ints[COL_BAD_OFFSET] != 0)
        {
            TBOX_ERROR("the entries across the periodic boundary or their periodic shifts are wrong; see the counts\n");
        }
    }
} // main
