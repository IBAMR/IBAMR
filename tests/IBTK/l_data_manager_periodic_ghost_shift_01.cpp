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

// Spreads a force from fixed Lagrangian points through LDataManager on a two-level, doubly periodic hierarchy in which
// the ghost box of one level-1 patch crosses a periodic boundary that the patch does not touch. Compares the result on
// each patch with the reference: the force spread from the points and from all their periodic images. All points lie
// in a patch that touches the boundary, so the test does not depend on how IBSAMRAI2 fills ghost cells from a patch
// that ends near a periodic boundary without touching it.
//
// With the test key compare_position_array_overloads, the test also interpolates and spreads the nodes on each patch
// through the position-array overloads of LEInteractor, with the periodic offsets of the index set, and reports whether
// the results equal those of the LIndexSetData overloads bitwise.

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

#include <tbox/PIO.h>
#include <tbox/Pointer.h>

#include <BergerRigoutsos.h>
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
#include <cstring>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include <ibtk/app_namespaces.h>

namespace
{
// Points on one level.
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
        if (level_number != d_lag_ln)
        {
            return 0;
        }
        unsigned int count = 0;
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(level_number);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            const Box<NDIM>& patch_box = level->getPatch(p())->getBox();
            for (const IBTK::Point& X : d_points)
            {
                const CellIndex<NDIM> cell_idx =
                    IndexUtilities::getAssignedCellIndex(X, hierarchy->getGridGeometry(), level->getRatio());
                if (patch_box.contains(cell_idx))
                {
                    ++count;
                }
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
        if (level_number != d_lag_ln)
        {
            return;
        }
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
        if (level_number != d_lag_ln)
        {
            return 0;
        }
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
                if (!patch_box.contains(cell_idx))
                {
                    continue;
                }
                const int local_petsc_idx = static_cast<int>(local_node_count + local_index_offset);
                const int global_petsc_idx = local_petsc_idx + static_cast<int>(global_index_offset);
                ++local_node_count;
                for (int d = 0; d < NDIM; ++d)
                {
                    X_array[local_petsc_idx][d] = d_points[k][d];
                    U_array[local_petsc_idx][d] = 0.0;
                }
                if (!index_data->isElement(cell_idx))
                {
                    index_data->appendItemPointer(cell_idx, new LNodeSet());
                }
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
class LDataManagerTagAndInit : public StandardTagAndInitStrategy<NDIM>
{
public:
    explicit LDataManagerTagAndInit(LDataManager* l_data_manager) : d_l_data_manager(l_data_manager)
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

} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);
        const std::string kernel = "IB_6";
        const int gcw = 4;
        // Points in the outermost layer of fine cells of refine box B, next to the upper x boundary.
        const std::vector<IBTK::Point> points = { IBTK::Point(0.9921875, 0.390625),
                                                  IBTK::Point(0.9921875, 0.515625),
                                                  IBTK::Point(0.9921875, 0.640625) };
        const int n_points = static_cast<int>(points.size());

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);

        // The test registers the Lagrangian data and the force variable before gridding, so that the descriptor's
        // largest ghost width includes theirs.
        LDataManager* const l_data_manager =
            LDataManager::getManager("LDataManager", kernel, kernel, false, IntVector<NDIM>(gcw), false);
        l_data_manager->registerLInitStrategy(new PointInitializer(points, 1));
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<VariableContext> ctx = var_db->getContext("l_data_manager_periodic_ghost_shift_01");
        Pointer<hier::Variable<NDIM>> f_var = new SideVariable<NDIM, double>("f");
        const int f_idx = var_db->registerVariableAndContext(f_var, ctx, IntVector<NDIM>(gcw));

        LDataManagerTagAndInit strategy(l_data_manager);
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
        gridding_algorithm->makeFinerLevel(patch_hierarchy, 0.0, true, 0);
        const int ln = patch_hierarchy->getFinestLevelNumber();
        if (ln != 1)
        {
            TBOX_ERROR("main():\n"
                       << "  expected two levels, found " << ln + 1 << "\n");
        }
        for (int k = 0; k <= ln; ++k)
        {
            patch_hierarchy->getPatchLevel(k)->allocatePatchData(f_idx, 0.0);
        }

        // As IBHierarchyIntegrator does after the initial gridding: this fills the ghost cells of the Lagrangian
        // index data and caches the periodic shifts.
        l_data_manager->beginDataRedistribution();
        l_data_manager->endDataRedistribution();

        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
        const int n_patches = level->getNumberOfPatches();
        // With more than one process, the fine patches must not share one owner, so that ghost nodes arrive through
        // LSet::unpackStream().
        if (IBTK_MPI::getNodes() > 1)
        {
            bool split = false;
            for (int pn = 1; pn < n_patches; ++pn)
            {
                split = split || level->getMappingForPatch(pn) != level->getMappingForPatch(0);
            }
            if (!split)
            {
                TBOX_ERROR("main():\n"
                           << "  every patch on level " << ln << " is on process " << level->getMappingForPatch(0)
                           << "\n");
            }
        }
        const double* const x_lo = grid_geometry->getXLower();
        const double* const x_up = grid_geometry->getXUpper();
        const int lnode_idx = l_data_manager->getLNodePatchDescriptorIndex();

        // Every point and its eight periodic images, with the force of the point.
        std::vector<double> X_img, Q_img;
        for (int k = 0; k < n_points; ++k)
        {
            for (int s0 = -1; s0 <= 1; ++s0)
            {
                for (int s1 = -1; s1 <= 1; ++s1)
                {
                    const int s[NDIM] = { s0, s1 };
                    for (int d = 0; d < NDIM; ++d)
                    {
                        X_img.push_back(points[k][d] + s[d] * (x_up[d] - x_lo[d]));
                        Q_img.push_back(force_value(k, d));
                    }
                }
            }
        }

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

        // The l2 norms of the spread force and of the reference on each patch interior, and their largest difference.
        std::vector<double> norm_sq(2 * n_patches, 0.0), max_diff(n_patches, 0.0), max_ref(n_patches, 0.0);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            const int pn = p();
            Pointer<Patch<NDIM>> patch = level->getPatch(pn);
            const Box<NDIM>& patch_box = patch->getBox();
            Pointer<LNodeSetData> idx_data = patch->getPatchData(lnode_idx);
            Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_idx);
            Pointer<SideData<NDIM, double>> ref_data =
                new SideData<NDIM, double>(patch_box, 1, f_data->getGhostCellWidth());
            ref_data->fillAll(0.0);
            // The reference points are already in their periodic images.
            LEInteractor::spread(ref_data,
                                 Q_img,
                                 NDIM,
                                 X_img,
                                 NDIM,
                                 LEInteractor::no_periodic_offsets(),
                                 patch,
                                 idx_data->getGhostBox(),
                                 kernel);
            for (int axis = 0; axis < NDIM; ++axis)
            {
                for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch_box, axis)); b; b++)
                {
                    const SideIndex<NDIM> si(b(), axis, SideIndex<NDIM>::Lower);
                    norm_sq[2 * pn] += (*f_data)(si) * (*f_data)(si);
                    norm_sq[2 * pn + 1] += (*ref_data)(si) * (*ref_data)(si);
                    max_diff[pn] = std::max(max_diff[pn], std::abs((*f_data)(si) - (*ref_data)(si)));
                    max_ref[pn] = std::max(max_ref[pn], std::abs((*ref_data)(si)));
                }
            }
        }
        IBTK_MPI::sumReduction(norm_sq.data(), 2 * n_patches);
        IBTK_MPI::maxReduction(max_diff.data(), n_patches);
        IBTK_MPI::maxReduction(max_ref.data(), n_patches);

        plog << "kernel " << kernel << " level " << ln << " patches " << n_patches << '\n';
        for (int pn = 0; pn < n_patches; ++pn)
        {
            plog << "patch " << level->getBoxes()[pn] << ": spread force l2 norm " << std::sqrt(norm_sq[2 * pn])
                 << ", reference l2 norm " << std::sqrt(norm_sq[2 * pn + 1]) << '\n';
        }
        plog.flush();
        for (int pn = 0; pn < n_patches; ++pn)
        {
            if (!std::isfinite(norm_sq[2 * pn]) || !std::isfinite(norm_sq[2 * pn + 1]) ||
                max_diff[pn] > 1.0e-12 * max_ref[pn])
            {
                TBOX_ERROR("main():\n"
                           << "  the spread force differs from the reference on the patch with box "
                           << level->getBoxes()[pn] << ": largest difference " << max_diff[pn]
                           << ", largest reference value " << max_ref[pn] << "\n");
            }
        }

        Pointer<Database> test_db = app_initializer->getInputDatabase()->isDatabase("test") ?
                                        app_initializer->getInputDatabase()->getDatabase("test") :
                                        Pointer<Database>(nullptr);
        if (test_db && test_db->getBoolWithDefault("compare_position_array_overloads", false))
        {
            // The nodes of each patch, with the periodic offset of each node taken from the index set, go through
            // the position-array overloads. The LIndexSetData overloads read the same nodes from the ghosted arrays.
            boost::multi_array_ref<double, 2>& X_ghosted = *X_data->getGhostedLocalFormVecArray();
            boost::multi_array_ref<double, 2>& F_ghosted = *F_data->getGhostedLocalFormVecArray();
            std::vector<double> mismatches(2, 0.0);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<LNodeSetData> idx_data = patch->getPatchData(lnode_idx);
                Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_idx);
                const Box<NDIM>& box = idx_data->getGhostBox();
                const std::vector<int>& local_indices = idx_data->getLocalPETScIndices();
                const std::vector<double>& X_shift = idx_data->getPeriodicShifts();
                const std::size_t n_nodes = local_indices.size();
                TBOX_ASSERT(X_shift.size() == NDIM * n_nodes);
                std::vector<double> X_pos(NDIM * n_nodes), Q_pos(NDIM * n_nodes);
                for (std::size_t k = 0; k < n_nodes; ++k)
                {
                    for (int d = 0; d < NDIM; ++d)
                    {
                        X_pos[NDIM * k + d] = X_ghosted.data()[NDIM * local_indices[k] + d];
                        Q_pos[NDIM * k + d] = F_ghosted.data()[NDIM * local_indices[k] + d];
                    }
                }

                // Interpolation.
                std::vector<double> Q_local(X_ghosted.num_elements(), 0.0);
                LEInteractor::interpolate(
                    Q_local.data(), NDIM, X_ghosted.data(), NDIM, idx_data, f_data, patch, box, kernel);
                std::vector<double> Q_interp(NDIM * n_nodes, 0.0);
                LEInteractor::interpolate(Q_interp, NDIM, X_pos, NDIM, X_shift, f_data, patch, box, kernel);
                for (std::size_t k = 0; k < n_nodes; ++k)
                {
                    for (int d = 0; d < NDIM; ++d)
                    {
                        if (std::memcmp(&Q_interp[NDIM * k + d], &Q_local[NDIM * local_indices[k] + d], sizeof(double)))
                        {
                            mismatches[0] += 1.0;
                        }
                    }
                }

                // Spreading.
                Pointer<SideData<NDIM, double>> spread_idx =
                    new SideData<NDIM, double>(patch->getBox(), 1, f_data->getGhostCellWidth());
                Pointer<SideData<NDIM, double>> spread_pos =
                    new SideData<NDIM, double>(patch->getBox(), 1, f_data->getGhostCellWidth());
                spread_idx->fillAll(0.0);
                spread_pos->fillAll(0.0);
                LEInteractor::spread(
                    spread_idx, F_ghosted.data(), NDIM, X_ghosted.data(), NDIM, idx_data, patch, box, kernel);
                LEInteractor::spread(spread_pos, Q_pos, NDIM, X_pos, NDIM, X_shift, patch, box, kernel);
                for (int axis = 0; axis < NDIM; ++axis)
                {
                    const std::size_t n_values = SideGeometry<NDIM>::toSideBox(spread_idx->getGhostBox(), axis).size();
                    if (std::memcmp(
                            spread_idx->getPointer(axis), spread_pos->getPointer(axis), n_values * sizeof(double)))
                    {
                        mismatches[1] += 1.0;
                    }
                }
            }
            X_data->restoreArrays();
            F_data->restoreArrays();
            IBTK_MPI::sumReduction(mismatches.data(), 2);
            plog << "position array overloads: interpolation " << (mismatches[0] == 0.0 ? "equal" : "different")
                 << ", spreading " << (mismatches[1] == 0.0 ? "equal" : "different") << '\n';
            plog.flush();
        }
    }
} // main
