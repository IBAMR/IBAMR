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
#include <ibtk/CCPoissonBoxRelaxationFACOperator.h>
#include <ibtk/CCPoissonLevelRelaxationFACOperator.h>
#include <ibtk/CCPoissonPointRelaxationFACOperator.h>
#include <ibtk/CellNoCornersFillPattern.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/PoissonFACPreconditionerStrategy.h>
#include <ibtk/SCPoissonPointRelaxationFACOperator.h>
#include <ibtk/SideNoCornersFillPattern.h>

#include <tbox/Array.h>
#include <tbox/MemoryDatabase.h>
#include <tbox/Pointer.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CellVariable.h>
#include <GriddingAlgorithm.h>
#include <HierarchyDataOpsManager.h>
#include <HierarchyDataOpsReal.h>
#include <LoadBalancer.h>
#include <LocationIndexRobinBcCoefs.h>
#include <PoissonSpecifications.h>
#include <ProcessorMapping.h>
#include <SAMRAIVectorReal.h>
#include <SideVariable.h>
#include <StandardTagAndInitStrategy.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "../coarse_fine_ghost_values.h"

#include <ibtk/app_namespaces.h>

using namespace coarse_fine_ghost_values;

namespace
{
// Allocates the test data on the levels that the gridding algorithm makes. A level that a regrid leaves in place
// retains its data.
class KeepLevelStrategy : public StandardTagAndInitStrategy<NDIM>
{
public:
    std::vector<int> data_idxs;

    void initializeLevelData(const Pointer<BasePatchHierarchy<NDIM>> hierarchy,
                             const int level_number,
                             const double /*init_data_time*/,
                             const bool /*can_be_refined*/,
                             const bool /*initial_time*/,
                             const Pointer<BasePatchLevel<NDIM>> /*old_level*/ = Pointer<BasePatchLevel<NDIM>>(nullptr),
                             const bool allocate_data = true) override
    {
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = hierarchy;
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(level_number);
        if (allocate_data)
        {
            for (const int idx : data_idxs)
            {
                if (!level->checkAllocated(idx))
                {
                    level->allocatePatchData(idx);
                }
            }
        }
    }

    bool canKeepUnchangedLevels() const override
    {
        return true;
    }

    void initializeKeptLevelData(const Pointer<BasePatchHierarchy<NDIM>> /*hierarchy*/,
                                 const int /*level_number*/,
                                 const double /*init_data_time*/,
                                 const bool /*can_be_refined*/) override
    {
    }

    void resetHierarchyConfiguration(const Pointer<BasePatchHierarchy<NDIM>> /*hierarchy*/,
                                     const int /*coarsest_level*/,
                                     const int /*finest_level*/) override
    {
    }

    void applyGradientDetector(const Pointer<BasePatchHierarchy<NDIM>> /*hierarchy*/,
                               const int /*level_number*/,
                               const double /*error_data_time*/,
                               const int /*tag_index*/,
                               const bool /*initial_time*/,
                               const bool /*uses_richardson_extrapolation_too*/) override
    {
    }
};

// Compare bit for bit the values of the data with indices u_idx and w_idx on the ghost cells (faces) of the patches of
// level ln that lie outside the physical domain, or, for side data, on a face of its boundary. Return the number of
// entries compared on all processes. Stop with an error at the first difference.
int
compare_physical_ghost_values(Pointer<PatchHierarchy<NDIM>> hierarchy,
                              const int ln,
                              const int u_idx,
                              const int w_idx,
                              const std::string& name)
{
    Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
    const FineLevel fine = make_fine_level(hierarchy, hierarchy->getGridGeometry(), ln);

    int count = 0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const bool is_cell = is_cell_data(patch, u_idx);
        const int depth_count = data_depth(patch, u_idx);
        for (const int axis : data_axes(is_cell))
        {
            const Box<NDIM> interior = index_box(patch->getBox(), axis);
            for_each_index(ghost_index_box(patch, u_idx, axis),
                           axis,
                           [&](const int ax, const hier::Index<NDIM>& i)
                           {
                               if (interior.contains(i))
                               {
                                   return;
                               }
                               // A cell is physical if it lies outside of the domain; a face, if one of the two cells
                               // that it separates does.
                               bool physical = !in_boxes(fine.domain, -1, i);
                               if (ax >= 0)
                               {
                                   hier::Index<NDIM> j = i;
                                   j(ax) -= 1;
                                   physical = physical || !in_boxes(fine.domain, -1, j);
                               }
                               if (!physical)
                               {
                                   return;
                               }
                               for (int depth = 0; depth < depth_count; ++depth)
                               {
                                   const double u = get_value(patch, u_idx, ax, i, depth);
                                   const double w = get_value(patch, w_idx, ax, i, depth);
                                   ++count;
                                   if (!same_bits(u, w))
                                   {
                                       std::ostringstream os;
                                       os << std::setprecision(17) << "index (" << i(0);
                                       for (int d = 1; d < NDIM; ++d)
                                       {
                                           os << "," << i(d);
                                       }
                                       os << ") depth " << depth << " of patch " << p() << " has " << u << " and " << w;
                                       TBOX_ERROR("compare_physical_ghost_values():\n"
                                                  << "  " << name << ": physical ghost value of "
                                                  << (is_cell ? std::string("cell data") :
                                                                "side data of axis " + std::to_string(ax))
                                                  << " differs at " << os.str() << "\n");
                                   }
                               }
                           });
        }
    }
    return IBTK_MPI::sumReduction(count);
}
} // namespace

// Compare the coarse-fine ghost values that the smoothers of the FAC preconditioner strategies set with the values that
// the ghost cell fill of the residual sets, after a prolongation and a post-smoothing sweep and after a pre-smoothing
// sweep from zero followed by a post-smoothing sweep. With num_sweeps > 1, compare instead the ghost values after the
// last of several sweeps with the values that the fills at the start of that sweep set from the interior after the
// sweep before it, also after a regrid that leaves the fine level in place (keep_level), and with Neumann walls
// (robin).
int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "fac_coarse_fine_ghost_values.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        Pointer<Database> test_db = input_db->getDatabase("test");

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        const int num_sweeps = test_db->getIntegerWithDefault("num_sweeps", 1);
        // The comparison of several sweeps uses zero-slope Robin walls until the smoothers extend the coarse data at
        // Dirichlet walls as the residual fill does.
        const bool robin = test_db->getBoolWithDefault("robin", false);
        const bool keep_level = test_db->getBoolWithDefault("keep_level", false);
        KeepLevelStrategy keep_level_strategy;
        Pointer<StandardTagAndInitialize<NDIM>> error_detector =
            new StandardTagAndInitialize<NDIM>("StandardTagAndInitialize",
                                               keep_level ? &keep_level_strategy : nullptr,
                                               app_initializer->getComponentDatabase("StandardTagAndInitialize"));
        Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
        Pointer<LoadBalancer<NDIM>> load_balancer =
            new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
        Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
            new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                        app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                        error_detector,
                                        box_generator,
                                        load_balancer);
        const bool is_cell = test_db->getString("centering") == "CELL";
        const int ghost_width = test_db->getIntegerWithDefault("ghost_width", 1);
        const int depth = test_db->getIntegerWithDefault("depth", 1);

        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<VariableContext> ctx = var_db->getContext("CTX");
        Pointer<Variable<NDIM>> u_var, f_var, w_var, a_var, s_var;
        if (is_cell)
        {
            u_var = new CellVariable<NDIM, double>("u", depth);
            f_var = new CellVariable<NDIM, double>("f", depth);
            w_var = new CellVariable<NDIM, double>("w", depth);
            a_var = new CellVariable<NDIM, double>("a", depth);
            s_var = new CellVariable<NDIM, double>("s", depth);
        }
        else
        {
            u_var = new SideVariable<NDIM, double>("u", depth);
            f_var = new SideVariable<NDIM, double>("f", depth);
            w_var = new SideVariable<NDIM, double>("w", depth);
            a_var = new SideVariable<NDIM, double>("a", depth);
            s_var = new SideVariable<NDIM, double>("s", depth);
        }
        const int u_idx = var_db->registerVariableAndContext(u_var, ctx, IntVector<NDIM>(ghost_width));
        const int f_idx = var_db->registerVariableAndContext(f_var, ctx, IntVector<NDIM>(ghost_width));
        const int w_idx = var_db->registerVariableAndContext(w_var, ctx, IntVector<NDIM>(ghost_width));
        const int a_idx = var_db->registerVariableAndContext(a_var, ctx, IntVector<NDIM>(ghost_width));
        const int s_idx = var_db->registerVariableAndContext(s_var, ctx, IntVector<NDIM>(ghost_width));
        keep_level_strategy.data_idxs = { u_idx, f_idx, w_idx, a_idx, s_idx };

        gridding_algorithm->makeCoarsestLevel(hierarchy, 0.0);
        if (keep_level)
        {
            // The gridding algorithm makes the fine level from the tags in the input.
            gridding_algorithm->makeFinerLevel(hierarchy, 0.0, true, 1);
            if (!hierarchy->finerLevelExists(0))
            {
                TBOX_ERROR("fac_coarse_fine_ghost_values: the gridding algorithm made no fine level\n");
            }
        }
        else
        {
            // The fine level has the given boxes, spread over the processes.
            const tbox::Array<tbox::DatabaseBox> db_boxes = test_db->getDatabaseBoxArray("fine_boxes");
            const tbox::Array<int> ratio_values = test_db->getIntegerArray("ref_ratio");
            IntVector<NDIM> ratio;
            for (int d = 0; d < NDIM; ++d)
            {
                ratio(d) = ratio_values[ratio_values.size() == 1 ? 0 : d];
            }
            BoxArray<NDIM> fine_boxes(db_boxes.size());
            ProcessorMapping mapping(db_boxes.size());
            for (int k = 0; k < db_boxes.size(); ++k)
            {
                fine_boxes[k] = Box<NDIM>(db_boxes[k]);
                mapping.setProcessorAssignment(k, k % IBTK_MPI::getNodes());
            }
            hierarchy->makeNewPatchLevel(1, ratio, fine_boxes, mapping);
            for (int ln = 0; ln <= 1; ++ln)
            {
                Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
                for (const int idx : keep_level_strategy.data_idxs)
                {
                    level->allocatePatchData(idx);
                }
            }
        }

        // The error satisfies homogeneous Dirichlet (or, with robin, zero-slope) conditions on the physical boundary.
        std::vector<std::unique_ptr<LocationIndexRobinBcCoefs<NDIM>>> bc_storage;
        std::vector<RobinBcCoefStrategy<NDIM>*> bc_coefs;
        for (int d = 0; d < (is_cell ? depth : NDIM); ++d)
        {
            bc_storage.push_back(std::make_unique<LocationIndexRobinBcCoefs<NDIM>>("bc_coefs", nullptr));
            for (int location = 0; location < 2 * NDIM; ++location)
            {
                if (robin)
                {
                    bc_storage.back()->setBoundarySlope(location, 0.0);
                }
                else
                {
                    bc_storage.back()->setBoundaryValue(location, 0.0);
                }
            }
            bc_coefs.push_back(bc_storage.back().get());
        }
        PoissonSpecifications poisson_spec("poisson_spec");
        poisson_spec.setCZero();
        poisson_spec.setDConstant(1.0);

        SAMRAIVectorReal<NDIM, double> u_vec("u_vec", hierarchy, 0, 1), f_vec("f_vec", hierarchy, 0, 1);
        SAMRAIVectorReal<NDIM, double> a_vec("a_vec", hierarchy, 0, 1), s_vec("s_vec", hierarchy, 0, 1);
        u_vec.addComponent(u_var, u_idx);
        f_vec.addComponent(f_var, f_idx);
        a_vec.addComponent(a_var, a_idx);
        s_vec.addComponent(s_var, s_idx);
        Pointer<HierarchyDataOpsReal<NDIM, double>> ops =
            HierarchyDataOpsManager<NDIM>::getManager()->getOperationsDouble(u_var, hierarchy, true);

        // The operators, with their names.
        Pointer<Database> op_db = new MemoryDatabase("op_db");
        op_db->putString("coarse_solver_type", "PATCH_GAUSS_SEIDEL");
        Pointer<Database> level_op_db = new MemoryDatabase("level_op_db");
        std::vector<std::pair<std::string, Pointer<PoissonFACPreconditionerStrategy>>> operators;
        if (is_cell)
        {
            operators.emplace_back("point relaxation",
                                   new CCPoissonPointRelaxationFACOperator("cc_point", op_db, "cc_point_"));
            operators.emplace_back("box relaxation", new CCPoissonBoxRelaxationFACOperator("cc_box", op_db, "cc_box_"));
            operators.emplace_back("level relaxation",
                                   new CCPoissonLevelRelaxationFACOperator("cc_level", level_op_db, "cc_level_"));
        }
        else
        {
            operators.emplace_back("point relaxation",
                                   new SCPoissonPointRelaxationFACOperator("sc_point", op_db, "sc_point_"));
        }

        // The ghost cell fill of the residual of the operators, without coarsening.
        Pointer<VariableFillPattern<NDIM>> fill_pattern;
        if (is_cell)
        {
            fill_pattern = new CellNoCornersFillPattern(1, /*overwrite_interior*/ false);
        }
        else
        {
            fill_pattern = new SideNoCornersFillPattern(1, /*overwrite_interior*/ false);
        }
        using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
        const InterpolationTransactionComponent w_comp(
            w_idx, "NONE", /*use_cf_bdry_interpolation*/ true, "NONE", "LINEAR", false, bc_coefs, fill_pattern);

        for (auto& entry : operators)
        {
            const std::string& name = entry.first;
            Pointer<PoissonFACPreconditionerStrategy> op = entry.second;
            op->setPoissonSpecifications(poisson_spec);
            op->setPhysicalBcCoefs(bc_coefs);
            op->setSolutionTime(0.0);
            op->setTimeInterval(0.0, 1.0);
            op->initializeOperatorState(u_vec, f_vec);
            HierarchyGhostCellInterpolation w_fill;
            w_fill.initializeOperatorState(w_comp, hierarchy, 0, 1);
            w_fill.setHomogeneousBc(true);

            // With several sweeps, the state u before a post-smoothing step is copied to a and s. After num_sweeps - 1
            // sweeps of a and num_sweeps sweeps of s, the ghost values of s are those that the fills at the start of
            // the last sweep set from the interior of a.
            auto compare_sweeps = [&](const std::string& step, const std::string& suffix)
            {
                ops->copyData(a_idx, u_idx, /*interior_only*/ false);
                ops->copyData(s_idx, u_idx, /*interior_only*/ false);
                op->smoothError(a_vec, f_vec, 1, num_sweeps - 1, /*performing_pre_sweeps*/ false, true);
                op->smoothError(s_vec, f_vec, 1, num_sweeps, /*performing_pre_sweeps*/ false, true);
                ops->copyData(w_idx, a_idx, /*interior_only*/ false);
                w_fill.fillData(0.0);
                const std::string label = name + " " + step + suffix;
                const int num_coarse_fine = compare_coarse_fine_ghost_values(hierarchy, 1, s_idx, w_idx, label);
                plog << name << ": " << step << ", sweep " << num_sweeps << ", compares " << num_coarse_fine
                     << " coarse-fine";
                // The level relaxation smoother sets no physical ghost values; its level solver applies the boundary
                // conditions.
                if (name != "level relaxation")
                {
                    plog << " and " << compare_physical_ghost_values(hierarchy, 1, s_idx, w_idx, label) << " physical";
                }
                plog << " ghost values" << suffix << "\n";
            };

            auto run_scenarios = [&](const std::string& suffix)
            {
                // A prolongation and a post-smoothing sweep.
                set_coarse_fine_ghost_test_data(hierarchy, u_idx, 0.0);
                set_coarse_fine_ghost_test_data(hierarchy, f_idx, 1.0);
                op->prolongErrorAndCorrect(u_vec, u_vec, 1);
                if (num_sweeps > 1)
                {
                    compare_sweeps("post-smoothing", suffix);
                }
                else
                {
                    ops->copyData(w_idx, u_idx, /*interior_only*/ false);
                    op->smoothError(
                        u_vec, f_vec, 1, 1, /*performing_pre_sweeps*/ false, /*performing_post_sweeps*/ true);
                    w_fill.fillData(0.0);
                    plog << name << ": post-smoothing compares "
                         << compare_coarse_fine_ghost_values(
                                hierarchy, 1, u_idx, w_idx, name + " post-smoothing" + suffix)
                         << " coarse-fine ghost values" << suffix << "\n";
                }

                // Pre-smoothing from zero, then a post-smoothing sweep; the coarse correction is zero.
                u_vec.setToScalar(0.0, /*interior_only*/ false);
                set_coarse_fine_ghost_test_data(hierarchy, f_idx, 1.0);
                op->smoothError(u_vec, f_vec, 1, 1, /*performing_pre_sweeps*/ true, /*performing_post_sweeps*/ false);
                if (num_sweeps > 1)
                {
                    compare_sweeps("zero-start smoothing", suffix);
                }
                else
                {
                    ops->copyData(w_idx, u_idx, /*interior_only*/ false);
                    op->smoothError(
                        u_vec, f_vec, 1, 1, /*performing_pre_sweeps*/ false, /*performing_post_sweeps*/ true);
                    w_fill.fillData(0.0);
                    plog << name << ": zero-start smoothing compares "
                         << compare_coarse_fine_ghost_values(
                                hierarchy, 1, u_idx, w_idx, name + " zero-start smoothing" + suffix)
                         << " coarse-fine ghost values" << suffix << "\n";
                }
            };

            run_scenarios("");

            if (keep_level)
            {
                // A regrid that leaves level 1 in place, then the reuse of the operators.
                Pointer<PatchLevel<NDIM>> level_before = hierarchy->getPatchLevel(1);
                tbox::Array<int> tag_buffer(gridding_algorithm->getMaxLevels());
                for (int ln = 0; ln < tag_buffer.size(); ++ln)
                {
                    tag_buffer[ln] = 1;
                }
                gridding_algorithm->regridAllFinerLevels(hierarchy, 0, 0.0, tag_buffer);
                if (!hierarchy->finerLevelExists(0) ||
                    hierarchy->getPatchLevel(1).getPointer() != level_before.getPointer())
                {
                    TBOX_ERROR("fac_coarse_fine_ghost_values: the regrid did not leave level 1 in place\n");
                }
                op->initializeOperatorState(u_vec, f_vec);
                w_fill.initializeOperatorState(w_comp, hierarchy, 0, 1);
                w_fill.setHomogeneousBc(true);
                run_scenarios(" after keeping level 1");
            }

            w_fill.deallocateOperatorState();
            op->deallocateOperatorState();
        }
    }
    return 0;
}
