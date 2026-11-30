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
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/PoissonFACPreconditionerStrategy.h>

#include <tbox/Pointer.h>

#include <HierarchyDataOpsManager.h>
#include <HierarchyDataOpsReal.h>
#include <LocationIndexRobinBcCoefs.h>
#include <PoissonSpecifications.h>
#include <SAMRAIVectorReal.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "../coarse_fine_ghost_values.h"

#include <ibtk/app_namespaces.h>

using namespace coarse_fine_ghost_values;

// Compare the coarse-fine and physical boundary ghost values that the smoothers of the FAC preconditioner strategies
// set at the start of the last of num_sweeps sweeps with the values that the ghost cell fill of the residual sets from
// the interior after the sweep before it, or, for the first sweep, after the prolongation. After pre-smoothing, compare
// at the last of std::max(num_sweeps, 2) sweeps. The error satisfies homogeneous Neumann conditions on the physical
// boundary.
int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "fac_sweep_ghost_values.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        Pointer<Database> test_db = input_db->getDatabase("test");
        const bool is_cell = test_db->getString("centering") == "CELL";
        const int ghost_width = test_db->getIntegerWithDefault("ghost_width", 1);
        const int depth = test_db->getIntegerWithDefault("depth", 1);
        const int num_sweeps = test_db->getIntegerWithDefault("num_sweeps", 1);
        // Whether to compare the coarse-fine ghost values next to physical boundaries too, except on the faces on a
        // physical boundary normal to it.
        const NearPhysicalBoundary near_boundary =
            test_db->getBoolWithDefault("compare_near_physical_boundaries", false) ?
                NearPhysicalBoundary::EXCEPT_NORMAL_FACES :
                NearPhysicalBoundary::NONE;

        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<VariableContext> ctx = var_db->getContext("CTX");
        Pointer<Variable<NDIM>> u_var = make_fac_test_variable(is_cell, "u", depth);
        Pointer<Variable<NDIM>> f_var = make_fac_test_variable(is_cell, "f", depth);
        Pointer<Variable<NDIM>> w_var = make_fac_test_variable(is_cell, "w", depth);
        Pointer<Variable<NDIM>> a_var = make_fac_test_variable(is_cell, "a", depth);
        Pointer<Variable<NDIM>> s_var = make_fac_test_variable(is_cell, "s", depth);
        const int u_idx = var_db->registerVariableAndContext(u_var, ctx, IntVector<NDIM>(ghost_width));
        const int f_idx = var_db->registerVariableAndContext(f_var, ctx, IntVector<NDIM>(ghost_width));
        const int w_idx = var_db->registerVariableAndContext(w_var, ctx, IntVector<NDIM>(ghost_width));
        const int a_idx = var_db->registerVariableAndContext(a_var, ctx, IntVector<NDIM>(ghost_width));
        const int s_idx = var_db->registerVariableAndContext(s_var, ctx, IntVector<NDIM>(ghost_width));

        Pointer<PatchHierarchy<NDIM>> hierarchy = make_fac_test_hierarchy(app_initializer, test_db);
        for (int ln = 0; ln <= 1; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
            for (const int idx : { u_idx, f_idx, w_idx, a_idx, s_idx })
            {
                level->allocatePatchData(idx);
            }
        }

        std::vector<std::unique_ptr<LocationIndexRobinBcCoefs<NDIM>>> bc_storage;
        std::vector<RobinBcCoefStrategy<NDIM>*> bc_coefs;
        for (int d = 0; d < (is_cell ? depth : NDIM); ++d)
        {
            bc_storage.push_back(std::make_unique<LocationIndexRobinBcCoefs<NDIM>>("bc_coefs", nullptr));
            for (int location = 0; location < 2 * NDIM; ++location)
            {
                bc_storage.back()->setBoundarySlope(location, 0.0);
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

        const auto w_comp = make_poisson_residual_fill_component(w_idx, is_cell, bc_coefs);
        for (auto& entry : make_poisson_fac_operators(is_cell))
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

            // a gets sweeps - 1 sweeps and s gets sweeps, so the ghost values of s come from the fills at the start of
            // its last sweep, which read the interior of a.
            auto compare_sweeps = [&](const std::string& step, const int sweeps)
            {
                ops->copyData(a_idx, u_idx, /*interior_only*/ false);
                ops->copyData(s_idx, u_idx, /*interior_only*/ false);
                op->smoothError(
                    a_vec, f_vec, 1, sweeps - 1, /*performing_pre_sweeps*/ false, /*performing_post_sweeps*/ true);
                op->smoothError(
                    s_vec, f_vec, 1, sweeps, /*performing_pre_sweeps*/ false, /*performing_post_sweeps*/ true);
                ops->copyData(w_idx, a_idx, /*interior_only*/ false);
                w_fill.fillData(0.0);
                const std::string label = name + " " + step;
                const int num_coarse_fine =
                    compare_coarse_fine_ghost_values(hierarchy, 1, s_idx, w_idx, label, near_boundary);
                plog << name << ": " << step << ", sweep " << sweeps << ", compares " << num_coarse_fine
                     << " coarse-fine";
                // The level relaxation smoother sets no physical boundary ghost values, because its level solver
                // applies the boundary conditions.
                if (name != "level relaxation")
                {
                    plog << " and " << compare_physical_boundary_ghost_values(hierarchy, 1, s_idx, w_idx, label)
                         << " physical boundary";
                }
                plog << " ghost values\n";
            };

            // A prolongation, then the post-smoothing sweeps.
            set_coarse_fine_ghost_test_data(hierarchy, u_idx, 0.0);
            set_coarse_fine_ghost_test_data(hierarchy, f_idx, 1.0);
            op->prolongErrorAndCorrect(u_vec, u_vec, 1);
            compare_sweeps("post-smoothing", num_sweeps);

            // Pre-smoothing from zero, then the post-smoothing sweeps; the coarse correction is zero.
            u_vec.setToScalar(0.0, /*interior_only*/ false);
            set_coarse_fine_ghost_test_data(hierarchy, f_idx, 1.0);
            op->smoothError(u_vec, f_vec, 1, 1, /*performing_pre_sweeps*/ true, /*performing_post_sweeps*/ false);
            // The first sweep after pre-smoothing reads stale ghost values, which smoothError()'s precondition
            // excludes.
            compare_sweeps("zero-start smoothing", std::max(num_sweeps, 2));

            w_fill.deallocateOperatorState();
            op->deallocateOperatorState();
        }
    }
    return 0;
}
