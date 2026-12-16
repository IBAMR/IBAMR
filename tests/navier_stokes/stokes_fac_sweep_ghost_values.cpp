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

#include <ibamr/StaggeredStokesBoxRelaxationFACOperator.h>
#include <ibamr/StaggeredStokesFACPreconditioner.h>

#include <ibtk/CellNoCornersFillPattern.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/SideNoCornersFillPattern.h>

#include <CellVariable.h>
#include <HierarchyCellDataOpsReal.h>
#include <HierarchySideDataOpsReal.h>
#include <LocationIndexRobinBcCoefs.h>
#include <SAMRAIVectorReal.h>
#include <SideVariable.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <memory>
#include <string>
#include <vector>

#include "../coarse_fine_ghost_values.h"
#include "../tests.h"
#include "stokes_fac_tests.h"

#include <ibamr/app_namespaces.h>

using namespace coarse_fine_ghost_values;
using namespace stokes_fac_tests;

// Compare the coarse-fine and physical boundary ghost values that the box smoother of the Stokes FAC preconditioner
// sets at the start of the last of num_sweeps sweeps with the values that the ghost cell fill of the residual sets from
// the interior after the sweep before it, or, for the first sweep, after the prolongation. After pre-smoothing, compare
// at the last of std::max(num_sweeps, 2) sweeps. The velocity and the pressure satisfy homogeneous Neumann conditions
// on the physical boundary. With compare_near_physical_boundaries, also compare the coarse-fine values next to the
// physical boundary, including the faces on it, in the stencil of the box smoother.
int
main(int argc, char* argv[])
{
    IBTKInit init(argc, argv, MPI_COMM_WORLD);
    Pointer<AppInitializer> app = new AppInitializer(argc, argv, "output");
    Pointer<Database> input_db = app->getInputDatabase();
    const auto hierarchy_data = setup_hierarchy<NDIM>(app);
    Pointer<PatchHierarchy<NDIM>> hierarchy = std::get<0>(hierarchy_data);
    Pointer<Database> test_db = input_db->getDatabase("test");
    const int num_sweeps = test_db->getIntegerWithDefault("num_sweeps", 1);
    const NearPhysicalBoundary near_boundary = test_db->getBoolWithDefault("compare_near_physical_boundaries", false) ?
                                                   NearPhysicalBoundary::ALL :
                                                   NearPhysicalBoundary::NONE;

    std::vector<std::unique_ptr<LocationIndexRobinBcCoefs<NDIM>>> bc_storage;
    std::vector<RobinBcCoefStrategy<NDIM>*> u_bc_coefs(NDIM, nullptr);
    for (int d = 0; d < NDIM; ++d)
    {
        bc_storage.push_back(std::make_unique<LocationIndexRobinBcCoefs<NDIM>>("u_bc_coefs", nullptr));
        for (int location = 0; location < 2 * NDIM; ++location)
        {
            bc_storage.back()->setBoundarySlope(location, 0.0);
        }
        u_bc_coefs[d] = bc_storage.back().get();
    }
    LocationIndexRobinBcCoefs<NDIM> p_bc_coef("p_bc_coef", nullptr);
    for (int location = 0; location < 2 * NDIM; ++location)
    {
        p_bc_coef.setBoundarySlope(location, 0.0);
    }

    // The state x, the right-hand side f, the reference w, and the copies a and s of x before the sweeps.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> ctx = var_db->getContext("sweeps");
    const IntVector<NDIM> gcw(input_db->getIntegerWithDefault("vector_ghost_cell_width", 1));
    SAMRAIVectorReal<NDIM, double> x_vec("x", hierarchy, 0, 1), f_vec("f", hierarchy, 0, 1);
    SAMRAIVectorReal<NDIM, double> w_vec("w", hierarchy, 0, 1), a_vec("a", hierarchy, 0, 1),
        s_vec("s", hierarchy, 0, 1);
    std::vector<std::pair<int, int>> idxs;
    for (SAMRAIVectorReal<NDIM, double>* vec : { &x_vec, &f_vec, &w_vec, &a_vec, &s_vec })
    {
        const std::string name = vec->getName();
        Pointer<SideVariable<NDIM, double>> u_var = new SideVariable<NDIM, double>(name + "_u");
        Pointer<CellVariable<NDIM, double>> p_var = new CellVariable<NDIM, double>(name + "_p");
        idxs.emplace_back(var_db->registerVariableAndContext(u_var, ctx, gcw),
                          var_db->registerVariableAndContext(p_var, ctx, gcw));
        for (int ln = 0; ln <= 1; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
            level->allocatePatchData(idxs.back().first);
            level->allocatePatchData(idxs.back().second);
        }
        vec->addComponent(u_var, idxs.back().first);
        vec->addComponent(p_var, idxs.back().second);
        vec->setToScalar(0.0, /*interior_only*/ false);
    }
    const int u_idx = idxs[0].first, p_idx = idxs[0].second;
    const int f_u_idx = idxs[1].first, f_p_idx = idxs[1].second;
    const int w_u_idx = idxs[2].first, w_p_idx = idxs[2].second;
    const int a_u_idx = idxs[3].first, a_p_idx = idxs[3].second;
    const int s_u_idx = idxs[4].first, s_p_idx = idxs[4].second;

    Pointer<StaggeredStokesFACPreconditionerStrategy> fac_op =
        new StaggeredStokesBoxRelaxationFACOperator("fac_op", input_db->getDatabase("FACPreconditioner"), "fac_");
    std::unique_ptr<StaggeredStokesFACPreconditioner> fac = make_stokes_fac_preconditioner(
        fac_op, input_db->getDatabase("FACPreconditioner"), u_bc_coefs, &p_bc_coef, hierarchy, x_vec, f_vec);

    // The ghost cell fill of the residual, without coarsening. As in StaggeredStokesOperator, extend the coarse
    // pressure linearly beyond the physical boundary.
    using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
    std::vector<InterpolationTransactionComponent> w_comps(2);
    w_comps[0] = InterpolationTransactionComponent(w_u_idx,
                                                   "NONE",
                                                   /*use_cf_bdry_interpolation*/ true,
                                                   "NONE",
                                                   "LINEAR",
                                                   false,
                                                   u_bc_coefs,
                                                   new SideNoCornersFillPattern(1, /*overwrite_interior*/ false));
    w_comps[1] = InterpolationTransactionComponent(w_p_idx,
                                                   "NONE",
                                                   /*use_cf_bdry_interpolation*/ true,
                                                   "NONE",
                                                   "LINEAR",
                                                   false,
                                                   &p_bc_coef,
                                                   new CellNoCornersFillPattern(1, /*overwrite_interior*/ false),
                                                   "LINEAR",
                                                   /*extend_coarse_data_linearly*/ true);
    HierarchyGhostCellInterpolation w_fill;
    w_fill.initializeOperatorState(w_comps, hierarchy, 0, 1);
    w_fill.setHomogeneousBc(true);

    HierarchySideDataOpsReal<NDIM, double> side_ops(hierarchy, 0, 1);
    HierarchyCellDataOpsReal<NDIM, double> cell_ops(hierarchy, 0, 1);
    auto copy = [&](const int dst_u_idx, const int dst_p_idx, const int src_u_idx, const int src_p_idx)
    {
        side_ops.copyData(dst_u_idx, src_u_idx, /*interior_only*/ false);
        cell_ops.copyData(dst_p_idx, src_p_idx, /*interior_only*/ false);
    };
    auto set_f = [&]()
    {
        set_coarse_fine_ghost_test_data(hierarchy, f_u_idx, 1.0);
        set_coarse_fine_ghost_test_data(hierarchy, f_p_idx, 2.0);
    };
    // a gets sweeps - 1 sweeps and s gets sweeps, so the ghost values of s come from the fills at the start of its last
    // sweep, which read the interior of a.
    auto compare_sweeps = [&](const std::string& name, const int sweeps)
    {
        copy(a_u_idx, a_p_idx, u_idx, p_idx);
        copy(s_u_idx, s_p_idx, u_idx, p_idx);
        fac_op->smoothError(
            a_vec, f_vec, 1, sweeps - 1, /*performing_pre_sweeps*/ false, /*performing_post_sweeps*/ true);
        fac_op->smoothError(s_vec, f_vec, 1, sweeps, /*performing_pre_sweeps*/ false, /*performing_post_sweeps*/ true);
        copy(w_u_idx, w_p_idx, a_u_idx, a_p_idx);
        w_fill.fillData(0.0);
        plog << name << ", sweep " << sweeps << ", compares "
             << compare_coarse_fine_ghost_values(hierarchy, 1, s_u_idx, w_u_idx, name + " velocity", near_boundary)
             << " velocity and "
             << compare_coarse_fine_ghost_values(hierarchy, 1, s_p_idx, w_p_idx, name + " pressure", near_boundary)
             << " pressure coarse-fine and "
             << compare_physical_boundary_ghost_values(hierarchy, 1, s_u_idx, w_u_idx, name + " velocity")
             << " velocity and "
             << compare_physical_boundary_ghost_values(hierarchy, 1, s_p_idx, w_p_idx, name + " pressure")
             << " pressure physical boundary ghost values\n";
    };

    // A prolongation, then the post-smoothing sweeps.
    set_coarse_fine_ghost_test_data(hierarchy, u_idx, 0.0);
    set_coarse_fine_ghost_test_data(hierarchy, p_idx, 3.0);
    set_f();
    fac_op->prolongErrorAndCorrect(x_vec, x_vec, 1);
    compare_sweeps("post-smoothing", num_sweeps);

    // Pre-smoothing from zero, then the post-smoothing sweeps; the coarse correction is zero.
    x_vec.setToScalar(0.0, /*interior_only*/ false);
    set_f();
    fac_op->smoothError(x_vec, f_vec, 1, 1, /*performing_pre_sweeps*/ true, /*performing_post_sweeps*/ false);
    // The first sweep after pre-smoothing reads stale ghost values, which smoothError()'s precondition excludes.
    compare_sweeps("zero-start smoothing", std::max(num_sweeps, 2));
    w_fill.deallocateOperatorState();
    fac->deallocateSolverState();
    return 0;
}
