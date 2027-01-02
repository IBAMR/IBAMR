// ---------------------------------------------------------------------
//
// Copyright (c) 2027 by the IBAMR developers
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
#include <ibtk/CCPoissonPointRelaxationFACOperator.h>
#include <ibtk/CellNoCornersFillPattern.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>

#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <CartesianGridGeometry.h>
#include <HierarchyDataOpsManager.h>
#include <HierarchyDataOpsReal.h>
#include <LocationIndexRobinBcCoefs.h>
#include <PoissonSpecifications.h>
#include <SAMRAIVectorReal.h>
#include <VariableDatabase.h>

#include <string>
#include <vector>

#include "../coarse_fine_ghost_values.h"

#include <ibtk/app_namespaces.h>

using namespace coarse_fine_ghost_values;

// Compare the ghost values on the fine level that the point relaxation smoother of the cell-centered FAC
// preconditioner sets at the start of its second post-smoothing sweep after a prolongation with the values that
// HierarchyGhostCellInterpolation::fillData() sets from the interior after the first sweep. The comparison is to the
// bit and covers every ghost cell of the fine patches: the coarse-fine ghost cells, the physical boundary ghost cells,
// and the ghost cells beyond the physical boundary next to the coarse-fine interface. The error satisfies homogeneous
// Neumann conditions, for which constant extrapolation gives the coarse values beyond the physical boundary that the
// smoother's prolongation uses.
int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "fac_sweep_ghost_values.log");
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));

        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<VariableContext> ctx = var_db->getContext("CTX");
        Pointer<CellVariable<NDIM, double>> u_var = new CellVariable<NDIM, double>("u");
        Pointer<CellVariable<NDIM, double>> f_var = new CellVariable<NDIM, double>("f");
        Pointer<CellVariable<NDIM, double>> a_var = new CellVariable<NDIM, double>("a");
        Pointer<CellVariable<NDIM, double>> s_var = new CellVariable<NDIM, double>("s");
        Pointer<CellVariable<NDIM, double>> w_var = new CellVariable<NDIM, double>("w");
        const IntVector<NDIM> gcw(1);
        const int u_idx = var_db->registerVariableAndContext(u_var, ctx, gcw);
        const int f_idx = var_db->registerVariableAndContext(f_var, ctx, gcw);
        const int a_idx = var_db->registerVariableAndContext(a_var, ctx, gcw);
        const int s_idx = var_db->registerVariableAndContext(s_var, ctx, gcw);
        const int w_idx = var_db->registerVariableAndContext(w_var, ctx, gcw);

        Pointer<PatchHierarchy<NDIM>> hierarchy = make_hierarchy(app_initializer, grid_geometry);
        const int finest_ln = hierarchy->getFinestLevelNumber();
        TBOX_ASSERT(finest_ln == 1);
        for (int ln = 0; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
            for (const int idx : { u_idx, f_idx, a_idx, s_idx, w_idx })
            {
                level->allocatePatchData(idx);
            }
        }
        fill_quadratic(hierarchy, { u_idx, f_idx }, make_quadratic(grid_geometry));

        LocationIndexRobinBcCoefs<NDIM> bc_coef("bc_coef", nullptr);
        for (int location_index = 0; location_index < 2 * NDIM; ++location_index)
        {
            bc_coef.setBoundarySlope(location_index, 0.0);
        }
        const std::vector<RobinBcCoefStrategy<NDIM>*> bc_coefs = { &bc_coef };
        PoissonSpecifications poisson_spec("poisson_spec");
        poisson_spec.setCZero();
        poisson_spec.setDConstant(1.0);

        SAMRAIVectorReal<NDIM, double> u_vec("u_vec", hierarchy, 0, finest_ln);
        SAMRAIVectorReal<NDIM, double> f_vec("f_vec", hierarchy, 0, finest_ln);
        SAMRAIVectorReal<NDIM, double> a_vec("a_vec", hierarchy, 0, finest_ln);
        SAMRAIVectorReal<NDIM, double> s_vec("s_vec", hierarchy, 0, finest_ln);
        u_vec.addComponent(u_var, u_idx);
        f_vec.addComponent(f_var, f_idx);
        a_vec.addComponent(a_var, a_idx);
        s_vec.addComponent(s_var, s_idx);
        Pointer<HierarchyDataOpsReal<NDIM, double>> ops =
            HierarchyDataOpsManager<NDIM>::getManager()->getOperationsDouble(u_var, hierarchy, true);

        Pointer<CCPoissonPointRelaxationFACOperator> op = new CCPoissonPointRelaxationFACOperator(
            "fac_op", app_initializer->getComponentDatabase("FACOperator"), "fac_op_");
        op->setPoissonSpecifications(poisson_spec);
        op->setPhysicalBcCoefs(bc_coefs);
        op->setSolutionTime(0.0);
        op->setTimeInterval(0.0, 0.0);
        op->initializeOperatorState(u_vec, f_vec);

        // The fill of the residual of the FAC operators, with constant extrapolation at the physical boundary and
        // without coarsening, so that the coarse values are those of the prolongation.
        using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
        Pointer<CellNoCornersFillPattern> fill_pattern = new CellNoCornersFillPattern(1, /*overwrite_interior*/ false);
        const InterpolationTransactionComponent w_comp(w_idx,
                                                       "NONE",
                                                       /*use_cf_bdry_interpolation*/ true,
                                                       "NONE",
                                                       "CONSTANT",
                                                       /*consistent_type_2_bdry*/ false,
                                                       bc_coefs,
                                                       fill_pattern);
        HierarchyGhostCellInterpolation w_fill;
        w_fill.initializeOperatorState(w_comp, hierarchy, 0, finest_ln);
        w_fill.setHomogeneousBc(true);

        // a gets one post-smoothing sweep and s gets two, so the ghost values of s come from the fill at the start of
        // its second sweep, which reads the interior of a.
        op->prolongErrorAndCorrect(u_vec, u_vec, finest_ln);
        ops->copyData(a_idx, u_idx, /*interior_only*/ false);
        ops->copyData(s_idx, u_idx, /*interior_only*/ false);
        op->smoothError(a_vec, f_vec, finest_ln, 1, /*performing_pre_sweeps*/ false, /*performing_post_sweeps*/ true);
        op->smoothError(s_vec, f_vec, finest_ln, 2, /*performing_pre_sweeps*/ false, /*performing_post_sweeps*/ true);
        ops->copyData(w_idx, a_idx, /*interior_only*/ false);
        w_fill.fillData(0.0);

        int num_compared = 0;
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(finest_ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            for_each_index(ghost_index_box(patch, s_idx, -1),
                           -1,
                           [&](const int axis, const hier::Index<NDIM>& i)
                           {
                               if (patch_box.contains(i)) return;
                               const double s = get_value(patch, s_idx, axis, i);
                               const double w = get_value(patch, w_idx, axis, i);
                               if (!same_bits(s, w))
                               {
                                   TBOX_ERROR("ghost value of the smoother at cell "
                                              << i << " is " << value_string(s) << ", not " << value_string(w) << "\n");
                               }
                               ++num_compared;
                           });
        }
        plog << "second post-smoothing sweep: compares " << IBTK_MPI::sumReduction(num_compared) << " ghost values\n";

        w_fill.deallocateOperatorState();
        op->deallocateOperatorState();
    }
    return 0;
}
