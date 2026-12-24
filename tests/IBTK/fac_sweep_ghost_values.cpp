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
#include <ibtk/SCPoissonPointRelaxationFACOperator.h>
#include <ibtk/SideNoCornersFillPattern.h>

#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <CartesianGridGeometry.h>
#include <CellVariable.h>
#include <HierarchyDataOpsManager.h>
#include <HierarchyDataOpsReal.h>
#include <LocationIndexRobinBcCoefs.h>
#include <PoissonSpecifications.h>
#include <SAMRAIVectorReal.h>
#include <SideVariable.h>
#include <VariableDatabase.h>

#include <string>
#include <vector>

#include "../coarse_fine_ghost_values.h"

#include <ibtk/app_namespaces.h>

using namespace coarse_fine_ghost_values;

// Compare bit for bit the ghost values on the fine level of a two-level hierarchy that the point relaxation smoother
// of the cell-centered or side-centered Poisson FAC preconditioner sets with the values that
// HierarchyGhostCellInterpolation::fillData() sets, as the ghost cell fill of the residual, after a prolongation and a
// post-smoothing sweep and after a pre-smoothing sweep from zero followed by a prolongation and a post-smoothing
// sweep. The comparison covers every ghost cell (face) of the fine patches: the coarse-fine ghost values, the physical
// boundary ghost values, and the ghost values beyond the physical boundary next to the coarse-fine interface. The
// input gives the centering and the Robin coefficients of the error. For side-centered data, the comparison skips the
// faces on a physical boundary normal to it: at the start of its first sweep, the smoother sets those in the
// coarse-fine ghost layer by coarse-fine interpolation, after the physical boundary fill, and reads them only in the
// equations of the Dirichlet boundary faces, which it masks, whereas the fill of the residual sets them from the
// boundary conditions last.
int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "fac_sweep_ghost_values.log");
        Pointer<Database> test_db = app_initializer->getComponentDatabase("test");
        const bool side_centered = test_db->getBoolWithDefault("side_centered", false);
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));

        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<VariableContext> ctx = var_db->getContext("CTX");
        auto make_variable = [&](const std::string& name) -> Pointer<Variable<NDIM>>
        {
            if (side_centered) return new SideVariable<NDIM, double>(name);
            return new CellVariable<NDIM, double>(name);
        };
        Pointer<Variable<NDIM>> u_var = make_variable("u");
        Pointer<Variable<NDIM>> f_var = make_variable("f");
        Pointer<Variable<NDIM>> w_var = make_variable("w");
        const IntVector<NDIM> gcw(1);
        const int u_idx = var_db->registerVariableAndContext(u_var, ctx, gcw);
        const int f_idx = var_db->registerVariableAndContext(f_var, ctx, gcw);
        const int w_idx = var_db->registerVariableAndContext(w_var, ctx, gcw);

        Pointer<PatchHierarchy<NDIM>> hierarchy = make_hierarchy(app_initializer, grid_geometry);
        const int finest_ln = hierarchy->getFinestLevelNumber();
        TBOX_ASSERT(finest_ln == 1);
        for (int ln = 0; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
            for (const int idx : { u_idx, f_idx, w_idx })
            {
                level->allocatePatchData(idx);
            }
        }

        LocationIndexRobinBcCoefs<NDIM> bc_coef("bc_coef", test_db->getDatabase("bc_coefs"));
        const std::vector<RobinBcCoefStrategy<NDIM>*> bc_coefs(side_centered ? NDIM : 1, &bc_coef);
        PoissonSpecifications poisson_spec("poisson_spec");
        poisson_spec.setCZero();
        poisson_spec.setDConstant(1.0);

        SAMRAIVectorReal<NDIM, double> u_vec("u_vec", hierarchy, 0, finest_ln);
        SAMRAIVectorReal<NDIM, double> f_vec("f_vec", hierarchy, 0, finest_ln);
        u_vec.addComponent(u_var, u_idx);
        f_vec.addComponent(f_var, f_idx);
        Pointer<HierarchyDataOpsReal<NDIM, double>> ops =
            HierarchyDataOpsManager<NDIM>::getManager()->getOperationsDouble(u_var, hierarchy, true);

        Pointer<Database> fac_db = app_initializer->getComponentDatabase("FACOperator");
        Pointer<PoissonFACPreconditionerStrategy> op;
        Pointer<VariableFillPattern<NDIM>> fill_pattern;
        if (side_centered)
        {
            op = new SCPoissonPointRelaxationFACOperator("fac_op", fac_db, "fac_op_");
            fill_pattern = new SideNoCornersFillPattern(1, /*overwrite_interior*/ false);
        }
        else
        {
            op = new CCPoissonPointRelaxationFACOperator("fac_op", fac_db, "fac_op_");
            fill_pattern = new CellNoCornersFillPattern(1, /*overwrite_interior*/ false);
        }
        op->setPoissonSpecifications(poisson_spec);
        op->setPhysicalBcCoefs(bc_coefs);
        op->setSolutionTime(0.0);
        op->setTimeInterval(0.0, 0.0);
        op->initializeOperatorState(u_vec, f_vec);

        // The fill of the residual of the FAC operators, without coarsening, so that the coarse values are those of the
        // prolongation.
        using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
        const InterpolationTransactionComponent w_comp(w_idx,
                                                       "NONE",
                                                       /*use_cf_bdry_interpolation*/ true,
                                                       "NONE",
                                                       "LINEAR",
                                                       /*consistent_type_2_bdry*/ false,
                                                       bc_coefs,
                                                       fill_pattern);
        HierarchyGhostCellInterpolation w_fill;
        w_fill.initializeOperatorState(w_comp, hierarchy, 0, finest_ln);
        w_fill.setHomogeneousBc(true);

        // Copy the error after the prolongation, smooth it with one post-smoothing sweep, which keeps its ghost values,
        // and compare them with those that the fill sets from the copy.
        auto smooth_and_compare = [&](const std::string& name)
        {
            ops->copyData(w_idx, u_idx, /*interior_only*/ false);
            op->smoothError(
                u_vec, f_vec, finest_ln, 1, /*performing_pre_sweeps*/ false, /*performing_post_sweeps*/ true);
            w_fill.fillData(0.0);
            plog << name << ": compares "
                 << compare_ghost_values(
                        hierarchy, u_idx, w_idx, name, /*skip_faces_on_physical_boundary*/ side_centered)
                 << " ghost values\n";
        };

        // A prolongation and a post-smoothing sweep.
        set_coarse_fine_ghost_test_data(hierarchy, u_idx, 0.0);
        set_coarse_fine_ghost_test_data(hierarchy, f_idx, 1.0);
        op->prolongErrorAndCorrect(u_vec, u_vec, finest_ln);
        smooth_and_compare("post-smoothing");

        // Pre-smoothing from zero, a prolongation, and a post-smoothing sweep: the order of FACPreconditioner with a
        // zero coarse correction.
        u_vec.setToScalar(0.0, /*interior_only*/ false);
        set_coarse_fine_ghost_test_data(hierarchy, f_idx, 1.0);
        op->smoothError(u_vec, f_vec, finest_ln, 1, /*performing_pre_sweeps*/ true, /*performing_post_sweeps*/ false);
        op->prolongErrorAndCorrect(u_vec, u_vec, finest_ln);
        smooth_and_compare("zero-start smoothing");

        w_fill.deallocateOperatorState();
        op->deallocateOperatorState();
    }
    return 0;
}
