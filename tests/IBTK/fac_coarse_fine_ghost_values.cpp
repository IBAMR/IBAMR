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
#include <ibtk/VCSCViscousOpPointRelaxationFACOperator.h>

#include <tbox/MemoryDatabase.h>
#include <tbox/Pointer.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CellVariable.h>
#include <EdgeVariable.h>
#include <GriddingAlgorithm.h>
#include <HierarchyDataOpsManager.h>
#include <HierarchyDataOpsReal.h>
#include <LoadBalancer.h>
#include <LocationIndexRobinBcCoefs.h>
#include <NodeVariable.h>
#include <PoissonSpecifications.h>
#include <ProcessorMapping.h>
#include <SAMRAIVectorReal.h>
#include <SideVariable.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "../coarse_fine_ghost_values.h"

#include <ibtk/app_namespaces.h>

using namespace coarse_fine_ghost_values;

namespace
{
// Set the viscosity, which is positive and linear in the position, at the nodes (two spatial dimensions) or at the
// midpoints of the edges (three spatial dimensions) of every patch, including the ghost cells.
void
set_viscosity(Pointer<PatchHierarchy<NDIM>> hierarchy, const int mu_idx)
{
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            const double* const x_lower = pgeom->getXLower();
            const double* const dx = pgeom->getDx();
            const hier::Index<NDIM>& i_lower = patch->getBox().lower();
            const auto set_values = [&](ArrayData<NDIM, double>& mu, const int edge_axis)
            {
                for (Box<NDIM>::Iterator b(mu.getBox()); b; b++)
                {
                    double value = 1.0;
                    for (int d = 0; d < NDIM; ++d)
                    {
                        value +=
                            0.2 / (d + 1) * (x_lower[d] + dx[d] * (b()(d) - i_lower(d) + (d == edge_axis ? 0.5 : 0.0)));
                    }
                    mu(b(), 0) = value;
                }
            };
#if (NDIM == 2)
            Pointer<NodeData<NDIM, double>> mu_data = patch->getPatchData(mu_idx);
            set_values(mu_data->getArrayData(), -1);
#else
            Pointer<EdgeData<NDIM, double>> mu_data = patch->getPatchData(mu_idx);
            for (int axis = 0; axis < NDIM; ++axis)
            {
                set_values(mu_data->getArrayData(axis), axis);
            }
#endif
        }
    }
}

// An affine function of position, with other coefficients for each component (the depth of cell data or the axis of
// side data).
double
affine_function(const VectorNd& x, const int component)
{
    double value = 1.0 + 0.5 * component;
    for (int d = 0; d < NDIM; ++d)
    {
        value += (0.3 + 0.2 * d - 0.1 * component) * x[d];
    }
    return value;
}

// Set the data with index data_idx on level 0 to the affine function, with the ghost values equal to the sentinel,
// and on level 1 to zero, with the same ghost values. A linear prolongation of level 0 into level 1 then makes the
// data of level 1 the affine function to round-off.
void
set_affine_coarse_data(Pointer<PatchHierarchy<NDIM>> hierarchy, const int data_idx)
{
    for (int ln = 0; ln <= 1; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const int depth_count = data_depth(patch, data_idx);
            for (const int axis : data_axes(is_cell_data(patch, data_idx)))
            {
                for (int depth = 0; depth < depth_count; ++depth)
                {
                    const int component = std::max(axis, 0) + depth;
                    for_each_index(ghost_index_box(patch, data_idx, axis),
                                   axis,
                                   [&](const int ax, const hier::Index<NDIM>& i)
                                   { set_value(patch, data_idx, ax, i, depth, SENTINEL); });
                    for_each_index(index_box(patch->getBox(), axis),
                                   axis,
                                   [&](const int ax, const hier::Index<NDIM>& i)
                                   {
                                       const double value =
                                           ln == 0 ? affine_function(position(patch, ax, i), component) : 0.0;
                                       set_value(patch, data_idx, ax, i, depth, value);
                                   });
                }
            }
        }
    }
}

// Set the interior and the ghost values of the data with index data_idx on level 1 to the affine function.
void
set_affine_fine_data(Pointer<PatchHierarchy<NDIM>> hierarchy, const int data_idx)
{
    Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(1);
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const int depth_count = data_depth(patch, data_idx);
        for (const int axis : data_axes(is_cell_data(patch, data_idx)))
        {
            for (int depth = 0; depth < depth_count; ++depth)
            {
                const int component = std::max(axis, 0) + depth;
                for_each_index(
                    ghost_index_box(patch, data_idx, axis),
                    axis,
                    [&](const int ax, const hier::Index<NDIM>& i)
                    { set_value(patch, data_idx, ax, i, depth, affine_function(position(patch, ax, i), component)); });
            }
        }
    }
}

// Print the number of the coarse-fine ghost values of level 1 that for_each_coarse_fine_ghost_value() visits, the
// largest difference between the values of the data with index u_idx and those of the affine field in the data with
// index w_idx, with the number of differences that are NaN if there are any, and both values at the first, middle,
// and last of the entries of process 0, with their index, axis (-1 for cell data), and depth.
void
print_affine_ghost_values(Pointer<PatchHierarchy<NDIM>> hierarchy,
                          const int u_idx,
                          const int w_idx,
                          const std::string& name)
{
    struct Entry
    {
        int axis;
        hier::Index<NDIM> i;
        int depth;
        double u, w;
    };
    std::vector<Entry> entries;
    double max_difference = 0.0;
    int nan_count = 0;
    for_each_coarse_fine_ghost_value(hierarchy,
                                     1,
                                     u_idx,
                                     w_idx,
                                     [&](const int /*patch_number*/,
                                         const int axis,
                                         const hier::Index<NDIM>& i,
                                         const int depth,
                                         const double u,
                                         const double w)
                                     {
                                         entries.push_back({ axis, i, depth, u, w });
                                         const double difference = std::abs(u - w);
                                         if (std::isnan(difference))
                                         {
                                             ++nan_count;
                                         }
                                         else
                                         {
                                             max_difference = std::max(max_difference, difference);
                                         }
                                     });
    const int count = IBTK_MPI::sumReduction(static_cast<int>(entries.size()));
    max_difference = IBTK_MPI::maxReduction(max_difference);
    nan_count = IBTK_MPI::sumReduction(nan_count);
    plog << name << ": affine field: " << count << " coarse-fine ghost values, largest difference " << std::scientific
         << std::setprecision(1) << max_difference << std::defaultfloat;
    if (nan_count > 0)
    {
        plog << ", and " << nan_count << " differences are NaN";
    }
    plog << "\n";
    if (entries.empty())
    {
        return;
    }
    const std::array<std::pair<const char*, std::size_t>, 3> samples = {
        { { "first", 0 }, { "middle", entries.size() / 2 }, { "last", entries.size() - 1 } }
    };
    for (const auto& sample : samples)
    {
        const Entry& e = entries[sample.second];
        plog << "  " << sample.first << ": index (" << e.i(0);
        for (int d = 1; d < NDIM; ++d)
        {
            plog << "," << e.i(d);
        }
        plog << ") axis " << e.axis << " depth " << e.depth << ": computed " << std::setprecision(12) << e.u
             << ", affine " << e.w << "\n";
    }
}
} // namespace

// Compare the coarse-fine ghost values that the smoothers of the FAC preconditioner strategies set with the values that
// the ghost cell fill of the residual sets, after a prolongation and a post-smoothing sweep and after a pre-smoothing
// sweep from zero followed by a post-smoothing sweep. With variable_viscosity = TRUE and side-centered data, the
// smoother is that of the variable-viscosity viscous operator, with a viscosity that varies in space. With
// affine_field = TRUE, the data are an affine field, and the program prints the coarse-fine ghost values with those of
// the field.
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
        const bool is_cell = test_db->getString("centering") == "CELL";
        const int ghost_width = test_db->getIntegerWithDefault("ghost_width", 1);
        const int depth = test_db->getIntegerWithDefault("depth", 1);
        // Whether the side-centered smoother is that of the viscous operator with variable viscosity.
        const bool variable_viscosity = test_db->getBoolWithDefault("variable_viscosity", false);
        if (variable_viscosity && is_cell)
        {
            TBOX_ERROR("fac_coarse_fine_ghost_values: variable_viscosity requires centering = \"SIDE\"\n");
        }
        // Whether to check the coarse-fine ghost values of an affine field instead of those of the test function.
        const bool affine_field = test_db->getBoolWithDefault("affine_field", false);
        // Whether to compare the coarse-fine ghost values next to physical boundaries too, except on the faces on a
        // physical boundary normal to it, which the side-centered smoothers mask as Dirichlet rows.
        const NearPhysicalBoundary near_boundary =
            test_db->getBoolWithDefault("compare_near_physical_boundaries", false) ?
                NearPhysicalBoundary::EXCEPT_NORMAL_FACES :
                NearPhysicalBoundary::NONE;

        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<VariableContext> ctx = var_db->getContext("CTX");
        Pointer<Variable<NDIM>> u_var, f_var, w_var;
        if (is_cell)
        {
            u_var = new CellVariable<NDIM, double>("u", depth);
            f_var = new CellVariable<NDIM, double>("f", depth);
            w_var = new CellVariable<NDIM, double>("w", depth);
        }
        else
        {
            u_var = new SideVariable<NDIM, double>("u", depth);
            f_var = new SideVariable<NDIM, double>("f", depth);
            w_var = new SideVariable<NDIM, double>("w", depth);
        }
        const int u_idx = var_db->registerVariableAndContext(u_var, ctx, IntVector<NDIM>(ghost_width));
        const int f_idx = var_db->registerVariableAndContext(f_var, ctx, IntVector<NDIM>(ghost_width));
        const int w_idx = var_db->registerVariableAndContext(w_var, ctx, IntVector<NDIM>(ghost_width));
        int mu_idx = -1;
        if (variable_viscosity)
        {
#if (NDIM == 2)
            Pointer<Variable<NDIM>> mu_var = new NodeVariable<NDIM, double>("mu", depth);
#else
            Pointer<Variable<NDIM>> mu_var = new EdgeVariable<NDIM, double>("mu", depth);
#endif
            mu_idx = var_db->registerVariableAndContext(mu_var, ctx, IntVector<NDIM>(ghost_width));
        }

        // The fine level has the given boxes, spread over the processes.
        gridding_algorithm->makeCoarsestLevel(hierarchy, 0.0);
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
            for (const int idx : { u_idx, f_idx, w_idx })
            {
                level->allocatePatchData(idx);
            }
            if (variable_viscosity)
            {
                level->allocatePatchData(mu_idx);
            }
        }
        if (variable_viscosity)
        {
            set_viscosity(hierarchy, mu_idx);
        }

        // The error satisfies homogeneous Dirichlet conditions on the physical boundary.
        std::vector<std::unique_ptr<LocationIndexRobinBcCoefs<NDIM>>> bc_storage;
        std::vector<RobinBcCoefStrategy<NDIM>*> bc_coefs;
        for (int d = 0; d < (is_cell ? depth : NDIM); ++d)
        {
            bc_storage.push_back(std::make_unique<LocationIndexRobinBcCoefs<NDIM>>("bc_coefs", nullptr));
            for (int location = 0; location < 2 * NDIM; ++location)
            {
                bc_storage.back()->setBoundaryValue(location, 0.0);
            }
            bc_coefs.push_back(bc_storage.back().get());
        }
        PoissonSpecifications poisson_spec("poisson_spec");
        poisson_spec.setCZero();
        poisson_spec.setDConstant(1.0);
        PoissonSpecifications vc_spec("vc_spec");
        vc_spec.setCZero();
        if (variable_viscosity)
        {
            vc_spec.setDPatchDataId(mu_idx);
        }

        SAMRAIVectorReal<NDIM, double> u_vec("u_vec", hierarchy, 0, 1), f_vec("f_vec", hierarchy, 0, 1);
        u_vec.addComponent(u_var, u_idx);
        f_vec.addComponent(f_var, f_idx);
        Pointer<HierarchyDataOpsReal<NDIM, double>> ops =
            HierarchyDataOpsManager<NDIM>::getManager()->getOperationsDouble(u_var, hierarchy, true);

        // The operators, with their names.
        Pointer<Database> op_db = new MemoryDatabase("op_db");
        op_db->putString("coarse_solver_type", "PATCH_GAUSS_SEIDEL");
        if (affine_field && !is_cell)
        {
            // The side-centered operators prolong with constant refinement by default, which leaves level 1 not affine.
            op_db->putString("prolongation_method", "CONSERVATIVE_LINEAR_REFINE");
        }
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
        else if (variable_viscosity)
        {
            operators.emplace_back("variable-viscosity point relaxation",
                                   new VCSCViscousOpPointRelaxationFACOperator("vcsc_point", op_db, "vcsc_point_"));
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
            op->setPoissonSpecifications(variable_viscosity ? vc_spec : poisson_spec);
            op->setPhysicalBcCoefs(bc_coefs);
            op->setSolutionTime(0.0);
            op->setTimeInterval(0.0, 1.0);
            op->initializeOperatorState(u_vec, f_vec);
            HierarchyGhostCellInterpolation w_fill;
            w_fill.initializeOperatorState(w_comp, hierarchy, 0, 1);
            w_fill.setHomogeneousBc(true);

            if (affine_field)
            {
                // The linear prolongation of the affine field of level 0 into the zero data of level 1 stores the
                // tangential values and keeps the data of level 1 affine. With zero right-hand side, the sweep then
                // leaves the field unchanged to round-off, so the coarse-fine ghost values that it sets equal the field
                // to round-off.
                set_affine_coarse_data(hierarchy, u_idx);
                f_vec.setToScalar(0.0, /*interior_only*/ false);
                op->prolongErrorAndCorrect(u_vec, u_vec, 1);
                op->smoothError(u_vec, f_vec, 1, 1, /*performing_pre_sweeps*/ false, /*performing_post_sweeps*/ true);
                set_affine_fine_data(hierarchy, w_idx);
                print_affine_ghost_values(hierarchy, u_idx, w_idx, name);
                w_fill.deallocateOperatorState();
                op->deallocateOperatorState();
                continue;
            }

            // A prolongation and a post-smoothing sweep.
            set_coarse_fine_ghost_test_data(hierarchy, u_idx, 0.0);
            set_coarse_fine_ghost_test_data(hierarchy, f_idx, 1.0);
            op->prolongErrorAndCorrect(u_vec, u_vec, 1);
            ops->copyData(w_idx, u_idx, /*interior_only*/ false);
            op->smoothError(u_vec, f_vec, 1, 1, /*performing_pre_sweeps*/ false, /*performing_post_sweeps*/ true);
            w_fill.fillData(0.0);
            plog << name << ": post-smoothing compares "
                 << compare_coarse_fine_ghost_values(
                        hierarchy, 1, u_idx, w_idx, name + " post-smoothing", near_boundary)
                 << " coarse-fine ghost values\n";

            // Pre-smoothing from zero, then a post-smoothing sweep; the coarse correction is zero.
            u_vec.setToScalar(0.0, /*interior_only*/ false);
            set_coarse_fine_ghost_test_data(hierarchy, f_idx, 1.0);
            op->smoothError(u_vec, f_vec, 1, 1, /*performing_pre_sweeps*/ true, /*performing_post_sweeps*/ false);
            ops->copyData(w_idx, u_idx, /*interior_only*/ false);
            op->smoothError(u_vec, f_vec, 1, 1, /*performing_pre_sweeps*/ false, /*performing_post_sweeps*/ true);
            w_fill.fillData(0.0);
            plog << name << ": zero-start smoothing compares "
                 << compare_coarse_fine_ghost_values(
                        hierarchy, 1, u_idx, w_idx, name + " zero-start smoothing", near_boundary)
                 << " coarse-fine ghost values\n";

            w_fill.deallocateOperatorState();
            op->deallocateOperatorState();
        }
    }
    return 0;
}
