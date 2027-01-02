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
#include <ibtk/CellNoCornersFillPattern.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/SideNoCornersFillPattern.h>

#include <tbox/Logger.h>

#include <CartesianGridGeometry.h>
#include <CellVariable.h>
#include <HierarchyDataOpsManager.h>
#include <HierarchyDataOpsReal.h>
#include <LocationIndexRobinBcCoefs.h>
#include <RobinBcCoefStrategy.h>
#include <SideVariable.h>

#include <algorithm>
#include <string>
#include <vector>

#include "../coarse_fine_ghost_values.h"
#include "../tests.h"

#include <ibtk/app_namespaces.h>

using namespace coarse_fine_ghost_values;

// Fill the ghost values of cell-centered or side-centered data on every level of a patch hierarchy in place, on a copy
// of the source, and out of place, from the source to a destination, with a fill built out of place and with a fill
// built in place and reset to fill out of place. Check that the out-of-place fills give the values of the in-place
// fill, to the bit, over the ghost box of every patch, and that the in-place fill gives the faces on the physical
// boundary in the ghost box of a patch that does not touch that boundary the value of the patch that contains them.
// The command line is: executable <input file name>

// Check that the data dst_idx equal the data ref_idx over the ghost box of every patch on every level, to the bit, and
// print the number of values compared.
static void
compare_fills(Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
              const int ref_idx,
              const int dst_idx,
              const std::vector<int>& axes,
              const std::string& fill_name)
{
    int num_compared = 0;
    for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            for (const int axis : axes)
            {
                for_each_index(ghost_index_box(patch, dst_idx, axis),
                               axis,
                               [&](const int ax, const hier::Index<NDIM>& i)
                               {
                                   const double ref = get_value(patch, ref_idx, ax, i);
                                   const double value = get_value(patch, dst_idx, ax, i);
                                   if (!same_bits(ref, value))
                                   {
                                       TBOX_ERROR("The " << fill_name << " differs from the in-place fill on level "
                                                         << ln << ", patch " << patch->getBox() << ", axis " << ax
                                                         << ", index " << i << ": " << value_string(value)
                                                         << " instead of " << value_string(ref) << "\n");
                                   }
                                   ++num_compared;
                               });
            }
        }
    }
    IBTK_MPI::sumReduction(&num_compared, 1);
    pout << "Compared " << num_compared << " values of the " << fill_name << " with the in-place fill.\n";
} // compare_fills

// Check that, in the data data_idx, each face on the physical boundary in the ghost box of a patch that does not touch
// that boundary has the value of the patch that contains the face, to the bit, and print the number of faces compared.
static void
check_boundary_face_agreement(Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
                              const int data_idx,
                              const std::vector<int>& axes)
{
    const IntVector<NDIM> periodic_shift = patch_hierarchy->getGridGeometry()->getPeriodicShift(IntVector<NDIM>(1));
    int num_compared = 0;
    for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
        FineLevel level_domain;
        level_domain.domain = level->getPhysicalDomain();
        const Box<NDIM> domain_box = level_domain.domain.getBoundingBox();
        std::vector<GhostValue> mine;
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            for (const int axis : axes)
            {
                for_each_index(ghost_index_box(patch, data_idx, axis),
                               axis,
                               [&](const int ax, const hier::Index<NDIM>& i)
                               {
                                   if (!on_physical_boundary(level_domain, periodic_shift, ax, i))
                                   {
                                       return;
                                   }
                                   const bool contains = index_box(patch_box, ax).contains(i);
                                   const bool touches = i(ax) == domain_box.lower(ax) ?
                                                            patch_box.lower(ax) == domain_box.lower(ax) :
                                                            patch_box.upper(ax) == domain_box.upper(ax);
                                   if (contains || !touches)
                                   {
                                       GhostValue v;
                                       v.axis = ax;
                                       for (int d = 0; d < NDIM; ++d)
                                       {
                                           v.idx[d] = i(d);
                                       }
                                       v.first_layer = contains ? 1 : 0; // Marks the patch that contains it.
                                       v.value = get_value(patch, data_idx, ax, i);
                                       mine.push_back(v);
                                   }
                               });
            }
        }
        std::vector<GhostValue> all = gather_all(mine);
        std::stable_sort(all.begin(), all.end(), less_key);
        for (std::size_t first = 0; first < all.size();)
        {
            std::size_t last = first;
            const GhostValue* interior = nullptr;
            while (last < all.size() && same_key(all[first], all[last]))
            {
                if (all[last].first_layer)
                {
                    interior = &all[last];
                }
                ++last;
            }
            for (std::size_t k = first; interior && k < last; ++k)
            {
                if (all[k].first_layer)
                {
                    continue;
                }
                ++num_compared;
                if (!same_bits(all[k].value, interior->value))
                {
                    TBOX_ERROR("A patch that does not touch the physical boundary has the value "
                               << value_string(all[k].value) << " at the boundary face on level " << ln << ", "
                               << key_string(all[k]) << ", instead of the value " << value_string(interior->value)
                               << " of the patch that contains it\n");
                }
            }
            first = last;
        }
    }
    pout << "Compared " << num_compared
         << " faces on the physical boundary in the ghost boxes of patches that do not touch it with the patches that "
            "contain them.\n";
} // check_boundary_face_agreement

int
main(int argc, char* argv[])
{
    // Initialize IBAMR and libraries. Deinitialization is handled by this object as well.
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    // Suppress the warning of the cubic coarsen operator for refinement ratios below 4, because it contains a path.
    Logger::getInstance()->setWarning(false);

    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);

    { // cleanup dynamically allocated objects prior to shutdown

        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "out_of_place_ghost_fill.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<Database> test_db = input_db->getDatabase("test");
        const int ghost_width = test_db->getIntegerWithDefault("ghost_width", 1);
        const bool is_cell = test_db->getString("centering") == "CELL";

        // The source, the copy of the source that is filled in place, and the destinations of the two out-of-place
        // fills.
        Pointer<hier::Variable<NDIM>> Q_var;
        if (is_cell)
        {
            Q_var = new CellVariable<NDIM, double>("Q");
        }
        else
        {
            Q_var = new SideVariable<NDIM, double>("Q");
        }
        auto var_db = VariableDatabase<NDIM>::getDatabase();
        const IntVector<NDIM> ghost_cell_width(ghost_width);
        const int Q_idx = var_db->registerVariableAndContext(Q_var, var_db->getContext("SOURCE"), ghost_cell_width);
        const int in_place_idx =
            var_db->registerVariableAndContext(Q_var, var_db->getContext("IN_PLACE"), ghost_cell_width);
        const int out_of_place_idx =
            var_db->registerVariableAndContext(Q_var, var_db->getContext("OUT_OF_PLACE"), ghost_cell_width);
        const int reset_idx = var_db->registerVariableAndContext(Q_var, var_db->getContext("RESET"), ghost_cell_width);

        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = make_hierarchy(app_initializer, grid_geometry);
        for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            for (const int idx : { Q_idx, in_place_idx, out_of_place_idx, reset_idx })
            {
                level->allocatePatchData(idx);
            }
        }

        // Set the source to a quadratic function, also in the ghost boxes, as a previous fill would leave them. Add 1
        // to the values at the faces on the physical boundary, which then differ from Dirichlet data, and 1e-3 to the
        // values at the upper faces of each patch, so that the two copies of a face on the border of two patches
        // differ.
        const auto Q_fcn = make_quadratic(grid_geometry);
        const IntVector<NDIM> periodic_shift = grid_geometry->getPeriodicShift(IntVector<NDIM>(1));
        const std::vector<int> axes = data_axes(is_cell);
        for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            FineLevel level_domain;
            level_domain.domain = level->getPhysicalDomain();
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                for (const int axis : axes)
                {
                    const Box<NDIM> interior_box = index_box(patch->getBox(), axis);
                    for_each_index(ghost_index_box(patch, Q_idx, axis),
                                   axis,
                                   [&](const int ax, const hier::Index<NDIM>& i)
                                   {
                                       double value = exact_value(patch, ax, i, Q_fcn);
                                       if (on_physical_boundary(level_domain, periodic_shift, ax, i))
                                       {
                                           value += 1.0;
                                       }
                                       if (ax >= 0 && interior_box.contains(i) && i(ax) == interior_box.upper(ax))
                                       {
                                           value += 1.0e-3;
                                       }
                                       set_value(patch, Q_idx, ax, i, 0, value);
                                   });
                }
            }
        }
        Pointer<HierarchyDataOpsReal<NDIM, double>> hier_data_ops =
            HierarchyDataOpsManager<NDIM>::getManager()->getOperationsDouble(Q_var, patch_hierarchy, true);
        hier_data_ops->copyData(in_place_idx, Q_idx, /*interior_only*/ false);
        hier_data_ops->setToScalar(out_of_place_idx, SENTINEL, /*interior_only*/ false);
        hier_data_ops->setToScalar(reset_idx, SENTINEL, /*interior_only*/ false);

        // With bc_type = "ROBIN", the data have Dirichlet boundary conditions. Otherwise, the fills extrapolate.
        LocationIndexRobinBcCoefs<NDIM> dirichlet_bc_coef("dirichlet_bc_coef", nullptr);
        for (int location_index = 0; location_index < 2 * NDIM; ++location_index)
        {
            dirichlet_bc_coef.setBoundaryValue(location_index, 2.0);
        }
        std::vector<RobinBcCoefStrategy<NDIM>*> bc_coefs;
        if (test_db->getStringWithDefault("bc_type", "EXTRAPOLATION") == "ROBIN")
        {
            bc_coefs.assign(is_cell ? 1 : NDIM, &dirichlet_bc_coef);
        }
        Pointer<VariableFillPattern<NDIM>> fill_pattern;
        if (test_db->getBoolWithDefault("no_corners_pattern", false))
        {
            if (is_cell)
            {
                fill_pattern = new CellNoCornersFillPattern(ghost_width, /*overwrite_interior*/ false);
            }
            else
            {
                fill_pattern = new SideNoCornersFillPattern(ghost_width, /*overwrite_interior*/ false);
            }
        }
        const std::string refine_op_name = test_db->getStringWithDefault("refine_op", "NONE");
        const bool use_cf_interpolation = test_db->getBoolWithDefault("coarse_fine_interpolation", true);
        const std::string coarsen_op_name = test_db->getStringWithDefault("coarsen_op", "NONE");
        using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
        const auto make_component = [&](const int dst_idx, const int src_idx)
        {
            return InterpolationTransactionComponent(dst_idx,
                                                     src_idx,
                                                     refine_op_name,
                                                     use_cf_interpolation,
                                                     coarsen_op_name,
                                                     "LINEAR",
                                                     false,
                                                     bc_coefs,
                                                     fill_pattern,
                                                     "LINEAR",
                                                     nullptr /*sc_phys_bdry_op*/);
        };

        HierarchyGhostCellInterpolation in_place_fill;
        in_place_fill.initializeOperatorState(make_component(in_place_idx, in_place_idx), patch_hierarchy);
        in_place_fill.fillData(0.0);
        check_boundary_face_agreement(patch_hierarchy, in_place_idx, axes);

        HierarchyGhostCellInterpolation out_of_place_fill;
        out_of_place_fill.initializeOperatorState(make_component(out_of_place_idx, Q_idx), patch_hierarchy);
        out_of_place_fill.fillData(0.0);
        compare_fills(patch_hierarchy, in_place_idx, out_of_place_idx, axes, "out-of-place fill");

        HierarchyGhostCellInterpolation reset_fill;
        reset_fill.initializeOperatorState(make_component(Q_idx, Q_idx), patch_hierarchy);
        reset_fill.resetTransactionComponent(make_component(reset_idx, Q_idx));
        reset_fill.fillData(0.0);
        compare_fills(patch_hierarchy, in_place_idx, reset_idx, axes, "out-of-place fill built in place and reset");

    } // cleanup dynamically allocated objects prior to shutdown
} // main
