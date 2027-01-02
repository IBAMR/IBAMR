// ---------------------------------------------------------------------
//
// Copyright (c) 2017 - 2026 by the IBAMR developers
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
#include <ibtk/CartCellDoubleQuadraticCFInterpolation.h>
#include <ibtk/CartSideDoubleQuadraticCFInterpolation.h>
#include <ibtk/CellNoCornersFillPattern.h>
#include <ibtk/CoarseFineBoundaryRefinePatchStrategy.h>
#include <ibtk/ExtendedRobinBcCoefStrategy.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/SideNoCornersFillPattern.h>
#include <ibtk/muParserCartGridFunction.h>

#include <tbox/Logger.h>

#include <petscsys.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CoarsenAlgorithm.h>
#include <CoarsenSchedule.h>
#include <RefineAlgorithm.h>
#include <RefineOperator.h>
#include <RefineSchedule.h>
#include <RobinBcCoefStrategy.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iomanip>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "../coarse_fine_ghost_values.h"
#include "../tests.h"

#include <ibtk/app_namespaces.h>

using namespace coarse_fine_ghost_values;

// Fill the ghost cells (or faces) of a quadratic function at coarse-fine interfaces with the quadratic coarse-fine
// interpolation, with the default fill pattern and with a no-corners fill pattern. Check on the finest level that every
// coarse-fine ghost value equals the quadratic function, that all patches agree to the bit on every ghost value outside
// the fine level, that the no-corners fill gives the values of the default fill in the ghost cells across the faces of
// each patch, and that the interior values are unchanged. The command line is: executable <input file name>

// Dirichlet data equal to a function at the physical boundary, evaluated at the cell centers along the boundary. For
// side-centered data, the boundary operator shifts the patch geometry. With depends_on_target_patch_data, the object
// says that its boundary data read the patch data, as the normal stress term of TRACTION conditions does.
class FunctionDirichletBoundaryCondition : public ExtendedRobinBcCoefStrategy
{
public:
    FunctionDirichletBoundaryCondition(std::function<double(const VectorNd&)> fcn,
                                       const bool depends_on_target_patch_data)
        : d_fcn(std::move(fcn)), d_depends_on_target_patch_data(depends_on_target_patch_data)
    {
    }

    bool dependsOnTargetPatchData(const Patch<NDIM>& /*patch*/,
                                  const BoundaryBox<NDIM>& /*bdry_box*/,
                                  double /*fill_time*/) const override
    {
        return d_depends_on_target_patch_data;
    }

    void setBcCoefs(Pointer<ArrayData<NDIM, double>>& acoef_data,
                    Pointer<ArrayData<NDIM, double>>& bcoef_data,
                    Pointer<ArrayData<NDIM, double>>& gcoef_data,
                    const Pointer<SAMRAI::hier::Variable<NDIM>>& /*variable*/,
                    const Patch<NDIM>& patch,
                    const BoundaryBox<NDIM>& bdry_box,
                    double /*fill_time*/) const override
    {
        Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
        const double* const x_lower = pgeom->getXLower();
        const double* const x_upper = pgeom->getXUpper();
        const double* const dx = pgeom->getDx();
        const hier::Index<NDIM>& patch_lower = patch.getBox().lower();
        const unsigned int location_index = bdry_box.getLocationIndex();
        const unsigned int normal_axis = location_index / 2;
        const Box<NDIM>& box = (acoef_data ? acoef_data->getBox() : gcoef_data->getBox());
        for (Box<NDIM>::Iterator b(box); b; b++)
        {
            const hier::Index<NDIM>& i = b();
            VectorNd x;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                if (d == normal_axis)
                {
                    x[d] = location_index % 2 == 0 ? x_lower[d] : x_upper[d];
                }
                else
                {
                    x[d] = x_lower[d] + dx[d] * (static_cast<double>(i(d) - patch_lower(d)) + 0.5);
                }
            }
            if (acoef_data)
            {
                (*acoef_data)(i, 0) = 1.0;
            }
            if (bcoef_data)
            {
                (*bcoef_data)(i, 0) = 0.0;
            }
            if (gcoef_data)
            {
                (*gcoef_data)(i, 0) = d_fcn(x);
            }
        }
    }

    IntVector<NDIM> numberOfExtensionsFillable() const override
    {
        return IntVector<NDIM>(128);
    }

private:
    std::function<double(const VectorNd&)> d_fcn;
    bool d_depends_on_target_patch_data;
};

// Summary of the ghost values at the distinct ghost locations outside the fine level that are away from the physical
// boundary. The ghost locations are cells (or faces) in the ghost region of some patch. The coarse-fine locations are
// those that get a coarse-fine value.
struct GhostSummary
{
    double num_locations = 0.0;
    double num_coarse_fine = 0.0;
    double max_abs = 0.0;
};

// Each ghost location enters the summary once, so it does not depend on the partition of the fine level or on the
// processes that own the patches.
static void
print_summary(const GhostSummary& s)
{
    pout << std::setprecision(14) << "ghost locations = " << s.num_locations << '\n'
         << "coarse-fine ghost locations = " << s.num_coarse_fine << '\n'
         << "largest absolute coarse-fine ghost value = " << s.max_abs << '\n';
} // print_summary

int
main(int argc, char* argv[])
{
    // Initialize IBAMR and libraries. Deinitialization is handled by this object as well.
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);

    { // cleanup dynamically allocated objects prior to shutdown

        // Parse command line options, set some standard options from the input
        // file, and enable file logging.
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "ghost_cells.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        // Create major algorithm and data objects that comprise the
        // application.  These objects are configured from the input database.
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<Database> test_db = input_db->getDatabase("test");
        const int ghost_width = test_db->getIntegerWithDefault("ghost_width", 1);
        const std::string refine_op_name = test_db->getStringWithDefault("refine_op", "NONE");
        const bool is_cell = test_db->getString("centering").compare("CELL") == 0;
        // With bc_type = "ROBIN", the component has Dirichlet data equal to the function. With
        // boundary_data_depend_on_patch_data, the boundary condition objects say that their data read the patch data,
        // which needs two ghost cells.
        const bool use_robin = test_db->getStringWithDefault("bc_type", "EXTRAPOLATION") == "ROBIN";
        const bool boundary_data_depend_on_patch_data =
            test_db->getBoolWithDefault("boundary_data_depend_on_patch_data", false);

        // Create cell-centered or side-centered quantities, and initialize them with a quadratic function. The second
        // quantity is filled with a no-corners fill pattern.
        Pointer<hier::Variable<NDIM>> Q_var, Q_nc_var, Q_ad_var;
        if (is_cell)
        {
            Q_var = new CellVariable<NDIM, double>("Q");
            Q_nc_var = new CellVariable<NDIM, double>("Q_no_corners");
            Q_ad_var = new CellVariable<NDIM, double>("Q_adapter");
        }
        else
        {
            Q_var = new SideVariable<NDIM, double>("Q");
            Q_nc_var = new SideVariable<NDIM, double>("Q_no_corners");
            Q_ad_var = new SideVariable<NDIM, double>("Q_adapter");
        }

        const auto Q_fcn = make_quadratic(grid_geometry);

        auto var_db = VariableDatabase<NDIM>::getDatabase();
        const int Q_idx =
            var_db->registerVariableAndContext(Q_var, var_db->getContext("CTX"), IntVector<NDIM>(ghost_width));
        const int Q_nc_idx =
            var_db->registerVariableAndContext(Q_nc_var, var_db->getContext("CTX"), IntVector<NDIM>(ghost_width));
        const int Q_ad_idx =
            var_db->registerVariableAndContext(Q_ad_var, var_db->getContext("CTX"), IntVector<NDIM>(ghost_width));

        // Initialize the AMR patch hierarchy.
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = make_hierarchy(app_initializer, grid_geometry);

        // Allocate patch data
        int coarsest_ln = 0, finest_ln = patch_hierarchy->getFinestLevelNumber();
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            level->allocatePatchData(Q_idx);
            level->allocatePatchData(Q_nc_idx);
            level->allocatePatchData(Q_ad_idx);
        }

        // Fill in initial data
        fill_quadratic(patch_hierarchy, { Q_idx, Q_nc_idx, Q_ad_idx }, Q_fcn);
        const bool perturb_faces = test_db->getBoolWithDefault("perturb_unprioritized_shared_faces", false);
        if (perturb_faces)
        {
            perturb_unprioritized_shared_faces(patch_hierarchy, { Q_idx, Q_nc_idx, Q_ad_idx });
        }

        // Fill the ghost cells with the coarse-fine interface operator, with the default fill pattern and with a
        // no-corners fill pattern.
        using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
        std::vector<std::unique_ptr<FunctionDirichletBoundaryCondition>> bcs;
        std::vector<RobinBcCoefStrategy<NDIM>*> bc_coefs;
        if (use_robin)
        {
            for (int c = 0; c < (is_cell ? 1 : NDIM); ++c)
            {
                bcs.push_back(
                    std::make_unique<FunctionDirichletBoundaryCondition>(Q_fcn, boundary_data_depend_on_patch_data));
                bc_coefs.push_back(bcs.back().get());
            }
        }
        std::vector<InterpolationTransactionComponent> ghost_cell_comps(1);
        ghost_cell_comps[0] = InterpolationTransactionComponent(Q_idx,
                                                                Q_idx,
                                                                refine_op_name,
                                                                true,
                                                                "NONE",
                                                                "LINEAR",
                                                                false,
                                                                bc_coefs,
                                                                nullptr /*fill_pattern*/,
                                                                "LINEAR",
                                                                nullptr /*sc_phys_bdry_op*/);
        HierarchyGhostCellInterpolation hier_ghost_cell;
        hier_ghost_cell.initializeOperatorState(ghost_cell_comps, patch_hierarchy);
        hier_ghost_cell.fillData(0.0);

        Pointer<VariableFillPattern<NDIM>> no_corners_pattern;
        if (is_cell)
        {
            no_corners_pattern = new CellNoCornersFillPattern(ghost_width, /*overwrite_interior*/ false);
        }
        else
        {
            no_corners_pattern = new SideNoCornersFillPattern(ghost_width, /*overwrite_interior*/ false);
        }
        std::vector<InterpolationTransactionComponent> no_corners_comps(1);
        no_corners_comps[0] = InterpolationTransactionComponent(Q_nc_idx,
                                                                Q_nc_idx,
                                                                refine_op_name,
                                                                true,
                                                                "NONE",
                                                                "LINEAR",
                                                                false,
                                                                bc_coefs,
                                                                no_corners_pattern,
                                                                "LINEAR",
                                                                nullptr /*sc_phys_bdry_op*/);
        HierarchyGhostCellInterpolation hier_ghost_cell_no_corners;
        hier_ghost_cell_no_corners.initializeOperatorState(no_corners_comps, patch_hierarchy);
        hier_ghost_cell_no_corners.fillData(0.0);

        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(patch_hierarchy->getFinestLevelNumber());
        FineLevel fine = make_fine_level(patch_hierarchy, grid_geometry);
        fine.coarse_data_extended = use_robin || ghost_width >= 2;
        const std::vector<int> axes = data_axes(is_cell);

        // The exact value of the quadratic function at a ghost cell or face of a patch.
        auto exact = [&](Pointer<Patch<NDIM>> patch, const int axis, const hier::Index<NDIM>& i)
        { return exact_value(patch, axis, i, Q_fcn); };

        std::ostringstream failures;
        GhostSummary summary;

        // Check that every ghost cell (or face) that is not in the fine level and that has fine-level cells (or faces)
        // on one side at distances one and two gets the exact value of the quadratic function. Such a cell is at the
        // coarse-fine interface of some patch of the level, whatever its position relative to the patch whose ghost box
        // contains it: beyond the end of the patch, deep in its ghost region, or at a convex or a concave corner.
        {
            int num_checked = 0, num_wrong = 0;
            std::string wrong_cells;
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                for (const int axis : axes)
                {
                    for_each_index(ghost_index_box(patch, Q_idx, axis),
                                   axis,
                                   [&](const int ax, const hier::Index<NDIM>& i)
                                   {
                                       if (!away_from_boundary(fine, i) ||
                                           coarse_fine_terms(fine, ax, i, ghost_width).empty())
                                       {
                                           return;
                                       }
                                       ++num_checked;
                                       const double value = get_value(patch, Q_idx, ax, i);
                                       if (!IBTK::abs_equal_eps(value, exact(patch, ax, i)))
                                       {
                                           if (num_wrong++ < 60)
                                           {
                                               std::ostringstream os;
                                               os << "    axis " << ax << " index " << i << " patch " << patch->getBox()
                                                  << " computed " << value << " exact " << exact(patch, ax, i) << "\n";
                                               wrong_cells += os.str();
                                           }
                                       }
                                   });
                }
            }
            IBTK_MPI::sumReduction(&num_checked, 1);
            int num_wrong_all = num_wrong;
            IBTK_MPI::sumReduction(&num_wrong_all, 1);
            pout << "Checked " << num_checked
                 << " ghost values at coarse-fine interfaces against the quadratic function.\n";
            if (num_wrong_all > 0)
            {
                failures << "  " << num_wrong_all
                         << " coarse-fine ghost values differ from the quadratic function (the first ones on this "
                            "process):\n"
                         << wrong_cells;
            }
        }

        // The values of the ghost cells (or faces) that are not in the fine level and that are away from the physical
        // boundary, or all of them if include_near_boundary is true, in the ghost regions of all patches on all
        // processes, sorted by location.
        auto collect_ghost_values =
            [&](Pointer<PatchLevel<NDIM>> level, const FineLevel& fine, const bool include_near_boundary)
        {
            std::vector<GhostValue> mine;
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                for (const int axis : axes)
                {
                    const Box<NDIM> ring_box = index_box(Box<NDIM>::grow(patch->getBox(), IntVector<NDIM>(1)), axis);
                    const Box<NDIM> interior_box = index_box(patch->getBox(), axis);
                    for_each_index(ghost_index_box(patch, Q_idx, axis),
                                   axis,
                                   [&](const int ax, const hier::Index<NDIM>& i)
                                   {
                                       if (interior_box.contains(i) || !in_boxes(fine.domain, ax, i) ||
                                           (!include_near_boundary && !away_from_boundary(fine, i)) ||
                                           in_fine_level(fine, ax, i))
                                       {
                                           return;
                                       }
                                       GhostValue v;
                                       v.axis = ax;
                                       for (int d = 0; d < NDIM; ++d)
                                       {
                                           v.idx[d] = i(d);
                                       }
                                       v.first_layer = ring_box.contains(i) ? 1 : 0;
                                       v.value = get_value(patch, Q_idx, ax, i);
                                       mine.push_back(v);
                                   });
                }
            }
            // Gather the values of all patches on all processes.
            std::vector<GhostValue> all = gather_all(mine);
            std::stable_sort(all.begin(), all.end(), less_key);
            return all;
        };

        // Check that all patches agree, to the bit, on the value of every ghost cell (or face) that is not in the fine
        // level. Set A is every such ghost cell. Set B is the cells that are in the first ghost layer of some patch,
        // within one cell of the tangential range of that patch; it is a diagnostic, a subset of set A.
        {
            const std::vector<GhostValue> all = collect_ghost_values(level, fine, false);

            int num_differ_a = 0;
            std::string examples;
            for (const char set : { 'B', 'A' })
            {
                int num_shared = 0, num_differ = 0;
                std::string set_examples;
                for (std::size_t first = 0; first < all.size();)
                {
                    std::size_t last = first;
                    bool in_set = false;
                    while (last < all.size() && same_key(all[first], all[last]))
                    {
                        if (all[last].first_layer)
                        {
                            in_set = true;
                        }
                        ++last;
                    }
                    if (last - first > 1 && (set == 'A' || in_set))
                    {
                        ++num_shared;
                        bool differ = false;
                        for (std::size_t k = first + 1; k < last; ++k)
                        {
                            if (!same_bits(all[first].value, all[k].value))
                            {
                                differ = true;
                            }
                        }
                        if (differ)
                        {
                            if (num_differ < 40)
                            {
                                set_examples += "    " + key_string(all[first]) + ":";
                                for (std::size_t k = first; k < last; ++k)
                                {
                                    set_examples += " " + value_string(all[k].value) + (all[k].first_layer ? "*" : "");
                                }
                                set_examples += "\n";
                            }
                            ++num_differ;
                        }
                    }
                    first = last;
                }
                pout << "Compared " << num_shared << " ghost cells that several patches contain, set " << set
                     << (set == 'A' ? " (all ghost cells outside the fine level)" :
                                      " (first ghost layer, within one cell of the tangential range)")
                     << ": " << num_differ << " differ.\n";
                if (set == 'A')
                {
                    num_differ_a = num_differ;
                    examples = set_examples;
                }
            }
            if (num_differ_a > 0)
            {
                failures << "  patches disagree on " << num_differ_a
                         << " ghost values in set A (* marks the first ghost layer of the patch):\n"
                         << examples;
            }

            // Summarize the value at each ghost location once, in the order of the sorted keys. Every process has all
            // the values.
            for (std::size_t k = 0; k < all.size(); ++k)
            {
                if (k > 0 && same_key(all[k - 1], all[k]))
                {
                    continue;
                }
                summary.num_locations += 1.0;
                hier::Index<NDIM> i;
                for (int d = 0; d < NDIM; ++d)
                {
                    i(d) = all[k].idx[d];
                }
                if (coarse_fine_terms(fine, all[k].axis, i, ghost_width).empty())
                {
                    continue;
                }
                const double v = all[k].value;
                summary.num_coarse_fine += 1.0;
                summary.max_abs = std::max(summary.max_abs, std::abs(v));
            }
        }

        check_fine_level_agreement(level, fine, grid_geometry, Q_idx, axes, is_cell, failures);

        // Check that the cells that the no-corners fill fills have the values of the default fill, to the bit: the
        // ghost cells across the faces of each patch, as wide as the ghost width. These include every face of the fine
        // level among them, also the face of a neighboring patch that bounds a gap of the width of the ghost region.
        {
            int num_compared = 0, num_differ = 0;
            std::string first_differ;
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                for (const int axis : axes)
                {
                    const Box<NDIM> axis_patch_box = index_box(patch->getBox(), axis);
                    for (int d = 0; d < NDIM; ++d)
                    {
                        for (const int side : { -1, +1 })
                        {
                            Box<NDIM> ghost_cells_across_face = axis_patch_box;
                            if (side < 0)
                            {
                                ghost_cells_across_face.lower(d) = axis_patch_box.lower(d) - ghost_width;
                                ghost_cells_across_face.upper(d) = axis_patch_box.lower(d) - 1;
                            }
                            else
                            {
                                ghost_cells_across_face.lower(d) = axis_patch_box.upper(d) + 1;
                                ghost_cells_across_face.upper(d) = axis_patch_box.upper(d) + ghost_width;
                            }
                            for_each_index(ghost_cells_across_face,
                                           axis,
                                           [&](const int ax, const hier::Index<NDIM>& i)
                                           {
                                               if (!in_boxes(fine.domain, ax, i) || !away_from_boundary(fine, i))
                                               {
                                                   return;
                                               }
                                               ++num_compared;
                                               const double v = get_value(patch, Q_idx, ax, i);
                                               const double v_nc = get_value(patch, Q_nc_idx, ax, i);
                                               if (!same_bits(v, v_nc) && num_differ++ < 20)
                                               {
                                                   std::ostringstream os;
                                                   os << "    axis " << ax << " index " << i << " patch "
                                                      << patch->getBox() << " default fill " << v << " no-corners fill "
                                                      << v_nc << "\n";
                                                   first_differ += os.str();
                                               }
                                           });
                        }
                    }
                }
            }
            IBTK_MPI::sumReduction(&num_compared, 1);
            int num_differ_all = num_differ;
            IBTK_MPI::sumReduction(&num_differ_all, 1);
            pout << "Compared " << num_compared
                 << " ghost values of the no-corners fill with the default fill: " << num_differ_all << " differ.\n";
            if (num_differ_all > 0)
            {
                failures << "  " << num_differ_all
                         << " ghost values of the no-corners fill differ from the default fill (the first ones on this "
                            "process):\n"
                         << first_differ;
            }
        }

        check_interior_unchanged(level,
                                 { Q_idx, Q_nc_idx },
                                 axes,
                                 Q_fcn,
                                 perturb_faces ? std::vector<int>{ Q_nc_idx } : std::vector<int>(),
                                 failures);

        // Fill a third variable with the quadratic coarse-fine interpolation strategy of the data centering as the
        // patch strategy of a refine schedule. These classes fill the first ghost layer of a patch inside its
        // tangential span, where a ghost location has one direction. Check these values against the quadratic
        // function. Nothing is printed if they are right.
        if (test_db->getBoolWithDefault("check_patch_strategy", true))
        {
            // The adapter classes extend no coarse data beyond the physical boundary.
            FineLevel unextended = fine;
            unextended.coarse_data_extended = false;
            std::unique_ptr<CoarseFineBoundaryRefinePatchStrategy> cf_strategy;
            if (is_cell)
            {
                cf_strategy = std::make_unique<CartCellDoubleQuadraticCFInterpolation>();
            }
            else
            {
                cf_strategy = std::make_unique<CartSideDoubleQuadraticCFInterpolation>();
            }
            cf_strategy->setPatchDataIndex(Q_ad_idx);
            cf_strategy->setPatchHierarchy(patch_hierarchy);
            Pointer<RefineAlgorithm<NDIM>> refine_alg = new RefineAlgorithm<NDIM>();
            Pointer<RefineOperator<NDIM>> refine_op = nullptr;
            refine_alg->registerRefine(Q_ad_idx, Q_ad_idx, Q_ad_idx, refine_op);
            for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
            {
                Pointer<PatchLevel<NDIM>> ad_level = patch_hierarchy->getPatchLevel(ln);
                refine_alg->createSchedule(ad_level, ln - 1, patch_hierarchy, cf_strategy.get())->fillData(0.0);
                for (PatchLevel<NDIM>::Iterator p(ad_level); p; p++)
                {
                    Pointer<Patch<NDIM>> patch = ad_level->getPatch(p());
                    cf_strategy->computeNormalExtension(
                        *patch, ad_level->getRatioToCoarserLevel(), patch->getPatchData(Q_ad_idx)->getGhostCellWidth());
                }
            }
            cf_strategy->clearPatchHierarchy();

            int num_checked = 0, num_wrong = 0;
            std::string wrong_cells;
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                for (const int axis : axes)
                {
                    const Box<NDIM> interior_box = index_box(patch->getBox(), axis);
                    const Box<NDIM> ring_box = index_box(Box<NDIM>::grow(patch->getBox(), IntVector<NDIM>(1)), axis);
                    for_each_index(ring_box,
                                   axis,
                                   [&](const int ax, const hier::Index<NDIM>& i)
                                   {
                                       int num_outside = 0;
                                       for (int d = 0; d < NDIM; ++d)
                                       {
                                           if (i(d) < interior_box.lower(d) || i(d) > interior_box.upper(d))
                                           {
                                               ++num_outside;
                                           }
                                       }
                                       if (num_outside != 1 || !away_from_boundary(unextended, i) ||
                                           coarse_fine_terms(unextended, ax, i, 1).size() != 1)
                                       {
                                           return;
                                       }
                                       ++num_checked;
                                       const double value = get_value(patch, Q_ad_idx, ax, i);
                                       if (!IBTK::abs_equal_eps(value, exact(patch, ax, i)) && num_wrong++ < 60)
                                       {
                                           std::ostringstream os;
                                           os << "    axis " << ax << " index " << i << " patch " << patch->getBox()
                                              << " computed " << value << " exact " << exact(patch, ax, i) << "\n";
                                           wrong_cells += os.str();
                                       }
                                   });
                }
            }
            int num_wrong_all = num_wrong;
            IBTK_MPI::sumReduction(&num_wrong_all, 1);
            if (num_wrong_all > 0)
            {
                failures << "  " << num_wrong_all
                         << " ghost values of the patch strategy differ from the quadratic function (the first ones "
                            "on this process):\n"
                         << wrong_cells;
            }
        }

        // Fill the same quadratic function on a hierarchy whose fine level covers the same region with other patches,
        // and compare the ghost values of the two layouts to the bit.
        if (test_db->keyExists("relayout_fine_boxes"))
        {
            Pointer<PatchHierarchy<NDIM>> relaid_hierarchy =
                make_hierarchy(app_initializer, grid_geometry, "relayout_fine_boxes");
            for (int ln = 0; ln <= relaid_hierarchy->getFinestLevelNumber(); ++ln)
            {
                relaid_hierarchy->getPatchLevel(ln)->allocatePatchData(Q_idx);
            }
            fill_quadratic(relaid_hierarchy, { Q_idx }, Q_fcn);
            if (perturb_faces)
            {
                perturb_unprioritized_shared_faces(relaid_hierarchy, { Q_idx });
            }
            HierarchyGhostCellInterpolation relaid_ghost_cell;
            relaid_ghost_cell.initializeOperatorState(ghost_cell_comps, relaid_hierarchy);
            relaid_ghost_cell.fillData(0.0);
            Pointer<PatchLevel<NDIM>> relaid_level =
                relaid_hierarchy->getPatchLevel(relaid_hierarchy->getFinestLevelNumber());
            const std::vector<GhostValue> ghost_values = collect_ghost_values(level, fine, true);
            const std::vector<GhostValue> relaid_values =
                collect_ghost_values(relaid_level, make_fine_level(relaid_hierarchy, grid_geometry), true);
            int num_compared = 0, num_differ = 0;
            std::string examples;
            for (std::size_t a = 0, b = 0; a < ghost_values.size() && b < relaid_values.size();)
            {
                if (less_key(ghost_values[a], relaid_values[b]))
                {
                    ++a;
                }
                else if (less_key(relaid_values[b], ghost_values[a]))
                {
                    ++b;
                }
                else
                {
                    ++num_compared;
                    if (!same_bits(ghost_values[a].value, relaid_values[b].value))
                    {
                        if (num_differ++ < 40)
                        {
                            examples += "    " + key_string(ghost_values[a]) + ": " +
                                        value_string(ghost_values[a].value) + " " +
                                        value_string(relaid_values[b].value) + "\n";
                        }
                    }
                    ++a;
                    ++b;
                }
            }
            pout << "Compared " << num_compared
                 << " ghost values of two patch layouts of the fine level: " << num_differ << " differ.\n";
            if (num_differ > 0)
            {
                failures << "  " << num_differ << " ghost values differ between the two patch layouts:\n" << examples;
            }
            for (int ln = 0; ln <= relaid_hierarchy->getFinestLevelNumber(); ++ln)
            {
                relaid_hierarchy->getPatchLevel(ln)->deallocatePatchData(Q_idx);
            }
        }

        // Fill a function that is not quadratic with each ghost width up to that of the test, and compare the values of
        // the layers that a smaller width has with those of the full width, away from the physical boundary. A ghost
        // takes only the directions in which it lies in the smallest layer, so its value does not depend on the ghost
        // width. The fills have no Robin coefficients, so only those of ghost width 2 or more extend the coarse data
        // beyond the physical boundary, and the comparison leaves out the cells (faces) near it.
        if (ghost_width > 1)
        {
            FineLevel unextended = fine;
            unextended.coarse_data_extended = false;
            const IntVector<NDIM> periodic_shift = grid_geometry->getPeriodicShift(IntVector<NDIM>(1));
            const auto R_fcn = [&](const VectorNd& x) -> double
            {
                double val = 1.0;
                for (int d = 0; d < NDIM; ++d)
                {
                    const double s = (x[d] - grid_geometry->getXLower()[d]) /
                                     (grid_geometry->getXUpper()[d] - grid_geometry->getXLower()[d]);
                    val += periodic_shift(d) != 0 ? std::cos(2.0 * M_PI * s) : std::sin(3.0 * s + d);
                }
                return val;
            };
            std::vector<int> R_idxs;
            for (int width = 1; width <= ghost_width; ++width)
            {
                Pointer<hier::Variable<NDIM>> R_var;
                const std::string name = "R_width_" + std::to_string(width);
                if (is_cell)
                {
                    R_var = new CellVariable<NDIM, double>(name);
                }
                else
                {
                    R_var = new SideVariable<NDIM, double>(name);
                }
                const int R_idx =
                    var_db->registerVariableAndContext(R_var, var_db->getContext("CTX"), IntVector<NDIM>(width));
                for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
                {
                    patch_hierarchy->getPatchLevel(ln)->allocatePatchData(R_idx);
                }
                fill_quadratic(patch_hierarchy, { R_idx }, R_fcn);
                std::vector<InterpolationTransactionComponent> R_comps(1);
                R_comps[0] = InterpolationTransactionComponent(
                    R_idx, refine_op_name, true, "NONE", "NONE", false, nullptr /*bdry_conds*/);
                HierarchyGhostCellInterpolation R_ghost_cell;
                R_ghost_cell.initializeOperatorState(R_comps, patch_hierarchy);
                R_ghost_cell.fillData(0.0);
                R_idxs.push_back(R_idx);
            }
            const int full_idx = R_idxs.back();
            for (int width = 1; width < ghost_width; ++width)
            {
                const int R_idx = R_idxs[width - 1];
                int num_compared = 0, num_differ = 0;
                double max_difference = 0.0;
                for (PatchLevel<NDIM>::Iterator p(level); p; p++)
                {
                    Pointer<Patch<NDIM>> patch = level->getPatch(p());
                    for (const int axis : axes)
                    {
                        const Box<NDIM> interior_box = index_box(patch->getBox(), axis);
                        for_each_index(ghost_index_box(patch, R_idx, axis),
                                       axis,
                                       [&](const int ax, const hier::Index<NDIM>& i)
                                       {
                                           const double value = get_value(patch, R_idx, ax, i);
                                           const double full_value = get_value(patch, full_idx, ax, i);
                                           if (interior_box.contains(i) || !away_from_boundary(unextended, i) ||
                                               (value == SENTINEL && full_value == SENTINEL))
                                           {
                                               return;
                                           }
                                           ++num_compared;
                                           const double difference = std::abs(value - full_value);
                                           if (difference != 0.0)
                                           {
                                               ++num_differ;
                                               max_difference = std::max(max_difference, difference);
                                           }
                                       });
                    }
                }
                IBTK_MPI::sumReduction(&num_compared, 1);
                IBTK_MPI::sumReduction(&num_differ, 1);
                max_difference = IBTK_MPI::maxReduction(max_difference);
                pout << "Compared " << num_compared << " ghost values of ghost width " << width
                     << " with those of ghost width " << ghost_width << ": " << num_differ << " differ";
                if (num_differ > 0)
                {
                    pout << ", by at most " << std::setprecision(3) << max_difference;
                    failures << "  " << num_differ << " ghost values of ghost width " << width
                             << " differ from those of ghost width " << ghost_width << "\n";
                }
                pout << ".\n";
            }
            for (const int R_idx : R_idxs)
            {
                for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
                {
                    patch_hierarchy->getPatchLevel(ln)->deallocatePatchData(R_idx);
                }
            }
        }

        print_summary(summary);

        if (!failures.str().empty())
        {
            TBOX_ERROR("cf_interface:\n" << failures.str());
        }

        // Deallocate patch data
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            level->deallocatePatchData(Q_idx);
            level->deallocatePatchData(Q_nc_idx);
            level->deallocatePatchData(Q_ad_idx);
        }

    } // cleanup dynamically allocated objects prior to shutdown
} // main
