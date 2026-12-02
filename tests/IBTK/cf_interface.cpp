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
//
// With compare_in_place = TRUE in the test database, the test instead fills a copy of Q in place and a destination out
// of place from Q, with the refine type refine_op, coarse-fine interpolation if coarse_fine_interpolation (default
// TRUE), and the coarsen type coarsen_op (default "NONE"). It compares the two over the ghost box of every patch on
// every level, to the bit. Before the fills, the ghost values of Q are set to the function, and:
//
//   - wrong_source_dirichlet_faces = TRUE adds 1 to the values of Q at the faces on the physical boundary;
//   - inconsistent_shared_values = TRUE adds 1e-3 to the values of each patch on its upper border faces, so that the
//     two copies of each value on the border of two patches differ;
//   - no_corners_pattern = TRUE fills with a no-corners fill pattern that does not overwrite the patch interior;
//   - reset_to_other_destination = TRUE builds the out-of-place fill in place on Q and resets it to the destination;
//     and
//   - wall_face_agreement = TRUE also checks that the in-place fill gives the faces on the Dirichlet boundary in the
//     ghost box of a patch that does not touch that boundary the value of the patch that contains them.
//
// With wrong_source_dirichlet_faces = TRUE and compare_in_place = FALSE, the test instead fills one destination out of
// place from Q and another from a copy of Q with wrong values at the faces on the physical boundary, and compares the
// two in the same way.

// Dirichlet data equal to a function at the physical boundary, evaluated at the cell centers along the boundary. For
// side-centered data, the boundary operator shifts the patch geometry.
class FunctionDirichletBc : public RobinBcCoefStrategy<NDIM>
{
public:
    explicit FunctionDirichletBc(std::function<double(const VectorNd&)> fcn) : d_fcn(std::move(fcn))
    {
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

// Set the value of a patch datum at index i, for cell data (axis = -1) or side data.
static void
set_value(Pointer<Patch<NDIM>> patch,
          const int data_idx,
          const int axis,
          const hier::Index<NDIM>& i,
          const double value)
{
    if (axis < 0)
    {
        Pointer<CellData<NDIM, double>> data = patch->getPatchData(data_idx);
        (*data)(CellIndex<NDIM>(i)) = value;
    }
    else
    {
        Pointer<SideData<NDIM, double>> data = patch->getPatchData(data_idx);
        (*data)(SideIndex<NDIM>(i, axis, SideIndex<NDIM>::Lower)) = value;
    }
} // set_value

// Apply f to the side indices of the faces normal to axis d in box that lie on the boundary of the domain of a level,
// unless d is periodic.
template <typename F>
static void
for_each_boundary_face(Pointer<PatchLevel<NDIM>> level, const Box<NDIM>& box, const int d, F f)
{
    if (level->getGridGeometry()->getPeriodicShift(IntVector<NDIM>(1))(d) != 0)
    {
        return;
    }
    const Box<NDIM> domain = level->getPhysicalDomain().getBoundingBox();
    for (const int face : { domain.lower(d), domain.upper(d) + 1 })
    {
        Box<NDIM> faces = box;
        faces.lower(d) = std::max(faces.lower(d), face);
        faces.upper(d) = std::min(faces.upper(d), face);
        for_each_index(faces, d, f);
    }
} // for_each_boundary_face

// Check that each face of a Dirichlet boundary in the ghost box of a patch that does not touch that boundary has the
// value of the patch that contains the face, to the bit.
static void
check_wall_face_agreement(Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
                          const int data_idx,
                          std::ostringstream& failures)
{
    int num_compared = 0, num_differ = 0;
    for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
        const Box<NDIM> domain = level->getPhysicalDomain().getBoundingBox();
        std::vector<GhostValue> mine;
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            for (int d = 0; d < NDIM; ++d)
            {
                // The faces along the boundary, within the domain along the other axes.
                Box<NDIM> box = ghost_index_box(patch, data_idx, d);
                for (int e = 0; e < NDIM; ++e)
                {
                    if (e != d)
                    {
                        box.lower(e) = std::max(box.lower(e), domain.lower(e));
                        box.upper(e) = std::min(box.upper(e), domain.upper(e));
                    }
                }
                for_each_boundary_face(level,
                                       box,
                                       d,
                                       [&](const int axis, const hier::Index<NDIM>& i)
                                       {
                                           const bool contains = index_box(patch_box, axis).contains(i);
                                           const bool touches = i(axis) == domain.lower(axis) ?
                                                                    patch_box.lower(axis) == domain.lower(axis) :
                                                                    patch_box.upper(axis) == domain.upper(axis);
                                           if (contains || !touches)
                                           {
                                               GhostValue v;
                                               v.axis = axis;
                                               for (int k = 0; k < NDIM; ++k)
                                               {
                                                   v.idx[k] = i(k);
                                               }
                                               v.first_layer = contains ? 1 : 0;
                                               v.value = get_value(patch, data_idx, axis, i);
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
                if (all[last].first_layer) interior = &all[last];
                ++last;
            }
            for (std::size_t k = first; interior && k < last; ++k)
            {
                if (!all[k].first_layer)
                {
                    ++num_compared;
                    num_differ += !same_bits(all[k].value, interior->value);
                }
            }
            first = last;
        }
    }
    pout << "Compared " << num_compared
         << " wall faces in ghost boxes of patches that do not touch the wall: " << num_differ
         << " differ from the value of the patch that contains them.\n";
    if (num_differ > 0)
    {
        failures << "  " << num_differ << " wall faces in ghost boxes differ from the value of the containing patch\n";
    }
} // check_wall_face_agreement

// Fill a destination out of place from a source and compare it with a reference fill, to the bit, over the ghost box of
// every patch on every level. The ghost values of Q are set to the function first, as a previous fill would leave them.
// With compare_in_place, the source is Q and the reference is an in-place fill of a copy of the source. Otherwise the
// source is a copy of Q with wrong values at the Dirichlet faces, and the reference is an out-of-place fill from Q.
static void
compare_out_of_place_fill(Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
                          Pointer<Database> test_db,
                          Pointer<hier::Variable<NDIM>> Q_var,
                          const int Q_idx,
                          const int Q_copy_idx,
                          const int ghost_width,
                          const bool is_cell,
                          const std::string& refine_op_name,
                          const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                          const bool extend_linearly,
                          const std::function<double(const VectorNd&)>& Q_fcn)
{
    using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
    const bool compare_in_place = test_db->getBoolWithDefault("compare_in_place", false);
    const bool coarse_fine = test_db->getBoolWithDefault("coarse_fine_interpolation", true);
    const std::string coarsen_op_name = test_db->getStringWithDefault("coarsen_op", "NONE");
    const bool wrong_faces = test_db->getBoolWithDefault("wrong_source_dirichlet_faces", false);
    const bool inconsistent_shared_values = test_db->getBoolWithDefault("inconsistent_shared_values", false);
    const bool reset_to_other_destination = test_db->getBoolWithDefault("reset_to_other_destination", false);
    Pointer<VariableFillPattern<NDIM>> fill_pattern;
    if (test_db->getBoolWithDefault("no_corners_pattern", false))
    {
        fill_pattern = is_cell ? Pointer<VariableFillPattern<NDIM>>(new CellNoCornersFillPattern(ghost_width, false)) :
                                 Pointer<VariableFillPattern<NDIM>>(new SideNoCornersFillPattern(ghost_width, false));
    }
    const auto make_comp = [&](const int dst_idx, const int src_idx)
    {
        InterpolationTransactionComponent comp(dst_idx,
                                               src_idx,
                                               refine_op_name,
                                               coarse_fine,
                                               coarsen_op_name,
                                               "LINEAR",
                                               false,
                                               bc_coefs,
                                               fill_pattern,
                                               "LINEAR",
                                               nullptr /*sc_phys_bdry_op*/);
        comp.d_extend_coarse_data_linearly = extend_linearly;
        return comp;
    };

    auto var_db = VariableDatabase<NDIM>::getDatabase();
    const int ref_idx =
        var_db->registerVariableAndContext(Q_var, var_db->getContext("REFERENCE"), IntVector<NDIM>(ghost_width));
    const int dst_idx =
        var_db->registerVariableAndContext(Q_var, var_db->getContext("DESTINATION"), IntVector<NDIM>(ghost_width));
    const int src_idx = compare_in_place ? Q_idx : Q_copy_idx;
    const std::vector<int> axes = data_axes(is_cell);
    const int finest_ln = patch_hierarchy->getFinestLevelNumber();
    for (int ln = 0; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
        level->allocatePatchData(ref_idx);
        level->allocatePatchData(dst_idx);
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
                                   if (!interior_box.contains(i))
                                   {
                                       set_value(patch, Q_idx, ax, i, exact_value(patch, ax, i, Q_fcn));
                                   }
                               });
            }
            patch->getPatchData(Q_copy_idx)->copy(*patch->getPatchData(Q_idx));
            for (const int axis : axes)
            {
                if (axis < 0) continue;
                if (wrong_faces)
                {
                    for_each_boundary_face(level,
                                           ghost_index_box(patch, src_idx, axis),
                                           axis,
                                           [&](const int ax, const hier::Index<NDIM>& i) {
                                               set_value(patch, src_idx, ax, i, get_value(patch, src_idx, ax, i) + 1.0);
                                           });
                }
                if (inconsistent_shared_values)
                {
                    // The two copies of each value on the border of two patches differ.
                    Box<NDIM> upper_faces = index_box(patch->getBox(), axis);
                    upper_faces.lower(axis) = upper_faces.upper(axis);
                    for_each_index(upper_faces,
                                   axis,
                                   [&](const int ax, const hier::Index<NDIM>& i)
                                   { set_value(patch, src_idx, ax, i, get_value(patch, src_idx, ax, i) + 1.0e-3); });
                }
            }
            Pointer<PatchData<NDIM>> ref_data = patch->getPatchData(ref_idx);
            Pointer<PatchData<NDIM>> dst_data = patch->getPatchData(dst_idx);
            for (const Pointer<PatchData<NDIM>>& data : { ref_data, dst_data })
            {
                Pointer<CellData<NDIM, double>> cc_data = data;
                Pointer<SideData<NDIM, double>> sc_data = data;
                if (cc_data) cc_data->fillAll(SENTINEL);
                if (sc_data) sc_data->fillAll(SENTINEL);
            }
            if (compare_in_place)
            {
                ref_data->copy(*patch->getPatchData(src_idx));
            }
        }
    }

    // The reference fill, then the out-of-place fill, which may be built in place on the source and reset.
    HierarchyGhostCellInterpolation ref_fill;
    ref_fill.initializeOperatorState(make_comp(ref_idx, compare_in_place ? ref_idx : Q_idx), patch_hierarchy);
    ref_fill.fillData(0.0);
    HierarchyGhostCellInterpolation dst_fill;
    if (reset_to_other_destination)
    {
        dst_fill.initializeOperatorState(make_comp(src_idx, src_idx), patch_hierarchy);
        dst_fill.resetTransactionComponent(make_comp(dst_idx, src_idx));
    }
    else
    {
        dst_fill.initializeOperatorState(make_comp(dst_idx, src_idx), patch_hierarchy);
    }
    dst_fill.fillData(0.0);

    int num_compared = 0, num_differ = 0;
    double max_diff = 0.0;
    for (int ln = 0; ln <= finest_ln; ++ln)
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
                                   ++num_compared;
                                   num_differ += !same_bits(ref, value);
                                   max_diff = std::max(max_diff, std::abs(ref - value));
                               });
            }
        }
    }
    IBTK_MPI::sumReduction(&num_compared, 1);
    IBTK_MPI::sumReduction(&num_differ, 1);
    max_diff = IBTK_MPI::maxReduction(max_diff);
    std::ostringstream failures;
    if (compare_in_place)
    {
        pout << "Compared " << num_compared << " values of the in-place and out-of-place fills: " << num_differ
             << " differ.\n";
    }
    else
    {
        pout << "Compared " << num_compared << " values of the two out-of-place fills on all levels: " << num_differ
             << " differ; the largest difference is " << max_diff << ".\n";
    }
    if (num_differ > 0)
    {
        failures << "  " << num_differ << " values of the out-of-place fill differ from the reference fill\n";
    }
    if (test_db->getBoolWithDefault("wall_face_agreement", false))
    {
        check_wall_face_agreement(patch_hierarchy, ref_idx, failures);
    }
    if (!failures.str().empty())
    {
        TBOX_ERROR("cf_interface:\n" << failures.str());
    }
} // compare_out_of_place_fill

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
        // With bc_type = "ROBIN", the component has Dirichlet data equal to the function. With unrelated_robin_data, it
        // fills a linear function with Robin data unrelated to it, as the pressure does, which only the linear
        // extension of the coarse data reproduces.
        const bool use_robin = test_db->getStringWithDefault("bc_type", "EXTRAPOLATION") == "ROBIN";
        const bool unrelated_robin_data = test_db->getBoolWithDefault("unrelated_robin_data", false);
        const bool extend_linearly = test_db->getBoolWithDefault("extend_coarse_data_linearly", false);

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

        const std::function<double(const VectorNd&)> linear_fcn = [](const VectorNd& x)
        {
            double val = 1.0;
            for (int d = 0; d < NDIM; ++d)
            {
                val += x[d];
            }
            return val;
        };
        const std::function<double(const VectorNd&)> Q_fcn =
            unrelated_robin_data ? linear_fcn : make_quadratic(grid_geometry);

        auto var_db = VariableDatabase<NDIM>::getDatabase();
        const int Q_idx =
            var_db->registerVariableAndContext(Q_var, var_db->getContext("CTX"), IntVector<NDIM>(ghost_width));
        const int Q_nc_idx =
            var_db->registerVariableAndContext(Q_nc_var, var_db->getContext("CTX"), IntVector<NDIM>(ghost_width));
        const int Q_ad_idx =
            var_db->registerVariableAndContext(Q_ad_var, var_db->getContext("CTX"), IntVector<NDIM>(ghost_width));
        const int Q_copy_idx =
            var_db->registerVariableAndContext(Q_var, var_db->getContext("COPY"), IntVector<NDIM>(ghost_width));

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
            level->allocatePatchData(Q_copy_idx);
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
        std::vector<std::unique_ptr<FunctionDirichletBc>> bcs;
        std::vector<RobinBcCoefStrategy<NDIM>*> bc_coefs;
        if (use_robin)
        {
            const std::function<double(const VectorNd&)> bc_fcn =
                unrelated_robin_data ? std::function<double(const VectorNd&)>([](const VectorNd&) { return 1000.0; }) :
                                       Q_fcn;
            for (int c = 0; c < (is_cell ? 1 : NDIM); ++c)
            {
                bcs.push_back(std::make_unique<FunctionDirichletBc>(bc_fcn));
                bc_coefs.push_back(bcs.back().get());
            }
        }
        if (test_db->getBoolWithDefault("compare_in_place", false) ||
            test_db->getBoolWithDefault("wrong_source_dirichlet_faces", false))
        {
            compare_out_of_place_fill(patch_hierarchy,
                                      test_db,
                                      Q_var,
                                      Q_idx,
                                      Q_copy_idx,
                                      ghost_width,
                                      is_cell,
                                      refine_op_name,
                                      bc_coefs,
                                      extend_linearly,
                                      Q_fcn);
            return 0;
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
        ghost_cell_comps[0].d_extend_coarse_data_linearly = extend_linearly;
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
        no_corners_comps[0].d_extend_coarse_data_linearly = extend_linearly;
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
        // ghost cells across the faces of each patch, as wide as the ghost width. Another patch holds each face of the
        // fine level among them. The no-corners refine schedule sets it if a cell of that patch that touches the face
        // is in the ghost box of the patch. It does not set the other faces of the fine level, which are not compared,
        // unless compare_all_fine_faces is true: then every face of the fine level among them is compared, including
        // the face of a neighboring patch that bounds a gap of the width of the ghost region.
        const bool compare_all_fine_faces = test_db->getBoolWithDefault("compare_all_fine_faces", false);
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
                                               if (ax >= 0 && in_fine_level(fine, ax, i))
                                               {
                                                   // The cells above and below the face.
                                                   hier::Index<NDIM> below = i;
                                                   below(ax) -= 1;
                                                   const Box<NDIM> ghost_cells =
                                                       Box<NDIM>::grow(patch->getBox(), IntVector<NDIM>(ghost_width));
                                                   const bool copied =
                                                       compare_all_fine_faces ||
                                                       (ghost_cells.contains(i) && in_fine_level(fine, -1, i)) ||
                                                       (ghost_cells.contains(below) && in_fine_level(fine, -1, below));
                                                   if (!copied)
                                                   {
                                                       return;
                                                   }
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
        // patch strategy of a refine schedule, which is the interface of the adapter classes. These classes fill the
        // first ghost layer of a patch inside its tangential span, where a ghost location has one direction. Check
        // these values against the quadratic function. Nothing is printed if they are right.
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
            level->deallocatePatchData(Q_copy_idx);
        }

    } // cleanup dynamically allocated objects prior to shutdown
} // main
