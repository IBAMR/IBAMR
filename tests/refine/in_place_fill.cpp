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

// Fill each level above the coarsest from the coarser level with a refine operator twice: in place (source,
// destination, and scratch data are the same) and out of place, into separate destination data. Print how many fine
// values on the patches, including the values on their patch boundaries, the in-place fill changes, and how many values
// in the ghost box of each fine patch differ between the two fills.

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/Complex.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <NodeData.h>
#include <NodeIndex.h>
#include <NodeIterator.h>
#include <NodeVariable.h>
#include <PatchHierarchy.h>
#include <RefineAlgorithm.h>
#include <RefineOperator.h>
#include <RefinePatchStrategy.h>
#include <RefineSchedule.h>
#include <SideData.h>
#include <SideIndex.h>
#include <SideIterator.h>
#include <SideVariable.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include <ibtk/app_namespaces.h>

namespace
{
double
Q_value(const VectorNd& x)
{
    double val = 1.0;
    for (int d = 0; d < NDIM; ++d) val += x[d] + x[d] * x[d];
    return val;
}

double
exact_value(const VectorNd& x, const double*)
{
    return Q_value(x);
}

dcomplex
exact_value(const VectorNd& x, const dcomplex*)
{
    return dcomplex(Q_value(x), -2.0 * Q_value(x));
}

template <typename T>
T&
value(PatchData<NDIM>& data, const SideIndex<NDIM>& i)
{
    return static_cast<SideData<NDIM, T>&>(data)(i);
}

template <typename T>
T&
value(PatchData<NDIM>& data, const NodeIndex<NDIM>& i)
{
    return static_cast<NodeData<NDIM, T>&>(data)(i);
}

// Call f(i, on_face) for the index i of each value of the side or node data data_idx of patch on box. on_face(d) is 1
// if the values lie on cell boundaries in direction d.
template <typename T, typename F>
void
for_each_value(Patch<NDIM>& patch, const int data_idx, const Box<NDIM>& box, F f)
{
    Pointer<SideData<NDIM, T>> side_data = patch.getPatchData(data_idx);
    Pointer<NodeData<NDIM, T>> node_data = patch.getPatchData(data_idx);
    if (side_data)
    {
        const IntVector<NDIM>& directions = side_data->getDirectionVector();
        for (int axis = 0; axis < NDIM; ++axis)
        {
            if (!directions(axis)) continue;
            IntVector<NDIM> on_face(0);
            on_face(axis) = 1;
            for (SideIterator<NDIM> si(box, axis); si; si++) f(si(), on_face);
        }
    }
    else if (node_data)
    {
        for (NodeIterator<NDIM> ni(box); ni; ni++) f(ni(), IntVector<NDIM>(1));
    }
}

VectorNd
position(Patch<NDIM>& patch, const hier::Index<NDIM>& i, const IntVector<NDIM>& on_face)
{
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    const double* const dx = pgeom->getDx();
    const double* const xlow = pgeom->getXLower();
    const hier::Index<NDIM>& idx_low = patch.getBox().lower();
    VectorNd x;
    for (int d = 0; d < NDIM; ++d)
        x[d] = xlow[d] + dx[d] * (static_cast<double>(i(d) - idx_low(d)) + (on_face(d) ? 0.0 : 0.5));
    return x;
}

// Counts of compared values and the largest difference, summed over all processes when printed.
struct Differences
{
    std::string values, differ, largest_name;
    int n_compared = 0;
    int n_differ = 0;
    double largest = 0.0;

    void add(const double difference)
    {
        ++n_compared;
        if (difference != 0.0) ++n_differ;
        largest = std::max(largest, difference);
    }

    void print(const std::string& variable_name)
    {
        n_compared = IBTK_MPI::sumReduction(n_compared);
        n_differ = IBTK_MPI::sumReduction(n_differ);
        largest = IBTK_MPI::maxReduction(largest);
        pout << variable_name << ": " << n_compared << " " << values << ", " << n_differ << " " << differ << ", "
             << largest_name << " " << largest << "\n";
    }
};

// Set the exact values on the patch box of the in-place data and zero on the rest of its ghost box, and zero on the
// whole ghost box of the out-of-place data, so that values neither fill sets compare equal.
template <typename T>
void
set_values(Patch<NDIM>& patch, const int in_place_idx, const int out_of_place_idx)
{
    PatchData<NDIM>& in_place = *patch.getPatchData(in_place_idx);
    PatchData<NDIM>& out_of_place = *patch.getPatchData(out_of_place_idx);
    for_each_value<T>(patch,
                      in_place_idx,
                      in_place.getGhostBox(),
                      [&](const auto& i, const IntVector<NDIM>&)
                      {
                          value<T>(in_place, i) = T(0.0);
                          value<T>(out_of_place, i) = T(0.0);
                      });
    for_each_value<T>(patch,
                      in_place_idx,
                      patch.getBox(),
                      [&](const auto& i, const IntVector<NDIM>& on_face)
                      { value<T>(in_place, i) = exact_value(position(patch, i, on_face), static_cast<T*>(nullptr)); });
}

template <typename T>
void
compare_values(Patch<NDIM>& patch,
               const int in_place_idx,
               const int out_of_place_idx,
               Differences& changed,
               Differences& differences)
{
    PatchData<NDIM>& in_place = *patch.getPatchData(in_place_idx);
    PatchData<NDIM>& out_of_place = *patch.getPatchData(out_of_place_idx);
    for_each_value<T>(patch,
                      in_place_idx,
                      patch.getBox(),
                      [&](const auto& i, const IntVector<NDIM>& on_face) {
                          changed.add(std::abs(value<T>(in_place, i) -
                                               exact_value(position(patch, i, on_face), static_cast<T*>(nullptr))));
                      });
    for_each_value<T>(patch,
                      in_place_idx,
                      in_place.getGhostBox(),
                      [&](const auto& i, const IntVector<NDIM>&)
                      { differences.add(std::abs(value<T>(in_place, i) - value<T>(out_of_place, i))); });
}

// Set the values of scratch data outside the physical domain to the exact values. The schedules leave these values
// unset unless a strategy sets them, so without this the values that the refine operator reads next to a physical
// boundary would depend on whatever the newly allocated scratch data held.
class ExactValuesOutsideDomain : public RefinePatchStrategy<NDIM>
{
public:
    ExactValuesOutsideDomain(Pointer<CartesianGridGeometry<NDIM>> grid_geometry,
                             std::vector<int> scratch_idxs,
                             std::vector<bool> is_complex)
        : d_grid_geometry(grid_geometry), d_scratch_idxs(std::move(scratch_idxs)), d_is_complex(std::move(is_complex))
    {
    }

    void setPhysicalBoundaryConditions(Patch<NDIM>& patch, double, const IntVector<NDIM>&) override
    {
        for (unsigned int k = 0; k < d_scratch_idxs.size(); ++k)
        {
            if (!patch.checkAllocated(d_scratch_idxs[k])) continue;
            if (d_is_complex[k])
                set_outside_values<dcomplex>(patch, d_scratch_idxs[k]);
            else
                set_outside_values<double>(patch, d_scratch_idxs[k]);
        }
    }

    IntVector<NDIM> getRefineOpStencilWidth() const override
    {
        return IntVector<NDIM>(0);
    }

    void preprocessRefine(Patch<NDIM>&, const Patch<NDIM>&, const Box<NDIM>&, const IntVector<NDIM>&) override
    {
    }

    void postprocessRefine(Patch<NDIM>&, const Patch<NDIM>&, const Box<NDIM>&, const IntVector<NDIM>&) override
    {
    }

private:
    // A value lies outside the domain if it is more than a quarter of a cell past a boundary that is not periodic.
    template <typename T>
    void set_outside_values(Patch<NDIM>& patch, const int data_idx)
    {
        Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
        const double* const dx = pgeom->getDx();
        const double* const x_lower = d_grid_geometry->getXLower();
        const double* const x_upper = d_grid_geometry->getXUpper();
        const IntVector<NDIM> periodic_shift = d_grid_geometry->getPeriodicShift();
        PatchData<NDIM>& data = *patch.getPatchData(data_idx);
        for_each_value<T>(patch,
                          data_idx,
                          data.getGhostBox(),
                          [&](const auto& i, const IntVector<NDIM>& on_face)
                          {
                              const VectorNd x = position(patch, i, on_face);
                              bool outside = false;
                              for (int d = 0; d < NDIM; ++d)
                              {
                                  if (periodic_shift(d) != 0) continue;
                                  if (x[d] < x_lower[d] - 0.25 * dx[d] || x[d] > x_upper[d] + 0.25 * dx[d])
                                      outside = true;
                              }
                              if (outside) value<T>(data, i) = exact_value(x, static_cast<T*>(nullptr));
                          });
    }

    Pointer<CartesianGridGeometry<NDIM>> d_grid_geometry;
    std::vector<int> d_scratch_idxs;
    std::vector<bool> d_is_complex;
};
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "in_place_fill.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        Pointer<Database> test_db = input_db->getDatabase("test");

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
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

        const std::string centering = test_db->getString("CENTERING");
        const bool use_complex = test_db->getStringWithDefault("DATA_TYPE", "DOUBLE") == "COMPLEX";
        const bool second_variable = test_db->getBoolWithDefault("SECOND_VARIABLE_ALL_DIRECTIONS", false);
        const std::string refine_type = test_db->getString("REFINE_TYPE");

        // With a second variable, the first has only the x components; both share an equivalence class unless
        // RefineClasses compares side directions.
        std::vector<Pointer<Variable<NDIM>>> vars;
        std::vector<bool> is_complex;
        if (centering == "SIDE")
        {
            const int direction = second_variable ? 0 : -1;
            if (use_complex)
                vars.push_back(new SideVariable<NDIM, dcomplex>("Q", 1, true, direction));
            else
                vars.push_back(new SideVariable<NDIM, double>("Q", 1, true, direction));
            is_complex.push_back(use_complex);
            if (second_variable)
            {
                vars.push_back(new SideVariable<NDIM, double>("Q2"));
                is_complex.push_back(false);
            }
        }
        else if (centering == "NODE")
        {
            if (use_complex)
                vars.push_back(new NodeVariable<NDIM, dcomplex>("Q"));
            else
                vars.push_back(new NodeVariable<NDIM, double>("Q"));
            is_complex.push_back(use_complex);
        }

        auto var_db = VariableDatabase<NDIM>::getDatabase();
        std::vector<int> in_place_idxs, out_of_place_idxs;
        for (const auto& var : vars)
        {
            in_place_idxs.push_back(
                var_db->registerVariableAndContext(var, var_db->getContext("IN_PLACE"), IntVector<NDIM>(1)));
            out_of_place_idxs.push_back(
                var_db->registerVariableAndContext(var, var_db->getContext("OUT_OF_PLACE"), IntVector<NDIM>(1)));
        }

        gridding_algorithm->makeCoarsestLevel(patch_hierarchy, 0.0);
        int level_number = 0;
        bool done = false;
        while (!done && (gridding_algorithm->levelCanBeRefined(level_number)))
        {
            gridding_algorithm->makeFinerLevel(patch_hierarchy, 0.0, 0.0, 1);
            done = !patch_hierarchy->finerLevelExists(level_number);
            ++level_number;
        }
        const int finest_ln = patch_hierarchy->getFinestLevelNumber();

        for (int ln = 0; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            for (unsigned int k = 0; k < vars.size(); ++k)
            {
                level->allocatePatchData(in_place_idxs[k]);
                level->allocatePatchData(out_of_place_idxs[k]);
                for (PatchLevel<NDIM>::Iterator p(level); p; p++)
                {
                    Pointer<Patch<NDIM>> patch = level->getPatch(p());
                    if (is_complex[k])
                        set_values<dcomplex>(*patch, in_place_idxs[k], out_of_place_idxs[k]);
                    else
                        set_values<double>(*patch, in_place_idxs[k], out_of_place_idxs[k]);
                }
            }
        }

        // Both fills read the in-place data, on the level itself and on the coarser level.
        Pointer<RefineAlgorithm<NDIM>> in_place_fill = new RefineAlgorithm<NDIM>();
        Pointer<RefineAlgorithm<NDIM>> out_of_place_fill = new RefineAlgorithm<NDIM>();
        for (unsigned int k = 0; k < vars.size(); ++k)
        {
            Pointer<RefineOperator<NDIM>> refine_op = grid_geometry->lookupRefineOperator(vars[k], refine_type);
            TBOX_ASSERT(refine_op);
            in_place_fill->registerRefine(in_place_idxs[k], in_place_idxs[k], in_place_idxs[k], refine_op);
            out_of_place_fill->registerRefine(out_of_place_idxs[k], in_place_idxs[k], out_of_place_idxs[k], refine_op);
        }
        ExactValuesOutsideDomain in_place_boundary_values(grid_geometry, in_place_idxs, is_complex);
        ExactValuesOutsideDomain out_of_place_boundary_values(grid_geometry, out_of_place_idxs, is_complex);
        for (int ln = 1; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            out_of_place_fill->createSchedule(level, ln - 1, patch_hierarchy, &out_of_place_boundary_values)
                ->fillData(0.0);
            in_place_fill->createSchedule(level, ln - 1, patch_hierarchy, &in_place_boundary_values)->fillData(0.0);
        }

        for (unsigned int k = 0; k < vars.size(); ++k)
        {
            Differences changed{ "fine values checked", "changed by the fill", "largest change" };
            Differences differences{ "ghost box values compared with an out-of-place fill",
                                     "differ",
                                     "largest difference" };
            for (int ln = 1; ln <= finest_ln; ++ln)
            {
                Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
                for (PatchLevel<NDIM>::Iterator p(level); p; p++)
                {
                    Pointer<Patch<NDIM>> patch = level->getPatch(p());
                    if (is_complex[k])
                        compare_values<dcomplex>(*patch, in_place_idxs[k], out_of_place_idxs[k], changed, differences);
                    else
                        compare_values<double>(*patch, in_place_idxs[k], out_of_place_idxs[k], changed, differences);
                }
            }
            changed.print(vars[k]->getName());
            differences.print(vars[k]->getName());
        }

        for (int ln = 0; ln <= finest_ln; ++ln)
        {
            for (unsigned int k = 0; k < vars.size(); ++k)
            {
                patch_hierarchy->getPatchLevel(ln)->deallocatePatchData(in_place_idxs[k]);
                patch_hierarchy->getPatchLevel(ln)->deallocatePatchData(out_of_place_idxs[k]);
            }
        }
    }
}
