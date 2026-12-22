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
#include <ibtk/EdgeDataSynchronization.h>
#include <ibtk/FaceDataSynchronization.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/NodeDataSynchronization.h>
#include <ibtk/SideDataSynchronization.h>
#include <ibtk/SideNoCornersFillPattern.h>

#include <tbox/Database.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <ArrayData.h>
#include <Box.h>
#include <BoxArray.h>
#include <CartesianGridGeometry.h>
#include <CoarsenAlgorithm.h>
#include <CoarsenSchedule.h>
#include <EdgeData.h>
#include <EdgeGeometry.h>
#include <EdgeVariable.h>
#include <FaceData.h>
#include <FaceGeometry.h>
#include <FaceVariable.h>
#include <Index.h>
#include <IntVector.h>
#include <NodeData.h>
#include <NodeGeometry.h>
#include <NodeVariable.h>
#include <OuteredgeVariable.h>
#include <OuterfaceVariable.h>
#include <OuternodeVariable.h>
#include <OutersideVariable.h>
#include <Patch.h>
#include <PatchData.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <ProcessorMapping.h>
#include <RefineAlgorithm.h>
#include <RefineSchedule.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideVariable.h>
#include <Variable.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <vector>

// Report which patch's value an operation uses on each patch boundary. The test
// counts values by the source cells that touch them
//   source level boundary: one patch and cells outside the source level
//   two patches:           two patches and no others
//   three or more patches: three or more patches
//   elsewhere:             one patch only, or none
// and by origin: the owner's value, the patch's own source value, the coarse
// value, no value set, or another value. The owner is the patch that contains
// the highest touching cell, comparing the last coordinate first.

namespace
{
using namespace SAMRAI;

using ArrayVector = std::vector<pdat::ArrayData<NDIM, double>*>;
// (array, index) or (patch, periodic shift).
using Key = std::array<int, NDIM + 1>;

// Values that are not source values; source values are nonnegative.
const double COARSE = -1.0;
const double NOT_SET = -2.0;
// Larger than any patch number and than any index on level 0 plus 2.
const double SOURCE_BASE = 64.0;
const int RATIO = 2;
const std::array<std::string, 2> PRIORITY_NAMES = { "coarse-priority", "fine-priority" };

// Variable 0 gives priority to the coarse values on a coarse-fine interface and
// variable 1 to the fine values.
struct TestVariables
{
    std::string name, refine_op, coarsen_op;
    int n_axes;
    bool has_outer_coarsen_op;
    std::array<tbox::Pointer<hier::Variable<NDIM>>, 2> vars;
    std::array<int, 2> idxs, ghost_idxs;
    tbox::Pointer<hier::Variable<NDIM>> outer_var;
    int outer_idx;
    std::function<ArrayVector(hier::PatchData<NDIM>&)> arrays;
    // The index box of array n for data on the given box of cells.
    std::function<hier::Box<NDIM>(const hier::Box<NDIM>&, int)> array_box;
    std::function<void(int, tbox::Pointer<hier::PatchHierarchy<NDIM>>)> synchronize;
};

template <class DataType>
pdat::ArrayData<NDIM, double>&
get_array(DataType& data, const int axis)
{
    return data.getArrayData(axis);
}

pdat::ArrayData<NDIM, double>&
get_array(pdat::NodeData<NDIM, double>& data, const int /*n*/)
{
    return data.getArrayData();
}

// Register the data of a centering; this must precede making the hierarchy.
template <template <int, class> class VariableType,
          template <int, class>
          class OuterVariableType,
          template <int, class>
          class DataType,
          class SynchronizationType>
TestVariables
make_test_variables(const std::string& name,
                    const std::string& refine_op,
                    const std::string& coarsen_op,
                    const int n_axes,
                    const bool has_outer_coarsen_op,
                    std::function<hier::Box<NDIM>(const hier::Box<NDIM>&, int)> array_box)
{
    TestVariables centering;
    centering.name = name;
    centering.refine_op = refine_op;
    centering.coarsen_op = coarsen_op;
    centering.n_axes = n_axes;
    centering.has_outer_coarsen_op = has_outer_coarsen_op;
    auto* var_db = hier::VariableDatabase<NDIM>::getDatabase();
    const hier::IntVector<NDIM> no_ghosts(0), ghosts(1);
    for (int priority = 0; priority <= 1; ++priority)
    {
        tbox::Pointer<hier::Variable<NDIM>> var =
            new VariableType<NDIM, double>(name + "::" + PRIORITY_NAMES[priority], 1, priority == 1);
        centering.vars[priority] = var;
        centering.idxs[priority] = var_db->registerVariableAndContext(var, var_db->getContext("no ghosts"), no_ghosts);
        centering.ghost_idxs[priority] = var_db->registerVariableAndContext(var, var_db->getContext("ghosts"), ghosts);
    }
    centering.outer_var = new OuterVariableType<NDIM, double>(name + "::outer", 1);
    centering.outer_idx =
        var_db->registerVariableAndContext(centering.outer_var, var_db->getContext("no ghosts"), no_ghosts);
    centering.arrays = [n_axes](hier::PatchData<NDIM>& data)
    {
        ArrayVector arrays;
        for (int n = 0; n < n_axes; ++n)
        {
            arrays.push_back(&get_array(dynamic_cast<DataType<NDIM, double>&>(data), n));
        }
        return arrays;
    };
    centering.array_box = array_box;
    centering.synchronize = [coarsen_op](const int idx, tbox::Pointer<hier::PatchHierarchy<NDIM>> hierarchy)
    {
        SynchronizationType synch_op;
        synch_op.initializeOperatorState(
            typename SynchronizationType::SynchronizationTransactionComponent(idx, coarsen_op), hierarchy);
        synch_op.synchronizeData(0.0);
    };
    return centering;
}

Key
make_key(const int n, const hier::IntVector<NDIM>& i)
{
    Key key;
    key[0] = n;
    for (int d = 0; d < NDIM; ++d)
    {
        key[d + 1] = i(d);
    }
    return key;
}

// Identifies a value's array, patch, and position, rounded down to level 0 so
// that the fine values that a coarsen operator combines have one source value.
double
source_value(const int patch, const Key& key, const hier::IntVector<NDIM>& ratio)
{
    double position = key[0];
    for (int d = 0; d < NDIM; ++d)
    {
        position = SOURCE_BASE * position + std::floor(static_cast<double>(key[d + 1]) / ratio(d)) + 2.0;
    }
    return SOURCE_BASE * position + patch;
}

// Includes ghost values.
void
fill_data(const TestVariables& centering,
          tbox::Pointer<hier::PatchLevel<NDIM>> level,
          const int idx,
          const double value)
{
    for (hier::PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        for (auto* array : centering.arrays(*level->getPatch(p())->getPatchData(idx)))
        {
            array->fillAll(value);
        }
    }
}

void
set_source_values(const TestVariables& centering, tbox::Pointer<hier::PatchLevel<NDIM>> level, const int idx)
{
    fill_data(centering, level, idx, NOT_SET);
    for (hier::PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        tbox::Pointer<hier::Patch<NDIM>> patch = level->getPatch(p());
        const ArrayVector arrays = centering.arrays(*patch->getPatchData(idx));
        for (int n = 0; n < centering.n_axes; ++n)
        {
            for (hier::Box<NDIM>::Iterator i(centering.array_box(patch->getBox(), n)); i; i++)
            {
                (*arrays[n])(i(), 0) = source_value(p(), make_key(n, i()), level->getRatio());
            }
        }
    }
}

// The cells that touch a value, each as (patch, periodic shift), or -1 and
// zeros for a cell that is in no patch.
struct Touching
{
    std::set<Key> sources;
    // The source value stored on the highest cell that is in a patch.
    double owner_value = std::numeric_limits<double>::quiet_NaN();
};

// Find the source-level cells that touch each value on a level.
std::map<Key, Touching>
find_touching_cells(const TestVariables& centering,
                    tbox::Pointer<hier::PatchLevel<NDIM>> level,
                    tbox::Pointer<hier::PatchLevel<NDIM>> src_level)
{
    hier::BoxArray<NDIM> src_boxes = src_level->getBoxes();
    src_boxes.coarsen(src_level->getRatio() / level->getRatio());
    const hier::Box<NDIM> domain = level->getPhysicalDomain()[0];
    const hier::IntVector<NDIM> periodic_shift = level->getGridGeometry()->getPeriodicShift(level->getRatio());
    std::map<Key, Touching> touching;
    // The iterator visits the cells in increasing order, comparing the last
    // coordinate first, so the last cell that touches a value is the highest.
    // A cell outside a periodic domain is the image of the cell that the
    // periodic shift maps to it.
    for (hier::Box<NDIM>::Iterator c(hier::Box<NDIM>::grow(domain, hier::IntVector<NDIM>(1))); c; c++)
    {
        hier::IntVector<NDIM> shift(0);
        for (int d = 0; d < NDIM; ++d)
        {
            shift(d) = c()(d) < domain.lower(d) ? -periodic_shift(d) : c()(d) > domain.upper(d) ? periodic_shift(d) : 0;
        }
        int patch = -1;
        for (int k = 0; k < src_boxes.size(); ++k)
        {
            if (src_boxes[k].contains(c() - shift))
            {
                patch = k;
            }
        }
        // The values of an image cell are the images of the original cell's values.
        const hier::Box<NDIM> cell(c(), c()), src_cell(c() - shift, c() - shift);
        for (int n = 0; n < centering.n_axes; ++n)
        {
            hier::Box<NDIM>::Iterator src_i(centering.array_box(src_cell, n));
            for (hier::Box<NDIM>::Iterator i(centering.array_box(cell, n)); i; i++, src_i++)
            {
                Touching& value_touching = touching[make_key(n, i())];
                value_touching.sources.insert(make_key(patch, patch < 0 ? hier::IntVector<NDIM>(0) : shift));
                if (patch >= 0)
                {
                    value_touching.owner_value = source_value(patch, make_key(n, src_i()), level->getRatio());
                }
            }
        }
    }
    return touching;
}

// Print the nonzero counts of a level's values by touching source cells and by
// origin. Count values off the source patch boundaries only on request.
void
report(const std::string& operation,
       const TestVariables& centering,
       tbox::Pointer<hier::PatchLevel<NDIM>> level,
       const int idx,
       tbox::Pointer<hier::PatchLevel<NDIM>> src_level,
       const bool examine_elsewhere = false)
{
    const std::array<std::string, 4> group_names = {
        "source level boundary", "two patches", "three or more patches", "elsewhere"
    };
    const std::array<std::string, 5> origin_names = { "owner", "the patch's own value", "coarse", "not set", "other" };
    const std::map<Key, Touching> touching = find_touching_cells(centering, level, src_level);
    std::array<std::array<int, 5>, 4> counts{};
    for (hier::PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        tbox::Pointer<hier::Patch<NDIM>> patch = level->getPatch(p());
        const ArrayVector arrays = centering.arrays(*patch->getPatchData(idx));
        for (int n = 0; n < centering.n_axes; ++n)
        {
            for (hier::Box<NDIM>::Iterator i(centering.array_box(patch->getBox(), n)); i; i++)
            {
                // Number groups and origins in the order of their names.
                // The source of a cell outside the source level sorts first,
                // and a value that matches no candidate has the last origin.
                const Key key = make_key(n, i());
                const Touching& value_touching = touching.at(key);
                const std::size_t n_sources = value_touching.sources.size();
                const bool on_level_boundary = value_touching.sources.begin()->front() < 0;
                const int group = n_sources == 1 ? 3 : n_sources > 2 ? 2 : on_level_boundary ? 0 : 1;
                const std::array<double, 4> candidates = {
                    value_touching.owner_value, source_value(p(), key, level->getRatio()), COARSE, NOT_SET
                };
                const std::ptrdiff_t origin =
                    std::find(candidates.begin(), candidates.end(), (*arrays[n])(i(), 0)) - candidates.begin();
                if (group != 3 || examine_elsewhere)
                {
                    ++counts[group][origin];
                }
            }
        }
    }

    tbox::plog << operation << ':';
    std::string separator = " ";
    for (std::size_t group = 0; group < counts.size(); ++group)
    {
        IBTK::IBTK_MPI::sumReduction(counts[group].data(), static_cast<int>(counts[group].size()));
        std::string origins;
        for (std::size_t origin = 0; origin < counts[group].size(); ++origin)
        {
            if (counts[group][origin] > 0)
            {
                origins += (origins.empty() ? "" : " / ") + origin_names[origin] + " (" +
                           std::to_string(counts[group][origin]) + ")";
            }
        }
        if (!origins.empty())
        {
            tbox::plog << separator << group_names[group] << " = " << origins;
            separator = "; ";
        }
    }
    tbox::plog << '\n';
}

// Assign patches to the processors in turn.
tbox::Pointer<hier::PatchHierarchy<NDIM>>
make_hierarchy(const std::vector<TestVariables>& centerings,
               tbox::Pointer<geom::CartesianGridGeometry<NDIM>> grid_geometry,
               const std::vector<hier::BoxArray<NDIM>>& boxes)
{
    tbox::Pointer<hier::PatchHierarchy<NDIM>> hierarchy =
        new hier::PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
    for (int ln = 0; ln < static_cast<int>(boxes.size()); ++ln)
    {
        hier::ProcessorMapping mapping(boxes[ln].size());
        for (int k = 0; k < boxes[ln].size(); ++k)
        {
            mapping.setProcessorAssignment(k, k % IBTK::IBTK_MPI::getNodes());
        }
        hierarchy->makeNewPatchLevel(ln, hier::IntVector<NDIM>(ln == 0 ? 1 : RATIO), boxes[ln], mapping);
        tbox::Pointer<hier::PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (const TestVariables& centering : centerings)
        {
            level->allocatePatchData(centering.outer_idx, 0.0);
            for (int priority = 0; priority <= 1; ++priority)
            {
                level->allocatePatchData(centering.idxs[priority], 0.0);
                level->allocatePatchData(centering.ghost_idxs[priority], 0.0);
            }
        }
    }
    return hierarchy;
}

// Fill level 1 and coarsen it to level 0 with each kind of schedule and the
// classes built on them. Level 1 is an L of three patches, numbered so that a
// rule based on patch numbers, or one that compares the first coordinate
// first, picks a different owner than the rule tested.
void
test_two_levels(const std::vector<TestVariables>& centerings,
                tbox::Pointer<geom::CartesianGridGeometry<NDIM>> grid_geometry)
{
    auto fine_box = [](const int i, const int j)
    {
        hier::Index<NDIM> lower(8);
        lower(0) = i;
        lower(1) = j;
        return hier::Box<NDIM>(lower, lower + 7);
    };
    std::vector<hier::BoxArray<NDIM>> boxes = { grid_geometry->getPhysicalDomain(), hier::BoxArray<NDIM>(3) };
    boxes[1][0] = fine_box(8, 16);
    boxes[1][1] = fine_box(8, 8);
    boxes[1][2] = fine_box(16, 8);
    tbox::Pointer<hier::PatchHierarchy<NDIM>> hierarchy = make_hierarchy(centerings, grid_geometry, boxes);
    tbox::Pointer<hier::PatchLevel<NDIM>> coarse_level = hierarchy->getPatchLevel(0);
    tbox::Pointer<hier::PatchLevel<NDIM>> fine_level = hierarchy->getPatchLevel(1);

    for (const TestVariables& centering : centerings)
    {
        auto prepare = [&](const int idx)
        {
            fill_data(centering, coarse_level, idx, COARSE);
            set_source_values(centering, fine_level, idx);
        };

        // A fill uses the priority of its destination and a coarsening that of
        // its source, so use every pair of priorities.
        tbox::plog << centering.name << " data\n";
        for (int src_priority = 0; src_priority <= 1; ++src_priority)
        {
            for (int dst_priority = 0; dst_priority <= 1; ++dst_priority)
            {
                const bool in_place = src_priority == dst_priority;
                const int dst_idx = centering.ghost_idxs[dst_priority];
                const int src_idx = in_place ? dst_idx : centering.idxs[src_priority];
                const std::string data =
                    PRIORITY_NAMES[src_priority] +
                    (in_place ? " data in place" : " into " + PRIORITY_NAMES[dst_priority] + " data");
                if (src_priority == 0 || dst_priority == 0)
                {
                    prepare(src_idx);
                    prepare(dst_idx);
                    xfer::RefineAlgorithm<NDIM> refine_alg;
                    refine_alg.registerRefine(
                        dst_idx,
                        src_idx,
                        dst_idx,
                        grid_geometry->lookupRefineOperator(centering.vars[0], centering.refine_op));
                    refine_alg.createSchedule(fine_level, 0, hierarchy)->fillData(0.0);
                    report("  refine schedule, " + data, centering, fine_level, dst_idx, fine_level);
                }

                prepare(src_idx);
                prepare(dst_idx);
                xfer::CoarsenAlgorithm<NDIM> coarsen_alg;
                coarsen_alg.registerCoarsen(
                    dst_idx, src_idx, grid_geometry->lookupCoarsenOperator(centering.vars[0], centering.coarsen_op));
                coarsen_alg.createSchedule(coarse_level, fine_level)->coarsenData();
                report("  coarsen schedule, " + data, centering, coarse_level, dst_idx, fine_level);
            }
        }

        const int idx = centering.ghost_idxs[1];
        prepare(idx);
        centering.synchronize(idx, hierarchy);
        report("  " + centering.name + "DataSynchronization, level 1", centering, fine_level, idx, fine_level);
        report("  " + centering.name + "DataSynchronization, level 0", centering, coarse_level, idx, fine_level);

        prepare(idx);
        using ITC = IBTK::HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
        IBTK::HierarchyGhostCellInterpolation ghost_fill_op;
        ghost_fill_op.initializeOperatorState(ITC(idx, "NONE", false, "NONE", "NONE", false), hierarchy);
        ghost_fill_op.fillData(0.0);
        report("  HierarchyGhostCellInterpolation without a refine operator", centering, fine_level, idx, fine_level);
    }
}

// Copy and coarsen from outer data when the source patches are one cell thick,
// so that the outer data of a patch contain both of its faces in that direction.
// Values on patch boundaries must come from the owner, and the operation must
// leave all other values alone.
void
test_outer_data(const std::vector<TestVariables>& centerings,
                tbox::Pointer<geom::CartesianGridGeometry<NDIM>> grid_geometry)
{
    std::vector<hier::BoxArray<NDIM>> boxes = { hier::BoxArray<NDIM>(16), hier::BoxArray<NDIM>(8) };
    for (int k = 0; k < 16; ++k)
    {
        hier::Index<NDIM> lower(0), upper(15);
        lower(0) = upper(0) = k;
        boxes[0][(5 * k + 3) % 16] = hier::Box<NDIM>(lower, upper);
    }
    for (int k = 0; k < 8; ++k)
    {
        hier::Index<NDIM> lower(8), upper(23);
        lower(0) = 8 + 2 * k;
        upper(0) = lower(0) + 1;
        boxes[1][(5 * k + 3) % 8] = hier::Box<NDIM>(lower, upper);
    }
    tbox::Pointer<hier::PatchHierarchy<NDIM>> hierarchy = make_hierarchy(centerings, grid_geometry, boxes);
    tbox::Pointer<hier::PatchLevel<NDIM>> dst_level = hierarchy->getPatchLevel(0);

    for (const TestVariables& centering : centerings)
    {
        // Copy when the source is level 0 and coarsen when the source is level 1.
        // The outer data get their source values from a copy of ordinary data.
        const int dst_idx = centering.idxs[0], tmp_idx = centering.idxs[1], outer_idx = centering.outer_idx;
        for (int src_ln = 0; src_ln <= (centering.has_outer_coarsen_op ? 1 : 0); ++src_ln)
        {
            tbox::Pointer<hier::PatchLevel<NDIM>> src_level = hierarchy->getPatchLevel(src_ln);
            fill_data(centering, dst_level, dst_idx, NOT_SET);
            set_source_values(centering, src_level, tmp_idx);
            for (hier::PatchLevel<NDIM>::Iterator p(src_level); p; p++)
            {
                tbox::Pointer<hier::Patch<NDIM>> patch = src_level->getPatch(p());
                patch->getPatchData(outer_idx)->copy(*patch->getPatchData(tmp_idx));
            }

            if (src_ln == 0)
            {
                xfer::RefineAlgorithm<NDIM> copy_alg;
                copy_alg.registerRefine(dst_idx, outer_idx, dst_idx, nullptr);
                copy_alg.createSchedule(dst_level)->fillData(0.0);
            }
            else
            {
                xfer::CoarsenAlgorithm<NDIM> coarsen_alg;
                coarsen_alg.registerCoarsen(
                    dst_idx,
                    outer_idx,
                    grid_geometry->lookupCoarsenOperator(centering.outer_var, centering.coarsen_op));
                coarsen_alg.createSchedule(dst_level, src_level)->coarsenData();
            }
            const std::string operation = src_ln == 0 ? " data, copy" : " data, coarsening";
            report(centering.name + operation + " from outer data", centering, dst_level, dst_idx, src_level, true);
        }
    }
}

// Copy and synchronize on a single patch covering a periodic domain, which is
// its own neighbor: values on the upper patch boundary must come from the value
// stored on the lowest-index image.
void
test_periodic_domain(const std::vector<TestVariables>& centerings,
                     tbox::Pointer<geom::CartesianGridGeometry<NDIM>> grid_geometry)
{
    tbox::Pointer<hier::PatchHierarchy<NDIM>> hierarchy =
        make_hierarchy(centerings, grid_geometry, { grid_geometry->getPhysicalDomain() });
    tbox::Pointer<hier::PatchLevel<NDIM>> level = hierarchy->getPatchLevel(0);
    for (const TestVariables& centering : centerings)
    {
        const int idx = centering.ghost_idxs[1];
        set_source_values(centering, level, idx);
        xfer::RefineAlgorithm<NDIM> copy_alg;
        copy_alg.registerRefine(idx, idx, idx, nullptr);
        copy_alg.createSchedule(level)->fillData(0.0);
        report(centering.name + " data, refine schedule without a refine operator", centering, level, idx, level);

        set_source_values(centering, level, idx);
        centering.synchronize(idx, hierarchy);
        report(centering.name + "DataSynchronization", centering, level, idx, level);
    }
}
// Side data with fineBoundaryRepresentsVariable() false or true and ghost
// widths 1, 2, and 3, for the tests below.
struct GhostRegionVariables
{
    std::array<tbox::Pointer<hier::Variable<NDIM>>, 2> vars;
    // idxs[fine_boundary_represents_var][ghost width]; width 0 is not used.
    std::array<std::array<int, 4>, 2> idxs{};
};

GhostRegionVariables
make_ghost_region_variables()
{
    GhostRegionVariables side_vars;
    auto* var_db = hier::VariableDatabase<NDIM>::getDatabase();
    for (int fine_boundary_represents_var = 0; fine_boundary_represents_var <= 1; ++fine_boundary_represents_var)
    {
        side_vars.vars[fine_boundary_represents_var] =
            new pdat::SideVariable<NDIM, double>(std::string("ghost_region::fine_boundary_represents_var_") +
                                                     (fine_boundary_represents_var ? "true" : "false"),
                                                 1,
                                                 fine_boundary_represents_var == 1);
        for (int g = 1; g <= 3; ++g)
        {
            side_vars.idxs[fine_boundary_represents_var][g] =
                var_db->registerVariableAndContext(side_vars.vars[fine_boundary_represents_var],
                                                   var_db->getContext("ghost width " + std::to_string(g)),
                                                   hier::IntVector<NDIM>(g));
        }
    }
    return side_vars;
}

void
allocate_ghost_width_data(const GhostRegionVariables& side_vars, tbox::Pointer<hier::PatchHierarchy<NDIM>> hierarchy)
{
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        for (int fine_boundary_represents_var = 0; fine_boundary_represents_var <= 1; ++fine_boundary_represents_var)
        {
            for (int g = 1; g <= 3; ++g)
            {
                hierarchy->getPatchLevel(ln)->allocatePatchData(side_vars.idxs[fine_boundary_represents_var][g], 0.0);
            }
        }
    }
}

// Set axis 1 of side data on the given boxes to value(j) at face (i, j), and
// axis 0 to zero.
void
set_side_data(tbox::Pointer<hier::PatchLevel<NDIM>> level,
              const int idx,
              const bool include_ghosts,
              const std::function<double(int)>& value)
{
    for (hier::PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        tbox::Pointer<hier::Patch<NDIM>> patch = level->getPatch(p());
        pdat::SideData<NDIM, double>& data = dynamic_cast<pdat::SideData<NDIM, double>&>(*patch->getPatchData(idx));
        data.getArrayData(0).fillAll(include_ghosts ? 0.0 : NOT_SET);
        data.getArrayData(1).fillAll(NOT_SET);
        const hier::Box<NDIM> box = include_ghosts ? data.getGhostBox() : patch->getBox();
        data.getArrayData(0).fill(0.0, pdat::SideGeometry<NDIM>::toSideBox(box, 0));
        for (hier::Box<NDIM>::Iterator i(pdat::SideGeometry<NDIM>::toSideBox(box, 1)); i; i++)
        {
            data.getArrayData(1)(i(), 0) = value(i()(1));
        }
    }
}

// Fill the ghost values of a fine patch D in place from a fine patch P and the
// coarse level, with an uncovered gap of two fine layers between them, and print
// D's ghost values on the face of P that bounds the gap. That face lies in the
// outermost layer of D's ghost region for ghost width 2 and inside the ghost
// region for ghost width 3. The coarse data, set to j at fine face j, differ
// from P's, set to j + 100, so a value of j is interpolated ("refined") and
// j + 100 is P's ("fine").
void
test_ghost_region_width(const GhostRegionVariables& side_vars,
                        tbox::Pointer<geom::CartesianGridGeometry<NDIM>> grid_geometry)
{
    auto fine_box = [](const int j_lower, const int j_upper)
    {
        hier::Index<NDIM> lower(8), upper(15);
        lower(1) = j_lower;
        upper(1) = j_upper;
        return hier::Box<NDIM>(lower, upper);
    };
    for (const bool gap_below_d : { true, false })
    {
        // P first and D second, so that they are on different processors
        // whenever there are two or more.
        hier::BoxArray<NDIM> fine_boxes(2);
        fine_boxes[0] = gap_below_d ? fine_box(8, 11) : fine_box(14, 17);
        fine_boxes[1] = gap_below_d ? fine_box(14, 17) : fine_box(8, 11);
        const int face_j = gap_below_d ? 12 : 14;
        tbox::Pointer<hier::PatchHierarchy<NDIM>> hierarchy =
            make_hierarchy({}, grid_geometry, { grid_geometry->getPhysicalDomain(), fine_boxes });
        allocate_ghost_width_data(side_vars, hierarchy);
        tbox::Pointer<hier::PatchLevel<NDIM>> coarse_level = hierarchy->getPatchLevel(0);
        tbox::Pointer<hier::PatchLevel<NDIM>> fine_level = hierarchy->getPatchLevel(1);
        for (int fine_boundary_represents_var = 0; fine_boundary_represents_var <= 1; ++fine_boundary_represents_var)
        {
            for (int g = 2; g <= 3; ++g)
            {
                const int idx = side_vars.idxs[fine_boundary_represents_var][g];
                set_side_data(coarse_level, idx, true, [](const int j) { return 2.0 * j; });
                set_side_data(fine_level, idx, false, [](const int j) { return j + 100.0; });
                xfer::RefineAlgorithm<NDIM> refine_alg;
                refine_alg.registerRefine(
                    idx,
                    idx,
                    idx,
                    grid_geometry->lookupRefineOperator(side_vars.vars[fine_boundary_represents_var],
                                                        "CONSERVATIVE_LINEAR_REFINE"));
                refine_alg.createSchedule(fine_level, 0, hierarchy)->fillData(0.0);

                std::vector<double> values(8, 0.0);
                if (fine_level->getProcessorMapping().isMappingLocal(1))
                {
                    pdat::SideData<NDIM, double>& data =
                        dynamic_cast<pdat::SideData<NDIM, double>&>(*fine_level->getPatch(1)->getPatchData(idx));
                    for (int i = 8; i <= 15; ++i)
                    {
                        hier::Index<NDIM> face(i);
                        face(1) = face_j;
                        values[i - 8] = data.getArrayData(1)(face, 0);
                    }
                }
                IBTK::IBTK_MPI::sumReduction(values.data(), static_cast<int>(values.size()));
                tbox::plog << "gap " << (gap_below_d ? "below" : "above")
                           << " the destination patch, fineBoundaryRepresentsVariable() "
                           << (fine_boundary_represents_var ? "true" : "false") << ", ghost width " << g
                           << ": the destination patch's ghost faces y = " << face_j << ":";
                for (const double value : values)
                {
                    if (value == face_j + 100.0)
                        tbox::plog << " fine";
                    else if (value == face_j)
                        tbox::plog << " refined";
                    else
                        tbox::plog << ' ' << value;
                }
                tbox::plog << '\n';
            }
        }
    }
}

// Coarsen two fine patches that meet one coarse cell above the top of coarse
// patch P0 into side data with one ghost cell on level 0, with no ghost width
// to coarsen, so that each value on a patch boundary comes from its owner. Print
// P0's ghost values on the upper face of its ghost box, y = 9. The fine
// patches' values differ, so the printout tells the owner of those faces, the
// upper fine patch, from the lower one; an unchanged value is "not set".
void
test_coarsen_ghost_faces(const GhostRegionVariables& side_vars,
                         tbox::Pointer<geom::CartesianGridGeometry<NDIM>> grid_geometry)
{
    auto box = [](const int j_lower, const int j_upper, const int i_upper)
    {
        hier::Index<NDIM> lower(0), upper(i_upper);
        lower(1) = j_lower;
        upper(1) = j_upper;
        return hier::Box<NDIM>(lower, upper);
    };
    hier::BoxArray<NDIM> coarse_boxes(2), fine_boxes(2);
    coarse_boxes[0] = box(0, 7, 15);
    coarse_boxes[1] = box(8, 15, 15);
    fine_boxes[0] = box(0, 17, 31);
    fine_boxes[1] = box(18, 31, 31);
    const int face_j = 9;
    const int idx = side_vars.idxs[1][1];
    for (const std::string method : { "BOX_TREE", "ORIG_NSQUARED" })
    {
        xfer::CoarsenSchedule<NDIM>::setScheduleGenerationMethod(method);
        tbox::plog << "schedule generation method " << method << '\n';
        tbox::Pointer<hier::PatchHierarchy<NDIM>> hierarchy =
            make_hierarchy({}, grid_geometry, { coarse_boxes, fine_boxes });
        allocate_ghost_width_data(side_vars, hierarchy);
        tbox::Pointer<hier::PatchLevel<NDIM>> coarse_level = hierarchy->getPatchLevel(0);
        tbox::Pointer<hier::PatchLevel<NDIM>> fine_level = hierarchy->getPatchLevel(1);
        set_side_data(coarse_level, idx, true, [](const int /*j*/) { return NOT_SET; });
        for (hier::PatchLevel<NDIM>::Iterator p(fine_level); p; p++)
        {
            pdat::SideData<NDIM, double>& data =
                dynamic_cast<pdat::SideData<NDIM, double>&>(*fine_level->getPatch(p())->getPatchData(idx));
            data.getArrayData(0).fillAll(0.0);
            data.getArrayData(1).fillAll(100.0 * (p() + 1));
        }
        xfer::CoarsenAlgorithm<NDIM> coarsen_alg;
        coarsen_alg.registerCoarsen(
            idx, idx, grid_geometry->lookupCoarsenOperator(side_vars.vars[1], "CONSERVATIVE_COARSEN"));
        coarsen_alg.createSchedule(coarse_level, fine_level)->coarsenData();

        std::vector<double> values(16, 0.0);
        if (coarse_level->getProcessorMapping().isMappingLocal(0))
        {
            pdat::SideData<NDIM, double>& data =
                dynamic_cast<pdat::SideData<NDIM, double>&>(*coarse_level->getPatch(0)->getPatchData(idx));
            for (int i = 0; i <= 15; ++i)
            {
                hier::Index<NDIM> face(0);
                face(0) = i;
                face(1) = face_j;
                values[i] = data.getArrayData(1)(face, 0);
            }
        }
        IBTK::IBTK_MPI::sumReduction(values.data(), static_cast<int>(values.size()));
        int n_owner = 0, n_other = 0, n_not_set = 0, n_wrong = 0;
        for (const double value : values)
        {
            if (value == 200.0)
                ++n_owner;
            else if (value == 100.0)
                ++n_other;
            else if (value == NOT_SET)
                ++n_not_set;
            else
                ++n_wrong;
        }
        tbox::plog << "coarse patch 0's ghost faces y = " << face_j << ": " << n_owner << " from the owner, " << n_other
                   << " from the other fine patch, " << n_not_set << " not set, " << n_wrong << " other values\n";
    }
}

// Coarsen side data into level 0 of a domain that is periodic in the first
// direction. The fine patches coarsen to [1, 7] and [0, 0] in x, so only the
// second touches the periodic boundary; the first is one cell from it. One
// schedule coarsens side data with each ghost width in ghost_widths. For a
// ghost width w, the faces x = 16 + k, k = 1, ..., w, past the upper end of the
// coarse patch [8, 15] are the faces x = k, which the image of [1, 7] owns.
// That image is a source only if the coarse level gives [1, 7] a periodic shift
// although it does not touch the boundary. Print the values there and on the
// faces x = k of the coarse patch [0, 7]. With two processors, [1, 7] and
// [8, 15] are on different processors.
void
test_coarsen_image_near_boundary(const GhostRegionVariables& side_vars,
                                 tbox::Pointer<geom::CartesianGridGeometry<NDIM>> grid_geometry,
                                 const std::vector<int>& ghost_widths)
{
    auto box = [](const int i_lower, const int i_upper, const int j_upper)
    {
        hier::Index<NDIM> lower(0), upper(j_upper);
        lower(0) = i_lower;
        upper(0) = i_upper;
        return hier::Box<NDIM>(lower, upper);
    };
    hier::BoxArray<NDIM> coarse_boxes(2), fine_boxes(2);
    coarse_boxes[0] = box(0, 7, 15);
    coarse_boxes[1] = box(8, 15, 15);
    fine_boxes[0] = box(2, 15, 31);
    fine_boxes[1] = box(0, 1, 31);
    for (const char* method : { "BOX_TREE", "ORIG_NSQUARED" })
    {
        xfer::CoarsenSchedule<NDIM>::setScheduleGenerationMethod(method);
        tbox::plog << "schedule generation method " << method << '\n';
        tbox::Pointer<hier::PatchHierarchy<NDIM>> hierarchy =
            make_hierarchy({}, grid_geometry, { coarse_boxes, fine_boxes });
        allocate_ghost_width_data(side_vars, hierarchy);
        tbox::Pointer<hier::PatchLevel<NDIM>> coarse_level = hierarchy->getPatchLevel(0);
        tbox::Pointer<hier::PatchLevel<NDIM>> fine_level = hierarchy->getPatchLevel(1);
        xfer::CoarsenAlgorithm<NDIM> coarsen_alg;
        for (const int width : ghost_widths)
        {
            const int idx = side_vars.idxs[1][width];
            for (hier::PatchLevel<NDIM>::Iterator p(coarse_level); p; p++)
            {
                pdat::SideData<NDIM, double>& data =
                    dynamic_cast<pdat::SideData<NDIM, double>&>(*coarse_level->getPatch(p())->getPatchData(idx));
                data.fillAll(NOT_SET);
            }
            for (hier::PatchLevel<NDIM>::Iterator p(fine_level); p; p++)
            {
                pdat::SideData<NDIM, double>& data =
                    dynamic_cast<pdat::SideData<NDIM, double>&>(*fine_level->getPatch(p())->getPatchData(idx));
                data.getArrayData(0).fillAll(100.0 * (p() + 1));
                data.getArrayData(1).fillAll(0.0);
            }
            coarsen_alg.registerCoarsen(
                idx, idx, grid_geometry->lookupCoarsenOperator(side_vars.vars[1], "CONSERVATIVE_COARSEN"));
        }
        coarsen_alg.createSchedule(coarse_level, fine_level)->coarsenData();

        for (const int width : ghost_widths)
        {
            const int idx = side_vars.idxs[1][width];
            // values[(k * width + (x - 1)) * 16 + j]: patch k, face offset x, layer j.
            std::vector<double> values(2 * width * 16, 0.0);
            const int face_i_lower[2] = { 0, 16 };
            for (int k = 0; k < 2; ++k)
            {
                if (!coarse_level->getProcessorMapping().isMappingLocal(k)) continue;
                pdat::SideData<NDIM, double>& data =
                    dynamic_cast<pdat::SideData<NDIM, double>&>(*coarse_level->getPatch(k)->getPatchData(idx));
                for (int x = 1; x <= width; ++x)
                {
                    for (int j = 0; j <= 15; ++j)
                    {
                        hier::Index<NDIM> face(0);
                        face(0) = face_i_lower[k] + x;
                        face(1) = j;
                        values[(k * width + (x - 1)) * 16 + j] = data.getArrayData(0)(face, 0);
                    }
                }
            }
            IBTK::IBTK_MPI::sumReduction(values.data(), static_cast<int>(values.size()));
            for (int k = 0; k < 2; ++k)
            {
                for (int x = 1; x <= width; ++x)
                {
                    int n_owner = 0, n_other = 0, n_not_set = 0, n_wrong = 0;
                    for (int j = 0; j <= 15; ++j)
                    {
                        const double value = values[(k * width + (x - 1)) * 16 + j];
                        if (value == 100.0)
                            ++n_owner;
                        else if (value == 200.0)
                            ++n_other;
                        else if (value == NOT_SET)
                            ++n_not_set;
                        else
                            ++n_wrong;
                    }
                    tbox::plog << "ghost width " << width << ", patch " << k << ", faces x = " << face_i_lower[k] + x
                               << ": " << n_owner << " from the owner, " << n_other << " from the other fine patch, "
                               << n_not_set << " not set, " << n_wrong << " other values\n";
                }
            }
        }
    }
    xfer::CoarsenSchedule<NDIM>::setScheduleGenerationMethod("BOX_TREE");
}

// Fill side data in place on one level of a domain that is periodic in the
// first direction, made of patches that span the second direction, given in
// the order in which they are assigned to the processors in turn. Check every
// value of the first axis in each patch's ghost box, in each layer of the
// domain: it must be the value stored on the patch that contains the cell above
// it, which owns it.
void
test_periodic_narrow_patches(const GhostRegionVariables& side_vars,
                             tbox::Pointer<geom::CartesianGridGeometry<NDIM>> grid_geometry,
                             const std::string& name,
                             const std::vector<std::array<int, 2>>& x_ranges,
                             const int ghost_width)
{
    const hier::Box<NDIM> domain = grid_geometry->getPhysicalDomain()[0];
    const int n_x = domain.numberCells(0);
    hier::BoxArray<NDIM> boxes(static_cast<int>(x_ranges.size()));
    for (std::size_t k = 0; k < x_ranges.size(); ++k)
    {
        hier::Index<NDIM> lower(domain.lower()), upper(domain.upper());
        lower(0) = x_ranges[k][0];
        upper(0) = x_ranges[k][1];
        boxes[static_cast<int>(k)] = hier::Box<NDIM>(lower, upper);
    }
    auto patch_of_cell = [&](const int i)
    {
        for (int k = 0; k < boxes.size(); ++k)
        {
            if (boxes[k].lower(0) <= i && i <= boxes[k].upper(0)) return k;
        }
        return -1;
    };
    auto stored_value = [](const int patch, const int i, const int j)
    { return 100000.0 * (patch + 1) + 100.0 * (i + 10) + j; };

    tbox::Pointer<hier::PatchHierarchy<NDIM>> hierarchy = make_hierarchy({}, grid_geometry, { boxes });
    allocate_ghost_width_data(side_vars, hierarchy);
    tbox::Pointer<hier::PatchLevel<NDIM>> level = hierarchy->getPatchLevel(0);
    const int idx = side_vars.idxs[1][ghost_width];
    for (hier::PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        tbox::Pointer<hier::Patch<NDIM>> patch = level->getPatch(p());
        pdat::SideData<NDIM, double>& data = dynamic_cast<pdat::SideData<NDIM, double>&>(*patch->getPatchData(idx));
        data.getArrayData(0).fillAll(NOT_SET);
        data.getArrayData(1).fillAll(NOT_SET);
        for (hier::Box<NDIM>::Iterator i(pdat::SideGeometry<NDIM>::toSideBox(patch->getBox(), 0)); i; i++)
        {
            data.getArrayData(0)(i(), 0) = stored_value(p(), i()(0), i()(1));
        }
    }
    xfer::RefineAlgorithm<NDIM> copy_alg;
    copy_alg.registerRefine(idx, idx, idx, nullptr);
    copy_alg.createSchedule(level)->fillData(0.0);

    // owner, own value, not set, other
    std::array<int, 4> counts{};
    for (hier::PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        tbox::Pointer<hier::Patch<NDIM>> patch = level->getPatch(p());
        pdat::SideData<NDIM, double>& data = dynamic_cast<pdat::SideData<NDIM, double>&>(*patch->getPatchData(idx));
        for (hier::Box<NDIM>::Iterator i(pdat::SideGeometry<NDIM>::toSideBox(data.getGhostBox(), 0)); i; i++)
        {
            const int j = i()(1);
            if (j < domain.lower(1) || j > domain.upper(1)) continue;
            const int cell = i()(0);
            const int wrapped = ((cell - domain.lower(0)) % n_x + n_x) % n_x + domain.lower(0);
            const int owner = patch_of_cell(wrapped);
            const double value = data.getArrayData(0)(i(), 0);
            const int origin = value == stored_value(owner, i()(0) - (cell - wrapped), j) ? 0 :
                               value == stored_value(p(), i()(0), j)                      ? 1 :
                               value == NOT_SET                                           ? 2 :
                                                                                            3;
            ++counts[origin];
        }
    }
    IBTK::IBTK_MPI::sumReduction(counts.data(), static_cast<int>(counts.size()));
    tbox::plog << name << ", ghost width " << ghost_width << ": owner (" << counts[0] << ") / the patch's own value ("
               << counts[1] << ") / not set (" << counts[2] << ") / other (" << counts[3] << ")\n";
}

// Fill the ghost region of a fine patch D through SideNoCornersFillPattern, a
// pattern that does not restrict its overlaps to the data each source patch
// owns. D's ghost region lies over the face y = 8 that coarse patches A (below)
// and B (above) share, so a schedule fills a temporary coarse level there from
// both. B owns that face, since it contains the cell above it. A stores a
// different value there, so D's ghost faces at y = 16 show which coarse value
// was interpolated. Both orders of A and B are checked.
void
test_temporary_coarse_level(const GhostRegionVariables& side_vars,
                            tbox::Pointer<geom::CartesianGridGeometry<NDIM>> grid_geometry)
{
    auto box = [](const int i_lower, const int j_lower, const int i_upper, const int j_upper)
    {
        hier::Index<NDIM> lower(0), upper(0);
        lower(0) = i_lower;
        lower(1) = j_lower;
        upper(0) = i_upper;
        upper(1) = j_upper;
        return hier::Box<NDIM>(lower, upper);
    };
    const int idx = side_vars.idxs[1][2];
    for (const bool a_first : { true, false })
    {
        hier::BoxArray<NDIM> coarse_boxes(2);
        coarse_boxes[a_first ? 0 : 1] = box(0, 0, 15, 7);
        coarse_boxes[a_first ? 1 : 0] = box(0, 8, 15, 15);
        hier::BoxArray<NDIM> fine_boxes(1);
        fine_boxes[0] = box(8, 18, 15, 21);
        tbox::Pointer<hier::PatchHierarchy<NDIM>> hierarchy =
            make_hierarchy({}, grid_geometry, { coarse_boxes, fine_boxes });
        allocate_ghost_width_data(side_vars, hierarchy);
        tbox::Pointer<hier::PatchLevel<NDIM>> coarse_level = hierarchy->getPatchLevel(0);
        tbox::Pointer<hier::PatchLevel<NDIM>> fine_level = hierarchy->getPatchLevel(1);
        const int a = a_first ? 0 : 1;
        set_side_data(coarse_level, idx, true, [](const int j) { return 2.0 * j; });
        if (coarse_level->getProcessorMapping().isMappingLocal(a))
        {
            pdat::SideData<NDIM, double>& data =
                dynamic_cast<pdat::SideData<NDIM, double>&>(*coarse_level->getPatch(a)->getPatchData(idx));
            for (hier::Box<NDIM>::Iterator i(pdat::SideGeometry<NDIM>::toSideBox(data.getGhostBox(), 1)); i; i++)
            {
                if (i()(1) == 8) data.getArrayData(1)(i(), 0) = 1016.0;
            }
        }
        set_side_data(fine_level, idx, false, [](const int /*j*/) { return NOT_SET; });
        xfer::RefineAlgorithm<NDIM> refine_alg;
        refine_alg.registerRefine(idx,
                                  idx,
                                  idx,
                                  grid_geometry->lookupRefineOperator(side_vars.vars[1], "CONSERVATIVE_LINEAR_REFINE"),
                                  new IBTK::SideNoCornersFillPattern(2, /*overwrite_interior*/ false));
        refine_alg.createSchedule(fine_level, 0, hierarchy)->fillData(0.0);

        std::vector<double> values(8, 0.0);
        if (fine_level->getProcessorMapping().isMappingLocal(0))
        {
            pdat::SideData<NDIM, double>& data =
                dynamic_cast<pdat::SideData<NDIM, double>&>(*fine_level->getPatch(0)->getPatchData(idx));
            for (int i = 8; i <= 15; ++i)
            {
                hier::Index<NDIM> face(i);
                face(1) = 16;
                values[i - 8] = data.getArrayData(1)(face, 0);
            }
        }
        IBTK::IBTK_MPI::sumReduction(values.data(), static_cast<int>(values.size()));
        tbox::plog << (a_first ? "A" : "B") << " first: D's ghost faces y = 16:";
        for (const double value : values)
        {
            if (value == 16.0)
                tbox::plog << " B";
            else if (value == 1016.0)
                tbox::plog << " A";
            else
                tbox::plog << ' ' << value;
        }
        tbox::plog << '\n';
    }
}
} // namespace

int
main(int argc, char** argv)
{
    IBTK::IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    tbox::Pointer<IBTK::AppInitializer> app_initializer = new IBTK::AppInitializer(argc, argv);
    tbox::Pointer<geom::CartesianGridGeometry<NDIM>> grid_geometry = new geom::CartesianGridGeometry<NDIM>(
        "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));

    using pdat::EdgeGeometry;
    using pdat::FaceGeometry;
    using pdat::NodeGeometry;
    using pdat::SideGeometry;
    const std::vector<TestVariables> centerings = {
        make_test_variables<pdat::SideVariable, pdat::OutersideVariable, pdat::SideData, IBTK::SideDataSynchronization>(
            "Side", "CONSTANT_REFINE", "CONSERVATIVE_COARSEN", NDIM, true, SideGeometry<NDIM>::toSideBox),
        make_test_variables<pdat::FaceVariable, pdat::OuterfaceVariable, pdat::FaceData, IBTK::FaceDataSynchronization>(
            "Face", "CONSTANT_REFINE", "CONSERVATIVE_COARSEN", NDIM, true, FaceGeometry<NDIM>::toFaceBox),
        make_test_variables<pdat::EdgeVariable, pdat::OuteredgeVariable, pdat::EdgeData, IBTK::EdgeDataSynchronization>(
            "Edge", "CONSTANT_REFINE", "CONSERVATIVE_COARSEN", NDIM, false, EdgeGeometry<NDIM>::toEdgeBox),
        make_test_variables<pdat::NodeVariable, pdat::OuternodeVariable, pdat::NodeData, IBTK::NodeDataSynchronization>(
            "Node",
            "LINEAR_REFINE",
            "CONSTANT_COARSEN",
            1,
            true,
            [](const hier::Box<NDIM>& box, const int /*n*/) { return NodeGeometry<NDIM>::toNodeBox(box); })
    };

    const GhostRegionVariables side_vars = make_ghost_region_variables();

    tbox::Pointer<tbox::Database> input_db = app_initializer->getInputDatabase();
    tbox::Pointer<tbox::Database> test_db = input_db->getDatabase("test");
    const std::string test_case = test_db->getString("CASE");
    if (test_case == "two_levels")
    {
        test_two_levels(centerings, grid_geometry);
    }
    else if (test_case == "ghost_region")
    {
        test_ghost_region_width(side_vars, grid_geometry);
    }
    else if (test_case == "periodic_narrow_patches")
    {
        // Patches two and six cells wide: with ghost width 2 the outermost layer
        // of a ghost region lies in the patch beyond a two-cell neighbor, also
        // across the periodic boundary.
        test_periodic_narrow_patches(
            side_vars, grid_geometry, "patches 2, 6, 2, 6 cells wide", { { 0, 1 }, { 2, 7 }, { 8, 9 }, { 10, 15 } }, 2);
    }
    else if (test_case == "image_near_boundary")
    {
        // The one-cell-wide patch at x = 0 touches the periodic boundary; its
        // neighbor [1, 4] does not, but the image of the neighbor that the
        // ghost box of [12, 15] reaches owns a ghost value. That image is a
        // source only if the level gives [1, 4] a periodic shift although it
        // does not touch the boundary. On two processors it is the only
        // supplier of [12, 15] on its processor.
        test_periodic_narrow_patches(side_vars,
                                     grid_geometry,
                                     "patch one cell wide at the periodic boundary",
                                     { { 12, 15 }, { 1, 4 }, { 0, 0 }, { 5, 8 }, { 9, 11 } },
                                     1);
    }
    else if (test_case == "temporary_coarse_level")
    {
        test_temporary_coarse_level(side_vars, grid_geometry);
    }
    else if (test_case == "outer")
    {
        test_outer_data(centerings, grid_geometry);
    }
    else if (test_case == "periodic")
    {
        test_periodic_domain(centerings, grid_geometry);
    }
    else if (test_case == "coarsen_ghost_faces")
    {
        test_coarsen_ghost_faces(side_vars, grid_geometry);
    }
    else if (test_case == "coarsen_image_near_boundary")
    {
        std::vector<int> ghost_widths = { 1 };
        if (test_db->keyExists("COARSEN_GHOST_WIDTHS"))
        {
            const tbox::Array<int> widths = test_db->getIntegerArray("COARSEN_GHOST_WIDTHS");
            ghost_widths.assign(widths.getPointer(), widths.getPointer() + widths.getSize());
        }
        test_coarsen_image_near_boundary(side_vars, grid_geometry, ghost_widths);
    }
    else
    {
        TBOX_ERROR("unknown test CASE \"" << test_case << "\"\n");
    }
}
