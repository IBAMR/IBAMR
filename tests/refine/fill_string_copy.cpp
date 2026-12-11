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
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>

#include <tbox/PIO.h>
#include <tbox/Pointer.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <Box.h>
#include <BoxArray.h>
#include <CartesianGridGeometry.h>
#include <CellData.h>
#include <CellIndex.h>
#include <CellVariable.h>
#include <FaceData.h>
#include <FaceGeometry.h>
#include <FaceVariable.h>
#include <Index.h>
#include <IntVector.h>
#include <NodeData.h>
#include <NodeGeometry.h>
#include <NodeIndex.h>
#include <NodeVariable.h>
#include <OuterfaceData.h>
#include <OuterfaceVariable.h>
#include <OutersideData.h>
#include <OutersideVariable.h>
#include <Patch.h>
#include <PatchGeometry.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <ProcessorMapping.h>
#include <RefineAlgorithm.h>
#include <RefinePatchStrategy.h>
#include <RefineSchedule.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideIndex.h>
#include <SideVariable.h>
#include <VariableDatabase.h>

#include <functional>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <ibtk/app_namespaces.h>

// Fill the patch borders of a level that touches the physical boundary with
// FILL_PATCH_BORDERS_ONLY for cell, side, and node items whose scratch data
// differ from their destination data, and print every destination value.
// Destination values start each fill as NOT_SET and scratch values as STALE,
// so a STALE value shows a copy of data that neither the schedule nor the
// patch strategy set. In fill 6 the boundary fill boxes are empty. In fill 7
// the destination data are outerface and outerside data.

namespace
{
const double NOT_SET = -1.0;
const double STALE = -2.0;

enum class Kind
{
    CELL,
    SIDE,
    NODE
};

struct Item
{
    std::string name;
    Kind kind;
    int number;
    int dst_idx;
    int src_idx;
    int scratch_idx;
    IntVector<NDIM> directions;
    bool printed_in_3d;
};

// The box of data points of an item's data on a cell box, for one axis.
Box<NDIM>
data_box(const Item& item, const Box<NDIM>& cell_box, const int axis)
{
    switch (item.kind)
    {
    case Kind::CELL:
        return cell_box;
    case Kind::SIDE:
        return SideGeometry<NDIM>::toSideBox(cell_box, axis);
    case Kind::NODE:
        return NodeGeometry<NDIM>::toNodeBox(cell_box);
    }
    return cell_box;
}

int
number_of_axes(const Item& item)
{
    return item.kind == Kind::SIDE ? NDIM : 1;
}

bool
axis_is_used(const Item& item, const int axis)
{
    return item.kind == Kind::SIDE ? item.directions(axis) != 0 : axis == 0;
}

double&
value(const Item& item, PatchData<NDIM>& data, const hier::Index<NDIM>& i, const int axis)
{
    switch (item.kind)
    {
    case Kind::CELL:
        return dynamic_cast<CellData<NDIM, double>&>(data)(CellIndex<NDIM>(i));
    case Kind::SIDE:
        return dynamic_cast<SideData<NDIM, double>&>(data)(SideIndex<NDIM>(i, axis, SideIndex<NDIM>::Lower));
    case Kind::NODE:
    default:
        return dynamic_cast<NodeData<NDIM, double>&>(data)(NodeIndex<NDIM>(i, IntVector<NDIM>(0)));
    }
}

int
linear_index(const hier::Index<NDIM>& i)
{
    int k = 0;
    int stride = 1;
    for (int d = 0; d < NDIM; ++d)
    {
        k += stride * i(d);
        stride *= 64;
    }
    return k;
}

// Interior values: distinct for each item, axis, level, and round.
double
interior_value(const Item& item, const int axis, const int level_number, const int round, const hier::Index<NDIM>& i)
{
    return 1.0e7 * (item.number + 1) + 1.0e6 * axis + 5.0e5 * level_number + 1.0e5 * round + linear_index(i);
}

// Physical boundary values, written by the patch strategy.
double
boundary_value(const Item& item, const int axis, const hier::Index<NDIM>& i)
{
    return -(1.0e7 * (item.number + 1) + 1.0e6 * axis + 9.0e5 + linear_index(i));
}

void
for_each_point(const Box<NDIM>& box, const std::function<void(const hier::Index<NDIM>&)>& f)
{
    for (Box<NDIM>::Iterator b(box); b; b++) f(b());
}

void
set_values(const std::vector<Item>& items, Pointer<PatchLevel<NDIM>> level, const int round, const bool reset_dst)
{
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        for (const Item& item : items)
        {
            Pointer<PatchData<NDIM>> src = patch->getPatchData(item.src_idx);
            for (int axis = 0; axis < number_of_axes(item); ++axis)
            {
                if (!axis_is_used(item, axis)) continue;
                for_each_point(data_box(item, src->getGhostBox(), axis),
                               [&](const hier::Index<NDIM>& i) {
                                   value(item, *src, i, axis) =
                                       interior_value(item, axis, level->getLevelNumber(), round, i);
                               });
            }
            if (reset_dst)
            {
                const std::pair<int, double> resets[] = { { item.dst_idx, NOT_SET }, { item.scratch_idx, STALE } };
                for (const auto& reset : resets)
                {
                    Pointer<PatchData<NDIM>> data = patch->getPatchData(reset.first);
                    for (int axis = 0; axis < number_of_axes(item); ++axis)
                    {
                        if (!axis_is_used(item, axis)) continue;
                        for_each_point(data_box(item, data->getGhostBox(), axis),
                                       [&](const hier::Index<NDIM>& i) { value(item, *data, i, axis) = reset.second; });
                    }
                }
            }
        }
    }
}

// Writes boundary_value() on every scratch value in the boundary fill boxes
// for the ghost width to fill, the data on the physical boundary included, and
// on no other. An empty boundary fill box has an empty data box and writes
// nothing.
class BoundaryStrategy : public RefinePatchStrategy<NDIM>
{
public:
    BoundaryStrategy(const std::vector<Item>& items) : d_items(items)
    {
    }

    void setPhysicalBoundaryConditions(Patch<NDIM>& patch,
                                       const double /*fill_time*/,
                                       const IntVector<NDIM>& ghost_width_to_fill) override
    {
        Pointer<PatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
        std::vector<Box<NDIM>> fill_boxes;
        for (int codim = 1; codim <= NDIM; ++codim)
        {
            const Array<BoundaryBox<NDIM>>& bdry_boxes = pgeom->getCodimensionBoundaries(codim);
            for (int k = 0; k < bdry_boxes.getSize(); ++k)
            {
                fill_boxes.push_back(pgeom->getBoundaryFillBox(bdry_boxes[k], patch.getBox(), ghost_width_to_fill));
            }
        }
        for (const Item& item : d_items)
        {
            Pointer<PatchData<NDIM>> data = patch.getPatchData(item.scratch_idx);
            for (int axis = 0; axis < number_of_axes(item); ++axis)
            {
                if (!axis_is_used(item, axis)) continue;
                std::vector<Box<NDIM>> fill_points;
                for (const Box<NDIM>& fill_box : fill_boxes)
                {
                    fill_points.push_back(data_box(item, fill_box, axis));
                }
                for_each_point(data_box(item, data->getGhostBox(), axis),
                               [&](const hier::Index<NDIM>& i)
                               {
                                   bool in_fill_box = false;
                                   for (const Box<NDIM>& points : fill_points)
                                   {
                                       in_fill_box = in_fill_box || points.contains(i);
                                   }
                                   if (in_fill_box)
                                   {
                                       value(item, *data, i, axis) = boundary_value(item, axis, i);
                                   }
                               });
            }
        }
    }

    IntVector<NDIM> getRefineOpStencilWidth() const override
    {
        return IntVector<NDIM>(1);
    }

    void preprocessRefine(Patch<NDIM>&, const Patch<NDIM>&, const Box<NDIM>&, const IntVector<NDIM>&) override
    {
    }

    void postprocessRefine(Patch<NDIM>&, const Patch<NDIM>&, const Box<NDIM>&, const IntVector<NDIM>&) override
    {
    }

private:
    const std::vector<Item>& d_items;
};

// Print every destination value in each destination ghost box. Rank 0 prints
// all patches, so the output does not depend on the number of ranks.
void
report(const std::string& label, const std::vector<Item>& items, Pointer<PatchLevel<NDIM>> level)
{
    tbox::plog << "== " << label << '\n';
    const BoxArray<NDIM>& boxes = level->getBoxes();
    for (const Item& item : items)
    {
        if (NDIM == 3 && !item.printed_in_3d) continue;
        Pointer<PatchDataFactory<NDIM>> factory = level->getPatchDescriptor()->getPatchDataFactory(item.dst_idx);
        const IntVector<NDIM> gcw = factory->getGhostCellWidth();
        for (int k = 0; k < boxes.size(); ++k)
        {
            if (NDIM == 3 && k > 1) continue;
            const Box<NDIM> ghost_box = Box<NDIM>::grow(boxes[k], gcw);
            for (int axis = 0; axis < number_of_axes(item); ++axis)
            {
                if (!axis_is_used(item, axis)) continue;
                const Box<NDIM> points = data_box(item, ghost_box, axis);
                std::vector<double> values(points.size(), 0.0);
                if (level->getProcessorMapping().isMappingLocal(k))
                {
                    Pointer<PatchData<NDIM>> data = level->getPatch(k)->getPatchData(item.dst_idx);
                    int n = 0;
                    for_each_point(points,
                                   [&](const hier::Index<NDIM>& i) { values[n++] = value(item, *data, i, axis); });
                }
                IBTK::IBTK_MPI::sumReduction(values.data(), static_cast<int>(values.size()));
                std::ostringstream row;
                int n = 0;
                hier::Index<NDIM> previous = points.lower();
                for (Box<NDIM>::Iterator b(points); b; b++, n++)
                {
                    bool new_row = (n == 0);
                    for (int d = 1; d < NDIM; ++d) new_row = new_row || b()(d) != previous(d);
                    if (new_row)
                    {
                        if (n > 0) tbox::plog << row.str() << '\n';
                        row.str("");
                        row << item.name << " patch " << k << " axis " << axis << " row (";
                        for (int d = 1; d < NDIM; ++d) row << (d > 1 ? "," : "") << b()(d);
                        row << ") from " << b()(0) << ':';
                    }
                    row << ' ' << std::setprecision(10) << values[n];
                    previous = b();
                }
                tbox::plog << row.str() << '\n';
            }
        }
    }
}

// An item whose destination data are outerface or outerside data, with face
// or side source and scratch data.
struct OuterItem
{
    std::string name;
    bool is_face;
    int number;
    int dst_idx;
    int src_idx;
    int scratch_idx;
};

ArrayData<NDIM, double>&
outer_scratch_array(const OuterItem& item, PatchData<NDIM>& data, const int axis)
{
    if (item.is_face) return dynamic_cast<FaceData<NDIM, double>&>(data).getArrayData(axis);
    return dynamic_cast<SideData<NDIM, double>&>(data).getArrayData(axis);
}

ArrayData<NDIM, double>&
outer_dst_array(const OuterItem& item, PatchData<NDIM>& data, const int axis, const int side)
{
    if (item.is_face) return dynamic_cast<OuterfaceData<NDIM, double>&>(data).getArrayData(axis, side);
    return dynamic_cast<OutersideData<NDIM, double>&>(data).getArrayData(axis, side);
}

// The box of the outer data of one axis and side on a cell box, as the
// OuterfaceData and OutersideData constructors build it.
Box<NDIM>
outer_box(const OuterItem& item, const Box<NDIM>& cell_box, const int axis, const int side)
{
    const int normal = item.is_face ? 0 : axis;
    Box<NDIM> box =
        item.is_face ? FaceGeometry<NDIM>::toFaceBox(cell_box, axis) : SideGeometry<NDIM>::toSideBox(cell_box, axis);
    if (side == 0)
        box.upper(normal) = box.lower(normal);
    else
        box.lower(normal) = box.upper(normal);
    return box;
}

void
set_outer_values(const std::vector<OuterItem>& items, Pointer<PatchLevel<NDIM>> level, const int round)
{
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        for (const OuterItem& item : items)
        {
            for (int axis = 0; axis < NDIM; ++axis)
            {
                ArrayData<NDIM, double>& src = outer_scratch_array(item, *patch->getPatchData(item.src_idx), axis);
                for_each_point(src.getBox(),
                               [&](const hier::Index<NDIM>& i)
                               {
                                   src(i, 0) = 1.0e7 * (item.number + 1) + 1.0e6 * axis +
                                               5.0e5 * level->getLevelNumber() + 1.0e5 * round + linear_index(i);
                               });
                ArrayData<NDIM, double>& scratch =
                    outer_scratch_array(item, *patch->getPatchData(item.scratch_idx), axis);
                scratch.fillAll(STALE);
                for (int side = 0; side < 2; ++side)
                {
                    outer_dst_array(item, *patch->getPatchData(item.dst_idx), axis, side).fillAll(NOT_SET);
                }
            }
        }
    }
}

// Print every outer destination value, as report() does.
void
report_outer(const std::string& label, const std::vector<OuterItem>& items, Pointer<PatchLevel<NDIM>> level)
{
    tbox::plog << "== " << label << '\n';
    const BoxArray<NDIM>& boxes = level->getBoxes();
    for (const OuterItem& item : items)
    {
        for (int k = 0; k < boxes.size(); ++k)
        {
            if (NDIM == 3 && k > 1) continue;
            for (int axis = 0; axis < NDIM; ++axis)
            {
                for (int side = 0; side < 2; ++side)
                {
                    const Box<NDIM> points = outer_box(item, boxes[k], axis, side);
                    std::vector<double> values(points.size(), 0.0);
                    if (level->getProcessorMapping().isMappingLocal(k))
                    {
                        ArrayData<NDIM, double>& data =
                            outer_dst_array(item, *level->getPatch(k)->getPatchData(item.dst_idx), axis, side);
                        int n = 0;
                        for_each_point(points, [&](const hier::Index<NDIM>& i) { values[n++] = data(i, 0); });
                    }
                    IBTK::IBTK_MPI::sumReduction(values.data(), static_cast<int>(values.size()));
                    tbox::plog << item.name << " patch " << k << " axis " << axis << " side " << side << ':';
                    for (const double v : values) tbox::plog << ' ' << std::setprecision(10) << v;
                    tbox::plog << '\n';
                }
            }
        }
    }
}

Pointer<PatchHierarchy<NDIM>>
make_hierarchy(Pointer<CartesianGridGeometry<NDIM>> grid_geometry)
{
    Pointer<PatchHierarchy<NDIM>> hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
    const Box<NDIM> domain = grid_geometry->getPhysicalDomain()[0];
    const int ratio = 2;
    const int n = domain.numberCells(0);

    // Level 0 is one patch. Level 1 is four patches side by side in the
    // first direction that touch the lower physical boundary in every
    // direction and the upper one in the first direction; their upper sides
    // in the other directions lie on the coarse-fine interface.
    BoxArray<NDIM> coarse_boxes(1);
    coarse_boxes[0] = domain;
    BoxArray<NDIM> fine_boxes(4);
    const int width = ratio * n / 4;
    for (int k = 0; k < 4; ++k)
    {
        hier::Index<NDIM> lower(0), upper(ratio * n / 4 - 1);
        lower(0) = k * width;
        upper(0) = (k + 1) * width - 1;
        fine_boxes[k] = Box<NDIM>(lower, upper);
    }
    const std::vector<BoxArray<NDIM>> boxes = { coarse_boxes, fine_boxes };
    for (int ln = 0; ln < 2; ++ln)
    {
        ProcessorMapping mapping(boxes[ln].size());
        for (int k = 0; k < boxes[ln].size(); ++k)
        {
            mapping.setProcessorAssignment(k, k % IBTK::IBTK_MPI::getNodes());
        }
        hierarchy->makeNewPatchLevel(ln, IntVector<NDIM>(ln == 0 ? 1 : ratio), boxes[ln], mapping);
    }
    return hierarchy;
}
} // namespace

int
main(int argc, char** argv)
{
    IBTK::IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    Pointer<IBTK::AppInitializer> app_initializer = new IBTK::AppInitializer(argc, argv);
    Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
        "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));

    auto* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> src_ctx = var_db->getContext("src");
    Pointer<VariableContext> scratch_ctx = var_db->getContext("scratch");
    Pointer<VariableContext> dst_ctx = var_db->getContext("dst");
    std::vector<Item> items;
    std::vector<Pointer<xfer::RefineOperator<NDIM>>> refine_ops;
    auto make_item = [&](const std::string& name,
                         const Kind kind,
                         Pointer<hier::Variable<NDIM>> var,
                         const IntVector<NDIM>& directions,
                         const bool printed_in_3d,
                         const int number,
                         const int dst_ghosts)
    {
        Item item;
        item.name = name;
        item.kind = kind;
        item.number = number;
        item.src_idx = var_db->registerVariableAndContext(var, src_ctx, IntVector<NDIM>(0));
        item.scratch_idx = var_db->registerVariableAndContext(var, scratch_ctx, IntVector<NDIM>(2));
        item.dst_idx = var_db->registerVariableAndContext(var, dst_ctx, IntVector<NDIM>(dst_ghosts));
        item.directions = directions;
        item.printed_in_3d = printed_in_3d;
        return item;
    };
    auto add_item = [&](const std::string& name,
                        const Kind kind,
                        Pointer<hier::Variable<NDIM>> var,
                        const std::string& op_name,
                        const IntVector<NDIM>& directions,
                        const bool printed_in_3d,
                        const int dst_ghosts = 1)
    {
        items.push_back(
            make_item(name, kind, var, directions, printed_in_3d, static_cast<int>(items.size()), dst_ghosts));
        refine_ops.push_back(grid_geometry->lookupRefineOperator(var, op_name));
    };
    add_item("cell", Kind::CELL, new CellVariable<NDIM, double>("cell"), "CONSTANT_REFINE", IntVector<NDIM>(1), true);
    // Two destination ghost cells, registered after the item with one: its
    // copies from scratch need overlaps of their own.
    add_item("cell wide",
             Kind::CELL,
             new CellVariable<NDIM, double>("cell wide"),
             "CONSTANT_REFINE",
             IntVector<NDIM>(1),
             true,
             2);
    add_item("side", Kind::SIDE, new SideVariable<NDIM, double>("side"), "CONSTANT_REFINE", IntVector<NDIM>(1), false);
    // The same box geometry as "side": it shares the first side item's overlaps.
    add_item(
        "side 2", Kind::SIDE, new SideVariable<NDIM, double>("side 2"), "CONSTANT_REFINE", IntVector<NDIM>(1), false);
    add_item("node", Kind::NODE, new NodeVariable<NDIM, double>("node"), "LINEAR_REFINE", IntVector<NDIM>(1), true);

    // Fill 6: one side item with fine_boundary_represents_var false and no
    // destination ghost cells, so the boundary fill boxes are empty and the
    // fill boxes are the ring of cells around each patch.
    Pointer<hier::Variable<NDIM>> coarse_priority_var = new SideVariable<NDIM, double>("side coarse", 1, false);
    const std::vector<Item> bracket_items = { make_item(
        "side coarse", Kind::SIDE, coarse_priority_var, IntVector<NDIM>(1), true, static_cast<int>(items.size()), 0) };
    Pointer<xfer::RefineOperator<NDIM>> bracket_op =
        grid_geometry->lookupRefineOperator(coarse_priority_var, "CONSTANT_REFINE");

    // Fill 7: outerface and outerside destinations, whose data lie only on the
    // patch boundary.
    std::vector<OuterItem> outer_items;
    std::vector<Pointer<xfer::RefineOperator<NDIM>>> outer_ops;
    for (const bool is_face : { true, false })
    {
        Pointer<hier::Variable<NDIM>> var, outer_var;
        if (is_face)
        {
            var = new FaceVariable<NDIM, double>("face");
            outer_var = new OuterfaceVariable<NDIM, double>("outerface");
        }
        else
        {
            var = new SideVariable<NDIM, double>("side for outerside");
            outer_var = new OutersideVariable<NDIM, double>("outerside");
        }
        OuterItem item;
        item.name = is_face ? "outerface" : "outerside";
        item.is_face = is_face;
        item.number = static_cast<int>(items.size() + bracket_items.size() + outer_items.size());
        item.src_idx = var_db->registerVariableAndContext(var, src_ctx, IntVector<NDIM>(0));
        item.scratch_idx = var_db->registerVariableAndContext(var, scratch_ctx, IntVector<NDIM>(2));
        item.dst_idx = var_db->registerVariableAndContext(outer_var, dst_ctx, IntVector<NDIM>(0));
        outer_items.push_back(item);
        outer_ops.push_back(grid_geometry->lookupRefineOperator(var, "CONSTANT_REFINE"));
    }

    // The grid geometry fixes its maximum ghost width when the first level is
    // made, so the variables are registered first.
    Pointer<PatchHierarchy<NDIM>> hierarchy = make_hierarchy(grid_geometry);
    const std::vector<Item>* const all_items[] = { &items, &bracket_items };
    for (int ln = 0; ln < 2; ++ln)
    {
        for (const std::vector<Item>* list : all_items)
        {
            for (const Item& item : *list)
            {
                for (const int idx : { item.src_idx, item.scratch_idx, item.dst_idx })
                {
                    hierarchy->getPatchLevel(ln)->allocatePatchData(idx, 0.0);
                }
            }
        }
        for (const OuterItem& item : outer_items)
        {
            for (const int idx : { item.src_idx, item.scratch_idx, item.dst_idx })
            {
                hierarchy->getPatchLevel(ln)->allocatePatchData(idx, 0.0);
            }
        }
    }
    Pointer<PatchLevel<NDIM>> coarse = hierarchy->getPatchLevel(0);
    Pointer<PatchLevel<NDIM>> fine = hierarchy->getPatchLevel(1);

    auto make_algorithm = [&]()
    {
        Pointer<xfer::RefineAlgorithm<NDIM>> alg = new xfer::RefineAlgorithm<NDIM>();
        for (std::size_t k = 0; k < items.size(); ++k)
        {
            alg->registerRefine(items[k].dst_idx, items[k].src_idx, items[k].scratch_idx, refine_ops[k]);
        }
        return alg;
    };

    BoundaryStrategy strategy(items);
    Pointer<xfer::RefineAlgorithm<NDIM>> alg = make_algorithm();
    Pointer<xfer::RefineSchedule<NDIM>> schedule =
        alg->createSchedule("FILL_PATCH_BORDERS_ONLY", fine, 0, hierarchy, &strategy);

    // 1. Fill with the physical boundary.
    set_values(items, coarse, 0, true);
    set_values(items, fine, 0, true);
    schedule->fillData(0.0, /*do_physical_boundary_fill*/ true);
    report("fill 1: physical boundary filled", items, fine);

    // 2. New interior values, filled again through the same schedule.
    set_values(items, coarse, 1, true);
    set_values(items, fine, 1, true);
    schedule->fillData(0.0, /*do_physical_boundary_fill*/ true);
    report("fill 2: new values, physical boundary filled", items, fine);

    // 3. Without the physical boundary on the destination level. The schedule
    // still fills the boundary of its temporary coarse level, where the strategy
    // runs, and refinement carries the boundary values, and values interpolated
    // from them, to the fine level, so this fill prints some boundary values.
    set_values(items, coarse, 1, true);
    set_values(items, fine, 1, true);
    schedule->fillData(0.0, /*do_physical_boundary_fill*/ false);
    report("fill 3: physical boundary not filled", items, fine);

    // 4. After a reset to items with the same patch data.
    Pointer<xfer::RefineAlgorithm<NDIM>> same_alg = make_algorithm();
    same_alg->resetSchedule(schedule);
    set_values(items, coarse, 2, true);
    set_values(items, fine, 2, true);
    schedule->fillData(0.0, /*do_physical_boundary_fill*/ true);
    report("fill 4: after a reset, physical boundary filled", items, fine);

    // 5. A schedule without a patch strategy: the schedule copies the data of
    // the fill boxes inside the domain, grown by the periodic shift, and no
    // data of the boundary fill boxes.
    Pointer<xfer::RefineSchedule<NDIM>> no_strategy_schedule =
        alg->createSchedule("FILL_PATCH_BORDERS_ONLY", fine, 0, hierarchy, nullptr);
    set_values(items, coarse, 3, true);
    set_values(items, fine, 3, true);
    no_strategy_schedule->fillData(0.0, /*do_physical_boundary_fill*/ true);
    report("fill 5: no patch strategy", items, fine);

    // 6. One item whose boundary fill boxes are empty. Its fill boxes are the
    // ring of cells around each patch. Neither the schedule nor the strategy
    // sets the data of the part of the ring outside the domain, so the copy
    // must leave the patch's own faces on the physical boundary NOT_SET.
    Pointer<xfer::RefineAlgorithm<NDIM>> bracket_alg = new xfer::RefineAlgorithm<NDIM>();
    bracket_alg->registerRefine(
        bracket_items[0].dst_idx, bracket_items[0].src_idx, bracket_items[0].scratch_idx, bracket_op);
    BoundaryStrategy bracket_strategy(bracket_items);
    Pointer<xfer::RefineSchedule<NDIM>> bracket_schedule =
        bracket_alg->createSchedule("FILL_PATCH_BORDERS_ONLY", fine, 0, hierarchy, &bracket_strategy);
    set_values(bracket_items, coarse, 4, true);
    set_values(bracket_items, fine, 4, true);
    bracket_schedule->fillData(0.0, /*do_physical_boundary_fill*/ true);
    report("fill 6: boundary fill boxes empty, physical boundary filled", bracket_items, fine);

    // 7. Outerface and outerside destinations, which cannot be copied on an
    // overlap. Outer data have no ghost cells, so the cell item, with one
    // destination ghost cell, gives the fill boxes their width. A schedule
    // without a patch strategy copies the scratch data of the fill boxes inside
    // the domain. Those boxes include the patch boundary away from the physical
    // boundary, and the outer data on the physical boundary stay NOT_SET.
    const std::vector<Item> width_items = { items[0] };
    Pointer<xfer::RefineAlgorithm<NDIM>> outer_alg = new xfer::RefineAlgorithm<NDIM>();
    outer_alg->registerRefine(items[0].dst_idx, items[0].src_idx, items[0].scratch_idx, refine_ops[0]);
    for (std::size_t k = 0; k < outer_items.size(); ++k)
    {
        outer_alg->registerRefine(
            outer_items[k].dst_idx, outer_items[k].src_idx, outer_items[k].scratch_idx, outer_ops[k]);
    }
    Pointer<xfer::RefineSchedule<NDIM>> outer_schedule =
        outer_alg->createSchedule("FILL_PATCH_BORDERS_ONLY", fine, 0, hierarchy, nullptr);
    set_values(width_items, coarse, 5, true);
    set_values(width_items, fine, 5, true);
    set_outer_values(outer_items, coarse, 5);
    set_outer_values(outer_items, fine, 5);
    outer_schedule->fillData(0.0);
    report_outer("fill 7: outerface and outerside destinations", outer_items, fine);
}
