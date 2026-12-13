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
#include <ibtk/CartCellRobinPhysBdryOp.h>
#include <ibtk/CartSideRobinPhysBdryOp.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/SAMRAIGhostDataAccumulator.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <ArrayData.h>
#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CellData.h>
#include <CellVariable.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <SAMRAI_config.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideVariable.h>
#include <StandardTagAndInitialize.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <memory>
#include <vector>

#include <ibtk/app_namespaces.h>

// test stuff
#include "../tests.h"

// Test of SAMRAIGhostDataAccumulator::accumulateGhostData() after the transpose of the physical boundary fill, as the
// IB spreading functions call it. The result is compared with the sum of all copies of each value.
//
// The inputs:
//   cell.gap: patches one ghost width apart, with cell-centered data;
//   cell.periodic_near: patches whose ghost regions overlap each other's periodic images;
//   side: a patch that spans the period;
//   side.gap: patches one ghost width apart, with side-centered data, whose outermost ghost sides lie in the side box
//     of a patch that has no cell in the ghost region;
//   side.no_shared_cell: patches as wide as the ghost width, with ghost sides in the side box of another patch that has
//     no cell in the ghost region;
//   side.stacked: a patch narrower than the ghost width, not adjacent to another patch.

// A value that depends only on the level, the patch box, the component, the index, and the depth.
static double
test_value(const int ln, const Box<NDIM>& patch_box, const int component, const hier::Index<NDIM>& i, const int depth)
{
    double arg = 0.37 * ln + 0.61 * component + 0.43 * depth;
    for (int d = 0; d < NDIM; ++d)
    {
        arg += (1.3 + 0.7 * d) * i(d) + (0.9 + 0.4 * d) * patch_box.lower(d) + (0.5 + 0.3 * d) * patch_box.upper(d);
    }
    return std::sin(arg);
}

static Box<NDIM>
data_box(const bool cell, const Box<NDIM>& cell_box, const int component)
{
    return cell ? cell_box : SideGeometry<NDIM>::toSideBox(cell_box, component);
}

static int
num_components(const bool cell)
{
    return cell ? 1 : NDIM;
}

static ArrayData<NDIM, double>&
array_data(const bool cell, PatchData<NDIM>& data, const int component)
{
    if (cell)
    {
        return dynamic_cast<CellData<NDIM, double>&>(data).getArrayData();
    }
    return dynamic_cast<SideData<NDIM, double>&>(data).getArrayData(component);
}

// All shifts that map a location to its periodic images.
static std::vector<IntVector<NDIM>>
periodic_shifts(Pointer<PatchLevel<NDIM>> level)
{
    const IntVector<NDIM> periodic_shift = level->getGridGeometry()->getPeriodicShift(level->getRatio());
    std::vector<IntVector<NDIM>> shifts(1, IntVector<NDIM>(0));
    for (int d = 0; d < NDIM; ++d)
    {
        if (periodic_shift(d) == 0)
        {
            continue;
        }
        const std::size_t n = shifts.size();
        for (std::size_t k = 0; k < n; ++k)
        {
            for (const int sign : { -1, 1 })
            {
                IntVector<NDIM> shift = shifts[k];
                shift(d) += sign * periodic_shift(d);
                shifts.push_back(shift);
            }
        }
    }
    return shifts;
}

// Copies of the data of every patch of the level on every process.
static std::vector<std::vector<std::unique_ptr<ArrayData<NDIM, double>>>>
gather_level(Pointer<PatchLevel<NDIM>> level,
             const int idx,
             const bool cell,
             const int depth,
             const IntVector<NDIM>& gcw)
{
    const BoxArray<NDIM>& boxes = level->getBoxes();
    std::vector<std::vector<std::unique_ptr<ArrayData<NDIM, double>>>> result(boxes.getNumberOfBoxes());
    for (int p = 0; p < boxes.getNumberOfBoxes(); ++p)
    {
        const Box<NDIM> ghost_box = Box<NDIM>::grow(boxes[p], gcw);
        for (int component = 0; component < num_components(cell); ++component)
        {
            result[p].emplace_back(new ArrayData<NDIM, double>(data_box(cell, ghost_box, component), depth));
            ArrayData<NDIM, double>& array = *result[p].back();
            array.fillAll(0.0);
            if (level->getMappingForPatch(p) == IBTK_MPI::getRank())
            {
                Pointer<PatchData<NDIM>> patch_data = level->getPatch(p)->getPatchData(idx);
                array.copy(array_data(cell, *patch_data, component), array.getBox());
            }
            IBTK_MPI::sumReduction(array.getPointer(), array.getBox().size() * depth);
        }
    }
    return result;
}

static void
fill_levels(Pointer<PatchHierarchy<NDIM>> hierarchy, const int idx, const bool cell, const int depth)
{
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<PatchData<NDIM>> patch_data = patch->getPatchData(idx);
            for (int component = 0; component < num_components(cell); ++component)
            {
                ArrayData<NDIM, double>& array = array_data(cell, *patch_data, component);
                for (int d = 0; d < depth; ++d)
                {
                    for (Box<NDIM>::Iterator i(array.getBox()); i; i++)
                    {
                        array(i(), d) = test_value(ln, patch->getBox(), component, i(), d);
                    }
                }
            }
        }
    }
}

// Return the number of sides on this process that lie in the ghost region of patch p and on the boundary of patch q or
// of a periodic image of q. Patches p and q share no cell.
static int
count_outermost_sides(Pointer<PatchLevel<NDIM>> level, const int idx)
{
    const BoxArray<NDIM>& boxes = level->getBoxes();
    const std::vector<IntVector<NDIM>> shifts = periodic_shifts(level);
    int count = 0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        Pointer<SideData<NDIM, double>> side_data = patch->getPatchData(idx);
        const Box<NDIM> ghost_box = side_data->getGhostBox();
        for (int axis = 0; axis < NDIM; ++axis)
        {
            for (Box<NDIM>::Iterator i(side_data->getArrayData(axis).getBox()); i; i++)
            {
                bool in_side_box_of_patch_without_ghost_cell = false;
                for (int q = 0; q < boxes.getNumberOfBoxes() && !in_side_box_of_patch_without_ghost_cell; ++q)
                {
                    for (const IntVector<NDIM>& shift : shifts)
                    {
                        if (q == p() && shift == IntVector<NDIM>(0))
                        {
                            continue;
                        }
                        const Box<NDIM> q_box = Box<NDIM>::shift(boxes[q], shift);
                        const Box<NDIM> q_side_box = SideGeometry<NDIM>::toSideBox(q_box, axis);
                        if (q_side_box.contains(i()) && (ghost_box * q_box).empty())
                        {
                            in_side_box_of_patch_without_ghost_cell = true;
                            break;
                        }
                    }
                }
                if (in_side_box_of_patch_without_ghost_cell)
                {
                    ++count;
                }
            }
        }
    }
    return count;
}

static void
copy_levels(Pointer<PatchHierarchy<NDIM>> hierarchy, const int dst_idx, const int src_idx)
{
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            patch->getPatchData(dst_idx)->copy(*patch->getPatchData(src_idx));
        }
    }
}

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    // prevent a warning about timer initializations
    TimerManager::createManager(nullptr);

    // Patches narrower than the ghost cell width, as in some inputs, cause a warning. The expected output of each
    // case that stops with an error contains the error message.
    Logger::getInstance()->setWarning(false);
    {
        Pointer<Logger::Appender> abort_append(new TestAppender());
        Logger::getInstance()->setAbortAppender(abort_append);

        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "ghost_accumulation_02.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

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

        Pointer<Database> test_db = input_db->getDatabase("test");
        const bool cell = test_db->getString("var_type") == "CELL";
        const int depth = test_db->getInteger("depth");
        const IntVector<NDIM> gcw(test_db->getInteger("ghost_width"));

        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<VariableContext> ctx = var_db->getContext("context");
        Pointer<hier::Variable<NDIM>> u_var =
            cell ? Pointer<hier::Variable<NDIM>>(new CellVariable<NDIM, double>("u", depth)) :
                   Pointer<hier::Variable<NDIM>>(new SideVariable<NDIM, double>("u", depth));
        const int original_idx = var_db->registerVariableAndContext(u_var, ctx, gcw);
        const int transposed_idx = var_db->registerClonedPatchDataIndex(u_var, original_idx);
        const int result_idx = var_db->registerClonedPatchDataIndex(u_var, original_idx);

        // set up grid
        gridding_algorithm->makeCoarsestLevel(patch_hierarchy, 0.0);
        const int tag_buffer = std::numeric_limits<int>::max();
        int level_number = 0;
        while (gridding_algorithm->levelCanBeRefined(level_number))
        {
            gridding_algorithm->makeFinerLevel(patch_hierarchy, 0.0, 0.0, tag_buffer);
            ++level_number;
        }
        const int finest_ln = patch_hierarchy->getFinestLevelNumber();
        for (int ln = 0; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            for (const int idx : { original_idx, transposed_idx, result_idx })
            {
                level->allocatePatchData(idx, 0.0);
            }
        }

        // Boundary operator with Dirichlet and Neumann conditions on different parts of the boundary, the same for all
        // depths.
        std::vector<std::unique_ptr<muParserRobinBcCoefs>> bc_coefs;
        std::vector<RobinBcCoefStrategy<NDIM>*> bc_coef_ptrs;
        for (int d = 0; d < num_components(cell) * depth; ++d)
        {
            // The coefficients of all depths are those of the first depth.
            bc_coefs.emplace_back(
                new muParserRobinBcCoefs("bc_coefs_" + std::to_string(d),
                                         input_db->getDatabase("BcCoefs_" + std::to_string(d % num_components(cell))),
                                         grid_geometry));
            bc_coef_ptrs.push_back(bc_coefs.back().get());
        }
        std::unique_ptr<RobinPhysBdryPatchStrategy> bdry_op;
        if (cell)
        {
            bdry_op = std::make_unique<CartCellRobinPhysBdryOp>(result_idx, bc_coef_ptrs, /*homogeneous_bc*/ false);
        }
        else
        {
            bdry_op = std::make_unique<CartSideRobinPhysBdryOp>(result_idx, bc_coef_ptrs, /*homogeneous_bc*/ false);
        }

        // Values in the interiors and ghost regions of all levels.
        fill_levels(patch_hierarchy, original_idx, cell, depth);
        int num_outermost = 0;
        if (!cell)
        {
            for (int ln = 0; ln <= finest_ln; ++ln)
            {
                num_outermost += count_outermost_sides(patch_hierarchy->getPatchLevel(ln), original_idx);
            }
        }
        num_outermost = IBTK_MPI::sumReduction(num_outermost);
        plog << "ghost sides in the side box of another patch that has no cell in the ghost region = " << num_outermost
             << '\n';
        for (const int idx : { transposed_idx, result_idx })
        {
            copy_levels(patch_hierarchy, idx, original_idx);
        }

        // Apply the transpose of the boundary fill, then sum the ghost values into the patches whose side boxes contain
        // them.
        for (int ln = 0; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                bdry_op->accumulateFromPhysicalBoundaryData(*level->getPatch(p()), 0.0, gcw);
            }
        }
        SAMRAIGhostDataAccumulator accumulator(patch_hierarchy, u_var, gcw, 0, finest_ln);
        accumulator.accumulateGhostData(result_idx);

        // The reference applies the transpose of the boundary fill to the patches of the copy and adds up the copies of
        // each value over all patches and periodic images.
        bdry_op->setPatchDataIndex(transposed_idx);
        std::vector<double> max_values;
        for (int ln = 0; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                bdry_op->accumulateFromPhysicalBoundaryData(*level->getPatch(p()), 0.0, gcw);
            }
            const auto copies = gather_level(level, transposed_idx, cell, depth, gcw);
            const BoxArray<NDIM>& boxes = level->getBoxes();
            const std::vector<IntVector<NDIM>> shifts = periodic_shifts(level);
            double max_error = 0.0, max_value = 0.0;
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<PatchData<NDIM>> result = patch->getPatchData(result_idx);
                for (int component = 0; component < num_components(cell); ++component)
                {
                    ArrayData<NDIM, double>& array = array_data(cell, *result, component);
                    for (Box<NDIM>::Iterator i(data_box(cell, patch->getBox(), component)); i; i++)
                    {
                        for (int d = 0; d < depth; ++d)
                        {
                            double total = 0.0;
                            for (int q = 0; q < boxes.getNumberOfBoxes(); ++q)
                            {
                                for (const IntVector<NDIM>& shift : shifts)
                                {
                                    const hier::Index<NDIM> j = i() + shift;
                                    const ArrayData<NDIM, double>& copy = *copies[q][component];
                                    if (copy.getBox().contains(j))
                                    {
                                        total += copy(j, d);
                                    }
                                }
                            }
                            // Check both values before they enter the maximum, because std::max discards a NaN.
                            if (!std::isfinite(array(i(), d)) || !std::isfinite(total))
                            {
                                TBOX_ERROR("the accumulated value " << array(i(), d) << " or the sum of the copies "
                                                                    << total << " is not finite at index " << i()
                                                                    << ", depth " << d << ", on level " << ln << "\n");
                            }
                            max_error = std::max(max_error, std::abs(array(i(), d) - total));
                            max_value = std::max(max_value, std::abs(total));
                        }
                    }
                }
            }
            max_error = IBTK_MPI::maxReduction(max_error);
            max_value = IBTK_MPI::maxReduction(max_value);
            if (!(max_error <= 1.0e-12 * std::max(1.0, max_value)))
            {
                TBOX_ERROR("accumulated values on level " << ln << " differ from the sum of the copies by " << max_error
                                                          << "\n");
            }
            max_values.push_back(max_value);
        }

        plog << "number of levels: " << finest_ln + 1 << '\n';
        for (int ln = 0; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            plog << "number of patches on level " << ln << ": " << level->getNumberOfPatches() << '\n';
            plog << "largest accumulated value on level " << ln << " = " << std::setprecision(10) << max_values[ln]
                 << '\n';
        }
    }
}
