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
#include <ibtk/CartCellRobinPhysBdryOp.h>
#include <ibtk/CartSideRobinPhysBdryOp.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/PhysicalBoundaryUtilities.h>
#include <ibtk/muParserCartGridFunction.h>
#include <ibtk/muParserRobinBcCoefs.h>
#include <ibtk/private/ScopedShiftedPatchGeometry.h>
#include <ibtk/private/linear_robin_ghost_value_weights.h>

#include <tbox/Array.h>
#include <tbox/Database.h>

#include <ArrayData.h>
#include <CellData.h>
#include <CellVariable.h>
#include <SideData.h>
#include <SideVariable.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "../tests.h"

#include <ibtk/app_namespaces.h>

// Fill the ghost values of cell-centered or side-centered data at the physical boundaries with the LINEAR Robin rule,
// and compare every ghost value in the boundary boxes of codimension one with the value that
// linear_robin_ghost_value_weights() gives from g and the interior value that mirrors it across the boundary. For
// side-centered data, the components tangential to each boundary are compared. The run stops at the first difference.
int
main(int argc, char* argv[])
{
    IBTKInit init(argc, argv, MPI_COMM_WORLD);
    Pointer<AppInitializer> app = new AppInitializer(argc, argv, "output");
    Pointer<Database> test_db = app->getInputDatabase()->getDatabase("test");
    const auto hierarchy_data = setup_hierarchy<NDIM>(app);
    Pointer<PatchHierarchy<NDIM>> hierarchy = std::get<0>(hierarchy_data);
    Pointer<CartesianGridGeometry<NDIM>> grid_geometry = hierarchy->getGridGeometry();

    const bool is_side = test_db->getString("VAR_CENTERING") == "SIDE";
    const IntVector<NDIM> gcw(test_db->getInteger("GHOST_WIDTH"));
    Pointer<hier::Variable<NDIM>> var;
    if (is_side)
        var = new SideVariable<NDIM, double>("u");
    else
        var = new CellVariable<NDIM, double>("u");
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const int u_idx = var_db->registerVariableAndContext(var, var_db->getContext("linear_robin_fill"), gcw);

    // One coefficient object for cell-centered data, and one for each component of side-centered data.
    std::vector<std::unique_ptr<muParserRobinBcCoefs>> bc_coef_objects;
    std::vector<RobinBcCoefStrategy<NDIM>*> bc_coefs;
    for (unsigned int axis = 0; axis < (is_side ? NDIM : 1); ++axis)
    {
        const std::string name = "bc_coefs_" + std::to_string(axis);
        bc_coef_objects.emplace_back(new muParserRobinBcCoefs(name, app->getComponentDatabase(name), grid_geometry));
        bc_coefs.push_back(bc_coef_objects.back().get());
    }
    std::unique_ptr<RobinPhysBdryPatchStrategy> fill_op;
    if (is_side)
        fill_op.reset(new CartSideRobinPhysBdryOp(u_idx, bc_coefs, false, "LINEAR"));
    else
        fill_op.reset(new CartCellRobinPhysBdryOp(u_idx, bc_coefs, false, "LINEAR"));
    muParserCartGridFunction u_fcn("u", app->getComponentDatabase("u"), grid_geometry);

    int n_checked = 0;
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        level->allocatePatchData(u_idx);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            // Ghost values that the fill does not set stay NaN and fail the comparison.
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<CellData<NDIM, double>> cell_data = patch->getPatchData(u_idx);
            Pointer<SideData<NDIM, double>> side_data = patch->getPatchData(u_idx);
            const double nan = std::numeric_limits<double>::quiet_NaN();
            if (is_side)
                side_data->fillAll(nan);
            else
                cell_data->fillAll(nan);
            u_fcn.setDataOnPatch(u_idx, var, patch, 0.0);
            fill_op->setPhysicalBoundaryConditions(*patch, 0.0, gcw);
            const auto value = [&](const hier::Index<NDIM>& i, const int axis)
            { return is_side ? (*side_data)(SideIndex<NDIM>(i, axis, SideIndex<NDIM>::Lower)) : (*cell_data)(i); };

            const Box<NDIM>& patch_box = patch->getBox();
            Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            const double* const dx = pgeom->getDx();
            const tbox::Array<BoundaryBox<NDIM>>& codim1_boxes =
                PhysicalBoundaryUtilities::getPhysicalBoundaryCodim1Boxes(*patch);
            for (int n = 0; n < codim1_boxes.size(); ++n)
            {
                const BoundaryBox<NDIM>& bdry_box = codim1_boxes[n];
                const unsigned int location_index = bdry_box.getLocationIndex();
                const unsigned int normal_axis = location_index / 2;
                const bool lower = location_index % 2 == 0;
                const Box<NDIM> fill_box = pgeom->getBoundaryFillBox(bdry_box, patch_box, gcw);
                const BoundaryBox<NDIM> trimmed_bdry_box(
                    bdry_box.getBox() * fill_box, bdry_box.getBoundaryType(), location_index);
                for (unsigned int axis = 0; axis < (is_side ? NDIM : 1); ++axis)
                {
                    if (is_side && axis == normal_axis) continue;

                    // As in the fill, the coefficients of a tangential component lie on the faces of that component.
                    Box<NDIM> coef_box = PhysicalBoundaryUtilities::makeSideBoundaryCodim1Box(trimmed_bdry_box);
                    std::array<double, NDIM> shift{};
                    if (is_side)
                    {
                        coef_box.upper()(axis) += 1;
                        shift[axis] = -0.5 * dx[axis];
                    }
                    Pointer<ArrayData<NDIM, double>> a_data = new ArrayData<NDIM, double>(coef_box, 1);
                    Pointer<ArrayData<NDIM, double>> b_data = new ArrayData<NDIM, double>(coef_box, 1);
                    Pointer<ArrayData<NDIM, double>> g_data = new ArrayData<NDIM, double>(coef_box, 1);
                    {
                        const IBTK::detail::ScopedShiftedPatchGeometry shifted_geometry(*patch, shift);
                        bc_coefs[axis]->setBcCoefs(a_data, b_data, g_data, var, *patch, trimmed_bdry_box, 0.0);
                    }
                    for (Box<NDIM>::Iterator bi(coef_box); bi; bi++)
                    {
                        const hier::Index<NDIM>& coef_index = bi();
                        for (int layer = 0; layer < gcw(normal_axis); ++layer)
                        {
                            // Ghost layer 0 is the cell next to the boundary face, and the interior value mirrors the
                            // ghost value across the boundary.
                            hier::Index<NDIM> ghost_index = coef_index, interior_index = coef_index;
                            ghost_index(normal_axis) += lower ? -1 - layer : layer;
                            interior_index(normal_axis) =
                                lower ? patch_box.lower(normal_axis) + layer : patch_box.upper(normal_axis) - layer;
                            const IBTK::detail::GhostValueWeights weights =
                                IBTK::detail::linear_robin_ghost_value_weights(
                                    (*a_data)(coef_index, 0), (*b_data)(coef_index, 0), dx[normal_axis], layer);
                            const double expected = weights.interior_weight * value(interior_index, axis) +
                                                    weights.g_weight * (*g_data)(coef_index, 0);
                            const double filled = value(ghost_index, axis);
                            if (!(std::abs(filled - expected) <=
                                  1.0e-14 * std::max({ std::abs(filled), std::abs(expected), 1.0 })))
                            {
                                TBOX_ERROR("The ghost value of component " << axis << " at index " << ghost_index
                                                                           << " is " << filled << " instead of "
                                                                           << expected << ".\n");
                            }
                            ++n_checked;
                        }
                    }
                }
            }
        }
    }
    plog << "ghost_values_checked = " << IBTK_MPI::sumReduction(n_checked) << '\n';
    return 0;
}
