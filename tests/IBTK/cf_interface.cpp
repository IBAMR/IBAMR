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
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/muParserCartGridFunction.h>

#include <tbox/Complex.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CoarsenAlgorithm.h>
#include <CoarsenSchedule.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <NodeData.h>
#include <NodeIndex.h>
#include <NodeIterator.h>
#include <NodeVariable.h>
#include <RefineAlgorithm.h>
#include <RefineOperator.h>
#include <RefineSchedule.h>
#include <SideData.h>
#include <SideIndex.h>
#include <SideIterator.h>
#include <SideVariable.h>
#include <StandardTagAndInitialize.h>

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

// Set (check == false) or compare with the exact values (check == true) the side or node data of one patch on box.
template <typename T>
void
set_or_check(Patch<NDIM>& patch,
             const int data_idx,
             const Box<NDIM>& box,
             const bool check,
             int& n_checked,
             int& n_changed,
             double& max_change)
{
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    const double* const dx = pgeom->getDx();
    const double* const xlow = pgeom->getXLower();
    const hier::Index<NDIM>& idx_low = patch.getBox().lower();
    auto visit = [&](T& value, const hier::Index<NDIM>& idx, const IntVector<NDIM>& on_face)
    {
        VectorNd x;
        for (int d = 0; d < NDIM; ++d)
            x[d] = xlow[d] + dx[d] * (static_cast<double>(idx(d) - idx_low(d)) + (on_face(d) ? 0.0 : 0.5));
        const T exact = exact_value(x, static_cast<const T*>(nullptr));
        if (!check)
        {
            value = exact;
            return;
        }
        ++n_checked;
        const double change = std::abs(value - exact);
        if (change != 0.0) ++n_changed;
        max_change = std::max(max_change, change);
    };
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
            for (SideIterator<NDIM> si(box, axis); si; si++) visit((*side_data)(si()), si(), on_face);
        }
    }
    else if (node_data)
    {
        for (NodeIterator<NDIM> ni(box); ni; ni++) visit((*node_data)(ni()), ni(), IntVector<NDIM>(1));
    }
}

// Fill the levels above the coarsest in place (source, destination, and scratch data are the same) with a refine
// operator from the coarser level, and count the values on fine patches, including their borders, that change.
void
test_in_place_fill(Pointer<Database> input_db,
                   Pointer<Database> test_db,
                   Pointer<CartesianGridGeometry<NDIM>> grid_geometry,
                   Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
                   Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm)
{
    const std::string centering = input_db->getString("CENTERING");
    const bool use_complex = test_db->getStringWithDefault("DATA_TYPE", "DOUBLE") == "COMPLEX";
    const bool second_variable = test_db->getBoolWithDefault("SECOND_VARIABLE_ALL_DIRECTIONS", false);
    const std::string refine_type = test_db->getString("REFINE_TYPE");

    // With a second variable, the first holds only the x components; both share an equivalence class unless the
    // classes compare side directions.
    std::vector<Pointer<Variable<NDIM>>> vars;
    if (centering == "SIDE")
    {
        const int direction = second_variable ? 0 : -1;
        if (use_complex)
            vars.push_back(new SideVariable<NDIM, dcomplex>("Q", 1, true, direction));
        else
            vars.push_back(new SideVariable<NDIM, double>("Q", 1, true, direction));
        if (second_variable) vars.push_back(new SideVariable<NDIM, double>("Q2"));
    }
    else if (centering == "NODE")
    {
        if (use_complex)
            vars.push_back(new NodeVariable<NDIM, dcomplex>("Q"));
        else
            vars.push_back(new NodeVariable<NDIM, double>("Q"));
    }
    auto var_db = VariableDatabase<NDIM>::getDatabase();
    std::vector<int> idxs;
    for (const auto& var : vars)
        idxs.push_back(var_db->registerVariableAndContext(var, var_db->getContext("CTX"), IntVector<NDIM>(1)));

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

    int n_checked = 0, n_changed = 0;
    double max_change = 0.0;
    for (int ln = 0; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
        for (const int idx : idxs)
        {
            level->allocatePatchData(idx);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                if (use_complex)
                    set_or_check<dcomplex>(*patch, idx, patch->getBox(), false, n_checked, n_changed, max_change);
                else
                    set_or_check<double>(*patch, idx, patch->getBox(), false, n_checked, n_changed, max_change);
            }
        }
    }

    Pointer<RefineAlgorithm<NDIM>> refine_alg = new RefineAlgorithm<NDIM>();
    for (unsigned int k = 0; k < vars.size(); ++k)
    {
        Pointer<RefineOperator<NDIM>> refine_op = grid_geometry->lookupRefineOperator(vars[k], refine_type);
        if (!refine_op)
        {
            pout << "No refine operator " << refine_type << " for " << vars[k]->getName() << "\n";
            return;
        }
        refine_alg->registerRefine(idxs[k], idxs[k], idxs[k], refine_op);
    }
    for (int ln = 1; ln <= finest_ln; ++ln)
    {
        refine_alg->createSchedule(patch_hierarchy->getPatchLevel(ln), ln - 1, patch_hierarchy)->fillData(0.0);
    }

    for (unsigned int k = 0; k < vars.size(); ++k)
    {
        n_checked = 0;
        n_changed = 0;
        max_change = 0.0;
        for (int ln = 1; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                if (use_complex)
                    set_or_check<dcomplex>(*patch, idxs[k], patch->getBox(), true, n_checked, n_changed, max_change);
                else
                    set_or_check<double>(*patch, idxs[k], patch->getBox(), true, n_checked, n_changed, max_change);
            }
        }
        n_checked = IBTK_MPI::sumReduction(n_checked);
        n_changed = IBTK_MPI::sumReduction(n_changed);
        max_change = IBTK_MPI::maxReduction(max_change);
        pout << vars[k]->getName() << ": " << n_checked << " fine values checked, " << n_changed
             << " changed by the fill, largest change " << max_change << "\n";
    }
    for (int ln = 0; ln <= finest_ln; ++ln)
    {
        for (const int idx : idxs) patch_hierarchy->getPatchLevel(ln)->deallocatePatchData(idx);
    }
}
} // namespace

/*******************************************************************************
 * For each run, the input filename must be given on the command line.  In all *
 * cases, the command line is:                                                 *
 *                                                                             *
 *    executable <input file name>                                             *
 *                                                                             *
 *******************************************************************************/
int
main(int argc, char* argv[])
{
    // Initialize IBAMR and libraries. Deinitialization is handled by this object as well.
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    { // cleanup dynamically allocated objects prior to shutdown

        // Parse command line options, set some standard options from the input
        // file, and enable file logging.
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "ghost_cells.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        // Create major algorithm and data objects that comprise the
        // application.  These objects are configured from the input database.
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

        Pointer<Database> test_db = input_db->keyExists("test") ? input_db->getDatabase("test") : nullptr;
        if (test_db &&
            test_db->getStringWithDefault("FILL", "HIERARCHY_GHOST_CELL_INTERPOLATION") == "REFINE_ALGORITHM")
        {
            test_in_place_fill(input_db, test_db, grid_geometry, patch_hierarchy, gridding_algorithm);
            return 0;
        }

        // Create cell-centered and node-centered quantities, and initialize them with a function read from the input
        // file
        Pointer<Variable<NDIM>> Q_var;
        if (input_db->getString("CENTERING").compare("CELL") == 0)
            Q_var = new CellVariable<NDIM, double>("Q");
        else if (input_db->getString("CENTERING").compare("SIDE") == 0)
            Q_var = new SideVariable<NDIM, double>("Q");

        auto Q_fcn = [](const VectorNd& x) -> double
        {
            double val = 1.0;
            for (int d = 0; d < NDIM; ++d) val += x[d] + x[d] * x[d];
            return val;
        };

        auto var_db = VariableDatabase<NDIM>::getDatabase();
        // Total amount patch indices. Note we need a single ghost cell width on the cell centered quantity.
        const int Q_idx = var_db->registerVariableAndContext(Q_var, var_db->getContext("CTX"), IntVector<NDIM>(1));
        // Initialize the AMR patch hierarchy.
        gridding_algorithm->makeCoarsestLevel(patch_hierarchy, 0.0);
        int tag_buffer = 1;
        int level_number = 0;
        bool done = false;
        while (!done && (gridding_algorithm->levelCanBeRefined(level_number)))
        {
            gridding_algorithm->makeFinerLevel(patch_hierarchy, 0.0, 0.0, tag_buffer);
            done = !patch_hierarchy->finerLevelExists(level_number);
            ++level_number;
        }

        // Allocate patch data
        int coarsest_ln = 0, finest_ln = patch_hierarchy->getFinestLevelNumber();
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            level->allocatePatchData(Q_idx);
        }

        // Fill in initial data
        for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
                const double* const dx = pgeom->getDx();
                const double* const xlow = pgeom->getXLower();
                const hier::Index<NDIM>& idx_low = patch->getBox().lower();
                Pointer<CellData<NDIM, double>> Q_cc_data = patch->getPatchData(Q_idx);
                Pointer<SideData<NDIM, double>> Q_sc_data = patch->getPatchData(Q_idx);
                if (Q_cc_data)
                {
                    for (CellIterator<NDIM> ci(patch->getBox()); ci; ci++)
                    {
                        const CellIndex<NDIM>& idx = ci();
                        VectorNd x;
                        for (int d = 0; d < NDIM; ++d)
                            x[d] = xlow[d] + dx[d] * (static_cast<double>(idx(d) - idx_low(d)) + 0.5);
                        (*Q_cc_data)(idx) = Q_fcn(x);
                    }
                }
                else if (Q_sc_data)
                {
                    for (int axis = 0; axis < NDIM; ++axis)
                    {
                        for (SideIterator<NDIM> si(patch->getBox(), axis); si; si++)
                        {
                            const SideIndex<NDIM>& idx = si();
                            VectorNd x;
                            for (int d = 0; d < NDIM; ++d)
                                x[d] = xlow[d] +
                                       dx[d] * (static_cast<double>(idx(d) - idx_low(d)) + (d == axis ? 0.0 : 0.5));
                            (*Q_sc_data)(idx) = Q_fcn(x);
                        }
                    }
                }
            }
        }

        // Test out the filling of coarse fine interfaces. We use the coarse fine interface operator, which fills one
        // layer of ghost cells using quadratic interpolation, optionally after refining data from the coarser level.
        const std::string refine_type = test_db ? test_db->getStringWithDefault("REFINE_TYPE", "NONE") : "NONE";
        using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
        std::vector<InterpolationTransactionComponent> ghost_cell_comps(1);
        ghost_cell_comps[0] =
            InterpolationTransactionComponent(Q_idx, refine_type, true, "NONE", "NONE", false, nullptr /*bdry_conds*/);
        HierarchyGhostCellInterpolation hier_ghost_cell;
        hier_ghost_cell.initializeOperatorState(ghost_cell_comps, patch_hierarchy);
        hier_ghost_cell.fillData(0.0);

        int n_checked = 0, n_incorrect = 0;
        {
            int ln = patch_hierarchy->getFinestLevelNumber();
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
                const double* const dx = pgeom->getDx();
                const double* const xlow = pgeom->getXLower();
                const hier::Index<NDIM>& idx_low = patch->getBox().lower();
                Pointer<CellData<NDIM, double>> Q_cc_data = patch->getPatchData(Q_idx);
                Pointer<SideData<NDIM, double>> Q_sc_data = patch->getPatchData(Q_idx);
                IntVector<NDIM> ghost_cells =
                    Q_cc_data ? Q_cc_data->getGhostCellWidth() : Q_sc_data->getGhostCellWidth();
                // Only print ghost cells on the left side.
                Box<NDIM> ghost_box = patch->getBox();
                ghost_box.upper(0) = ghost_box.lower(0) + (ghost_cells(0) - 1);
                ghost_box.shift(0, -ghost_cells(0));

                // Shrink the box in other directions. CF-interfaces are only filled away from corners (where enough
                // cells exist to perform interpolation)
                for (int d = 1; d < NDIM; ++d)
                {
                    ghost_box.shorten(d, 2);
                    ghost_box.shorten(d, -2);
                }

                // Filling ghost cells must not change the values in the patch interior, including those on the patch
                // boundary, so check them as well.
                const std::pair<Box<NDIM>, std::string> boxes[] = { { ghost_box, "ghost" },
                                                                    { patch->getBox(), "interior" } };
                for (const auto& box : boxes)
                {
                    if (Q_cc_data)
                    {
                        for (CellIterator<NDIM> ci(box.first); ci; ci++)
                        {
                            const CellIndex<NDIM>& idx = ci();
                            ++n_checked;
                            VectorNd x;
                            for (int d = 0; d < NDIM; ++d)
                                x[d] = xlow[d] + dx[d] * (static_cast<double>(idx(d) - idx_low(d)) + 0.5);
                            if (!IBTK::abs_equal_eps((*Q_cc_data)(idx)-Q_fcn(x), 0.0))
                            {
                                ++n_incorrect;
                                pout << "Incorrect " << box.second << " value!\n";
                                pout << "On " << box.second << " cell " << idx << "\n";
                                pout << "Computed value " << (*Q_cc_data)(idx) << "\n";
                                pout << "Exact value:   " << Q_fcn(x) << "\n";
                            }
                        }
                    }
                    else if (Q_sc_data)
                    {
                        for (int axis = 0; axis < NDIM; ++axis)
                        {
                            for (SideIterator<NDIM> si(box.first, axis); si; si++)
                            {
                                const SideIndex<NDIM>& idx = si();
                                ++n_checked;
                                VectorNd x;
                                for (int d = 0; d < NDIM; ++d)
                                    x[d] = xlow[d] +
                                           dx[d] * (static_cast<double>(idx(d) - idx_low(d)) + (d == axis ? 0.0 : 0.5));
                                if (!IBTK::abs_equal_eps((*Q_sc_data)(idx)-Q_fcn(x), 0.0))
                                {
                                    ++n_incorrect;
                                    pout << "Incorrect " << box.second << " value!\n";
                                    pout << "On " << box.second << " cell " << idx << " and axis " << axis << "\n";
                                    pout << "Computed value " << (*Q_sc_data)(idx) << "\n";
                                    pout << "Exact value:   " << Q_fcn(x) << "\n";
                                }
                            }
                        }
                    }
                }
            }
        }
        // Inputs without a refine operator keep their empty outputs.
        if (refine_type != "NONE")
        {
            n_checked = IBTK_MPI::sumReduction(n_checked);
            n_incorrect = IBTK_MPI::sumReduction(n_incorrect);
            pout << "Q: " << n_checked << " fine values checked, " << n_incorrect << " incorrect\n";
        }

        // Deallocate patch data
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            level->deallocatePatchData(Q_idx);
        }

    } // cleanup dynamically allocated objects prior to shutdown
} // main
