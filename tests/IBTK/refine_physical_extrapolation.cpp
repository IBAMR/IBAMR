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

// Fill the ghost cells of the finest level with linear refinement and extrapolation at the physical boundary, without
// coarse-fine interpolation, and check the ghost cells between the lower boundary and a patch within the ghost cell
// width of it against a linear function, which both reproduce. The temporary coarse patch of the refinement is one
// cell wide there, so the extrapolation must declare the stencil width that it uses.

#include <ibtk/AppInitializer.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/ibtk_utilities.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <CellIterator.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <StandardTagAndInitialize.h>

#include <string>
#include <vector>

#include <ibtk/app_namespaces.h>

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    { // cleanup dynamically allocated objects prior to shutdown
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "refine_physical_extrapolation.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<Database> test_db = input_db->getDatabase("test");
        // With SECOND_GHOST_WIDTH, one fill sets a second component with that ghost width.
        std::vector<int> ghost_widths = { test_db->getIntegerWithDefault("GHOST_WIDTH", 1) };
        if (test_db->keyExists("SECOND_GHOST_WIDTH"))
        {
            ghost_widths.push_back(test_db->getInteger("SECOND_GHOST_WIDTH"));
        }
        const std::string extrap_type = test_db->getString("EXTRAP_TYPE");

        const auto Q_fcn = [](const VectorNd& x)
        {
            double val = 1.0;
            for (int d = 0; d < NDIM; ++d)
            {
                val += x[d];
            }
            return val;
        };

        auto var_db = VariableDatabase<NDIM>::getDatabase();
        std::vector<int> Q_idxs;
        for (unsigned int k = 0; k < ghost_widths.size(); ++k)
        {
            Pointer<hier::Variable<NDIM>> Q_var = new CellVariable<NDIM, double>("Q_" + std::to_string(k));
            Q_idxs.push_back(
                var_db->registerVariableAndContext(Q_var, var_db->getContext("CTX"), IntVector<NDIM>(ghost_widths[k])));
        }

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
        gridding_algorithm->makeCoarsestLevel(patch_hierarchy, 0.0);
        for (int ln = 0; gridding_algorithm->levelCanBeRefined(ln); ++ln)
        {
            gridding_algorithm->makeFinerLevel(patch_hierarchy, 0.0, 0.0, /*tag_buffer*/ 1);
            if (!patch_hierarchy->finerLevelExists(ln)) break;
        }
        const int coarsest_ln = 0;
        const int finest_ln = patch_hierarchy->getFinestLevelNumber();

        // The position of the center of a cell of a patch.
        const auto cell_position = [](Pointer<Patch<NDIM>> patch, const CellIndex<NDIM>& idx)
        {
            Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            VectorNd x;
            for (int d = 0; d < NDIM; ++d)
            {
                x[d] = pgeom->getXLower()[d] +
                       pgeom->getDx()[d] * (static_cast<double>(idx(d) - patch->getBox().lower()(d)) + 0.5);
            }
            return x;
        };

        // Set the interiors to the linear function and the ghost values to a sentinel.
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            for (const int Q_idx : Q_idxs)
            {
                level->allocatePatchData(Q_idx);
                for (PatchLevel<NDIM>::Iterator p(level); p; p++)
                {
                    Pointer<Patch<NDIM>> patch = level->getPatch(p());
                    Pointer<CellData<NDIM, double>> Q_data = patch->getPatchData(Q_idx);
                    Q_data->fillAll(-12345.678);
                    for (CellIterator<NDIM> ci(patch->getBox()); ci; ci++)
                    {
                        (*Q_data)(ci()) = Q_fcn(cell_position(patch, ci()));
                    }
                }
            }
        }

        using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
        std::vector<InterpolationTransactionComponent> ghost_cell_comps;
        for (const int Q_idx : Q_idxs)
        {
            ghost_cell_comps.emplace_back(Q_idx,
                                          "CONSERVATIVE_LINEAR_REFINE",
                                          false,
                                          "CONSERVATIVE_COARSEN",
                                          extrap_type,
                                          false,
                                          nullptr /*bdry_conds*/);
        }
        HierarchyGhostCellInterpolation hier_ghost_cell;
        hier_ghost_cell.initializeOperatorState(ghost_cell_comps, patch_hierarchy);
        hier_ghost_cell.fillData(0.0);

        // Check the ghost cells below each patch, away from its corners and from the other boundaries.
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(finest_ln);
        BoxArray<NDIM> fine_domain = grid_geometry->getPhysicalDomain();
        fine_domain.refine(level->getRatio());
        for (unsigned int k = 0; k < Q_idxs.size(); ++k)
        {
            const int Q_idx = Q_idxs[k];
            const int ghost_width = ghost_widths[k];
            int num_checked = 0;
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<CellData<NDIM, double>> Q_data = patch->getPatchData(Q_idx);
                Box<NDIM> below = patch->getBox();
                below.upper(1) = below.lower(1) - 1;
                below.lower(1) -= ghost_width;
                for (int d = 0; d < NDIM; ++d)
                {
                    if (d != 1)
                    {
                        below.lower(d) += 2;
                        below.upper(d) -= 2;
                    }
                }
                for (CellIterator<NDIM> ci(below); ci; ci++)
                {
                    const CellIndex<NDIM>& idx = ci();
                    bool in_domain = false;
                    for (int b = 0; b < fine_domain.getNumberOfBoxes(); ++b)
                    {
                        in_domain = in_domain || fine_domain[b].contains(idx);
                    }
                    if (!in_domain)
                    {
                        continue;
                    }
                    const double exact = Q_fcn(cell_position(patch, idx));
                    ++num_checked;
                    if (!IBTK::abs_equal_eps((*Q_data)(idx)-exact, 0.0))
                    {
                        TBOX_ERROR("refine_physical_extrapolation:\n"
                                   << "  incorrect ghost value on cell " << idx << ", patch " << patch->getBox()
                                   << ": computed " << (*Q_data)(idx) << ", exact " << exact << "\n");
                    }
                }
            }
            pout << "Checked " << num_checked << " values below patches.\n";
        }

        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            for (const int Q_idx : Q_idxs)
            {
                patch_hierarchy->getPatchLevel(ln)->deallocatePatchData(Q_idx);
            }
        }
    } // cleanup dynamically allocated objects prior to shutdown
} // main
