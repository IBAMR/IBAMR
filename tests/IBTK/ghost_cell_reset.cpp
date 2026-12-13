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
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <tbox/Logger.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CellVariable.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <string>
#include <vector>

#include "../tests.h"

#include <ibtk/app_namespaces.h>

// Set up a ghost cell fill of cell-centered data with neither a physical boundary extrapolation nor Robin coefficients,
// then reset its component with a LINEAR extrapolation (test::reset_adds = "EXTRAPOLATION") or with a Robin coefficient
// object (test::reset_adds = "ROBIN"). The reset reuses the physical boundary operators that initializeOperatorState()
// set up, so it must stop with an error. If the reset returns, the program ends normally.
int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "ghost_cell_reset.log");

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

        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<CellVariable<NDIM, double>> Q_var = new CellVariable<NDIM, double>("Q");
        const int Q_idx = var_db->registerVariableAndContext(Q_var, var_db->getContext("CTX"), IntVector<NDIM>(1));
        gridding_algorithm->makeCoarsestLevel(patch_hierarchy, 0.0);
        patch_hierarchy->getPatchLevel(0)->allocatePatchData(Q_idx);

        using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
        std::vector<InterpolationTransactionComponent> transaction_comps(1, InterpolationTransactionComponent(Q_idx));
        HierarchyGhostCellInterpolation ghost_fill;
        ghost_fill.initializeOperatorState(transaction_comps, patch_hierarchy);

        const std::string reset_adds = app_initializer->getComponentDatabase("test")->getString("reset_adds");
        if (reset_adds == "EXTRAPOLATION")
        {
            transaction_comps[0].d_phys_bdry_extrap_type = "LINEAR";
            ghost_fill.resetTransactionComponents(transaction_comps);
        }
        else if (reset_adds == "ROBIN")
        {
            muParserRobinBcCoefs bc_coef("bc_coef", app_initializer->getComponentDatabase("BcCoefs"), grid_geometry);
            transaction_comps[0].d_robin_bc_coefs = { &bc_coef };
            ghost_fill.resetTransactionComponents(transaction_comps);
        }
    }
    return 0;
} // main
