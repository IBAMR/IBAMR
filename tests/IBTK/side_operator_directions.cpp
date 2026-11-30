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

// Config files

#include <SAMRAI_config.h>

// Headers for major SAMRAI objects
#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <PatchLevel.h>
#include <RefineAlgorithm.h>
#include <SideVariable.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

// Headers for application-specific algorithm/data structure objects
#include <ibtk/AppInitializer.h>
#include <ibtk/CartSideDoubleCubicCoarsen.h>
#include <ibtk/CartSideDoubleRT0Coarsen.h>
#include <ibtk/CartSideDoubleRT0Refine.h>
#include <ibtk/CartSideDoubleSpecializedLinearRefine.h>
#include <ibtk/IBTKInit.h>

#include "../tests.h"

// Set up application namespace declarations
#include <ibtk/app_namespaces.h>

// This test checks that the IBTK side-centered refine and coarsen operators accept a SideVariable that holds every face
// normal and reject one that holds only some of them.

namespace
{
void
report(const std::string& op_name, const std::string& var_label, const bool accepted)
{
    plog << op_name << ' ' << var_label << ": " << (accepted ? "accepted" : "rejected") << '\n';
}
} // namespace

int
main(int argc, char* argv[])
{
    // Initialize IBAMR and libraries. Deinitialization is handled by this object as well.
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    // Do not print file names or line numbers to the output file.
    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);

    { // cleanup dynamically allocated objects prior to shutdown

        // Parse command line options, set some standard options from the input
        // file, and enable file logging.
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "side_operator_directions.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));

        // A variable that holds every face normal and one that holds only the normal to axis 0.
        Pointer<SideVariable<NDIM, double>> full_var = new SideVariable<NDIM, double>("full");
        Pointer<SideVariable<NDIM, double>> masked_var = new SideVariable<NDIM, double>("masked", 1, true, 0);

        const CartSideDoubleRT0Refine rt0_refine;
        const CartSideDoubleSpecializedLinearRefine specialized_linear_refine;
        const CartSideDoubleRT0Coarsen rt0_coarsen;
        const CartSideDoubleCubicCoarsen cubic_coarsen;

        for (const RefineOperator<NDIM>* op :
             std::initializer_list<const RefineOperator<NDIM>*>{ &rt0_refine, &specialized_linear_refine })
        {
            const std::string& name = op->getOperatorName();
            report(name, "full", op->findRefineOperator(full_var, name));
            report(name, "direction 0", op->findRefineOperator(masked_var, name));
        }
        for (const CoarsenOperator<NDIM>* op :
             std::initializer_list<const CoarsenOperator<NDIM>*>{ &rt0_coarsen, &cubic_coarsen })
        {
            const std::string& name = op->getOperatorName();
            report(name, "full", op->findCoarsenOperator(full_var, name));
            report(name, "direction 0", op->findCoarsenOperator(masked_var, name));
        }

        if (input_db->getBoolWithDefault("lookup_masked", false))
        {
            // Look up the operator for the masked variable and fill a fine level with it. The lookup stops with an
            // error when the operator rejects the variable.
            grid_geometry->addSpatialRefineOperator(new CartSideDoubleRT0Refine());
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
            gridding_algorithm->makeFinerLevel(patch_hierarchy, 0.0, 0.0, 1);

            VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
            const int u_idx =
                var_db->registerVariableAndContext(masked_var, var_db->getContext("context"), IntVector<NDIM>(1));
            for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
            {
                Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
                level->allocatePatchData(u_idx, 0.0);
                for (PatchLevel<NDIM>::Iterator p(level); p; p++)
                {
                    Pointer<SideData<NDIM, double>> data = level->getPatch(p())->getPatchData(u_idx);
                    data->fillAll(1.0);
                }
            }

            Pointer<RefineOperator<NDIM>> refine_op = grid_geometry->lookupRefineOperator(masked_var, "RT0_REFINE");
            RefineAlgorithm<NDIM> refine_alg;
            refine_alg.registerRefine(u_idx, u_idx, u_idx, refine_op);
            refine_alg.createSchedule(patch_hierarchy->getPatchLevel(1), 0, patch_hierarchy)->fillData(0.0);
            plog << "filled the fine level with the operator for the masked variable\n";
        }
    } // cleanup dynamically allocated objects prior to shutdown
}
