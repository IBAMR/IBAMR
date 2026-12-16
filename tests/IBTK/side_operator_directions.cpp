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
#include <ibtk/CartSideDoubleDivPreservingRefine.h>
#include <ibtk/CartSideDoubleLinearRefine.h>
#include <ibtk/CartSideDoubleRT0Coarsen.h>
#include <ibtk/CartSideDoubleRT0Refine.h>
#include <ibtk/CartSideDoubleSpecializedLinearRefine.h>
#include <ibtk/IBTKInit.h>

#include "../tests.h"

// Set up application namespace declarations
#include <ibtk/app_namespaces.h>

// This test checks that the IBTK side-centered refine and coarsen operators accept a SideVariable that holds every face
// normal and reject one that holds only some of them. They also reject data with non-uniform ghost cell widths.

namespace
{
void
report(const std::string& op_name, const std::string& var_label, const bool accepted)
{
    plog << op_name << ' ' << var_label << ": " << (accepted ? "accepted" : "rejected") << '\n';
}

// Print warnings without file names or line numbers.
class WarningAppender : public Logger::Appender
{
public:
    void logMessage(const std::string& message, const std::string&, const int) override
    {
        plog << "Warning: " << message.c_str();
    }
};
} // namespace

int
main(int argc, char* argv[])
{
    // Initialize IBAMR and libraries. Deinitialization is handled by this object as well.
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    // Do not print file names or line numbers of errors or warnings to the output file.
    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);
    Pointer<Logger::Appender> warning_append(new WarningAppender());
    Logger::getInstance()->setWarningAppender(warning_append);

    { // cleanup dynamically allocated objects prior to shutdown

        // Parse command line options, set some standard options from the input
        // file, and enable file logging.
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "side_operator_directions.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));

        // A SideVariable that has an array for every axis and one that has an array only for axis 0.
        Pointer<SideVariable<NDIM, double>> full_var = new SideVariable<NDIM, double>("full");
        Pointer<SideVariable<NDIM, double>> masked_var = new SideVariable<NDIM, double>("masked", 1, true, 0);

        const CartSideDoubleRT0Refine rt0_refine;
        const CartSideDoubleLinearRefine linear_refine;
        // Remains tested while registered; remove with CartSideDoubleSpecializedLinearRefine.
        IBTK_DISABLE_EXTRA_WARNINGS
        const CartSideDoubleSpecializedLinearRefine specialized_linear_refine;
        IBTK_ENABLE_EXTRA_WARNINGS
        const CartSideDoubleRT0Coarsen rt0_coarsen;
        const CartSideDoubleCubicCoarsen cubic_coarsen;

        for (const RefineOperator<NDIM>* op : std::initializer_list<const RefineOperator<NDIM>*>{
                 &rt0_refine, &linear_refine, &specialized_linear_refine })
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

        const bool lookup_masked = input_db->getBoolWithDefault("lookup_masked", false);
        const bool div_preserving_masked_source = input_db->getBoolWithDefault("div_preserving_masked_source", false);
        const bool anisotropic_ghosts = input_db->getBoolWithDefault("anisotropic_ghosts", false);
        if (lookup_masked || div_preserving_masked_source || anisotropic_ghosts)
        {
            grid_geometry->addSpatialRefineOperator(new CartSideDoubleRT0Refine());

            // Register the data with ghost cell widths (1,2) before the hierarchy exists, because the grid geometry
            // fixes its maximum ghost width when the hierarchy is built.
            VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
            Pointer<VariableContext> context = var_db->getContext("context");
            int aniso_idx = -1;
            if (anisotropic_ghosts)
            {
                IntVector<NDIM> ghosts(1);
                ghosts(1) = 2;
                aniso_idx = var_db->registerVariableAndContext(full_var, context, ghosts);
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
            gridding_algorithm->makeFinerLevel(patch_hierarchy, 0.0, 0.0, 1);

            auto allocate_and_fill = [&](const int idx, const double value)
            {
                for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
                {
                    Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
                    level->allocatePatchData(idx, 0.0);
                    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
                    {
                        Pointer<SideData<NDIM, double>> data = level->getPatch(p())->getPatchData(idx);
                        data->fillAll(value);
                    }
                }
            };

            if (div_preserving_masked_source)
            {
                // Call the divergence- and curl-preserving operator on the first fine patch, with a source that holds
                // only direction 0. The input sets the indicator to 1, so the operator copies the source on every axis
                // and would read the missing axis. It stops with an error when it rejects the source first.
                const int u_dst_idx = var_db->registerVariableAndContext(full_var, context, IntVector<NDIM>(1));
                const int u_src_idx = var_db->registerVariableAndContext(masked_var, context, IntVector<NDIM>(1));
                Pointer<SideVariable<NDIM, double>> indicator_var = new SideVariable<NDIM, double>("indicator");
                const int indicator_idx =
                    var_db->registerVariableAndContext(indicator_var, context, IntVector<NDIM>(1));
                allocate_and_fill(u_dst_idx, 1.0);
                allocate_and_fill(u_src_idx, 1.0);
                allocate_and_fill(indicator_idx, input_db->getDouble("indicator_value"));

                CartSideDoubleDivPreservingRefine div_preserving_refine(u_dst_idx,
                                                                        u_src_idx,
                                                                        indicator_idx,
                                                                        new CartSideDoubleRT0Refine(),
                                                                        new CartSideDoubleRT0Coarsen(),
                                                                        0.0,
                                                                        nullptr);
                Pointer<PatchLevel<NDIM>> coarse_level = patch_hierarchy->getPatchLevel(0);
                Pointer<PatchLevel<NDIM>> fine_level = patch_hierarchy->getPatchLevel(1);
                Pointer<Patch<NDIM>> coarse_patch = coarse_level->getPatch(0);
                Pointer<Patch<NDIM>> fine_patch = fine_level->getPatch(0);
                div_preserving_refine.postprocessRefine(
                    *fine_patch, *coarse_patch, fine_patch->getBox(), IntVector<NDIM>(2));
                plog << "refined the fine patch with the source that holds only direction 0\n";
            }
            else if (anisotropic_ghosts)
            {
                // Fill a fine level whose data has ghost cell widths (1,2). The operator stops with an error because
                // it passes one ghost cell width per array to the kernel.
                const int u_idx = aniso_idx;
                allocate_and_fill(u_idx, 1.0);

                Pointer<RefineOperator<NDIM>> refine_op = grid_geometry->lookupRefineOperator(full_var, "RT0_REFINE");
                RefineAlgorithm<NDIM> refine_alg;
                refine_alg.registerRefine(u_idx, u_idx, u_idx, refine_op);
                refine_alg.createSchedule(patch_hierarchy->getPatchLevel(1), 0, patch_hierarchy)->fillData(0.0);
                plog << "filled the fine level with ghost cell widths (1,2)\n";
            }
            else
            {
                // Look up the operator for the masked variable and fill a fine level with it. The lookup stops with
                // an error when the operator rejects the variable.
                const int u_idx = var_db->registerVariableAndContext(masked_var, context, IntVector<NDIM>(1));
                allocate_and_fill(u_idx, 1.0);

                Pointer<RefineOperator<NDIM>> refine_op = grid_geometry->lookupRefineOperator(masked_var, "RT0_REFINE");
                RefineAlgorithm<NDIM> refine_alg;
                refine_alg.registerRefine(u_idx, u_idx, u_idx, refine_op);
                refine_alg.createSchedule(patch_hierarchy->getPatchLevel(1), 0, patch_hierarchy)->fillData(0.0);
                plog << "filled the fine level with the operator for the masked variable\n";
            }
        }
    } // cleanup dynamically allocated objects prior to shutdown
}
