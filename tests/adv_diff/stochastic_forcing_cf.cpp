// ---------------------------------------------------------------------
//
// Copyright (c) 2026 - 2026 by the IBAMR developers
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

// Headers for basic PETSc functions
#include <petscsys.h>

// Headers for basic SAMRAI objects
#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CellData.h>
#include <CellIterator.h>
#include <HierarchyCellDataOpsReal.h>
#include <LoadBalancer.h>
#include <StandardTagAndInitialize.h>

// Headers for application-specific algorithm/data structure objects
#include <ibamr/AdvDiffSemiImplicitHierarchyIntegrator.h>
#include <ibamr/AdvDiffStochasticForcing.h>
#include <ibamr/RNG.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>

// Set up application namespace declarations
#include <ibamr/app_namespaces.h>

namespace
{
// Compare the two forcing terms on every level, and stop if any value differs.
void
compare_forcing(const int F_C_idx,
                const int F_one_idx,
                Pointer<PatchHierarchy<NDIM>> hierarchy,
                const int cycle_num,
                std::ofstream& out)
{
    static const int MAX_PRINTED_DIFFERENCES = 5;
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        int num_values = 0, num_differences = 0;
        double max_difference = 0.0;
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<CellData<NDIM, double>> F_C_data = patch->getPatchData(F_C_idx);
            Pointer<CellData<NDIM, double>> F_one_data = patch->getPatchData(F_one_idx);
            for (CellIterator<NDIM> i(patch->getBox()); i; i++)
            {
                const hier::Index<NDIM>& ic = i();
                const double F_C = (*F_C_data)(ic);
                const double F_one = (*F_one_data)(ic);
                ++num_values;
                max_difference = std::max(max_difference, std::abs(F_C - F_one));
                if (F_C != F_one)
                {
                    if (num_differences < MAX_PRINTED_DIFFERENCES)
                    {
                        out << "  index " << ic << ": f = C gives " << std::setprecision(17) << F_C << ", f = 1 gives "
                            << F_one << "\n";
                    }
                    ++num_differences;
                }
            }
        }
        out << "cycle " << cycle_num << ", level " << ln << ": " << num_values
            << " values compared, largest absolute difference: " << max_difference << "\n";
        if (num_differences != 0)
        {
            out << std::flush;
            TBOX_ERROR("compare_forcing():\n"
                       << "  forcing terms differ at " << num_differences << " values on level " << ln << "\n");
        }
    }
    return;
} // compare_forcing

// For C = 1 everywhere, the noise amplitudes for f(C) = C and f = 1 are equal, so the two forcing
// terms computed with the same random numbers are equal. This requires that the ghost values of C
// also equal 1; f = 1 does not depend on them.
void
test_adv_diff_forcing(Pointer<AppInitializer> app_initializer)
{
    Pointer<Database> input_db = app_initializer->getInputDatabase();

    Pointer<AdvDiffSemiImplicitHierarchyIntegrator> time_integrator = new AdvDiffSemiImplicitHierarchyIntegrator(
        "AdvDiffSemiImplicitHierarchyIntegrator",
        app_initializer->getComponentDatabase("AdvDiffSemiImplicitHierarchyIntegrator"));
    Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
        "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
    Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
    Pointer<StandardTagAndInitialize<NDIM>> error_detector = new StandardTagAndInitialize<NDIM>(
        "StandardTagAndInitialize", time_integrator, app_initializer->getComponentDatabase("StandardTagAndInitialize"));
    Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
    Pointer<LoadBalancer<NDIM>> load_balancer =
        new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
    Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
        new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                    app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                    error_detector,
                                    box_generator,
                                    load_balancer);

    Pointer<CellVariable<NDIM, double>> C_var = new CellVariable<NDIM, double>("C");
    time_integrator->registerTransportedQuantity(C_var);
    time_integrator->setDiffusionCoefficient(C_var, input_db->getDouble("KAPPA"));

    Pointer<AdvDiffStochasticForcing> C_forcing = new AdvDiffStochasticForcing(
        "C_forcing", app_initializer->getComponentDatabase("StochasticForcingC"), C_var, time_integrator.getPointer());
    Pointer<AdvDiffStochasticForcing> one_forcing =
        new AdvDiffStochasticForcing("one_forcing",
                                     app_initializer->getComponentDatabase("StochasticForcingOne"),
                                     C_var,
                                     time_integrator.getPointer());

    time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);

    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<CellVariable<NDIM, double>> F_var = new CellVariable<NDIM, double>("F");
    const int F_C_idx = var_db->registerVariableAndContext(F_var, var_db->getContext("test"), IntVector<NDIM>(0));
    const int F_one_idx = var_db->registerClonedPatchDataIndex(F_var, F_C_idx);

    const double current_time = time_integrator->getIntegratorTime();
    const double new_time = current_time + input_db->getDouble("DT");
    const int finest_ln = patch_hierarchy->getFinestLevelNumber();
    for (int ln = 0; ln <= finest_ln; ++ln)
    {
        patch_hierarchy->getPatchLevel(ln)->allocatePatchData(F_C_idx, current_time);
        patch_hierarchy->getPatchLevel(ln)->allocatePatchData(F_one_idx, current_time);
    }

    const int num_cycles = time_integrator->getNumberOfCycles();
    time_integrator->preprocessIntegrateHierarchy(current_time, new_time, num_cycles);
    HierarchyCellDataOpsReal<NDIM, double> hier_cc_data_ops(patch_hierarchy, 0, finest_ln);
    hier_cc_data_ops.setToScalar(var_db->mapVariableAndContextToIndex(C_var, time_integrator->getCurrentContext()),
                                 1.0);
    hier_cc_data_ops.setToScalar(var_db->mapVariableAndContextToIndex(C_var, time_integrator->getNewContext()), 1.0);

    const int seed = input_db->getInteger("SEED");
    std::ofstream out("output");
    for (int cycle_num = 0; cycle_num < num_cycles; ++cycle_num)
    {
        // Advance the cycle number without solving, so that C remains equal to 1.
        time_integrator->skipCycle(current_time, new_time, cycle_num);
        RNG::srandgen(seed);
        C_forcing->setDataOnPatchHierarchy(F_C_idx, F_var, patch_hierarchy, current_time);
        RNG::srandgen(seed);
        one_forcing->setDataOnPatchHierarchy(F_one_idx, F_var, patch_hierarchy, current_time);
        compare_forcing(F_C_idx, F_one_idx, patch_hierarchy, cycle_num, out);
    }
    return;
} // test_adv_diff_forcing
} // namespace

int
main(int argc, char* argv[])
{
    // Initialize IBAMR and libraries. Deinitialization is handled by this object as well.
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    { // cleanup dynamically allocated objects prior to shutdown

        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "stochastic_forcing_cf.log");
        const std::string forcing = app_initializer->getComponentDatabase("test")->getString("FORCING");
        if (forcing == "ADV_DIFF")
        {
            test_adv_diff_forcing(app_initializer);
        }
        else
        {
            TBOX_ERROR("main():\n"
                       << "  unsupported FORCING = " << forcing << "\n"
                       << "  valid choices are: ADV_DIFF\n");
        }

    } // cleanup dynamically allocated objects prior to shutdown
} // main
