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

// SAMRAI INCLUDES
#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CellVariable.h>
#include <FaceVariable.h>
#include <HyperbolicLevelIntegrator.h>
#include <LoadBalancer.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

// Headers for application-specific algorithm/data structure objects
#include <ibamr/AdvectorExplicitPredictorPatchOps.h>
#include <ibamr/AdvectorPredictorCorrectorHyperbolicPatchOps.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>

#include <array>
#include <fstream>
#include <string>
#include <utility>

#include <ibamr/app_namespaces.h>

// Return two variables in decreasing address order, so that an address-ordered container reverses their order of
// registration.
template <class VariableType>
std::array<Pointer<VariableType>, 2>
make_variables_in_decreasing_address_order(const std::string& name)
{
    std::array<Pointer<VariableType>, 2> vars = { new VariableType(name + "_0"), new VariableType(name + "_1") };
    if (vars[0].getPointer() < vars[1].getPointer())
    {
        std::swap(vars[0], vars[1]);
    }
    return vars;
}

// Stop with an error if the level integrator gave the second registered variable a lower patch data index than the
// first.
template <class VariableType>
void
check_index_order(const std::array<Pointer<VariableType>, 2>& vars,
                  Pointer<VariableContext> ctx,
                  const std::string& kind)
{
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const int idx_0 = var_db->mapVariableAndContextToIndex(vars[0], ctx);
    const int idx_1 = var_db->mapVariableAndContextToIndex(vars[1], ctx);
    if (idx_0 >= idx_1)
    {
        TBOX_ERROR("check_index_order():\n"
                   << "  the " << kind << " registered first has patch data index " << idx_0
                   << ", which is not below the index " << idx_1 << " of the one registered second\n");
    }
}

// Check that AdvectorPredictorCorrectorHyperbolicPatchOps registers its variables with the level integrator in the
// order in which they were added, not in address order.
int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    std::ofstream output("output");
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "advect.log");

        Pointer<AdvectorExplicitPredictorPatchOps> explicit_predictor = new AdvectorExplicitPredictorPatchOps(
            "AdvectorExplicitPredictorPatchOps",
            app_initializer->getComponentDatabase("AdvectorExplicitPredictorPatchOps"));
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<AdvectorPredictorCorrectorHyperbolicPatchOps> hyp_patch_ops =
            new AdvectorPredictorCorrectorHyperbolicPatchOps(
                "AdvectorPredictorCorrectorHyperbolicPatchOps",
                app_initializer->getComponentDatabase("AdvectorPredictorCorrectorHyperbolicPatchOps"),
                explicit_predictor,
                grid_geometry);
        Pointer<HyperbolicLevelIntegrator<NDIM>> hyp_level_integrator =
            new HyperbolicLevelIntegrator<NDIM>("HyperbolicLevelIntegrator",
                                                app_initializer->getComponentDatabase("HyperbolicLevelIntegrator"),
                                                hyp_patch_ops,
                                                true,
                                                false);
        Pointer<StandardTagAndInitialize<NDIM>> error_detector =
            new StandardTagAndInitialize<NDIM>("StandardTagAndInitialize",
                                               hyp_level_integrator,
                                               app_initializer->getComponentDatabase("StandardTagAndInitialize"));
        Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
        Pointer<LoadBalancer<NDIM>> load_balancer =
            new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
        Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
            new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                        app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                        error_detector,
                                        box_generator,
                                        load_balancer);

        const auto u_vars = make_variables_in_decreasing_address_order<FaceVariable<NDIM, double>>("u");
        const auto F_vars = make_variables_in_decreasing_address_order<CellVariable<NDIM, double>>("F");
        const auto Q_vars = make_variables_in_decreasing_address_order<CellVariable<NDIM, double>>("Q");
        for (int k = 0; k < 2; ++k)
        {
            hyp_patch_ops->registerAdvectionVelocity(u_vars[k]);
            hyp_patch_ops->registerSourceTerm(F_vars[k]);
            hyp_patch_ops->registerTransportedQuantity(Q_vars[k]);
        }
        hyp_level_integrator->initializeLevelIntegrator(gridding_algorithm);

        const Pointer<VariableContext> ctx = hyp_level_integrator->getCurrentContext();
        check_index_order(u_vars, ctx, "advection velocity");
        check_index_order(F_vars, ctx, "source term");
        check_index_order(Q_vars, ctx, "transported quantity");
        output << "advection velocities, source terms, and transported quantities have patch data indices in the "
                  "order of registration\n";
    }
    return 0;
}
