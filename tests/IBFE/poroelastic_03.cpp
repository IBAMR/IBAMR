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

// Expected-error test for stale time-level and configuration guards in
// PoroelasticIBFEMethod::applyDarcySlipToVelocity().

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>

#include <tbox/Logger.h>
#include <tbox/MemoryDatabase.h>
#include <tbox/Pointer.h>

#include <libmesh/equation_systems.h>
#include <libmesh/explicit_system.h>
#include <libmesh/mesh.h>
#include <libmesh/mesh_generation.h>
#include <libmesh/petsc_vector.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <IBFEPoroelasticity.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <SAMRAI_config.h>
#include <StandardTagAndInitialize.h>

#include <cstdlib>

#include "../tests.h"

#include <ibamr/app_namespaces.h>

namespace
{
using namespace IBAMR::FEPoroelasticity;

void
pk1_stress_fcn(TensorValue<double>& PP,
               const TensorValue<double>& FF,
               const libMesh::Point& /*x*/,
               const libMesh::Point& /*X*/,
               Elem* const /*elem*/,
               const std::vector<const std::vector<double>*>& /*var_data*/,
               const std::vector<const std::vector<VectorValue<double>>*>& /*grad_var_data*/,
               double /*time*/,
               void* /*ctx*/)
{
    compute_isochoric_neohookean_pk1(PP, FF, 0.25);
}

void
coord_mapping(libMesh::Point& x_out, const libMesh::Point& X_ref, void* /*ctx*/)
{
    x_out(0) = 6.0 + 0.9 * (X_ref(0) - 6.0);
    x_out(1) = 6.0 + 0.9 * (X_ref(1) - 6.0);
}
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    const LibMeshInit& init = ibtk_init.getLibMeshInit();

    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "poroelastic_03.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        const double coord_shift = input_db->getDouble("COORD_SHIFT");
        const double apply_time = input_db->getDouble("APPLY_TIME");

        Mesh mesh(init.comm(), NDIM);
        MeshTools::Generation::build_square(mesh, 2, 2, 5.0, 7.0, 5.0, 7.0, TRI6);
        mesh.prepare_for_use();

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<INSHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<PoroelasticIBFEMethod> ib_method_ops = new PoroelasticIBFEMethod(
            "IBFEMethod",
            app_initializer->getComponentDatabase("IBFEMethod"),
            &mesh,
            app_initializer->getComponentDatabase("GriddingAlgorithm")->getInteger("max_levels"),
            /*register_for_restart*/ false);

        const PoroelasticParameters poro = make_poroelastic_parameters(0.25, 0.30, 0.02, NDIM, true, false);
        ib_method_ops->setPoroelasticParameters(poro, 0);

        Pointer<IBHierarchyIntegrator> time_integrator =
            new IBExplicitHierarchyIntegrator("IBHierarchyIntegrator",
                                              app_initializer->getComponentDatabase("IBHierarchyIntegrator"),
                                              ib_method_ops,
                                              navier_stokes_integrator);
        Pointer<StandardTagAndInitialize<NDIM>> error_detector =
            new StandardTagAndInitialize<NDIM>("StandardTagAndInitialize",
                                               time_integrator,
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

        ib_method_ops->registerInitialCoordinateMappingFunction(
            IBFEMethod::CoordinateMappingFcnData(coord_mapping, nullptr));
        ib_method_ops->registerPK1StressFunction(
            IBFEMethod::PK1StressFcnData(pk1_stress_fcn, {}, nullptr, QGAUSS, FIFTH));
        ib_method_ops->initializeFEEquationSystems();
        ib_method_ops->initializeFEData();
        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);

        ib_method_ops->preprocessIntegrateData(0.0, 0.01, 1);
        ib_method_ops->computeBulkElasticForceForSlip(0.0, 0);

        EquationSystems* es = ib_method_ops->getFEDataManager()->getEquationSystems();
        auto& X_sys = es->get_system<ExplicitSystem>(ib_method_ops->getCurrentCoordinatesSystemName());
        auto& X_cur = *X_sys.current_local_solution;
        for (const auto& nd : mesh.local_node_ptr_range())
        {
            const auto dof = nd->dof_number(X_sys.number(), 0, 0);
            X_cur.set(dof, X_cur(dof) + coord_shift);
        }
        X_cur.close();

        ib_method_ops->applyDarcySlipToVelocity(apply_time, 0);
    }
    return EXIT_SUCCESS;
}
