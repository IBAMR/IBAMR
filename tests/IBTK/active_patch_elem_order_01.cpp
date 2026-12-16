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

// Verify that FEDataManager stores the active elements of each patch in
// increasing id order, even if the elements are allocated in the reverse of
// their id order.

// Headers for basic SAMRAI objects
#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <StandardTagAndInitialize.h>

// Headers for basic libMesh objects
#include <libmesh/elem.h>
#include <libmesh/enum_elem_type.h>
#include <libmesh/enum_quadrature_type.h>
#include <libmesh/equation_systems.h>
#include <libmesh/explicit_system.h>
#include <libmesh/libmesh_version.h>
#include <libmesh/replicated_mesh.h>

// Headers for application-specific algorithm/data structure objects
#include <ibtk/AppInitializer.h>
#include <ibtk/FEDataManager.h>
#include <ibtk/IBTKInit.h>

#include <tbox/PIO.h>

#include <memory>
#include <string>
#include <utility>
#include <vector>

// Set up application namespace declarations
#include <ibamr/app_namespaces.h>

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    const LibMeshInit& init = ibtk_init.getLibMeshInit();

    Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "active_patch_elem_order_01.log");
    Pointer<Database> input_db = app_initializer->getInputDatabase();

    // Build an n x n QUAD4 mesh on [-0.55, 0.45] x [-0.45, 0.55] whose elements are created in decreasing id order,
    // so that their allocation order is the reverse of their id order. No element edge lies on a patch boundary grown
    // by one cell, so each patch contains a different subset of the elements.
    const unsigned int n = 4;
    ReplicatedMesh mesh(init.comm(), NDIM);
    mesh.allow_renumbering(false);
    for (unsigned int j = 0; j <= n; ++j)
    {
        for (unsigned int i = 0; i <= n; ++i)
        {
            mesh.add_point(libMesh::Point(-0.55 + static_cast<double>(i) / n, -0.45 + static_cast<double>(j) / n),
                           j * (n + 1) + i);
        }
    }
    for (int e = static_cast<int>(n * n) - 1; e >= 0; --e)
    {
        const unsigned int i = e % n;
        const unsigned int j = e / n;
        std::unique_ptr<Elem> elem = Elem::build(QUAD4);
        elem->set_id(e);
#if LIBMESH_VERSION_LESS_THAN(1, 9, 0)
        elem->set_node(0) = mesh.node_ptr(j * (n + 1) + i);
        elem->set_node(1) = mesh.node_ptr(j * (n + 1) + i + 1);
        elem->set_node(2) = mesh.node_ptr((j + 1) * (n + 1) + i + 1);
        elem->set_node(3) = mesh.node_ptr((j + 1) * (n + 1) + i);
#else
        elem->set_node(0, mesh.node_ptr(j * (n + 1) + i));
        elem->set_node(1, mesh.node_ptr(j * (n + 1) + i + 1));
        elem->set_node(2, mesh.node_ptr((j + 1) * (n + 1) + i + 1));
        elem->set_node(3, mesh.node_ptr((j + 1) * (n + 1) + i));
#endif
        mesh.add_elem(std::move(elem));
    }
    mesh.prepare_for_use();

    EquationSystems equation_systems(mesh);
    auto& X_system = equation_systems.add_system<ExplicitSystem>("X");
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        X_system.add_variable("X_" + std::to_string(d), FIRST, LAGRANGE);
    }
    equation_systems.init();
    for (const Node* const node : mesh.local_node_ptr_range())
    {
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            X_system.solution->set(node->dof_number(X_system.number(), d, 0), (*node)(d));
        }
    }
    X_system.solution->close();

    auto fe_data = std::make_shared<FEData>("fe_data", equation_systems, true);
    FEDataManager::InterpSpec interp_spec("IB_4", QGAUSS, THIRD, true, 0.9, true, false);
    FEDataManager::SpreadSpec spread_spec("IB_4", QGAUSS, THIRD, true, 0.9, false);
    FEDataManager::WorkloadSpec workload_spec;
    FEDataManager* fe_data_manager = FEDataManager::getManager(fe_data,
                                                               "fe_data_manager",
                                                               input_db->getDatabase("FEDataManager"),
                                                               input_db->getInteger("MAX_LEVELS"),
                                                               interp_spec,
                                                               spread_spec,
                                                               workload_spec);
    fe_data_manager->setCurrentCoordinatesSystemName(X_system.name());

    // Set up a single-level hierarchy with several patches.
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
    gridding_algorithm->makeCoarsestLevel(patch_hierarchy, 0.0);

    fe_data_manager->setPatchHierarchy(patch_hierarchy);
    fe_data_manager->reinitElementMappings();

    // Print the element ids of each patch in the order that the map stores them.
    const std::vector<std::vector<Elem*>>& patch_elems = fe_data_manager->getActivePatchElementMap();
    for (std::size_t patch_n = 0; patch_n < patch_elems.size(); ++patch_n)
    {
        plog << "patch " << patch_n << " element ids:";
        for (const Elem* const elem : patch_elems[patch_n])
        {
            plog << " " << elem->id();
        }
        plog << "\n";
    }
}
