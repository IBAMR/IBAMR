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

// Spread the force of four identical discs of material points: one within the kernel width of the lower x boundary,
// its mirror image about the center of the domain, and both translated by half the period. The set of discs is
// invariant under that translation and the stress depends only on the reference y coordinate, so the spread force at
// each face must equal the force half a period away.

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IMPInitializer.h>
#include <ibamr/IMPMethod.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>

#include <libmesh/elem.h>
#include <libmesh/mesh.h>
#include <libmesh/mesh_triangle_interface.h>
#include <libmesh/tensor_value.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <LoadBalancer.h>
#include <SideData.h>
#include <SideVariable.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>

#include <ibamr/app_namespaces.h>

namespace
{
double c1_s = 5.0;

// The stress depends only on the reference y coordinate.
void
PK1_stress_function(TensorValue<double>& PP,
                    const TensorValue<double>& FF,
                    const libMesh::Point& /*x*/,
                    const libMesh::Point& X,
                    subdomain_id_type /*subdomain_id*/,
                    std::vector<double>& /*internal_vars*/,
                    double /*time*/,
                    void* /*ctx*/)
{
    PP = 2.0 * c1_s * (1.0 + 2.0 * (X(1) - 0.5)) * FF;
    PP(0, 1) += c1_s * (X(1) - 0.5);
}

void
make_disc(Mesh& mesh, const double cx, const double cy, const double R, const double ds)
{
    const int num_circum_nodes = static_cast<int>(std::ceil(2.0 * M_PI * R / ds));
    for (int k = 0; k < num_circum_nodes; ++k)
    {
        const double theta = 2.0 * M_PI * static_cast<double>(k) / static_cast<double>(num_circum_nodes);
        mesh.add_point(libMesh::Point(R * std::cos(theta), R * std::sin(theta)));
    }
    TriangleInterface triangle(mesh);
    triangle.triangulation_type() = TriangleInterface::GENERATE_CONVEX_HULL;
    triangle.elem_type() = TRI3;
    triangle.desired_area() = 1.5 * std::sqrt(3.0) / 4.0 * ds * ds;
    triangle.insert_extra_points() = true;
    triangle.smooth_after_generating() = true;
    triangle.triangulate();
    for (MeshBase::node_iterator it = mesh.nodes_begin(); it != mesh.nodes_end(); ++it)
    {
        Node& n = **it;
        n(0) += cx;
        n(1) += cy;
    }
    mesh.prepare_for_use();
}

int
wrap(const int i, const int N)
{
    return ((i % N) + N) % N;
}
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    const LibMeshInit& init = ibtk_init.getLibMeshInit();
    SAMRAI::tbox::Logger::getInstance()->setWarning(false);
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "IB.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        Pointer<Database> test_db = input_db->getDatabase("test");
        const int N = input_db->getInteger("N");
        TBOX_ASSERT(N % 2 == 0);
        const double dx = input_db->getDouble("DX");
        const double L = input_db->getDouble("L");
        const double ds = input_db->getDouble("MFAC") * dx;
        c1_s = input_db->getDouble("C1_S");
        const double radius = test_db->getDouble("radius");
        const double center_x = test_db->getDouble("center_x");

        const double offsets[4] = { center_x, center_x + 0.5 * L, L - center_x, 0.5 * L - center_x };
        std::vector<std::unique_ptr<Mesh>> meshes;
        for (const double cx : offsets)
        {
            meshes.push_back(std::make_unique<Mesh>(init.comm(), NDIM));
            make_disc(*meshes.back(), cx, 0.5 * L, radius, ds);
        }

        Pointer<INSHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<IMPMethod> ib_method_ops =
            new IMPMethod("IMPMethod", app_initializer->getComponentDatabase("IMPMethod"));
        Pointer<IBHierarchyIntegrator> time_integrator =
            new IBExplicitHierarchyIntegrator("IBHierarchyIntegrator",
                                              app_initializer->getComponentDatabase("IBHierarchyIntegrator"),
                                              ib_method_ops,
                                              navier_stokes_integrator);
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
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

        Pointer<IMPInitializer> ib_initializer =
            new IMPInitializer("IMPInitializer",
                               app_initializer->getComponentDatabase("IMPInitializer"),
                               patch_hierarchy,
                               gridding_algorithm);
        for (const auto& mesh : meshes) ib_initializer->registerMesh(mesh.get());
        ib_method_ops->registerPK1StressTensorFunction(PK1_stress_function);
        ib_method_ops->registerLInitStrategy(ib_initializer);

        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);
        ib_method_ops->freeLInitStrategy();
        ib_initializer.setNull();

        // Fill the index set ghost cells with the periodic images.
        ib_method_ops->beginDataRedistribution(patch_hierarchy, gridding_algorithm);
        ib_method_ops->endDataRedistribution(patch_hierarchy, gridding_algorithm);

        const double dt = 0.01;
        ib_method_ops->preprocessIntegrateData(0.0, dt, 1);
        ib_method_ops->computeLagrangianForce(0.0);

        // spreadForce accumulates into the incoming field, so zero it first.
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<SideVariable<NDIM, double>> f_var = new SideVariable<NDIM, double>("f_test");
        const int f_idx = var_db->registerVariableAndContext(f_var, var_db->getContext("TEST"), IntVector<NDIM>(0));
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(0);
        level->allocatePatchData(f_idx, 0.0);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<SideData<NDIM, double>> f = level->getPatch(p())->getPatchData(f_idx);
            f->fillAll(0.0);
        }
        ib_method_ops->spreadForce(f_idx, nullptr, std::vector<Pointer<RefineSchedule<NDIM>>>(), 0.0);

        const int num_patches = level->getNumberOfPatches();

        // Gather the lower faces of all patches into one periodic array per axis.
        std::vector<double> F[NDIM];
        for (unsigned int axis = 0; axis < NDIM; ++axis) F[axis].assign(N * N, 0.0);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<SideData<NDIM, double>> f = patch->getPatchData(f_idx);
            for (unsigned int axis = 0; axis < NDIM; ++axis)
            {
                for (Box<NDIM>::Iterator b(patch->getBox()); b; b++)
                {
                    const hier::Index<NDIM>& i = b();
                    F[axis][wrap(i(0), N) * N + wrap(i(1), N)] = (*f)(SideIndex<NDIM>(i, axis, SideIndex<NDIM>::Lower));
                }
            }
        }

        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            IBTK_MPI::sumReduction(F[axis].data(), static_cast<int>(F[axis].size()));
        }

        double f_max = 0.0, f_abs_sum = 0.0;
        double f_total[NDIM] = { 0.0, 0.0 };
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            for (const double v : F[axis])
            {
                f_max = std::max(f_max, std::abs(v));
                f_abs_sum += std::abs(v) * dx * dx;
                f_total[axis] += v * dx * dx;
            }
        }
        double max_diff = 0.0;
        int num_faces = 0;
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            for (int i = 0; i < N / 2; ++i)
            {
                for (int j = 0; j < N; ++j)
                {
                    max_diff = std::max(max_diff, std::abs(F[axis][i * N + j] - F[axis][(i + N / 2) * N + j]));
                    ++num_faces;
                }
            }
        }

        const double tol = 1.0e-12;
        plog << "patches on the level = " << num_patches << "\n";
        plog << "number of face pairs compared = " << num_faces << "\n";
        plog << "max |f| = " << f_max << "\n";
        plog << "integral of |f|: " << f_abs_sum << "\n";
        if (!(max_diff <= tol * f_max))
        {
            TBOX_ERROR("spread force differs between faces half a period apart: max relative difference "
                       << max_diff / f_max << "\n");
        }
        plog << "max face difference relative to max |f| is below " << tol << "\n";
        const double f_net = std::sqrt(f_total[0] * f_total[0] + f_total[1] * f_total[1]);
        if (!(f_net <= tol * f_abs_sum))
        {
            TBOX_ERROR("net spread force is not zero: " << f_net << " relative to " << f_abs_sum << "\n");
        }
        plog << "net force relative to the integral of |f| is below " << tol << "\n";

        ib_method_ops->postprocessIntegrateData(0.0, dt, 1);
    }
    return 0;
}
