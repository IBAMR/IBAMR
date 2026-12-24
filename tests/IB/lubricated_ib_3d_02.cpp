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

// Sphere-plate squeeze regression test for LubricatedIBMethod3d: a loaded sphere approaches a tethered flat
// plate across a gap smaller than the grid spacing. The test reports the squeeze resistance relative to the
// Reynolds lubrication resistance and the gap statistics of the last correction.

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IBLagrangianForceStrategy.h>
#include <ibamr/IBRedundantInitializer.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/LData.h>
#include <ibtk/LDataManager.h>
#include <ibtk/LMesh.h>
#include <ibtk/LNode.h>
#include <ibtk/muParserCartGridFunction.h>

#include <IBLubrication3d.h>
#include <tbox/Logger.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <SAMRAI_config.h>
#include <StandardTagAndInitialize.h>

#include <array>
#include <cmath>
#include <iomanip>
#include <vector>

#include <ibamr/app_namespaces.h>

namespace
{
using namespace IBLubrication3d;

// Structure 0 is a flat plate y = 0 spanning the periodic x-z cross section; structure 1 is a sphere of radius
// a with a lat-long grid whose polar axis is x, so that the equator faces the plate.
struct SqueezeSpec
{
    double L = 1.0;
    double a = 0.25;
    double h0 = 1.0 / 32.0;
    double load = 0.04;
    double k_tether = 1.0e3;
    Vec3d shift = { 0.0, 0.0, 0.0 };
    std::array<SurfaceGrid, 2> grids;
    std::array<std::vector<Vec3d>, 2> X_init;
    std::array<std::vector<double>, 2> dA;

    void setup(const int N)
    {
        const int nx = 2 * N;
        grids[0] = { nx, nx, true, true };
        X_init[0].resize(nx * nx);
        dA[0].assign(nx * nx, (L / nx) * (L / nx));
        for (int k = 0; k < nx * nx; ++k)
        {
            const int i = k % nx, j = k / nx;
            X_init[0][k] = { -0.5 * L + (j + 0.5) * (L / nx), 0.0, -0.5 * L + (i + 0.5) * (L / nx) };
        }
        const int ni = static_cast<int>(std::ceil(M_PI * a / (0.5 * L / N)));
        const int nj = 2 * ni;
        grids[1] = { ni, nj, false, true };
        X_init[1].resize(ni * nj);
        dA[1].resize(ni * nj);
        for (int k = 0; k < ni * nj; ++k)
        {
            const double th = (M_PI * (k % ni + 0.5)) / ni;
            const double phi = (2.0 * M_PI * (k / ni)) / nj;
            X_init[1][k] = { a * std::cos(th),
                             a + h0 - a * std::sin(th) * std::cos(phi),
                             a * std::sin(th) * std::sin(phi) };
            dA[1][k] = a * a * std::sin(th) * (M_PI / ni) * (2.0 * M_PI / nj);
        }
    }

    // Plate nodes are tethered in place. Sphere nodes follow the mean sphere displacement, so the sphere springs
    // resist deformation without a net force.
    Vec3d target(const int s, const int k) const
    {
        return (s == 0) ? X_init[s][k] : add3(X_init[s][k], shift);
    }

    double sphere_area() const
    {
        double area = 0.0;
        for (const double a_k : dA[1]) area += a_k;
        return area;
    }
};

void
generate_structures(const unsigned int& strct_num,
                    const int& ln,
                    int& num_vertices,
                    std::vector<IBTK::Point>& vertex_posn,
                    void* ctx)
{
    const auto* spec = static_cast<const SqueezeSpec*>(ctx);
    if (ln != 0)
    {
        num_vertices = 0;
        vertex_posn.clear();
        return;
    }
    const std::vector<Vec3d>& X = spec->X_init[strct_num];
    num_vertices = static_cast<int>(X.size());
    vertex_posn.resize(X.size());
    for (std::size_t k = 0; k < X.size(); ++k) vertex_posn[k] = IBTK::Point(X[k][0], X[k][1], X[k][2]);
}

// Tether and rigidity springs plus the uniform load -load e_y on the sphere.
class SqueezeForceGen : public IBLagrangianForceStrategy
{
public:
    explicit SqueezeForceGen(SqueezeSpec& spec) : d_spec(spec)
    {
    }

    void computeLagrangianForce(Pointer<LData> F_data,
                                Pointer<LData> X_data,
                                Pointer<LData> /*U_data*/,
                                const Pointer<PatchHierarchy<NDIM>> /*hierarchy*/,
                                const int level_number,
                                const double /*data_time*/,
                                LDataManager* const l_data_manager) override
    {
        if (!l_data_manager->levelContainsLagrangianData(level_number)) return;
        const std::pair<int, int> range_0 = l_data_manager->getLagrangianStructureIndexRange(0, level_number);
        const std::pair<int, int> range_1 = l_data_manager->getLagrangianStructureIndexRange(1, level_number);
        const Vec3d dom_len = { d_spec.L, d_spec.L, d_spec.L };
        const double area = d_spec.sphere_area();
        double* const F_arr = F_data->getLocalFormVecArray()->data();
        const double* const X_arr = X_data->getLocalFormVecArray()->data();
        const std::vector<LNode*>& local_nodes = l_data_manager->getLMesh(level_number)->getLocalNodes();
        d_spec.shift = { 0.0, 0.0, 0.0 };
        for (const LNode* node : local_nodes)
        {
            const int lag_idx = node->getLagrangianIndex();
            if (lag_idx < range_1.first) continue;
            const int k = lag_idx - range_1.first;
            const int loc = node->getLocalPETScIndex();
            for (int c = 0; c < 3; ++c)
            {
                d_spec.shift[c] += (X_arr[3 * loc + c] - d_spec.X_init[1][k][c]) * d_spec.dA[1][k] / area;
            }
        }
        IBTK_MPI::sumReduction(d_spec.shift.data(), 3);
        for (const LNode* node : local_nodes)
        {
            const int lag_idx = node->getLagrangianIndex();
            const int loc_idx = node->getLocalPETScIndex();
            const int s = (lag_idx < range_0.second) ? 0 : 1;
            const int k = lag_idx - (s == 0 ? range_0.first : range_1.first);
            const Vec3d X = { X_arr[3 * loc_idx], X_arr[3 * loc_idx + 1], X_arr[3 * loc_idx + 2] };
            const Vec3d d = periodic_displacement(d_spec.target(s, k), X, dom_len, { 1, 1, 1 });
            for (int c = 0; c < 3; ++c) F_arr[3 * loc_idx + c] += -d_spec.k_tether * d_spec.dA[s][k] * d[c];
            if (s == 1) F_arr[3 * loc_idx + 1] -= d_spec.load * d_spec.dA[1][k] / area;
        }
        F_data->restoreArrays();
        X_data->restoreArrays();
    }

private:
    SqueezeSpec& d_spec;
};
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
#ifndef IBTK_HAVE_SILO
    SAMRAI::tbox::Logger::getInstance()->setWarning(false);
#endif

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "lubricated_ib_3d_02.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        SqueezeSpec spec;
        const int N = input_db->getInteger("N");
        spec.L = input_db->getDouble("L");
        spec.a = input_db->getDouble("SPHERE_RADIUS");
        spec.h0 = input_db->getDouble("GAP_HEIGHT");
        spec.load = input_db->getDouble("SPHERE_FORCE");
        spec.k_tether = input_db->getDouble("TETHER_STIFFNESS");
        spec.setup(N);

        Pointer<INSHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<LubricatedIBMethod3d> ib_method_ops =
            new LubricatedIBMethod3d("IBMethod", app_initializer->getComponentDatabase("IBMethod"));
        LubricationPair pair;
        pair.lower_structure_name = "plate";
        pair.upper_structure_name = "sphere";
        pair.lower_grid = spec.grids[0];
        pair.upper_grid = spec.grids[1];
        pair.lower_normal_sign = 1;
        ib_method_ops->registerLubricationPair(pair);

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

        Pointer<IBRedundantInitializer> ib_initializer = new IBRedundantInitializer(
            "IBRedundantInitializer", app_initializer->getComponentDatabase("IBRedundantInitializer"));
        ib_initializer->setStructureNamesOnLevel(0, { "plate", "sphere" });
        ib_initializer->registerInitStructureFunction(generate_structures, &spec);
        ib_method_ops->registerLInitStrategy(ib_initializer);
        Pointer<SqueezeForceGen> force_gen = new SqueezeForceGen(spec);
        ib_method_ops->registerIBLagrangianForceFunction(force_gen);

        Pointer<CartGridFunction> u_init = new muParserCartGridFunction(
            "u_init", app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry);
        navier_stokes_integrator->registerVelocityInitialConditions(u_init);

        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);
        ib_method_ops->freeLInitStrategy();
        ib_initializer.setNull();

        double loop_time = time_integrator->getIntegratorTime();
        const double loop_time_end = time_integrator->getEndTime();
        while (!IBTK::rel_equal_eps(loop_time, loop_time_end) && time_integrator->stepsRemaining())
        {
            const double dt = time_integrator->getMaximumTimeStepSize();
            time_integrator->advanceHierarchy(dt);
            loop_time += dt;
        }

        // Resistance load / U, with the mean closing speed U = (h0 - h) / t of the gap between the lowest sphere
        // point and the mean plate height.
        LDataManager* const l_dm = ib_method_ops->getLDataManager();
        Pointer<LData> X_data = l_dm->getLData(LDataManager::POSN_DATA_NAME, 0);
        const std::pair<int, int> range_0 = l_dm->getLagrangianStructureIndexRange(0, 0);
        const std::pair<int, int> range_1 = l_dm->getLagrangianStructureIndexRange(1, 0);
        const double* const X_arr = X_data->getLocalFormVecArray()->data();
        double sums[2] = { 0.0, 0.0 };
        for (const LNode* node : l_dm->getLMesh(0)->getLocalNodes())
        {
            const int lag_idx = node->getLagrangianIndex();
            const double y = X_arr[3 * node->getLocalPETScIndex() + 1];
            if (lag_idx < range_0.second)
                sums[0] += y / spec.X_init[0].size();
            else
                sums[1] += y * spec.dA[1][lag_idx - range_1.first] / spec.sphere_area();
        }
        X_data->restoreArrays();
        IBTK_MPI::sumReduction(sums, 2);
        const double h = sums[1] - spec.a - sums[0];
        const double U = (spec.h0 - h) / loop_time;
        const double R_rey = reynolds_sphere_plane_force(
            navier_stokes_integrator->getStokesSpecifications()->getMu(), spec.a, 1.0, 0.5 * (spec.h0 + h));
        const LubricationStats& stats = ib_method_ops->getLastLubricationStats();
        plog << std::scientific << std::setprecision(6) << "a_over_h=" << spec.a / h << " closing_speed=" << U
             << " R_over_R_reynolds=" << spec.load / U / R_rey << "\n"
             << "min_height=" << stats.min_height << " max_height=" << stats.max_height
             << " active_lower=" << stats.num_active_lower_nodes << " active_upper=" << stats.num_active_upper_nodes
             << "\n";
    }

    return 0;
}
