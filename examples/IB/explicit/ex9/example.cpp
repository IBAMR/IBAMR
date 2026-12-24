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

// Three-dimensional Lubricated Immersed Boundary (LIB) example: parallel plates, eccentric cylinders
// extruded along z, and a sphere squeezing a thin film against a flat plate. The first two reduce to the
// benchmarks of Fai & Rycroft (2018, J. Comput. Phys. 356:319-339, Sections 4.1 and 4.2).

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IBLagrangianForceStrategy.h>
#include <ibamr/IBRedundantInitializer.h>
#include <ibamr/INSCollocatedHierarchyIntegrator.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/LData.h>
#include <ibtk/LDataManager.h>
#include <ibtk/LMesh.h>
#include <ibtk/LNode.h>
#include <ibtk/muParserCartGridFunction.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CellData.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <SAMRAI_config.h>
#include <SideData.h>
#include <StandardTagAndInitialize.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <string>
#include <vector>

#include "IBLubrication3d.h"

#include <ibamr/app_namespaces.h>

namespace
{
using IBLubrication3d::Vec3d;

// Geometry of the two tethered surfaces of each benchmark. Structure 0 is the lower surface of the pair and
// structure 1 the upper surface; node (i, j) of a surface has index i + ni * j.
struct BenchmarkSpec
{
    std::string mode = "PARALLEL_PLATES_3D";
    int N = 16;
    double L = 2.0;
    double Lz = 0.5;
    double z_nodes_per_cell = 2.0;
    double mu = 0.02;
    // Parallel plates.
    double shear_rate = 0.15;
    double shear_angle = 0.0;
    double h_gap = 1.0 / 24.0;
    // Eccentric cylinders.
    double omega = 8.33e-4;
    double r1 = 0.75;
    double r2 = 0.75 * (1.0 + 1.0 / 24.0);
    double x0 = 3.0 / 128.0;
    // Sphere and plate.
    double radius = 0.25;
    double sphere_force = 0.04;
    double plate_y = 0.0;
    std::array<IBLubrication3d::SurfaceGrid, 2> grids;
    std::array<std::vector<Vec3d>, 2> X_init;
    std::array<std::vector<double>, 2> dA;
    double k_tether = 50.0;
    mutable Vec3d sphere_shift = { 0.0, 0.0, 0.0 };

    // Tether target of node k of structure s at time t.
    Vec3d target(const int s, const int k, const double t) const
    {
        const Vec3d& X = X_init[s][k];
        if (mode == "PARALLEL_PLATES_3D")
        {
            const double u = (s == 0 ? -0.5 : 0.5) * shear_rate * h_gap * t;
            return { X[0] + u * std::cos(shear_angle), X[1], X[2] + u * std::sin(shear_angle) };
        }
        if (mode == "ECCENTRIC_CYLINDERS_3D")
        {
            if (s == 0) return X;
            const double c = std::cos(omega * t), sn = std::sin(omega * t);
            const double dx = X[0] - x0, dy = X[1];
            return { x0 + c * dx - sn * dy, sn * dx + c * dy, X[2] };
        }
        // The sphere follows its centroid shift, which MovingTetherForceGen sets.
        if (s == 0) return X;
        return IBLubrication3d::add3(X, sphere_shift);
    }
};

// Flat sheet y = y0 spanning the periodic x-z cross section with nx x nz nodes; i runs along z and j along x so
// that X_i x X_j = +y.
void
make_sheet(const double y0,
           const double Lx,
           const double Lz,
           const int nx,
           const int nz,
           BenchmarkSpec& spec,
           const int s)
{
    spec.grids[s] = { nz, nx, true, true };
    spec.X_init[s].resize(nx * nz);
    spec.dA[s].assign(nx * nz, (Lx / nx) * (Lz / nz));
    for (int j = 0; j < nx; ++j)
    {
        for (int i = 0; i < nz; ++i)
        {
            spec.X_init[s][i + nz * j] = { -0.5 * Lx + (static_cast<double>(j) + 0.5) * (Lx / nx),
                                           y0,
                                           -0.5 * Lz + (static_cast<double>(i) + 0.5) * (Lz / nz) };
        }
    }
}

void
setup_geometry(BenchmarkSpec& spec)
{
    const int Nr = 2 * spec.N;
    const double dx = spec.L / spec.N;
    const int nz = std::max(2, static_cast<int>(std::lround(spec.z_nodes_per_cell * spec.Lz / dx)));
    const double scale = static_cast<double>(Nr) / 16.0;
    if (spec.mode == "PARALLEL_PLATES_3D")
    {
        make_sheet(0.0, spec.L, spec.Lz, Nr, nz, spec, 0);
        make_sheet(spec.h_gap, spec.L, spec.Lz, Nr, nz, spec, 1);
        // The two-dimensional benchmark uses the node weight 2 pi / Nr instead of the spacing L / Nr.
        spec.k_tether = 12.5 * scale * scale * (2.0 * M_PI / spec.L);
    }
    else if (spec.mode == "ECCENTRIC_CYLINDERS_3D")
    {
        // Structure 0 is the outer cylinder; X_theta x X_z points outward, so the pair uses lower_normal_sign = -1.
        const int n_circ = 2 * Nr;
        for (int s = 0; s < 2; ++s)
        {
            const double r = (s == 0) ? spec.r2 : spec.r1;
            const double cx = (s == 0) ? 0.0 : spec.x0;
            spec.grids[s] = { n_circ, nz, true, true };
            spec.X_init[s].resize(n_circ * nz);
            spec.dA[s].assign(n_circ * nz, (2.0 * M_PI * r / n_circ) * (spec.Lz / nz));
            for (int j = 0; j < nz; ++j)
            {
                for (int i = 0; i < n_circ; ++i)
                {
                    const double th = (2.0 * M_PI * static_cast<double>(i)) / static_cast<double>(n_circ);
                    const double z = -0.5 * spec.Lz + (static_cast<double>(j) + 0.5) * (spec.Lz / nz);
                    spec.X_init[s][i + n_circ * j] = { cx + r * std::cos(th), r * std::sin(th), z };
                }
            }
        }
        spec.k_tether = 50.0 * scale * scale;
    }
    else if (spec.mode == "SPHERE_PLATE_SQUEEZE")
    {
        make_sheet(spec.plate_y, spec.L, spec.L, Nr, Nr, spec, 0);
        // Lat-long sphere with polar axis along x so that the equator faces the plate; node spacing about dx / 2.
        const double a = spec.radius;
        const int ni = std::max(8, static_cast<int>(std::ceil(M_PI * a / (0.5 * dx))));
        const int nj = 2 * ni;
        const Vec3d c = { 0.0, spec.plate_y + a + spec.h_gap, 0.0 };
        spec.grids[1] = { ni, nj, false, true };
        spec.X_init[1].resize(ni * nj);
        spec.dA[1].resize(ni * nj);
        for (int j = 0; j < nj; ++j)
        {
            const double phi = (2.0 * M_PI * static_cast<double>(j)) / static_cast<double>(nj);
            for (int i = 0; i < ni; ++i)
            {
                const double th = (M_PI * (static_cast<double>(i) + 0.5)) / static_cast<double>(ni);
                spec.X_init[1][i + ni * j] = { c[0] + a * std::cos(th),
                                               c[1] - a * std::sin(th) * std::cos(phi),
                                               c[2] + a * std::sin(th) * std::sin(phi) };
                spec.dA[1][i + ni * j] = a * a * std::sin(th) * (M_PI / ni) * (2.0 * M_PI / nj);
            }
        }
    }
    else
    {
        TBOX_ERROR("Unsupported BENCHMARK=\"" << spec.mode
                                              << "\". Use PARALLEL_PLATES_3D, ECCENTRIC_CYLINDERS_3D, or "
                                                 "SPHERE_PLATE_SQUEEZE.\n");
    }
}

void
generate_structure(const unsigned int& strct_num,
                   const int& ln,
                   int& num_vertices,
                   std::vector<IBTK::Point>& vertex_posn,
                   void* ctx)
{
    const auto* spec = static_cast<const BenchmarkSpec*>(ctx);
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

// Stiff springs F = -k dA (X - Z(t)) to target points Z(t). The sphere targets follow the sphere centroid, so its
// springs exert no net force and only resist deformation; the sphere also carries the uniform load -SPHERE_FORCE e_y.
class MovingTetherForceGen : public IBLagrangianForceStrategy
{
public:
    explicit MovingTetherForceGen(const BenchmarkSpec& spec) : d_spec(spec)
    {
    }

    void computeLagrangianForce(Pointer<LData> F_data,
                                Pointer<LData> X_data,
                                Pointer<LData> /*U_data*/,
                                const Pointer<PatchHierarchy<NDIM>> hierarchy,
                                const int level_number,
                                const double data_time,
                                LDataManager* const l_data_manager) override
    {
        if (!l_data_manager->levelContainsLagrangianData(level_number)) return;
        const Pointer<CartesianGridGeometry<NDIM>> grid_geom = hierarchy->getGridGeometry();
        const double* const x_lo = grid_geom->getXLower();
        const double* const x_up = grid_geom->getXUpper();
        const IntVector<NDIM>& periodic = grid_geom->getPeriodicShift();
        const Vec3d dom_len = { x_up[0] - x_lo[0], x_up[1] - x_lo[1], x_up[2] - x_lo[2] };
        const std::array<int, 3> is_per = { periodic(0) > 0 ? 1 : 0, periodic(1) > 0 ? 1 : 0, periodic(2) > 0 ? 1 : 0 };
        std::array<std::pair<int, int>, 2> ranges;
        for (int s = 0; s < 2; ++s) ranges[s] = l_data_manager->getLagrangianStructureIndexRange(s, level_number);

        double* const F_arr = F_data->getLocalFormVecArray()->data();
        const double* const X_arr = X_data->getLocalFormVecArray()->data();
        const std::vector<LNode*>& local_nodes = l_data_manager->getLMesh(level_number)->getLocalNodes();
        const bool sphere = d_spec.mode == "SPHERE_PLATE_SQUEEZE";
        double total_area = 0.0;
        for (const double a : d_spec.dA[1]) total_area += a;
        if (sphere)
        {
            // Area-weighted displacement of the sphere from its initial position.
            Vec3d shift = { 0.0, 0.0, 0.0 };
            for (const LNode* node : local_nodes)
            {
                const int lag_idx = node->getLagrangianIndex();
                if (lag_idx < ranges[1].first || lag_idx >= ranges[1].second) continue;
                const int k = lag_idx - ranges[1].first;
                const int loc_idx = node->getLocalPETScIndex();
                for (int c = 0; c < 3; ++c)
                {
                    shift[c] += (X_arr[3 * loc_idx + c] - d_spec.X_init[1][k][c]) * d_spec.dA[1][k] / total_area;
                }
            }
            IBTK_MPI::sumReduction(shift.data(), 3);
            d_spec.sphere_shift = shift;
        }
        for (const LNode* node : local_nodes)
        {
            const int lag_idx = node->getLagrangianIndex();
            const int loc_idx = node->getLocalPETScIndex();
            const int s = (lag_idx >= ranges[0].first && lag_idx < ranges[0].second) ? 0 : 1;
            const int k = lag_idx - ranges[s].first;
            const Vec3d X = { X_arr[3 * loc_idx], X_arr[3 * loc_idx + 1], X_arr[3 * loc_idx + 2] };
            const Vec3d d = IBLubrication3d::periodic_displacement(d_spec.target(s, k, data_time), X, dom_len, is_per);
            for (int c = 0; c < 3; ++c) F_arr[3 * loc_idx + c] += -d_spec.k_tether * d_spec.dA[s][k] * d[c];
            if (sphere && s == 1) F_arr[3 * loc_idx + 1] -= d_spec.sphere_force * d_spec.dA[1][k] / total_area;
        }
        F_data->restoreArrays();
        X_data->restoreArrays();
    }

private:
    const BenchmarkSpec& d_spec;
};

// Gather node positions and velocities of both structures on every rank.
void
gather_nodes(LDataManager* const l_dm,
             const BenchmarkSpec& spec,
             std::array<std::vector<Vec3d>, 2>& X,
             std::array<std::vector<Vec3d>, 2>& U)
{
    Pointer<LData> X_data = l_dm->getLData(LDataManager::POSN_DATA_NAME, 0);
    Pointer<LData> U_data = l_dm->getLData(LDataManager::VEL_DATA_NAME, 0);
    const unsigned int n_glob = l_dm->getNumberOfNodes(0);
    std::vector<double> glob(6 * n_glob, 0.0);
    const double* const X_arr = X_data->getLocalFormVecArray()->data();
    const double* const U_arr = U_data->getLocalFormVecArray()->data();
    for (const LNode* node : l_dm->getLMesh(0)->getLocalNodes())
    {
        const std::size_t base = 6 * static_cast<std::size_t>(node->getLagrangianIndex());
        const int loc = node->getLocalPETScIndex();
        for (int c = 0; c < 3; ++c)
        {
            glob[base + c] = X_arr[3 * loc + c];
            glob[base + 3 + c] = U_arr[3 * loc + c];
        }
    }
    X_data->restoreArrays();
    U_data->restoreArrays();
    IBTK_MPI::sumReduction(glob.data(), static_cast<int>(glob.size()));
    for (int s = 0; s < 2; ++s)
    {
        const std::pair<int, int> range = l_dm->getLagrangianStructureIndexRange(s, 0);
        const int n = static_cast<int>(spec.X_init[s].size());
        X[s].resize(n);
        U[s].resize(n);
        for (int k = 0; k < n; ++k)
        {
            const std::size_t base = 6 * static_cast<std::size_t>(range.first + k);
            X[s][k] = { glob[base], glob[base + 1], glob[base + 2] };
            U[s][k] = { glob[base + 3], glob[base + 4], glob[base + 5] };
        }
    }
}
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "IB3d.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        const bool dump_viz_data = app_initializer->dumpVizData();
        const int viz_dump_interval = app_initializer->getVizDumpInterval();
        const bool uses_visit = dump_viz_data && app_initializer->getVisItDataWriter();

        BenchmarkSpec spec;
        spec.mode = input_db->getStringWithDefault("BENCHMARK", "PARALLEL_PLATES_3D");
        spec.N = input_db->getInteger("N");
        spec.L = input_db->getDouble("L");
        spec.Lz = input_db->getDoubleWithDefault("LZ", spec.L);
        spec.z_nodes_per_cell = input_db->getDoubleWithDefault("Z_NODES_PER_CELL", 2.0);
        spec.mu = input_db->getDouble("MU");
        spec.h_gap = input_db->getDoubleWithDefault("GAP_HEIGHT", 1.0 / 24.0);
        spec.shear_rate = input_db->getDoubleWithDefault("SHEAR_RATE", 0.15);
        spec.shear_angle = input_db->getDoubleWithDefault("SHEAR_ANGLE", 0.0);
        spec.omega = input_db->getDoubleWithDefault("ANGULAR_VELOCITY", 8.33e-4);
        spec.r1 = input_db->getDoubleWithDefault("INNER_RADIUS", 0.75);
        spec.r2 = input_db->getDoubleWithDefault("OUTER_RADIUS", 0.75 * (1.0 + 1.0 / 24.0));
        spec.x0 = input_db->getDoubleWithDefault("ECCENTRICITY_SHIFT", 3.0 / 128.0);
        spec.radius = input_db->getDoubleWithDefault("SPHERE_RADIUS", 0.25);
        spec.sphere_force = input_db->getDoubleWithDefault("SPHERE_FORCE", 0.04);
        spec.plate_y = input_db->getDoubleWithDefault("PLATE_Y", 0.0);
        setup_geometry(spec);
        spec.k_tether = input_db->getDoubleWithDefault("TETHER_STIFFNESS", spec.k_tether);

        const std::string solver_type =
            app_initializer->getComponentDatabase("Main")->getStringWithDefault("solver_type", "STAGGERED");
        Pointer<INSHierarchyIntegrator> navier_stokes_integrator;
        if (solver_type == "STAGGERED")
        {
            navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
                "INSStaggeredHierarchyIntegrator",
                app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        }
        else if (solver_type == "COLLOCATED")
        {
            navier_stokes_integrator = new INSCollocatedHierarchyIntegrator(
                "INSCollocatedHierarchyIntegrator",
                app_initializer->getComponentDatabase("INSCollocatedHierarchyIntegrator"));
        }
        else
        {
            TBOX_ERROR("Unsupported solver type: " << solver_type << "\n");
        }

        Pointer<LubricatedIBMethod3d> ib_method_ops =
            new LubricatedIBMethod3d("IBMethod", app_initializer->getComponentDatabase("IBMethod"));
        if (!app_initializer->isFromRestart())
        {
            IBLubrication3d::LubricationPair pair;
            pair.lower_structure_name = "lower_surface";
            pair.upper_structure_name = "upper_surface";
            pair.lower_grid = spec.grids[0];
            pair.upper_grid = spec.grids[1];
            pair.lower_normal_sign = (spec.mode == "ECCENTRIC_CYLINDERS_3D") ? -1 : 1;
            ib_method_ops->registerLubricationPair(pair);
        }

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
        ib_initializer->setStructureNamesOnLevel(0, { "lower_surface", "upper_surface" });
        ib_initializer->registerInitStructureFunction(generate_structure, &spec);
        ib_method_ops->registerLInitStrategy(ib_initializer);

        Pointer<MovingTetherForceGen> force_gen = new MovingTetherForceGen(spec);
        ib_method_ops->registerIBLagrangianForceFunction(force_gen);

        Pointer<CartGridFunction> u_init = new muParserCartGridFunction(
            "u_init", app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry);
        navier_stokes_integrator->registerVelocityInitialConditions(u_init);

        Pointer<VisItDataWriter<NDIM>> visit_data_writer = app_initializer->getVisItDataWriter();
        Pointer<LSiloDataWriter> silo_data_writer = app_initializer->getLSiloDataWriter();
        if (uses_visit)
        {
            ib_initializer->registerLSiloDataWriter(silo_data_writer);
            time_integrator->registerVisItDataWriter(visit_data_writer);
            ib_method_ops->registerLSiloDataWriter(silo_data_writer);
        }

        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);
        ib_method_ops->freeLInitStrategy();
        ib_initializer.setNull();

        int iteration_num = time_integrator->getIntegratorStep();
        double loop_time = time_integrator->getIntegratorTime();
        // Squeeze resistance F / U of the sphere under the applied load F against the Reynolds and Cox-Brenner
        // near-contact resistances at the gap h between the lowest sphere point and the mean plate height. U is the
        // closing speed -dh/dt since the previous report.
        double prev_t = loop_time, prev_h = spec.h_gap;
        const auto print_squeeze_force = [&]()
        {
            LDataManager* const l_dm = ib_method_ops->getLDataManager();
            std::array<std::vector<Vec3d>, 2> X, U;
            gather_nodes(l_dm, spec, X, U);
            const double area = 4.0 * M_PI * spec.radius * spec.radius;
            double center_y = 0.0, plate_y = 0.0, sphere_u = 0.0;
            for (std::size_t k = 0; k < X[1].size(); ++k)
            {
                center_y += X[1][k][1] * spec.dA[1][k] / area;
                sphere_u += U[1][k][1] * spec.dA[1][k] / area;
            }
            for (const Vec3d& x : X[0]) plate_y += x[1] / X[0].size();
            const double h = center_y - spec.radius - plate_y;
            const double U_gap = (prev_h - h) / (loop_time - prev_t);
            const double R = spec.sphere_force / U_gap;
            prev_t = loop_time;
            prev_h = h;
            const double R_rey = IBLubrication3d::reynolds_sphere_plane_force(spec.mu, spec.radius, 1.0, h);
            const double R_cb = IBLubrication3d::cox_brenner_sphere_plane_force(spec.mu, spec.radius, 1.0, h);
            pout << std::scientific << std::setprecision(6) << "BENCHMARK=SPHERE_PLATE_SQUEEZE enabled="
                 << (ib_method_ops->getLubricationParameters().enabled ? 1 : 0) << " N=" << spec.N << " t=" << loop_time
                 << " a_over_h=" << spec.radius / h << " sphere_U_y=" << sphere_u << " U_gap=" << U_gap << " R=" << R
                 << " R_reynolds=" << R_rey << " R_cox_brenner=" << R_cb << " R_over_R_reynolds=" << R / R_rey
                 << " R_over_R_cox_brenner=" << R / R_cb << "\n";
        };
        const int diagnostic_interval = input_db->getIntegerWithDefault("DIAGNOSTIC_INTERVAL", 0);

        if (uses_visit && viz_dump_interval > 0)
        {
            visit_data_writer->writePlotData(patch_hierarchy, iteration_num, loop_time);
            silo_data_writer->writePlotData(iteration_num, loop_time);
        }
        const double loop_time_end = time_integrator->getEndTime();
        while (!IBTK::rel_equal_eps(loop_time, loop_time_end) && time_integrator->stepsRemaining())
        {
            const double dt = time_integrator->getMaximumTimeStepSize();
            time_integrator->advanceHierarchy(dt);
            loop_time += dt;
            iteration_num = time_integrator->getIntegratorStep();
            if (uses_visit && viz_dump_interval > 0 && iteration_num % viz_dump_interval == 0)
            {
                visit_data_writer->writePlotData(patch_hierarchy, iteration_num, loop_time);
                silo_data_writer->writePlotData(iteration_num, loop_time);
            }
            if (spec.mode == "SPHERE_PLATE_SQUEEZE" && diagnostic_interval > 0 &&
                iteration_num % diagnostic_interval == 0 && !IBTK::rel_equal_eps(loop_time, loop_time_end))
            {
                print_squeeze_force();
            }
        }

        // End-of-run diagnostics from the node positions, velocities, and tether forces.
        LDataManager* const l_dm = ib_method_ops->getLDataManager();
        std::array<std::vector<Vec3d>, 2> X, U;
        gather_nodes(l_dm, spec, X, U);
        const double* const x_lo = grid_geometry->getXLower();
        const double* const x_up = grid_geometry->getXUpper();
        const Vec3d dom_len = { x_up[0] - x_lo[0], x_up[1] - x_lo[1], x_up[2] - x_lo[2] };
        const IntVector<NDIM>& periodic = grid_geometry->getPeriodicShift();
        const std::array<int, 3> is_per = { periodic(0) > 0 ? 1 : 0, periodic(1) > 0 ? 1 : 0, periodic(2) > 0 ? 1 : 0 };
        // Total tether force exerted by structure s on the fluid.
        const auto structure_force = [&](const int s)
        {
            Vec3d F = { 0.0, 0.0, 0.0 };
            for (std::size_t k = 0; k < X[s].size(); ++k)
            {
                const Vec3d d = IBLubrication3d::periodic_displacement(
                    spec.target(s, static_cast<int>(k), loop_time), X[s][k], dom_len, is_per);
                F = IBLubrication3d::add3(F, IBLubrication3d::scale3(-spec.k_tether * spec.dA[s][k], d));
            }
            return F;
        };
        const int enabled = ib_method_ops->getLubricationParameters().enabled ? 1 : 0;
        pout << std::scientific << std::setprecision(6);

        if (spec.mode == "PARALLEL_PLATES_3D")
        {
            const Vec3d e_s = { std::cos(spec.shear_angle), 0.0, std::sin(spec.shear_angle) };
            const double u0_exact = -0.5 * spec.shear_rate * spec.h_gap;
            const double u1_exact = +0.5 * spec.shear_rate * spec.h_gap;
            double x_err = 0.0, u_err = 0.0, mean_u[2] = { 0.0, 0.0 }, mean_y[2] = { 0.0, 0.0 };
            for (int s = 0; s < 2; ++s)
            {
                const double u_ex = (s == 0) ? u0_exact : u1_exact;
                for (std::size_t k = 0; k < X[s].size(); ++k)
                {
                    const Vec3d d = IBLubrication3d::periodic_displacement(
                        spec.target(s, static_cast<int>(k), loop_time), X[s][k], dom_len, is_per);
                    x_err = std::max(x_err, IBLubrication3d::norm3(d));
                    u_err = std::max(
                        u_err,
                        IBLubrication3d::norm3(IBLubrication3d::sub3(U[s][k], IBLubrication3d::scale3(u_ex, e_s))));
                    mean_u[s] += IBLubrication3d::dot3(U[s][k], e_s) / X[s].size();
                    mean_y[s] += X[s][k][1] / X[s].size();
                }
            }
            const double mean_h = mean_y[1] - mean_y[0];
            const double gamma_rel_err = std::abs((mean_u[1] - mean_u[0]) / mean_h - spec.shear_rate) / spec.shear_rate;

            // Eulerian error against the exact piecewise-linear Couette profile along e_s, per unit length in z.
            VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
            const int u_cur_idx = var_db->mapVariableAndContextToIndex(navier_stokes_integrator->getVelocityVariable(),
                                                                       navier_stokes_integrator->getCurrentContext());
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(0);
            double u_linf = 0.0, u_l1 = 0.0, v_linf = 0.0;
            const auto exact_u = [&](const double y_raw)
            {
                double y = std::fmod(y_raw, dom_len[1]);
                if (y < 0.0) y += dom_len[1];
                if (y <= spec.h_gap) return u0_exact + (u1_exact - u0_exact) * (y / spec.h_gap);
                return u1_exact + (u0_exact - u1_exact) * ((y - spec.h_gap) / (dom_len[1] - spec.h_gap));
            };
            for (PatchLevel<NDIM>::Iterator p_it(level); p_it; p_it++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p_it());
                const Box<NDIM>& pbox = patch->getBox();
                const Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
                const double* const xl = pgeom->getXLower();
                const double* const dx = pgeom->getDx();
                const double cell_vol = dx[0] * dx[1] * dx[2];
                Pointer<SideData<NDIM, double>> u_sc = patch->getPatchData(u_cur_idx);
                Pointer<CellData<NDIM, double>> u_cc = patch->getPatchData(u_cur_idx);
                for (Box<NDIM>::Iterator b(pbox); b; b++)
                {
                    const SAMRAI::hier::Index<NDIM>& idx = b();
                    const double yc = xl[1] + dx[1] * (static_cast<double>(idx(1) - pbox.lower()(1)) + 0.5);
                    Vec3d u;
                    for (int c = 0; c < 3; ++c)
                    {
                        u[c] = u_sc ? 0.5 * ((*u_sc)(SideIndex<NDIM>(idx, c, SideIndex<NDIM>::Lower)) +
                                             (*u_sc)(SideIndex<NDIM>(idx, c, SideIndex<NDIM>::Upper))) :
                                      (*u_cc)(idx, c);
                    }
                    const Vec3d u_in_plane = { u[0], 0.0, u[2] };
                    const double ue = IBLubrication3d::norm3(
                        IBLubrication3d::sub3(u_in_plane, IBLubrication3d::scale3(exact_u(yc), e_s)));
                    u_linf = std::max(u_linf, ue);
                    v_linf = std::max(v_linf, std::abs(u[1]));
                    u_l1 += ue * cell_vol / dom_len[2];
                }
            }
            u_linf = IBTK_MPI::maxReduction(u_linf);
            v_linf = IBTK_MPI::maxReduction(v_linf);
            u_l1 = IBTK_MPI::sumReduction(u_l1);
            pout << "BENCHMARK=PARALLEL_PLATES_3D enabled=" << enabled << " N=" << spec.N
                 << " shear_angle=" << spec.shear_angle << " u_Linf_err=" << u_linf << " u_L1_err=" << u_l1
                 << " v_Linf_err=" << v_linf << " X_Linf_err=" << x_err << " U_Linf_err=" << u_err
                 << " gamma_dot_rel_err=" << gamma_rel_err << " mean_h=" << mean_h << "\n";
        }
        else if (spec.mode == "ECCENTRIC_CYLINDERS_3D")
        {
            // Lift per unit length on the inner cylinder, as in the two-dimensional benchmark.
            const double F_lift_y = -structure_force(1)[1] / dom_len[2];
            const double eps = (spec.r2 - spec.r1) / spec.r1;
            const double lambda = spec.x0 / (spec.r1 * eps);
            const double F_lift_exact =
                IBLubrication3d::sommerfeld_eccentric_cylinder_lift(spec.mu, spec.r1 * spec.omega, eps, lambda);
            pout << "BENCHMARK=ECCENTRIC_CYLINDERS_3D enabled=" << enabled << " N=" << spec.N
                 << " F_lift_y_per_length=" << F_lift_y << " F_lift_exact=" << F_lift_exact
                 << " F_lift_rel_err=" << std::abs(F_lift_y - F_lift_exact) / std::abs(F_lift_exact) << "\n";
        }
        else
        {
            print_squeeze_force();
        }
    }

    return 0;
}
