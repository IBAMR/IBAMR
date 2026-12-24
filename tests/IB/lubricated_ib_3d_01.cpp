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

// Parallel-plate regression test for LubricatedIBMethod3d: two periodic sheets at gap h are pulled in
// opposite directions along a direction in the x-z plane by moving tether points (the three-dimensional
// form of Fai & Rycroft 2018, Sec. 4.1).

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
#include <tbox/RestartManager.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <SAMRAI_config.h>
#include <SideData.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <string>
#include <vector>

#include "../tests.h"

#include <ibamr/app_namespaces.h>

namespace
{
using namespace IBLubrication3d;

struct PlateSpec
{
    double L = 2.0;
    double Lz = 0.5;
    double shear_rate = 0.15;
    double shear_angle = 0.0;
    double h_gap = 1.0 / 24.0;
    int nx = 32;
    int nz = 8;
    double k_tether = 50.0;

    double dA() const
    {
        return (L / nx) * (Lz / nz);
    }

    // Initial position of node k of sheet s; i runs along z and j along x so that X_i x X_j = +y.
    Vec3d initial(const int s, const int k) const
    {
        const int i = k % nz, j = k / nz;
        return { -0.5 * L + (static_cast<double>(j) + 0.5) * (L / nx),
                 (s == 0) ? 0.0 : h_gap,
                 -0.5 * Lz + (static_cast<double>(i) + 0.5) * (Lz / nz) };
    }

    Vec3d direction() const
    {
        return { std::cos(shear_angle), 0.0, std::sin(shear_angle) };
    }

    double sheet_speed(const int s) const
    {
        return (s == 0 ? -0.5 : 0.5) * shear_rate * h_gap;
    }

    Vec3d target(const int s, const int k, const double t) const
    {
        return add3(initial(s, k), scale3(sheet_speed(s) * t, direction()));
    }
};

void
generate_sheets(const unsigned int& strct_num,
                const int& ln,
                int& num_vertices,
                std::vector<IBTK::Point>& vertex_posn,
                void* ctx)
{
    const auto* spec = static_cast<const PlateSpec*>(ctx);
    if (ln != 0)
    {
        num_vertices = 0;
        vertex_posn.clear();
        return;
    }
    num_vertices = spec->nx * spec->nz;
    vertex_posn.resize(num_vertices);
    for (int k = 0; k < num_vertices; ++k)
    {
        const Vec3d X = spec->initial(static_cast<int>(strct_num), k);
        vertex_posn[k] = IBTK::Point(X[0], X[1], X[2]);
    }
}

class MovingTetherForceGen : public IBLagrangianForceStrategy
{
public:
    explicit MovingTetherForceGen(const PlateSpec& spec) : d_spec(spec)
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
        const Vec3d dom_len = { x_up[0] - x_lo[0], x_up[1] - x_lo[1], x_up[2] - x_lo[2] };
        const std::pair<int, int> range_0 = l_data_manager->getLagrangianStructureIndexRange(0, level_number);
        const std::pair<int, int> range_1 = l_data_manager->getLagrangianStructureIndexRange(1, level_number);
        double* const F_arr = F_data->getLocalFormVecArray()->data();
        const double* const X_arr = X_data->getLocalFormVecArray()->data();
        for (const LNode* node : l_data_manager->getLMesh(level_number)->getLocalNodes())
        {
            const int lag_idx = node->getLagrangianIndex();
            const int loc_idx = node->getLocalPETScIndex();
            const int s = (lag_idx < range_0.second) ? 0 : 1;
            const int k = lag_idx - (s == 0 ? range_0.first : range_1.first);
            const Vec3d X = { X_arr[3 * loc_idx], X_arr[3 * loc_idx + 1], X_arr[3 * loc_idx + 2] };
            const Vec3d d = periodic_displacement(d_spec.target(s, k, data_time), X, dom_len, { 1, 1, 1 });
            for (int c = 0; c < 3; ++c) F_arr[3 * loc_idx + c] += -d_spec.k_tether * d_spec.dA() * d[c];
        }
        F_data->restoreArrays();
        X_data->restoreArrays();
    }

private:
    PlateSpec d_spec;
};
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
#ifndef IBTK_HAVE_SILO
    SAMRAI::tbox::Logger::getInstance()->setWarning(false);
#endif
    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "lubricated_ib_3d_01.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        const bool dump_restart_data = app_initializer->dumpRestartData();
        const int restart_dump_interval = app_initializer->getRestartDumpInterval();
        const std::string restart_dump_dirname = app_initializer->getRestartDumpDirectory();

        PlateSpec spec;
        const int N = input_db->getInteger("N");
        spec.L = input_db->getDouble("L");
        spec.Lz = input_db->getDouble("LZ");
        spec.shear_rate = input_db->getDouble("SHEAR_RATE");
        spec.shear_angle = input_db->getDouble("SHEAR_ANGLE");
        spec.h_gap = input_db->getDouble("GAP_HEIGHT");
        spec.nx = 2 * N;
        spec.nz = static_cast<int>(std::lround(2.0 * N * spec.Lz / spec.L));
        const double scale = static_cast<double>(spec.nx) / 16.0;
        // Same tether force density as the two-dimensional test, whose node weight is 2 pi / nx.
        spec.k_tether = 12.5 * scale * scale * (2.0 * M_PI / spec.L);

        Pointer<INSHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<LubricatedIBMethod3d> ib_method_ops =
            new LubricatedIBMethod3d("IBMethod", app_initializer->getComponentDatabase("IBMethod"));

        // On restart, the pair definitions are restored from the restart database.
        if (!app_initializer->isFromRestart())
        {
            LubricationPair pair;
            pair.lower_structure_name = "lower_sheet";
            pair.upper_structure_name = "upper_sheet";
            pair.lower_grid = { spec.nz, spec.nx, true, true };
            pair.upper_grid = pair.lower_grid;
            pair.lower_normal_sign = 1;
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
        ib_initializer->setStructureNamesOnLevel(0, { "lower_sheet", "upper_sheet" });
        ib_initializer->registerInitStructureFunction(generate_sheets, &spec);
        ib_method_ops->registerLInitStrategy(ib_initializer);
        Pointer<MovingTetherForceGen> force_gen = new MovingTetherForceGen(spec);
        ib_method_ops->registerIBLagrangianForceFunction(force_gen);

        Pointer<CartGridFunction> u_init = new muParserCartGridFunction(
            "u_init", app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry);
        navier_stokes_integrator->registerVelocityInitialConditions(u_init);

        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);
        ib_method_ops->freeLInitStrategy();
        ib_initializer.setNull();

        int iteration_num = time_integrator->getIntegratorStep();
        double loop_time = time_integrator->getIntegratorTime();
        const double loop_time_end = time_integrator->getEndTime();
        while (!IBTK::rel_equal_eps(loop_time, loop_time_end) && time_integrator->stepsRemaining())
        {
            const double dt = time_integrator->getMaximumTimeStepSize();
            time_integrator->advanceHierarchy(dt);
            loop_time += dt;
            iteration_num = time_integrator->getIntegratorStep();
            if (dump_restart_data && restart_dump_interval > 0 && iteration_num % restart_dump_interval == 0)
            {
                RestartManager::getManager()->writeRestartFile(restart_dump_dirname, iteration_num);
            }
        }

        // Sheet velocities and the effective shear rate.
        LDataManager* const l_dm = ib_method_ops->getLDataManager();
        Pointer<LData> X_data = l_dm->getLData(LDataManager::POSN_DATA_NAME, 0);
        Pointer<LData> U_data = l_dm->getLData(LDataManager::VEL_DATA_NAME, 0);
        const std::pair<int, int> range_0 = l_dm->getLagrangianStructureIndexRange(0, 0);
        const std::pair<int, int> range_1 = l_dm->getLagrangianStructureIndexRange(1, 0);
        const double* const X_arr = X_data->getLocalFormVecArray()->data();
        const double* const U_arr = U_data->getLocalFormVecArray()->data();
        const double* const x_lo = grid_geometry->getXLower();
        const double* const x_up = grid_geometry->getXUpper();
        const Vec3d dom_len = { x_up[0] - x_lo[0], x_up[1] - x_lo[1], x_up[2] - x_lo[2] };
        const Vec3d e_s = spec.direction();
        double x_err = 0.0, u_err = 0.0;
        double sums[4] = { 0.0, 0.0, 0.0, 0.0 };
        int counts[2] = { 0, 0 };
        for (const LNode* node : l_dm->getLMesh(0)->getLocalNodes())
        {
            const int lag_idx = node->getLagrangianIndex();
            const int loc = node->getLocalPETScIndex();
            const int s = (lag_idx < range_0.second) ? 0 : 1;
            const int k = lag_idx - (s == 0 ? range_0.first : range_1.first);
            const Vec3d X = { X_arr[3 * loc], X_arr[3 * loc + 1], X_arr[3 * loc + 2] };
            const Vec3d U = { U_arr[3 * loc], U_arr[3 * loc + 1], U_arr[3 * loc + 2] };
            x_err =
                std::max(x_err, norm3(periodic_displacement(spec.target(s, k, loop_time), X, dom_len, { 1, 1, 1 })));
            u_err = std::max(u_err, norm3(sub3(U, scale3(spec.sheet_speed(s), e_s))));
            sums[s] += dot3(U, e_s);
            sums[2 + s] += X[1];
            ++counts[s];
        }
        X_data->restoreArrays();
        U_data->restoreArrays();
        x_err = IBTK_MPI::maxReduction(x_err);
        u_err = IBTK_MPI::maxReduction(u_err);
        IBTK_MPI::sumReduction(sums, 4);
        IBTK_MPI::sumReduction(counts, 2);
        const double mean_h = sums[3] / counts[1] - sums[2] / counts[0];
        const double gamma_sim = (sums[1] / counts[1] - sums[0] / counts[0]) / mean_h;
        const double gamma_rel_err = std::abs(gamma_sim - spec.shear_rate) / spec.shear_rate;

        // Eulerian error of the in-plane velocity against the exact piecewise-linear Couette profile along e_s,
        // integrated over the domain and divided by its z length.
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        const int u_cur_idx = var_db->mapVariableAndContextToIndex(navier_stokes_integrator->getVelocityVariable(),
                                                                   navier_stokes_integrator->getCurrentContext());
        const auto exact_u = [&](const double y_raw)
        {
            double y = std::fmod(y_raw, dom_len[1]);
            if (y < 0.0) y += dom_len[1];
            const double u0 = spec.sheet_speed(0), u1 = spec.sheet_speed(1);
            if (y <= spec.h_gap) return u0 + (u1 - u0) * (y / spec.h_gap);
            return u1 + (u0 - u1) * ((y - spec.h_gap) / (dom_len[1] - spec.h_gap));
        };
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(0);
        double u_linf = 0.0, u_l1 = 0.0, v_linf = 0.0;
        for (PatchLevel<NDIM>::Iterator p_it(level); p_it; p_it++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p_it());
            const Box<NDIM>& pbox = patch->getBox();
            const Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            const double* const xl = pgeom->getXLower();
            const double* const dx = pgeom->getDx();
            Pointer<SideData<NDIM, double>> u_sc = patch->getPatchData(u_cur_idx);
            for (Box<NDIM>::Iterator b(pbox); b; b++)
            {
                const SAMRAI::hier::Index<NDIM>& idx = b();
                const double yc = xl[1] + dx[1] * (static_cast<double>(idx(1) - pbox.lower()(1)) + 0.5);
                Vec3d u;
                for (int c = 0; c < 3; ++c)
                {
                    u[c] = 0.5 * ((*u_sc)(SideIndex<NDIM>(idx, c, SideIndex<NDIM>::Lower)) +
                                  (*u_sc)(SideIndex<NDIM>(idx, c, SideIndex<NDIM>::Upper)));
                }
                const double ue = norm3(sub3({ u[0], 0.0, u[2] }, scale3(exact_u(yc), e_s)));
                u_linf = std::max(u_linf, ue);
                v_linf = std::max(v_linf, std::abs(u[1]));
                u_l1 += ue * dx[0] * dx[1] * dx[2] / dom_len[2];
            }
        }
        u_linf = IBTK_MPI::maxReduction(u_linf);
        v_linf = IBTK_MPI::maxReduction(v_linf);
        u_l1 = IBTK_MPI::sumReduction(u_l1);

        plog << std::scientific << std::setprecision(6) << "BENCHMARK=PARALLEL_PLATES_3D"
             << " enabled=" << (ib_method_ops->getLubricationParameters().enabled ? 1 : 0)
             << " num_pairs=" << ib_method_ops->getLubricationPairs().size() << " shear_angle=" << spec.shear_angle
             << " N=" << N << " step=" << iteration_num << "\n"
             << "u_Linf_err=" << u_linf << " u_L1_err=" << u_l1 << " v_Linf_err=" << v_linf << " X_Linf_err=" << x_err
             << " U_Linf_err=" << u_err << " gamma_dot_rel_err=" << gamma_rel_err << " mean_h=" << mean_h << "\n";
    }

    return 0;
}
