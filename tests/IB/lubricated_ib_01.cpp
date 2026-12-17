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

// Parallel-shear regression test driver for two-dimensional LubricatedIBMethod
// (Fai & Rycroft 2018, Sec. 4.1) covering staggered, collocated, disabled,
// restart, and kernel-validation configurations.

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

#include <tbox/Logger.h>
#include <tbox/RestartManager.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CellData.h>
#include <IBLubrication.h>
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
struct ParallelShearSpec
{
    int N = 16;
    double L = 2.0;
    double shear_rate = 0.15;
    double h_gap = 1.0 / 24.0;
    int num_nodes_0 = 32;
    int num_nodes_1 = 32;
    double dq = 0.0;
    double k_tether = 50.0;
};

void
generate_parallel_lines(const unsigned int& strct_num,
                        const int& ln,
                        int& num_vertices,
                        std::vector<IBTK::Point>& vertex_posn,
                        void* ctx)
{
    const auto* spec = static_cast<const ParallelShearSpec*>(ctx);
    if (ln != 0)
    {
        num_vertices = 0;
        vertex_posn.clear();
        return;
    }

    const int n_pts = (strct_num == 0) ? spec->num_nodes_0 : spec->num_nodes_1;
    const double y_pos = (strct_num == 0) ? 0.0 : spec->h_gap;
    num_vertices = n_pts;
    vertex_posn.resize(n_pts);
    for (int k = 0; k < n_pts; ++k)
    {
        const double x = -0.5 * spec->L + (static_cast<double>(k) + 0.5) * (spec->L / static_cast<double>(n_pts));
        vertex_posn[k] = IBTK::Point(x, y_pos);
    }
}

class MovingTetherForceGen : public IBLagrangianForceStrategy
{
public:
    explicit MovingTetherForceGen(const ParallelShearSpec& spec) : d_spec(spec)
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
        const SAMRAI::hier::IntVector<NDIM>& periodic = grid_geom->getPeriodicShift();
        const IBLubrication::Vec2d dom_len = { x_up[0] - x_lo[0], x_up[1] - x_lo[1] };
        const std::array<int, 2> is_per = { periodic(0) > 0 ? 1 : 0, periodic(1) > 0 ? 1 : 0 };

        const std::pair<int, int> range_0 = l_data_manager->getLagrangianStructureIndexRange(0, level_number);
        const std::pair<int, int> range_1 = l_data_manager->getLagrangianStructureIndexRange(1, level_number);

        const Pointer<LMesh> mesh = l_data_manager->getLMesh(level_number);
        const std::vector<LNode*>& local_nodes = mesh->getLocalNodes();
        double* const F_arr = F_data->getLocalFormVecArray()->data();
        const double* const X_arr = X_data->getLocalFormVecArray()->data();

        for (const LNode* node : local_nodes)
        {
            const int lag_idx = node->getLagrangianIndex();
            const int loc_idx = node->getLocalPETScIndex();
            const IBLubrication::Vec2d X_cur = { X_arr[2 * loc_idx + 0], X_arr[2 * loc_idx + 1] };

            IBLubrication::Vec2d Z_target = X_cur;
            if (lag_idx >= range_0.first && lag_idx < range_0.second)
            {
                const int k = lag_idx - range_0.first;
                const double x0_init = -0.5 * d_spec.L + (static_cast<double>(k) + 0.5) *
                                                             (d_spec.L / static_cast<double>(d_spec.num_nodes_0));
                const double u_tether = -0.5 * d_spec.shear_rate * d_spec.h_gap;
                Z_target = { x0_init + u_tether * data_time, 0.0 };
            }
            else if (lag_idx >= range_1.first && lag_idx < range_1.second)
            {
                const int k = lag_idx - range_1.first;
                const double x0_init = -0.5 * d_spec.L + (static_cast<double>(k) + 0.5) *
                                                             (d_spec.L / static_cast<double>(d_spec.num_nodes_1));
                const double u_tether = +0.5 * d_spec.shear_rate * d_spec.h_gap;
                Z_target = { x0_init + u_tether * data_time, d_spec.h_gap };
            }
            else
            {
                continue;
            }

            const IBLubrication::Vec2d d = IBLubrication::periodic_displacement(Z_target, X_cur, dom_len, is_per);
            F_arr[2 * loc_idx + 0] += -d_spec.k_tether * d_spec.dq * d[0];
            F_arr[2 * loc_idx + 1] += -d_spec.k_tether * d_spec.dq * d[1];
        }

        F_data->restoreArrays();
        X_data->restoreArrays();
    }

private:
    ParallelShearSpec d_spec;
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
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "lubricated_ib_01.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        const bool dump_restart_data = app_initializer->dumpRestartData();
        const int restart_dump_interval = app_initializer->getRestartDumpInterval();
        const std::string restart_dump_dirname = app_initializer->getRestartDumpDirectory();

        ParallelShearSpec spec;
        spec.N = input_db->getInteger("N");
        spec.L = input_db->getDouble("L");
        spec.shear_rate = input_db->getDoubleWithDefault("SHEAR_RATE", 0.15);
        spec.h_gap = input_db->getDoubleWithDefault("GAP_HEIGHT", 1.0 / 24.0);
        const int Nr = 2 * spec.N;
        spec.num_nodes_0 = Nr;
        spec.num_nodes_1 = Nr;
        spec.dq = (2.0 * M_PI) / static_cast<double>(Nr);
        const double scale = static_cast<double>(Nr) / 16.0;
        spec.k_tether = 12.5 * scale * scale;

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

        Pointer<LubricatedIBMethod> ib_method_ops =
            new LubricatedIBMethod("IBMethod", app_initializer->getComponentDatabase("IBMethod"));

        // On restart, rely on getLubricationFromRestart() restoring pair definitions.
        if (!app_initializer->isFromRestart())
        {
            IBLubrication::LubricationPair pair;
            pair.lower_structure_name = "lower_line";
            pair.upper_structure_name = "upper_line";
            pair.lower_closed = true;
            pair.upper_closed = true;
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
        ib_initializer->setStructureNamesOnLevel(0, { "lower_line", "upper_line" });
        ib_initializer->registerInitStructureFunction(generate_parallel_lines, &spec);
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

        LDataManager* const l_dm = ib_method_ops->getLDataManager();
        Pointer<LData> X_data = l_dm->getLData(LDataManager::POSN_DATA_NAME, 0);
        Pointer<LData> U_data = l_dm->getLData(LDataManager::VEL_DATA_NAME, 0);
        Pointer<LMesh> mesh = l_dm->getLMesh(0);

        const std::pair<int, int> range_0 = l_dm->getLagrangianStructureIndexRange(0, 0);
        const std::pair<int, int> range_1 = l_dm->getLagrangianStructureIndexRange(1, 0);
        const double* const X_arr = X_data->getLocalFormVecArray()->data();
        const double* const U_arr = U_data->getLocalFormVecArray()->data();

        const double* const x_lo = grid_geometry->getXLower();
        const double* const x_up = grid_geometry->getXUpper();
        const IBLubrication::Vec2d dom_len = { x_up[0] - x_lo[0], x_up[1] - x_lo[1] };
        const std::array<int, 2> is_per = { 1, 1 };

        double x_err_max = 0.0;
        double u_err_max = 0.0;
        double u0_sum = 0.0;
        double u1_sum = 0.0;
        double y0_sum = 0.0;
        double y1_sum = 0.0;
        int n0_loc = 0;
        int n1_loc = 0;
        const double u0_exact = -0.5 * spec.shear_rate * spec.h_gap;
        const double u1_exact = +0.5 * spec.shear_rate * spec.h_gap;

        for (const LNode* node : mesh->getLocalNodes())
        {
            const int lag_idx = node->getLagrangianIndex();
            const int loc = node->getLocalPETScIndex();
            const IBLubrication::Vec2d X = { X_arr[2 * loc + 0], X_arr[2 * loc + 1] };
            const IBLubrication::Vec2d U = { U_arr[2 * loc + 0], U_arr[2 * loc + 1] };
            if (lag_idx < range_0.second)
            {
                const int k = lag_idx - range_0.first;
                const double x0_init =
                    -0.5 * spec.L + (static_cast<double>(k) + 0.5) * (spec.L / static_cast<double>(spec.num_nodes_0));
                const IBLubrication::Vec2d Z = { x0_init + u0_exact * loop_time, 0.0 };
                const IBLubrication::Vec2d dx_vec = IBLubrication::periodic_displacement(Z, X, dom_len, is_per);
                x_err_max = std::max(x_err_max, IBLubrication::norm2(dx_vec));
                u_err_max = std::max(u_err_max, std::hypot(U[0] - u0_exact, U[1]));
                u0_sum += U[0];
                y0_sum += X[1];
                ++n0_loc;
            }
            else if (lag_idx >= range_1.first && lag_idx < range_1.second)
            {
                const int k = lag_idx - range_1.first;
                const double x0_init =
                    -0.5 * spec.L + (static_cast<double>(k) + 0.5) * (spec.L / static_cast<double>(spec.num_nodes_1));
                const IBLubrication::Vec2d Z = { x0_init + u1_exact * loop_time, spec.h_gap };
                const IBLubrication::Vec2d dx_vec = IBLubrication::periodic_displacement(Z, X, dom_len, is_per);
                x_err_max = std::max(x_err_max, IBLubrication::norm2(dx_vec));
                u_err_max = std::max(u_err_max, std::hypot(U[0] - u1_exact, U[1]));
                u1_sum += U[0];
                y1_sum += X[1];
                ++n1_loc;
            }
        }
        X_data->restoreArrays();
        U_data->restoreArrays();

        x_err_max = IBTK_MPI::maxReduction(x_err_max);
        u_err_max = IBTK_MPI::maxReduction(u_err_max);
        double sums[4] = { u0_sum, u1_sum, y0_sum, y1_sum };
        int counts[2] = { n0_loc, n1_loc };
        IBTK_MPI::sumReduction(sums, 4);
        IBTK_MPI::sumReduction(counts, 2);
        const double mean_h = sums[3] / counts[1] - sums[2] / counts[0];
        const double gamma_sim = (sums[1] / counts[1] - sums[0] / counts[0]) / mean_h;
        const double gamma_rel_err = std::abs(gamma_sim - spec.shear_rate) / spec.shear_rate;

        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        const int u_cur_idx = var_db->mapVariableAndContextToIndex(navier_stokes_integrator->getVelocityVariable(),
                                                                   navier_stokes_integrator->getCurrentContext());
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(0);
        double u_linf = 0.0;
        double u_l1 = 0.0;
        double v_linf = 0.0;
        for (PatchLevel<NDIM>::Iterator p_it(level); p_it; p_it++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p_it());
            const Box<NDIM>& pbox = patch->getBox();
            const SAMRAI::hier::Index<NDIM>& plo = pbox.lower();
            const Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            const double* const xl = pgeom->getXLower();
            const double* const dx = pgeom->getDx();
            const double cell_vol = dx[0] * dx[1];
            Pointer<PatchData<NDIM>> ud = patch->getPatchData(u_cur_idx);
            Pointer<SideData<NDIM, double>> u_sc = ud;
            Pointer<CellData<NDIM, double>> u_cc = ud;

            auto exact_u = [&](const double y_raw) -> double
            {
                double y = std::fmod(y_raw, spec.L);
                if (y < 0.0) y += spec.L;
                if (y <= spec.h_gap)
                {
                    return u0_exact + (u1_exact - u0_exact) * (y / spec.h_gap);
                }
                return u1_exact + (u0_exact - u1_exact) * ((y - spec.h_gap) / (spec.L - spec.h_gap));
            };

            if (u_sc)
            {
                for (Box<NDIM>::Iterator b(pbox); b; b++)
                {
                    const SAMRAI::hier::Index<NDIM>& idx = b();
                    const double yc = xl[1] + dx[1] * (static_cast<double>(idx(1) - plo(1)) + 0.5);
                    const double u_num = 0.5 * ((*u_sc)(SideIndex<NDIM>(idx, 0, SideIndex<NDIM>::Lower)) +
                                                (*u_sc)(SideIndex<NDIM>(idx, 0, SideIndex<NDIM>::Upper)));
                    const double v_num = 0.5 * ((*u_sc)(SideIndex<NDIM>(idx, 1, SideIndex<NDIM>::Lower)) +
                                                (*u_sc)(SideIndex<NDIM>(idx, 1, SideIndex<NDIM>::Upper)));
                    const double ue = std::abs(u_num - exact_u(yc));
                    u_linf = std::max(u_linf, ue);
                    v_linf = std::max(v_linf, std::abs(v_num));
                    u_l1 += ue * cell_vol;
                }
            }
            else
            {
                for (Box<NDIM>::Iterator b(pbox); b; b++)
                {
                    const SAMRAI::hier::Index<NDIM>& idx = b();
                    const double yc = xl[1] + dx[1] * (static_cast<double>(idx(1) - plo(1)) + 0.5);
                    const double ue = std::abs((*u_cc)(idx, 0) - exact_u(yc));
                    u_linf = std::max(u_linf, ue);
                    v_linf = std::max(v_linf, std::abs((*u_cc)(idx, 1)));
                    u_l1 += ue * cell_vol;
                }
            }
        }
        u_linf = IBTK_MPI::maxReduction(u_linf);
        v_linf = IBTK_MPI::maxReduction(v_linf);
        u_l1 = IBTK_MPI::sumReduction(u_l1);

        plog << std::scientific << std::setprecision(6) << "BENCHMARK=PARALLEL_SHEAR"
             << " enabled=" << (ib_method_ops->getLubricationParameters().enabled ? 1 : 0)
             << " num_pairs=" << ib_method_ops->getLubricationPairs().size() << " N=" << spec.N
             << " step=" << iteration_num << " u_Linf_err=" << u_linf << " u_L1_err=" << u_l1
             << " v_Linf_err=" << v_linf << " X_Linf_err=" << x_err_max << " U_Linf_err=" << u_err_max
             << " gamma_dot_rel_err=" << gamma_rel_err << " mean_h=" << mean_h << "\n";
    }

    return 0;
}
