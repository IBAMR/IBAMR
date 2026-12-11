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

// Eccentric rotating cylinders regression test for two-dimensional
// LubricatedIBMethod (Fai & Rycroft 2018, Sec. 4.2).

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

#include <tbox/Logger.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <IBLubrication.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <RefineAlgorithm.h>
#include <SAMRAI_config.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <vector>

#include <ibamr/app_namespaces.h>

namespace
{
struct EccentricCylinderSpec
{
    int N = 32;
    double L = 2.0;
    double mu = 0.02;
    double omega = 8.33e-4;
    double r1 = 0.75;
    double r2 = 0.75 * (1.0 + 1.0 / 24.0);
    double x0 = 3.0 / 128.0;
    int num_nodes_0 = 128;
    int num_nodes_1 = 128;
    double dq0 = 0.0;
    double dq1 = 0.0;
    double k_tether = 800.0;
};

void
generate_cylinders(const unsigned int& strct_num,
                   const int& ln,
                   int& num_vertices,
                   std::vector<IBTK::Point>& vertex_posn,
                   void* ctx)
{
    const auto* spec = static_cast<const EccentricCylinderSpec*>(ctx);
    if (ln != 0)
    {
        num_vertices = 0;
        vertex_posn.clear();
        return;
    }

    const int n_pts = (strct_num == 0) ? spec->num_nodes_0 : spec->num_nodes_1;
    const double radius = (strct_num == 0) ? spec->r2 : spec->r1;
    const double cx = (strct_num == 0) ? 0.0 : spec->x0;
    num_vertices = n_pts;
    vertex_posn.resize(n_pts);
    for (int k = 0; k < n_pts; ++k)
    {
        const double theta = (2.0 * M_PI * static_cast<double>(k)) / static_cast<double>(n_pts);
        vertex_posn[k] = IBTK::Point(cx + radius * std::cos(theta), radius * std::sin(theta));
    }
}

class CylinderTetherForceGen : public IBLagrangianForceStrategy
{
public:
    explicit CylinderTetherForceGen(const EccentricCylinderSpec& spec) : d_spec(spec)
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
            double dq = 0.0;
            if (lag_idx >= range_0.first && lag_idx < range_0.second)
            {
                const int k = lag_idx - range_0.first;
                dq = d_spec.dq0;
                const double theta = (2.0 * M_PI * static_cast<double>(k)) / static_cast<double>(d_spec.num_nodes_0);
                Z_target = { d_spec.r2 * std::cos(theta), d_spec.r2 * std::sin(theta) };
            }
            else if (lag_idx >= range_1.first && lag_idx < range_1.second)
            {
                const int k = lag_idx - range_1.first;
                dq = d_spec.dq1;
                const double theta0 = (2.0 * M_PI * static_cast<double>(k)) / static_cast<double>(d_spec.num_nodes_1);
                const double theta = theta0 + d_spec.omega * data_time;
                Z_target = { d_spec.x0 + d_spec.r1 * std::cos(theta), d_spec.r1 * std::sin(theta) };
            }
            else
            {
                continue;
            }

            const IBLubrication::Vec2d d = IBLubrication::periodic_displacement(Z_target, X_cur, dom_len, is_per);
            F_arr[2 * loc_idx + 0] += -d_spec.k_tether * dq * d[0];
            F_arr[2 * loc_idx + 1] += -d_spec.k_tether * dq * d[1];
        }

        F_data->restoreArrays();
        X_data->restoreArrays();
    }

private:
    EccentricCylinderSpec d_spec;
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
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "lubricated_ib_02.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        EccentricCylinderSpec spec;
        spec.N = input_db->getInteger("N");
        spec.L = input_db->getDouble("L");
        spec.mu = input_db->getDouble("MU");
        spec.omega = input_db->getDoubleWithDefault("ANGULAR_VELOCITY", 8.33e-4);
        spec.r1 = input_db->getDoubleWithDefault("INNER_RADIUS", 0.75);
        spec.r2 = input_db->getDoubleWithDefault("OUTER_RADIUS", 0.75 * (1.0 + 1.0 / 24.0));
        spec.x0 = input_db->getDoubleWithDefault("ECCENTRICITY_SHIFT", 3.0 / 128.0);
        const int Nr = 2 * spec.N;
        const int n_circ = 2 * Nr;
        spec.num_nodes_0 = n_circ;
        spec.num_nodes_1 = n_circ;
        spec.dq0 = (2.0 * M_PI * spec.r2) / static_cast<double>(n_circ);
        spec.dq1 = (2.0 * M_PI * spec.r1) / static_cast<double>(n_circ);
        const double scale = static_cast<double>(Nr) / 16.0;
        spec.k_tether = 50.0 * scale * scale;

        Pointer<INSStaggeredHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<LubricatedIBMethod> ib_method_ops =
            new LubricatedIBMethod("IBMethod", app_initializer->getComponentDatabase("IBMethod"));

        IBLubrication::LubricationPair pair;
        pair.lower_structure_name = "outer_cylinder";
        pair.upper_structure_name = "inner_cylinder";
        pair.lower_closed = true;
        pair.upper_closed = true;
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
        ib_initializer->setStructureNamesOnLevel(0, { "outer_cylinder", "inner_cylinder" });
        ib_initializer->registerInitStructureFunction(generate_cylinders, &spec);
        ib_method_ops->registerLInitStrategy(ib_initializer);

        Pointer<CylinderTetherForceGen> force_gen = new CylinderTetherForceGen(spec);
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
        }

        LDataManager* const l_dm = ib_method_ops->getLDataManager();
        Pointer<LData> X_data = l_dm->getLData(LDataManager::POSN_DATA_NAME, 0);
        Pointer<LData> U_data = l_dm->getLData(LDataManager::VEL_DATA_NAME, 0);
        Pointer<LData> F_data = l_dm->getLData("F", 0);
        Pointer<LMesh> mesh = l_dm->getLMesh(0);

        const std::pair<int, int> range_0 = l_dm->getLagrangianStructureIndexRange(0, 0);
        const std::pair<int, int> range_1 = l_dm->getLagrangianStructureIndexRange(1, 0);
        const double* const X_arr = X_data->getLocalFormVecArray()->data();
        const double* const U_arr = U_data->getLocalFormVecArray()->data();
        const double* const F_arr = F_data->getLocalFormVecArray()->data();

        const double* const x_lo = grid_geometry->getXLower();
        const double* const x_up = grid_geometry->getXUpper();
        const IBLubrication::Vec2d dom_len = { x_up[0] - x_lo[0], x_up[1] - x_lo[1] };
        const std::array<int, 2> is_per = { 1, 1 };

        const int n0 = spec.num_nodes_0;
        const int n1 = spec.num_nodes_1;
        const unsigned int n_glob = l_dm->getNumberOfNodes(0);
        std::vector<double> glob(static_cast<std::size_t>(6 * n_glob), 0.0);
        for (const LNode* node : mesh->getLocalNodes())
        {
            const int lag_idx = node->getLagrangianIndex();
            const int loc = node->getLocalPETScIndex();
            const std::size_t base = static_cast<std::size_t>(6 * lag_idx);
            glob[base + 0] = X_arr[2 * loc + 0];
            glob[base + 1] = X_arr[2 * loc + 1];
            glob[base + 2] = U_arr[2 * loc + 0];
            glob[base + 3] = U_arr[2 * loc + 1];
            glob[base + 4] = F_arr[2 * loc + 0];
            glob[base + 5] = F_arr[2 * loc + 1];
        }
        X_data->restoreArrays();
        U_data->restoreArrays();
        F_data->restoreArrays();
        IBTK_MPI::sumReduction(glob.data(), static_cast<int>(glob.size()));

        double f_inner_y = 0.0;
        std::vector<IBLubrication::Vec2d> X_out(n0), f_out(n0), U_out(n0);
        std::vector<IBLubrication::Vec2d> X_in(n1), f_in(n1), U_in(n1);
        for (int k = 0; k < n0; ++k)
        {
            const std::size_t base = static_cast<std::size_t>(6 * (range_0.first + k));
            X_out[k] = { glob[base + 0], glob[base + 1] };
            U_out[k] = { glob[base + 2], glob[base + 3] };
            f_out[k] = { glob[base + 4] / spec.dq0, glob[base + 5] / spec.dq0 };
        }
        for (int k = 0; k < n1; ++k)
        {
            const std::size_t base = static_cast<std::size_t>(6 * (range_1.first + k));
            X_in[k] = { glob[base + 0], glob[base + 1] };
            U_in[k] = { glob[base + 2], glob[base + 3] };
            f_in[k] = { glob[base + 4] / spec.dq1, glob[base + 5] / spec.dq1 };
            f_inner_y += glob[base + 5];
        }

        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        const Pointer<SAMRAI::hier::Variable<NDIM>> p_var = navier_stokes_integrator->getPressureVariable();
        const Pointer<SAMRAI::hier::Variable<NDIM>> u_var = navier_stokes_integrator->getVelocityVariable();
        const int p_cur_idx =
            var_db->mapVariableAndContextToIndex(p_var, navier_stokes_integrator->getCurrentContext());
        const int u_cur_idx =
            var_db->mapVariableAndContextToIndex(u_var, navier_stokes_integrator->getCurrentContext());
        Pointer<VariableContext> diag_ctx = var_db->getContext("lub_test_02::diag");
        const IntVector<NDIM> diag_gcw(3);
        const int p_tmp_idx = var_db->registerVariableAndContext(p_var, diag_ctx, diag_gcw);
        const int u_tmp_idx = var_db->registerVariableAndContext(u_var, diag_ctx, diag_gcw);
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(0);
        level->allocatePatchData(p_tmp_idx, loop_time);
        level->allocatePatchData(u_tmp_idx, loop_time);
        for (PatchLevel<NDIM>::Iterator p_it(level); p_it; p_it++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p_it());
            patch->getPatchData(p_tmp_idx)->copy(*patch->getPatchData(p_cur_idx));
            patch->getPatchData(u_tmp_idx)->copy(*patch->getPatchData(u_cur_idx));
        }
        RefineAlgorithm<NDIM> p_ref_alg, u_ref_alg;
        p_ref_alg.registerRefine(p_tmp_idx, p_tmp_idx, p_tmp_idx, Pointer<RefineOperator<NDIM>>(nullptr));
        u_ref_alg.registerRefine(u_tmp_idx, u_tmp_idx, u_tmp_idx, Pointer<RefineOperator<NDIM>>(nullptr));
        p_ref_alg.createSchedule(level)->fillData(loop_time);
        u_ref_alg.createSchedule(level)->fillData(loop_time);

        const double dx_grid = spec.L / static_cast<double>(spec.N);
        const double delta_probe = ib_method_ops->getLubricationParameters().outer_probe_distance_cells * dx_grid;
        std::vector<IBLubrication::Vec2d> probes(2 * n1);
        std::vector<IBLubrication::Vec2d> N_in_list(n1), T_in_list(n1);
        for (int k = 0; k < n1; ++k)
        {
            const double theta = (2.0 * M_PI * static_cast<double>(k)) / static_cast<double>(n1);
            const IBLubrication::Vec2d N_rad = { std::cos(theta), std::sin(theta) };
            N_in_list[k] = N_rad;
            T_in_list[k] = { -std::sin(theta), std::cos(theta) };
            probes[k] = { X_in[k][0] - delta_probe * N_rad[0], X_in[k][1] - delta_probe * N_rad[1] };
            probes[n1 + k] = { X_out[k][0] + delta_probe * N_rad[0], X_out[k][1] + delta_probe * N_rad[1] };
        }
        std::vector<std::array<double, 4>> gu_probes;
        std::vector<double> p_probes;
        std::vector<bool> valid_probes;
        IBLubrication::evaluate_velocity_gradient_and_pressure_probes(
            patch_hierarchy, u_tmp_idx, p_tmp_idx, probes, gu_probes, p_probes, valid_probes);
        level->deallocatePatchData(p_tmp_idx);
        level->deallocatePatchData(u_tmp_idx);
        var_db->removePatchDataIndex(p_tmp_idx);
        var_db->removePatchDataIndex(u_tmp_idx);

        std::vector<double> P_gap_sim(n1, 0.0);
        for (int k = 0; k < n1; ++k)
        {
            const double f_in_perp = IBLubrication::dot2(f_in[k], N_in_list[k]);
            const double f_out_perp = IBLubrication::dot2(f_out[k], N_in_list[k]);
            P_gap_sim[k] = 0.5 * (f_in_perp - f_out_perp + p_probes[k] + p_probes[n1 + k]);
        }
        const double dtheta = (2.0 * M_PI) / static_cast<double>(n1);
        double dp_dtheta_min_sim = std::numeric_limits<double>::infinity();
        for (int k = 0; k < n1; ++k)
        {
            const int kp = (k + 1) % n1;
            const int km = (k + n1 - 1) % n1;
            dp_dtheta_min_sim = std::min(dp_dtheta_min_sim, (P_gap_sim[kp] - P_gap_sim[km]) / (2.0 * dtheta));
        }
        const int kw = n1 / 2;
        const int kwp = (kw + 1) % n1;
        const int kwm = (kw + n1 - 1) % n1;
        const double dp_ds_wide_sim = (P_gap_sim[kwp] - P_gap_sim[kwm]) / (2.0 * dtheta * spec.r1);
        const double h_wide_sim =
            IBLubrication::norm2(IBLubrication::periodic_displacement(X_in[kw], X_out[kw], dom_len, is_per));
        const double u_out_par = IBLubrication::dot2(U_out[kw], T_in_list[kw]);
        const double u_in_par = IBLubrication::dot2(U_in[kw], T_in_list[kw]);
        double u_theta_gap_min = std::numeric_limits<double>::infinity();
        for (int m = 0; m <= 32; ++m)
        {
            const double w = h_wide_sim * (static_cast<double>(m) / 32.0);
            const double ut = IBLubrication::reconstruct_gap_tangential_velocity(
                w, h_wide_sim, spec.mu, dp_ds_wide_sim, u_out_par, u_in_par);
            u_theta_gap_min = std::min(u_theta_gap_min, ut);
        }

        const double F_lift_y = -f_inner_y;
        const double eps = (spec.r2 - spec.r1) / spec.r1;
        const double lambda = spec.x0 / (spec.r1 * eps);
        const double V_s = spec.r1 * spec.omega;
        const double F_lift_exact = IBLubrication::sommerfeld_eccentric_cylinder_lift(spec.mu, V_s, eps, lambda);
        const double F_lift_rel_err = std::abs(F_lift_y - F_lift_exact) / std::abs(F_lift_exact);

        plog << std::scientific << std::setprecision(6) << "BENCHMARK=ECCENTRIC_CYLINDERS"
             << " enabled=" << (ib_method_ops->getLubricationParameters().enabled ? 1 : 0)
             << " num_pairs=" << ib_method_ops->getLubricationPairs().size() << " N=" << spec.N
             << " step=" << iteration_num << " F_lift_y=" << F_lift_y << " F_lift_exact=" << F_lift_exact
             << " F_lift_rel_err=" << F_lift_rel_err << " dp_dtheta_min=" << dp_dtheta_min_sim
             << " u_theta_gap_min=" << u_theta_gap_min << "\n";
    }

    return 0;
}
