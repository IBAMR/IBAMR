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

// Unit tests for IBLubrication.h kernels, cubic height solvers, and discrete
// Eqs. (6)-(7) lubrication velocity operators.

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IBRedundantInitializer.h>
#include <ibamr/IBStandardForceGen.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/muParserCartGridFunction.h>

#include <tbox/Logger.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <CellVariable.h>
#include <GriddingAlgorithm.h>
#include <IBLubrication.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <RefineAlgorithm.h>
#include <SAMRAI_config.h>
#include <SideData.h>
#include <SideVariable.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <cmath>
#include <iomanip>
#include <vector>

#include <ibamr/app_namespaces.h>

namespace
{
void
init_simple_line(const unsigned int& /*strct_num*/,
                 const int& ln,
                 int& num_vertices,
                 std::vector<IBTK::Point>& vertex_posn,
                 void* /*ctx*/)
{
    if (ln != 0)
    {
        num_vertices = 0;
        vertex_posn.clear();
        return;
    }
    num_vertices = 8;
    vertex_posn.resize(8);
    for (int k = 0; k < 8; ++k)
    {
        vertex_posn[k] = IBTK::Point(-0.875 + 0.25 * static_cast<double>(k), 0.0);
    }
}

void
run_math_operator_tests(const Pointer<PatchHierarchy<NDIM>>& hierarchy)
{
    using namespace IBLubrication;

    // 1. Peskin 4-point kernel moments and derivative vs centered finite differences.
    double max_moment_err = 0.0;
    double max_dphi_err = 0.0;
    const double eps_fd = 1.0e-6;
    for (int m = 0; m < 19; ++m)
    {
        const double frac = 0.05 * static_cast<double>(m) + 0.025;
        double sum0 = 0.0;
        double sum1 = 0.0;
        for (int k = -2; k <= 2; ++k)
        {
            const double r = static_cast<double>(k) - frac;
            const double w = ib_4_delta(r);
            sum0 += w;
            sum1 += r * w;
            const double dphi_exact = ib_4_delta_deriv(r);
            const double dphi_fd = (ib_4_delta(r + eps_fd) - ib_4_delta(r - eps_fd)) / (2.0 * eps_fd);
            max_dphi_err = std::max(max_dphi_err, std::abs(dphi_exact - dphi_fd));
        }
        max_moment_err = std::max(max_moment_err, std::abs(sum0 - 1.0));
        max_moment_err = std::max(max_moment_err, std::abs(sum1));
    }

    // 2. Smooth cutoff C^2 Hermite weight checks.
    const double w0 = smooth_cutoff_weight(1.5, 2.0, 3.0);
    const double wm = smooth_cutoff_weight(2.5, 2.0, 3.0);
    const double w1 = smooth_cutoff_weight(3.5, 2.0, 3.0);
    const double w_mono = smooth_cutoff_weight(2.2, 2.0, 3.0) - smooth_cutoff_weight(2.8, 2.0, 3.0);
    const double cutoff_err =
        std::max({ std::abs(w0 - 1.0), std::abs(wm - 0.5), std::abs(w1 - 0.0), (w_mono > 0.0 ? 0.0 : 1.0) });

    // 3. Linear Eulerian velocity gradient & pressure interpolation on SideData and CellData.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> ctx = var_db->getContext("lub_math_unit");
    Pointer<SideVariable<NDIM, double>> u_sc_var = new SideVariable<NDIM, double>("u_sc_unit", 1);
    Pointer<CellVariable<NDIM, double>> u_cc_var = new CellVariable<NDIM, double>("u_cc_unit", 2);
    Pointer<CellVariable<NDIM, double>> p_cc_var = new CellVariable<NDIM, double>("p_cc_unit", 1);
    const IntVector<NDIM> ghosts(3);
    const int u_sc_idx = var_db->registerVariableAndContext(u_sc_var, ctx, ghosts);
    const int u_cc_idx = var_db->registerVariableAndContext(u_cc_var, ctx, ghosts);
    const int p_cc_idx = var_db->registerVariableAndContext(p_cc_var, ctx, ghosts);

    Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(0);
    level->allocatePatchData(u_sc_idx, 0.0);
    level->allocatePatchData(u_cc_idx, 0.0);
    level->allocatePatchData(p_cc_idx, 0.0);

    // Domain is non-periodic [-1, 1]^2 for linear field exactness test (ghosts populated analytically).
    const double ux_c = 1.5;
    const double uy_c = -0.75;
    const double vx_c = -0.4;
    const double vy_c = 2.25;
    const double px_c = 3.1;
    const double py_c = -1.2;

    for (PatchLevel<NDIM>::Iterator p_it(level); p_it; p_it++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p_it());
        const SAMRAI::hier::Index<NDIM>& plo = patch->getBox().lower();
        const Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
        const double* const x_lo = pgeom->getXLower();
        const double* const dx = pgeom->getDx();
        Pointer<SideData<NDIM, double>> u_sc = patch->getPatchData(u_sc_idx);
        Pointer<CellData<NDIM, double>> u_cc = patch->getPatchData(u_cc_idx);
        Pointer<CellData<NDIM, double>> p_cc = patch->getPatchData(p_cc_idx);

        for (Box<NDIM>::Iterator b(u_cc->getGhostBox()); b; b++)
        {
            const SAMRAI::hier::Index<NDIM>& idx = b();
            const double xc = x_lo[0] + dx[0] * (static_cast<double>(idx(0) - plo(0)) + 0.5);
            const double yc = x_lo[1] + dx[1] * (static_cast<double>(idx(1) - plo(1)) + 0.5);
            (*u_cc)(idx, 0) = ux_c * xc + uy_c * yc + 0.2;
            (*u_cc)(idx, 1) = vx_c * xc + vy_c * yc - 0.1;
            (*p_cc)(idx) = px_c * xc + py_c * yc + 0.5;
        }
        for (Box<NDIM>::Iterator b(u_sc->getArrayData(0).getBox()); b; b++)
        {
            const SAMRAI::hier::Index<NDIM>& idx = b();
            const double xs = x_lo[0] + dx[0] * static_cast<double>(idx(0) - plo(0));
            const double ys = x_lo[1] + dx[1] * (static_cast<double>(idx(1) - plo(1)) + 0.5);
            u_sc->getArrayData(0)(idx, 0) = ux_c * xs + uy_c * ys + 0.2;
        }
        for (Box<NDIM>::Iterator b(u_sc->getArrayData(1).getBox()); b; b++)
        {
            const SAMRAI::hier::Index<NDIM>& idx = b();
            const double xs = x_lo[0] + dx[0] * (static_cast<double>(idx(0) - plo(0)) + 0.5);
            const double ys = x_lo[1] + dx[1] * static_cast<double>(idx(1) - plo(1));
            u_sc->getArrayData(1)(idx, 0) = vx_c * xs + vy_c * ys - 0.1;
        }
    }

    const std::vector<Vec2d> probes = { { -0.37, 0.21 }, { 0.44, -0.31 } };
    std::vector<std::array<double, 4>> gu_sc, gu_cc;
    std::vector<double> p_sc, p_cc_vals;
    std::vector<bool> v_sc, v_cc;
    evaluate_velocity_gradient_and_pressure_probes(hierarchy, u_sc_idx, p_cc_idx, probes, gu_sc, p_sc, v_sc);
    evaluate_velocity_gradient_and_pressure_probes(hierarchy, u_cc_idx, p_cc_idx, probes, gu_cc, p_cc_vals, v_cc);

    double max_grad_p_err = 0.0;
    for (std::size_t m = 0; m < probes.size(); ++m)
    {
        if (!v_sc[m] || !v_cc[m]) max_grad_p_err = 1.0;
        const double p_ex = px_c * probes[m][0] + py_c * probes[m][1] + 0.5;
        max_grad_p_err = std::max(max_grad_p_err, std::abs(p_sc[m] - p_ex));
        max_grad_p_err = std::max(max_grad_p_err, std::abs(p_cc_vals[m] - p_ex));
        const std::array<double, 4> exact_g = { ux_c, uy_c, vx_c, vy_c };
        for (int c = 0; c < 4; ++c)
        {
            max_grad_p_err = std::max(max_grad_p_err, std::abs(gu_sc[m][c] - exact_g[c]));
            max_grad_p_err = std::max(max_grad_p_err, std::abs(gu_cc[m][c] - exact_g[c]));
        }
    }

    level->deallocatePatchData(u_sc_idx);
    level->deallocatePatchData(u_cc_idx);
    level->deallocatePatchData(p_cc_idx);

    // 4. Cubic height finders (Sec. 3.3 and Appendix A) on parallel lines across periodic seam and eccentric circles.
    const Vec2d dom_len = { 2.0, 2.0 };
    const std::array<int, 2> per_xy = { 1, 1 };
    const int n_line = 32;
    const double h_line = 1.0 / 24.0;
    std::vector<Vec2d> X_low(n_line), X_up(n_line), T_low;
    std::vector<double> ds_low, ds_up;
    for (int k = 0; k < n_line; ++k)
    {
        const double xk = -1.0 + (2.0 * static_cast<double>(k)) / static_cast<double>(n_line);
        X_low[k] = { xk, 0.0 };
        X_up[k] = { xk + 0.02, h_line };
    }
    std::vector<Vec2d> T_up;
    compute_curve_geometry(X_low, true, dom_len, per_xy, T_low, ds_low, ds_up);
    compute_curve_geometry(X_up, true, dom_len, per_xy, T_up, ds_up, ds_up);
    const auto hit_l = find_height_from_lower(
        X_low[0], { 1.0, 0.0 }, { 0.0, 1.0 }, X_up, T_up, true, dom_len, per_xy, 1.0e-12, 0.0, 20, 1.0e-12, {});
    const auto hit_u = find_height_from_upper(
        X_up[n_line - 1], T_up[n_line - 1], X_low, T_low, true, 1, dom_len, per_xy, 1.0e-12, 0.0, 20, 1.0e-12, {});
    double line_h_err =
        (hit_l.found && hit_u.found) ? std::max(std::abs(hit_l.h - h_line), std::abs(hit_u.h - h_line)) : 1.0;

    // Also verify lower_normal_sign = -1 invariance on reversed lower curve.
    std::vector<Vec2d> X_low_rev(X_low.rbegin(), X_low.rend());
    std::vector<Vec2d> T_low_rev;
    compute_curve_geometry(X_low_rev, true, dom_len, per_xy, T_low_rev, ds_low, ds_up);
    const auto hit_rev = find_height_from_upper(
        X_up[0], T_up[0], X_low_rev, T_low_rev, true, -1, dom_len, per_xy, 1.0e-12, 0.0, 20, 1.0e-12, {});
    if (!hit_rev.found) line_h_err = 1.0;
    line_h_err = std::max(line_h_err, std::abs(hit_rev.h - h_line));

    // Eccentric circles height accuracy (r1 = 0.75, r2 = 25/32, x0 = 3/128, N = 128).
    const int n_circ = 128;
    const double r1 = 0.75;
    const double r2 = 0.75 * (1.0 + 1.0 / 24.0);
    const double x0 = 3.0 / 128.0;
    std::vector<Vec2d> X_out(n_circ), X_in(n_circ), T_out, T_in;
    for (int k = 0; k < n_circ; ++k)
    {
        const double th = (2.0 * M_PI * static_cast<double>(k)) / static_cast<double>(n_circ);
        X_out[k] = { r2 * std::cos(th), r2 * std::sin(th) };
        X_in[k] = { x0 + r1 * std::cos(th), r1 * std::sin(th) };
    }
    compute_curve_geometry(X_out, true, dom_len, per_xy, T_out, ds_low, ds_up);
    compute_curve_geometry(X_in, true, dom_len, per_xy, T_in, ds_low, ds_up);
    double circ_h_err = 0.0;
    for (int k = 0; k < n_circ; ++k)
    {
        const double th = (2.0 * M_PI * static_cast<double>(k)) / static_cast<double>(n_circ);
        const Vec2d N0 = { -std::cos(th), -std::sin(th) };
        const Vec2d T0 = { -std::sin(th), std::cos(th) };
        const double b = x0 * std::cos(th);
        const double s_hit = b + std::sqrt(r1 * r1 - x0 * x0 * std::sin(th) * std::sin(th));
        const double h_exact = r2 - s_hit;

        const auto hl =
            find_height_from_lower(X_out[k], T0, N0, X_in, T_in, true, dom_len, per_xy, 1.0e-12, 0.0, 20, 1.0e-12, {});
        const auto hu = find_height_from_upper(
            X_in[k], T_in[k], X_out, T_out, true, 1, dom_len, per_xy, 1.0e-12, 0.0, 20, 1.0e-12, {});
        if (!hl.found || !hu.found)
        {
            circ_h_err = 1.0;
            break;
        }
        circ_h_err = std::max(circ_h_err, std::abs(hl.h - h_exact));
    }

    // 5. Eqs. (6)-(7) Couette & Sommerfeld differential operator consistency.
    const double mu = 0.02;
    const double dU_couette = compute_tangential_velocity_diff(h_line,
                                                               mu,
                                                               { 1.0, 0.0 },
                                                               { 0.0, 1.0 },
                                                               { 0.0, 1.0 },
                                                               { -0.006, 0.0 },
                                                               { 0.006, 0.0 },
                                                               { 0, 0, 0, 0 },
                                                               { 0, 0, 0, 0 });
    const double couette_err = std::abs(dU_couette - 0.5 * h_line * (0.012 / mu));

    // Analytical Sommerfeld flow conservation check on a periodic circle of radius r1 with h(theta) = c(1 - lambda cos
    // theta).
    const double eps = 1.0 / 24.0;
    const double lambda = 0.75;
    const double c_gap = r1 * eps;
    const double V_s = 6.2475e-4;
    const int n_som = 256;
    const double ds_som = (2.0 * M_PI * r1) / static_cast<double>(n_som);
    std::vector<bool> act_som(n_som, true);
    std::vector<double> h_som(n_som), P_som(n_som), Uavg_som(n_som, 0.5 * V_s), Uh_som(n_som, V_s);
    std::vector<double> ds_vec_som(n_som, ds_som), dU_perp_som;
    double p_val = 0.0;
    for (int k = 0; k < n_som; ++k)
    {
        const double th = (2.0 * M_PI * static_cast<double>(k)) / static_cast<double>(n_som);
        h_som[k] = c_gap * (1.0 - lambda * std::cos(th));
        P_som[k] = 2.0 * p_val;
        const double th_mid = th + M_PI / static_cast<double>(n_som);
        p_val += sommerfeld_dp_dtheta(th_mid, mu, r1, V_s, eps, lambda) * (2.0 * M_PI / static_cast<double>(n_som));
    }
    compute_normal_velocity_diff_1d(act_som, h_som, P_som, Uavg_som, Uh_som, ds_vec_som, true, mu, dU_perp_som);
    double max_reynolds_resid = 0.0;
    for (int k = 0; k < n_som; ++k)
    {
        const double th = (2.0 * M_PI * static_cast<double>(k)) / static_cast<double>(n_som);
        const double expected_dU_perp = V_s * (c_gap * lambda * std::sin(th) / r1);
        max_reynolds_resid = std::max(max_reynolds_resid, std::abs(dU_perp_som[k] - expected_dU_perp));
    }

    plog << std::scientific << std::setprecision(6) << "max_moment_err=" << max_moment_err
         << " max_dphi_err=" << max_dphi_err << " cutoff_err=" << cutoff_err << " max_grad_p_err=" << max_grad_p_err
         << " line_h_err=" << line_h_err << " circ_h_err=" << circ_h_err << " couette_err=" << couette_err
         << " max_reynolds_resid=" << max_reynolds_resid << "\n";
}
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
#ifndef IBTK_HAVE_SILO
    SAMRAI::tbox::Logger::getInstance()->setWarning(false);
#endif

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "lubricated_ib_03.log");

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<INSStaggeredHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<LubricatedIBMethod> ib_method_ops =
            new LubricatedIBMethod("IBMethod", app_initializer->getComponentDatabase("IBMethod"));

        IBLubrication::LubricationPair dummy_pair;
        dummy_pair.lower_structure_name = "s0";
        dummy_pair.upper_structure_name = "s1";
        ib_method_ops->registerLubricationPair(dummy_pair);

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

        Pointer<IBRedundantInitializer> ib_initializer = new IBRedundantInitializer(
            "IBRedundantInitializer", app_initializer->getComponentDatabase("IBRedundantInitializer"));
        ib_initializer->setStructureNamesOnLevel(0, { "s0", "s1" });
        ib_initializer->registerInitStructureFunction(init_simple_line, nullptr);
        ib_method_ops->registerLInitStrategy(ib_initializer);
        Pointer<IBStandardForceGen> force_gen = new IBStandardForceGen();
        ib_method_ops->registerIBLagrangianForceFunction(force_gen);

        Pointer<CartGridFunction> u_init = new muParserCartGridFunction(
            "u_init", app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry);
        navier_stokes_integrator->registerVelocityInitialConditions(u_init);

        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);
        ib_method_ops->freeLInitStrategy();
        ib_initializer.setNull();

        run_math_operator_tests(patch_hierarchy);
    }

    return 0;
}
