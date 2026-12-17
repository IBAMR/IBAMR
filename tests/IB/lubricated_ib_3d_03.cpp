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

// Unit tests for IBLubrication3d.h: outer derivative evaluation, bicubic Hermite heights, and the
// three-dimensional thin-film velocity operators.

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IBRedundantInitializer.h>
#include <ibamr/IBStandardForceGen.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/muParserCartGridFunction.h>

#include <IBLubrication3d.h>
#include <tbox/Logger.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <CellVariable.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <SAMRAI_config.h>
#include <SideData.h>
#include <SideVariable.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <array>
#include <cmath>
#include <iomanip>
#include <utility>
#include <vector>

#include <ibamr/app_namespaces.h>

namespace
{
using namespace IBLubrication3d;

void
init_simple_sheet(const unsigned int& /*strct_num*/,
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
    num_vertices = 4;
    vertex_posn.resize(4);
    for (int k = 0; k < 4; ++k)
    {
        vertex_posn[k] =
            IBTK::Point(-0.375 + 0.25 * static_cast<double>(k % 2), 0.0, 0.25 * static_cast<double>(k / 2));
    }
}

// Lat-long grid on a sphere whose polar axis is the x axis; the equator faces -y. Node (i, j) has polar angle
// theta_i = (i + 1/2) pi / ni from +x and azimuth phi_j = 2 pi j / nj measured from -y towards +z.
std::vector<Vec3d>
sphere_nodes(const Vec3d& center, const double R, const int ni, const int nj)
{
    std::vector<Vec3d> X(ni * nj);
    for (int j = 0; j < nj; ++j)
    {
        const double phi = (2.0 * M_PI * static_cast<double>(j)) / static_cast<double>(nj);
        for (int i = 0; i < ni; ++i)
        {
            const double th = (M_PI * (static_cast<double>(i) + 0.5)) / static_cast<double>(ni);
            X[i + ni * j] = { center[0] + R * std::cos(th),
                              center[1] - R * std::sin(th) * std::cos(phi),
                              center[2] + R * std::sin(th) * std::sin(phi) };
        }
    }
    return X;
}

double
outer_derivative_error(const Pointer<PatchHierarchy<NDIM>>& hierarchy)
{
    // Linear velocity and pressure fields are reproduced exactly by the 4-point kernel and its derivative.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> ctx = var_db->getContext("lub3d_unit");
    Pointer<SideVariable<NDIM, double>> u_sc_var = new SideVariable<NDIM, double>("u_sc_unit3d", 1);
    Pointer<CellVariable<NDIM, double>> u_cc_var = new CellVariable<NDIM, double>("u_cc_unit3d", 3);
    Pointer<CellVariable<NDIM, double>> p_cc_var = new CellVariable<NDIM, double>("p_cc_unit3d", 1);
    const IntVector<NDIM> ghosts(3);
    const int u_sc_idx = var_db->registerVariableAndContext(u_sc_var, ctx, ghosts);
    const int u_cc_idx = var_db->registerVariableAndContext(u_cc_var, ctx, ghosts);
    const int p_cc_idx = var_db->registerVariableAndContext(p_cc_var, ctx, ghosts);
    Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(0);
    level->allocatePatchData(u_sc_idx, 0.0);
    level->allocatePatchData(u_cc_idx, 0.0);
    level->allocatePatchData(p_cc_idx, 0.0);

    const Mat3d G = { 1.5, -0.75, 0.3, -0.4, 2.25, 0.6, 0.9, -1.1, -0.35 };
    const Vec3d u_c = { 0.2, -0.1, 0.05 };
    const Vec3d gp = { 3.1, -1.2, 0.7 };
    const auto u_exact = [&](const int comp, const Vec3d& x)
    { return u_c[comp] + G[3 * comp] * x[0] + G[3 * comp + 1] * x[1] + G[3 * comp + 2] * x[2]; };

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
        const auto position = [&](const SAMRAI::hier::Index<NDIM>& idx, const int side_axis)
        {
            Vec3d x;
            for (int d = 0; d < NDIM; ++d)
            {
                const double offset = (d == side_axis) ? 0.0 : 0.5;
                x[d] = x_lo[d] + dx[d] * (static_cast<double>(idx(d) - plo(d)) + offset);
            }
            return x;
        };
        for (Box<NDIM>::Iterator b(u_cc->getGhostBox()); b; b++)
        {
            const Vec3d x = position(b(), -1);
            for (int comp = 0; comp < NDIM; ++comp) (*u_cc)(b(), comp) = u_exact(comp, x);
            (*p_cc)(b()) = 0.5 + dot3(gp, x);
        }
        for (int comp = 0; comp < NDIM; ++comp)
        {
            for (Box<NDIM>::Iterator b(u_sc->getArrayData(comp).getBox()); b; b++)
            {
                u_sc->getArrayData(comp)(b(), 0) = u_exact(comp, position(b(), comp));
            }
        }
    }

    const std::vector<Vec3d> points = { { -0.37, 0.21, 0.13 }, { 0.44, -0.31, -0.22 } };
    std::vector<Mat3d> g_sc, g_cc;
    std::vector<double> p_sc, p_cc;
    std::vector<bool> v_sc, v_cc;
    evaluate_velocity_gradient_and_pressure(hierarchy, u_sc_idx, p_cc_idx, points, g_sc, p_sc, v_sc);
    evaluate_velocity_gradient_and_pressure(hierarchy, u_cc_idx, p_cc_idx, points, g_cc, p_cc, v_cc);
    double err = 0.0;
    for (std::size_t m = 0; m < points.size(); ++m)
    {
        if (!v_sc[m] || !v_cc[m])
        {
            TBOX_ERROR("lubricated_ib_3d_03: outer derivative point " << m << " was not found\n");
        }
        const double p_ex = 0.5 + dot3(gp, points[m]);
        err = std::max({ err, std::abs(p_sc[m] - p_ex), std::abs(p_cc[m] - p_ex) });
        for (int q = 0; q < 9; ++q) err = std::max({ err, std::abs(g_sc[m][q] - G[q]), std::abs(g_cc[m][q] - G[q]) });
    }
    level->deallocatePatchData(u_sc_idx);
    level->deallocatePatchData(u_cc_idx);
    level->deallocatePatchData(p_cc_idx);
    return err;
}

void
run_unit_tests(const Pointer<PatchHierarchy<NDIM>>& hierarchy)
{
    const double max_grad_p_err = outer_derivative_error(hierarchy);
    const int max_it = 20;
    const double tol = 1.0e-12;
    double max_newton_resid = 0.0;
    const auto record = [&](const HeightHit& hit) -> bool
    {
        if (hit.found) max_newton_resid = std::max(max_newton_resid, hit.residual);
        return hit.found;
    };

    // 1. Flat lower sheet y = 0 below a tilted plane y = h0 + alpha x; i runs along z and j along x so that the
    // lower normal X_i x X_j is +y.
    const std::array<int, 3> per_xz = { 1, 0, 1 };
    const Vec3d dom = { 2.0, 2.0, 2.0 };
    double plane_h_err = 0.0;
    {
        const int n = 16;
        const double h0 = 1.0 / 24.0, alpha = 0.05;
        SurfaceGrid g_low{ n, n, true, true }, g_up{ n, n, false, false };
        std::vector<Vec3d> X_low(n * n), X_up(n * n);
        for (int j = 0; j < n; ++j)
        {
            for (int i = 0; i < n; ++i)
            {
                const double x = -1.0 + 2.0 * static_cast<double>(j) / n, z = -1.0 + 2.0 * static_cast<double>(i) / n;
                X_low[i + n * j] = { x, 0.0, z };
                const double xu = -0.6 + 1.2 * static_cast<double>(j) / (n - 1) + 0.01;
                X_up[i + n * j] = { xu, h0 + alpha * xu, -0.6 + 1.2 * static_cast<double>(i) / (n - 1) };
            }
        }
        HermiteSurface low, up;
        build_hermite_surface(X_low, g_low, 1, dom, per_xz, low);
        build_hermite_surface(X_up, g_up, 1, dom, per_xz, up);
        for (int k = 0; k < n * n; ++k)
        {
            if (std::max(std::abs(X_low[k][0]), std::abs(X_low[k][2])) <= 0.5)
            {
                const HeightHit hl =
                    find_height_from_lower(X_low[k], low.N[k], up, dom, per_xz, 1.0e-12, 0.0, max_it, tol);
                if (!record(hl)) TBOX_ERROR("lubricated_ib_3d_03: no plane height above lower node " << k << "\n");
                plane_h_err = std::max(plane_h_err, std::abs(hl.h - (h0 + alpha * X_low[k][0])));
            }
            const HeightHit hu = find_height_from_upper(X_up[k], low, dom, per_xz, 1.0e-12, 0.0, max_it, tol);
            if (!record(hu)) TBOX_ERROR("lubricated_ib_3d_03: no plane height below upper node " << k << "\n");
            plane_h_err = std::max(plane_h_err, std::abs(hu.h - X_up[k][1]));
        }
    }

    // 2. Eccentric circles of Fai & Rycroft (2018) Sec. 4.2 extruded along z: heights match the two-dimensional ones.
    double cyl_h_err = 0.0;
    {
        const int n_th = 128, n_z = 4;
        const double r1 = 0.75, r2 = 0.75 * (1.0 + 1.0 / 24.0), x0 = 3.0 / 128.0, Lz = 0.25;
        const std::array<int, 3> per_z = { 0, 0, 1 };
        const Vec3d dom_z = { 2.0, 2.0, Lz };
        SurfaceGrid g{ n_th, n_z, true, true };
        std::vector<Vec3d> X_out(n_th * n_z), X_in(n_th * n_z);
        for (int j = 0; j < n_z; ++j)
        {
            for (int i = 0; i < n_th; ++i)
            {
                const double th = (2.0 * M_PI * static_cast<double>(i)) / static_cast<double>(n_th);
                const double z = -0.5 * Lz + Lz * (static_cast<double>(j) + 0.5) / static_cast<double>(n_z);
                X_out[i + n_th * j] = { r2 * std::cos(th), r2 * std::sin(th), z };
                X_in[i + n_th * j] = { x0 + r1 * std::cos(th), r1 * std::sin(th), z };
            }
        }
        // X_theta x X_z points outward, so the outer (lower) surface uses normal sign -1.
        HermiteSurface outer, inner;
        build_hermite_surface(X_out, g, -1, dom_z, per_z, outer);
        build_hermite_surface(X_in, g, 1, dom_z, per_z, inner);
        for (int k = 0; k < n_th * n_z; ++k)
        {
            const double th = (2.0 * M_PI * static_cast<double>(k % n_th)) / static_cast<double>(n_th);
            const double s_hit = x0 * std::cos(th) + std::sqrt(r1 * r1 - x0 * x0 * std::sin(th) * std::sin(th));
            const HeightHit hl =
                find_height_from_lower(X_out[k], outer.N[k], inner, dom_z, per_z, 1.0e-12, 0.0, max_it, tol);
            const HeightHit hu = find_height_from_upper(X_in[k], outer, dom_z, per_z, 1.0e-12, 0.0, max_it, tol);
            if (!record(hl) || !record(hu)) TBOX_ERROR("lubricated_ib_3d_03: no cylinder height at node " << k << "\n");
            cyl_h_err = std::max(cyl_h_err, std::abs(hl.h - (r2 - s_hit)));
        }
    }

    // 3. Sphere of radius a above the flat sheet y = 0 with minimum gap h_min; the equator faces the sheet.
    double sphere_h_err = 0.0;
    {
        const int n = 32;
        const double a = 0.5, h_min = a / 16.0;
        const Vec3d center = { 0.0, a + h_min, 0.0 };
        SurfaceGrid g_low{ n, n, true, true }, g_sph{ 32, 64, false, true };
        std::vector<Vec3d> X_low(n * n);
        for (int j = 0; j < n; ++j)
        {
            for (int i = 0; i < n; ++i)
            {
                X_low[i + n * j] = { -1.0 + 2.0 * (static_cast<double>(j) + 0.5) / n,
                                     0.0,
                                     -1.0 + 2.0 * (static_cast<double>(i) + 0.5) / n };
            }
        }
        const std::vector<Vec3d> X_sph = sphere_nodes(center, a, g_sph.ni, g_sph.nj);
        HermiteSurface low, sph;
        build_hermite_surface(X_low, g_low, 1, dom, per_xz, low);
        build_hermite_surface(X_sph, g_sph, 1, dom, per_xz, sph);
        for (int k = 0; k < n * n; ++k)
        {
            const double r2 = X_low[k][0] * X_low[k][0] + X_low[k][2] * X_low[k][2];
            if (r2 > 0.25 * a * a) continue;
            const HeightHit hl =
                find_height_from_lower(X_low[k], low.N[k], sph, dom, per_xz, 1.0e-12, 0.0, max_it, tol);
            if (!record(hl)) TBOX_ERROR("lubricated_ib_3d_03: no sphere height above lower node " << k << "\n");
            sphere_h_err = std::max(sphere_h_err, std::abs(hl.h - (center[1] - std::sqrt(a * a - r2))) / h_min);
        }
        for (int k = 0; k < g_sph.size(); ++k)
        {
            if (X_sph[k][1] > center[1] - 0.8 * a) continue;
            const HeightHit hu = find_height_from_upper(X_sph[k], low, dom, per_xz, 1.0e-12, 0.0, max_it, tol);
            if (!record(hu)) TBOX_ERROR("lubricated_ib_3d_03: no sphere height below upper node " << k << "\n");
            sphere_h_err = std::max(sphere_h_err, std::abs(hu.h - X_sph[k][1]) / h_min);
        }
    }

    // 4. Tangential jump terms of Eq. (6): Couette flow between flat sheets and a tilted upper normal. With
    // N0 = e_y and Nh tilted by beta in the x-y plane, the slope component has factor cos^2(beta) and the e_z
    // component has factor cos(beta).
    const double mu = 0.02, h_gap = 1.0 / 24.0;
    Mat3d zero_g;
    zero_g.fill(0.0);
    const Vec3d e_y = { 0.0, 1.0, 0.0 };
    const Vec3d dU_c = compute_tangential_velocity_diff(
        h_gap, mu, e_y, e_y, { -0.006, 0.0, -0.002 }, { 0.006, 0.0, 0.002 }, zero_g, zero_g);
    const double couette_err = norm3(sub3(dU_c, scale3(0.5 * h_gap / mu, { 0.012, 0.0, 0.004 })));
    const double beta = 0.3, fa = 0.01, fb = -0.004, fc = 0.02;
    const Vec3d Nh = { -std::sin(beta), std::cos(beta), 0.0 };
    const Vec3d Th = { std::cos(beta), std::sin(beta), 0.0 };
    const Vec3d fh = add3(add3(scale3(fa, Th), scale3(fb, Vec3d{ 0.0, 0.0, 1.0 })), scale3(fc, Nh));
    const Mat3d g_out = { 0.0, 0.3, 0.0, 0.0, 0.0, 0.0, 0.0, -0.2, 0.0 };
    const Vec3d dU_t = compute_tangential_velocity_diff(h_gap, mu, e_y, Nh, { 0.0, 0.0, 0.0 }, fh, g_out, g_out);
    const double cb = std::cos(beta);
    const Vec3d dU_t_exact = { 0.5 * h_gap * (fa * cb * cb / mu + 0.6), 0.0, 0.5 * h_gap * (fb * cb / mu - 0.4) };
    const double tilt_err = norm3(sub3(dU_t, dU_t_exact));

    // 5. Reynolds-equation residual of the normal operator for the Sommerfeld solution on the extruded inner cylinder.
    double max_reynolds_resid = 0.0;
    {
        const double r1 = 0.75, eps = 1.0 / 24.0, lambda = 0.75, c_gap = r1 * eps, V_s = 6.2475e-4, Lz = 0.25;
        const int n_th = 256, n_z = 4;
        SurfaceGrid g{ n_th, n_z, true, true };
        const int n = g.size();
        std::vector<bool> act(n, true);
        std::vector<double> h(n), P(n), dU_perp;
        std::vector<Vec3d> Y(n), N(n), U_avg(n), U_h(n);
        double p_val = 0.0;
        std::vector<double> P_th(n_th);
        for (int i = 0; i < n_th; ++i)
        {
            const double th = (2.0 * M_PI * static_cast<double>(i)) / static_cast<double>(n_th);
            P_th[i] = 2.0 * p_val;
            p_val += sommerfeld_dp_dtheta(th + M_PI / n_th, mu, r1, V_s, eps, lambda) * (2.0 * M_PI / n_th);
        }
        for (int k = 0; k < n; ++k)
        {
            const int i = k % n_th, j = k / n_th;
            const double th = (2.0 * M_PI * static_cast<double>(i)) / static_cast<double>(n_th);
            const Vec3d t_th = { -std::sin(th), std::cos(th), 0.0 };
            Y[k] = { r1 * std::cos(th), r1 * std::sin(th), Lz * (static_cast<double>(j) + 0.5) / n_z };
            N[k] = { std::cos(th), std::sin(th), 0.0 };
            h[k] = c_gap * (1.0 - lambda * std::cos(th));
            P[k] = P_th[i];
            U_avg[k] = scale3(0.5 * V_s, t_th);
            U_h[k] = scale3(V_s, t_th);
        }
        compute_normal_velocity_diff(g, act, Y, N, h, P, U_avg, U_h, { 2.0, 2.0, Lz }, { 0, 0, 1 }, false, mu, dU_perp);
        for (int k = 0; k < n; ++k)
        {
            const double th = (2.0 * M_PI * static_cast<double>(k % n_th)) / static_cast<double>(n_th);
            max_reynolds_resid =
                std::max(max_reynolds_resid, std::abs(dU_perp[k] - V_s * c_gap * lambda * std::sin(th) / r1));
        }
    }

    // 6. Surface Laplacian and divergence on a sphere of radius R: div_s grad_s y = -2 y / R^2. Pressure term with
    // P = y and h constant, then divergence term with h U_avg = h grad_s y.
    double sphere_lap_err = 0.0, sphere_div_err = 0.0;
    {
        const double R = 0.5, h_c = 0.02;
        SurfaceGrid g{ 32, 64, false, true };
        const int n = g.size();
        const std::vector<Vec3d> Y = sphere_nodes({ 0.0, 0.0, 0.0 }, R, g.ni, g.nj);
        std::vector<bool> act(n, true);
        std::vector<double> h(n, h_c), P(n), zeros(n, 0.0), dU_lap, dU_div;
        std::vector<Vec3d> N(n), U_zero(n, { 0.0, 0.0, 0.0 }), U_grad(n);
        for (int k = 0; k < n; ++k)
        {
            N[k] = scale3(1.0 / R, Y[k]);
            P[k] = Y[k][1];
            U_grad[k] = project_tangent(e_y, N[k]);
        }
        compute_normal_velocity_diff(g, act, Y, N, h, P, U_zero, U_zero, dom, { 0, 0, 0 }, false, mu, dU_lap);
        compute_normal_velocity_diff(g, act, Y, N, h, zeros, U_grad, U_zero, dom, { 0, 0, 0 }, false, mu, dU_div);
        const double A = h_c * h_c * h_c / (24.0 * mu);
        for (int k = 0; k < n; ++k)
        {
            if (std::abs(Y[k][0]) > 0.5 * R) continue;
            const double lap = -2.0 * Y[k][1] / (R * R);
            sphere_lap_err = std::max(sphere_lap_err, std::abs(dU_lap[k] - A * lap) / (A * 2.0 / R));
            sphere_div_err = std::max(sphere_div_err, std::abs(dU_div[k] + h_c * lap) / (h_c * 2.0 / R));
        }
    }

    // 7. Sphere-plane squeeze: with P_gap = 6 mu a V / h^2 and U_avg = 0, the normal operator gives
    // -(a V / 2) Lap_s h, which is -V for the paraboloid h0 + r^2 / (2 a); for the exact sphere
    // Lap_s h = a^2 / s^3 + 1 / s with s = sqrt(a^2 - r^2). Heights come from a bicubic spherical cap.
    std::array<double, 3> squeeze_err = { 0.0, 0.0, 0.0 };
    for (int level = 0; level < 3; ++level)
    {
        const double a = 0.5, h0 = a / 16.0, V = 1.0e-3, ds = 1.0 / (32.0 * std::pow(2.0, level));
        const int n = 2 * static_cast<int>(std::lround(0.3 / ds)) + 1;
        const double alpha = 0.8;
        const int m = 2 * static_cast<int>(std::lround(alpha * a / ds)) + 1;
        const std::array<int, 3> no_per = { 0, 0, 0 };
        SurfaceGrid g_low{ n, n, false, false }, g_cap{ m, m, false, false };
        std::vector<Vec3d> X_low(n * n), X_cap(m * m);
        for (int k = 0; k < n * n; ++k)
        {
            X_low[k] = { (k / n - n / 2) * ds, 0.0, (k % n - n / 2) * ds };
        }
        for (int k = 0; k < m * m; ++k)
        {
            const double th = 0.5 * M_PI + alpha * (2.0 * (k % m) / (m - 1.0) - 1.0);
            const double phi = alpha * (2.0 * (k / m) / (m - 1.0) - 1.0);
            X_cap[k] = { a * std::cos(th),
                         a + h0 - a * std::sin(th) * std::cos(phi),
                         a * std::sin(th) * std::sin(phi) };
        }
        HermiteSurface low, cap;
        build_hermite_surface(X_low, g_low, 1, dom, no_per, low);
        build_hermite_surface(X_cap, g_cap, 1, dom, no_per, cap);
        CellSpatialHash hash;
        hash.build(cap, { -1.0, -1.0, -1.0 }, dom, no_per, ds);
        std::vector<int> cand, stamp(cap.cell_center.size(), 0);
        std::vector<bool> act(n * n, false);
        std::vector<double> h(n * n, 0.0), P(n * n, 0.0), dU_perp;
        std::vector<Vec3d> N(n * n, e_y), U_zero(n * n, { 0.0, 0.0, 0.0 });
        for (int k = 0; k < n * n; ++k)
        {
            hash.query(X_low[k], 0.5 * a, cand, stamp, k + 1);
            const HeightHit hit =
                find_height_from_lower(X_low[k], e_y, cap, dom, no_per, 1.0e-12, 0.0, max_it, tol, &cand);
            if (!record(hit)) continue;
            act[k] = true;
            h[k] = hit.h;
            P[k] = 6.0 * mu * a * V / (hit.h * hit.h);
        }
        compute_normal_velocity_diff(g_low, act, X_low, N, h, P, U_zero, U_zero, dom, no_per, false, mu, dU_perp);
        for (int k = 0; k < n * n; ++k)
        {
            const double r2 = X_low[k][0] * X_low[k][0] + X_low[k][2] * X_low[k][2];
            if (r2 > 0.25 * a * a) continue;
            if (!act[k]) TBOX_ERROR("lubricated_ib_3d_03: no sphere-cap height above node " << k << "\n");
            const double sr = std::sqrt(a * a - r2);
            const double expected = -0.5 * a * V * (a * a / (sr * sr * sr) + 1.0 / sr);
            squeeze_err[level] = std::max(squeeze_err[level], std::abs(dU_perp[k] - expected) / V);
        }
    }
    const double squeeze_order = std::log2(squeeze_err[1] / squeeze_err[2]);
    if (!(squeeze_order > 1.5)) TBOX_ERROR("lubricated_ib_3d_03: squeeze operator order " << squeeze_order << "\n");

    // 8. Non-orthogonal projected lat-lon sphere cap: general curvilinear div_p and div_M converge at O(ds^2).
    std::array<double, 3> skew_p_err = { 0.0, 0.0, 0.0 }, skew_m_err = { 0.0, 0.0, 0.0 };
    for (int level = 0; level < 3; ++level)
    {
        const double a = 0.5, h0 = a / 16.0, V = 1.0e-3, alpha = 0.7;
        const int m = (16 << level) + 1;
        const std::array<int, 3> no_per = { 0, 0, 0 };
        SurfaceGrid g_skew{ m, m, false, false };
        std::vector<bool> act(m * m, true);
        std::vector<Vec3d> Y(m * m), N(m * m, e_y), U_avg(m * m), U_zero(m * m, { 0.0, 0.0, 0.0 });
        std::vector<double> h(m * m), P(m * m), zeros(m * m, 0.0), dU_p, dU_m;
        for (int j = 0; j < m; ++j)
        {
            const double phi = alpha * (2.0 * static_cast<double>(j) / (m - 1) - 1.0);
            for (int i = 0; i < m; ++i)
            {
                const int k = i + m * j;
                const double th = 0.5 * M_PI + alpha * (2.0 * static_cast<double>(i) / (m - 1) - 1.0);
                const double x = a * std::cos(th);
                const double y_sph = a + h0 - a * std::sin(th) * std::cos(phi);
                const double z = a * std::sin(th) * std::sin(phi);
                Y[k] = { x, 0.0, z };
                h[k] = y_sph;
                P[k] = 6.0 * mu * a * V / (y_sph * y_sph);
                U_avg[k] = { x / y_sph, 0.0, z / y_sph };
            }
        }
        compute_normal_velocity_diff(g_skew, act, Y, N, h, P, U_zero, U_zero, dom, no_per, false, mu, dU_p);
        compute_normal_velocity_diff(g_skew, act, Y, N, h, zeros, U_avg, U_zero, dom, no_per, false, mu, dU_m);
        for (int j = 2; j < m - 2; ++j)
        {
            for (int i = 2; i < m - 2; ++i)
            {
                const int k = i + m * j;
                const double r2 = Y[k][0] * Y[k][0] + Y[k][2] * Y[k][2];
                if (r2 > (0.65 * a) * (0.65 * a)) continue;
                const double sr = std::sqrt(a * a - r2);
                const double ex_p = -0.5 * a * V * (a * a / (sr * sr * sr) + 1.0 / sr);
                skew_p_err[level] = std::max(skew_p_err[level], std::abs(dU_p[k] - ex_p) / std::abs(ex_p));
                skew_m_err[level] = std::max(skew_m_err[level], std::abs(dU_m[k] + 2.0) / 2.0);
            }
        }
    }
    const double skew_squeeze_order = std::log2(skew_p_err[1] / skew_p_err[2]);
    const double skew_div_order = std::log2(skew_m_err[1] / skew_m_err[2]);
    if (!(skew_squeeze_order > 1.5))
    {
        TBOX_ERROR("lubricated_ib_3d_03: skew squeeze operator order " << skew_squeeze_order << "\n");
    }
    if (!(skew_div_order > 1.5))
    {
        TBOX_ERROR("lubricated_ib_3d_03: skew divergence operator order " << skew_div_order << "\n");
    }

    // Linear fields, planes, and the closed-form jump terms are reproduced to round-off.
    const std::array<std::pair<const char*, double>, 5> exact_checks = { { { "max_grad_p_err", max_grad_p_err },
                                                                           { "plane_h_err", plane_h_err },
                                                                           { "max_newton_resid", max_newton_resid },
                                                                           { "couette_err", couette_err },
                                                                           { "tilt_err", tilt_err } } };
    for (const auto& check : exact_checks)
    {
        if (!(check.second < 1.0e-11))
            TBOX_ERROR("lubricated_ib_3d_03: " << check.first << "=" << check.second << "\n");
    }
    plog << std::scientific << std::setprecision(6) << "tilt_dU_slope=" << dU_t[0] << " tilt_dU_z=" << dU_t[2]
         << " cyl_h_err=" << cyl_h_err << " sphere_h_rel_err=" << sphere_h_err << "\n"
         << "max_reynolds_resid=" << max_reynolds_resid << " sphere_lap_rel_err=" << sphere_lap_err
         << " sphere_div_rel_err=" << sphere_div_err << "\n"
         << "squeeze_rel_err=" << squeeze_err[0] << " " << squeeze_err[1] << " " << squeeze_err[2]
         << " squeeze_order=" << std::log2(squeeze_err[0] / squeeze_err[1]) << " " << squeeze_order << "\n"
         << "skew_squeeze_order=" << std::log2(skew_p_err[0] / skew_p_err[1]) << " " << skew_squeeze_order
         << " skew_div_order=" << std::log2(skew_m_err[0] / skew_m_err[1]) << " " << skew_div_order << "\n";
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
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "lubricated_ib_3d_03.log");

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<INSStaggeredHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<LubricatedIBMethod3d> ib_method_ops =
            new LubricatedIBMethod3d("IBMethod", app_initializer->getComponentDatabase("IBMethod"));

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
        ib_initializer->setStructureNamesOnLevel(0, { "sheet" });
        ib_initializer->registerInitStructureFunction(init_simple_sheet, nullptr);
        ib_method_ops->registerLInitStrategy(ib_initializer);
        Pointer<IBStandardForceGen> force_gen = new IBStandardForceGen();
        ib_method_ops->registerIBLagrangianForceFunction(force_gen);

        Pointer<CartGridFunction> u_init = new muParserCartGridFunction(
            "u_init", app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry);
        navier_stokes_integrator->registerVelocityInitialConditions(u_init);

        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);
        ib_method_ops->freeLInitStrategy();
        ib_initializer.setNull();

        run_unit_tests(patch_hierarchy);
    }

    return 0;
}
