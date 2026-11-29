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

/////////////////////////////// INCLUDE GUARD ////////////////////////////////

#ifndef included_IBAMR_IBLubrication
#define included_IBAMR_IBLubrication

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

#include <ibamr/IBHierarchyIntegrator.h>
#include <ibamr/IBLagrangianForceStrategy.h>
#include <ibamr/IBMethod.h>
#include <ibamr/INSHierarchyIntegrator.h>
#include <ibamr/StokesSpecifications.h>

#include <ibtk/CartCellRobinPhysBdryOp.h>
#include <ibtk/CartExtrapPhysBdryOp.h>
#include <ibtk/IBTK_CHKERRQ.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/IndexUtilities.h>
#include <ibtk/LData.h>
#include <ibtk/LDataManager.h>
#include <ibtk/LMesh.h>
#include <ibtk/LNode.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/Database.h>
#include <tbox/Pointer.h>
#include <tbox/RestartManager.h>
#include <tbox/Utilities.h>

#include <BasePatchLevel.h>
#include <Box.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <CellVariable.h>
#include <CoarsenAlgorithm.h>
#include <CoarsenOperator.h>
#include <CoarsenSchedule.h>
#include <HierarchyDataOpsReal.h>
#include <Index.h>
#include <IntVector.h>
#include <Patch.h>
#include <PatchData.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <RefineAlgorithm.h>
#include <RefineOperator.h>
#include <RefinePatchStrategy.h>
#include <RefineSchedule.h>
#include <SideData.h>
#include <SideIndex.h>
#include <Variable.h>
#include <VariableContext.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace IBAMR
{
namespace IBLubrication
{
using Vec2d = std::array<double, 2>;

struct LubricationParameters
{
    bool enabled = true;
    // Fai & Rycroft (2018) Sec. 3.4 recommends evaluating outer velocity derivatives at 2-4 gridpoints from the
    // boundary. Two grid cells places outer sampling points outside the regularized delta support.
    double outer_probe_distance_cells = 2.0;
    bool use_cutoff = false;
    double h_cutoff_inner_cells = 2.0;
    double h_cutoff_outer_cells = 3.0;
    double h_search_max_cells = 0.0;
    bool enable_normal_correction = true;
    double min_height_tol = 1.0e-12;
    int max_newton_iters = 20;
    double newton_tol = 1.0e-12;

    void validate() const
    {
        if (!std::isfinite(outer_probe_distance_cells) || !(outer_probe_distance_cells > 0.0))
        {
            TBOX_ERROR("IBAMR::IBLubrication::LubricationParameters::validate():\n"
                       << "  outer_probe_distance_cells=" << outer_probe_distance_cells << " must be finite and > 0\n");
        }
        if (!std::isfinite(h_cutoff_inner_cells) || h_cutoff_inner_cells < 0.0)
        {
            TBOX_ERROR("IBAMR::IBLubrication::LubricationParameters::validate():\n"
                       << "  h_cutoff_inner_cells=" << h_cutoff_inner_cells << " must be finite and >= 0\n");
        }
        if (!std::isfinite(h_cutoff_outer_cells) || h_cutoff_outer_cells < h_cutoff_inner_cells)
        {
            TBOX_ERROR("IBAMR::IBLubrication::LubricationParameters::validate():\n"
                       << "  h_cutoff_outer_cells=" << h_cutoff_outer_cells
                       << " must be finite and >= h_cutoff_inner_cells=" << h_cutoff_inner_cells << "\n");
        }
        if (!std::isfinite(h_search_max_cells) || h_search_max_cells < 0.0)
        {
            TBOX_ERROR("IBAMR::IBLubrication::LubricationParameters::validate():\n"
                       << "  h_search_max_cells=" << h_search_max_cells << " must be finite and >= 0\n");
        }
        if (!std::isfinite(min_height_tol) || !(min_height_tol > 0.0))
        {
            TBOX_ERROR("IBAMR::IBLubrication::LubricationParameters::validate():\n"
                       << "  min_height_tol=" << min_height_tol << " must be finite and > 0\n");
        }
        if (max_newton_iters <= 0)
        {
            TBOX_ERROR("IBAMR::IBLubrication::LubricationParameters::validate():\n"
                       << "  max_newton_iters=" << max_newton_iters << " must be > 0\n");
        }
        if (!std::isfinite(newton_tol) || !(newton_tol > 0.0))
        {
            TBOX_ERROR("IBAMR::IBLubrication::LubricationParameters::validate():\n"
                       << "  newton_tol=" << newton_tol << " must be finite and > 0\n");
        }
    }
};

struct LubricationPair
{
    std::string lower_structure_name;
    std::string upper_structure_name;
    int lower_structure_id = -1;
    int upper_structure_id = -1;
    bool lower_closed = true;
    bool upper_closed = true;
    int lower_normal_sign = 1;
};

struct LubricationStats
{
    double min_height = std::numeric_limits<double>::infinity();
    double max_height = 0.0;
    int num_active_lower_nodes = 0;
    int num_active_upper_nodes = 0;
};

inline Vec2d
periodic_displacement(const Vec2d& a, const Vec2d& b, const Vec2d& domain_len, const std::array<int, 2>& is_periodic)
{
    Vec2d d = { b[0] - a[0], b[1] - a[1] };
    for (int axis = 0; axis < 2; ++axis)
    {
        if (is_periodic[axis])
        {
            d[axis] = std::remainder(d[axis], domain_len[axis]);
        }
    }
    return d;
}

inline Vec2d
wrap_or_clamp_point(const Vec2d& x, const Vec2d& x_lo, const Vec2d& x_up, const std::array<int, 2>& is_periodic)
{
    Vec2d out = x;
    for (int axis = 0; axis < 2; ++axis)
    {
        const double len = x_up[axis] - x_lo[axis];
        if (is_periodic[axis])
        {
            out[axis] = x_lo[axis] + std::fmod(out[axis] - x_lo[axis], len);
            if (out[axis] < x_lo[axis]) out[axis] += len;
            if (out[axis] >= x_up[axis]) out[axis] -= len;
        }
        else
        {
            const double margin = 1.0e-12 * len;
            out[axis] = std::min(std::max(out[axis], x_lo[axis] + margin), x_up[axis] - margin);
        }
    }
    return out;
}

inline double
dot2(const Vec2d& a, const Vec2d& b)
{
    return a[0] * b[0] + a[1] * b[1];
}

inline double
norm2(const Vec2d& a)
{
    return std::hypot(a[0], a[1]);
}

// Standard 4-point Peskin delta function, Fai & Rycroft (2018) Eq. (44).
inline double
ib_4_delta(const double r_in)
{
    const double r = std::abs(r_in);
    if (r < 1.0)
    {
        const double q = std::sqrt(std::max(1.0 + 4.0 * r - 4.0 * r * r, 0.0));
        return 0.125 * (3.0 - 2.0 * r + q);
    }
    if (r <= 2.0)
    {
        const double q = std::sqrt(std::max(-7.0 + 12.0 * r - 4.0 * r * r, 0.0));
        return 0.125 * (5.0 - 2.0 * r - q);
    }
    return 0.0;
}

// Analytic derivative of the 4-point Peskin delta function, Fai & Rycroft (2018) Eq. (64).
inline double
ib_4_delta_deriv(const double r)
{
    if (r < -2.0 || r > 2.0) return 0.0;
    if (r < -1.0)
    {
        const double rad = std::max(-7.0 - 12.0 * r - 4.0 * r * r, 1.0e-30);
        return 0.125 * (2.0 + (6.0 + 4.0 * r) / std::sqrt(rad));
    }
    if (r < 0.0)
    {
        const double rad = std::max(1.0 - 4.0 * r - 4.0 * r * r, 1.0e-30);
        return 0.125 * (2.0 + (-2.0 - 4.0 * r) / std::sqrt(rad));
    }
    if (r < 1.0)
    {
        const double rad = std::max(1.0 + 4.0 * r - 4.0 * r * r, 1.0e-30);
        return 0.125 * (-2.0 + (2.0 - 4.0 * r) / std::sqrt(rad));
    }
    const double rad = std::max(-7.0 + 12.0 * r - 4.0 * r * r, 1.0e-30);
    return 0.125 * (-2.0 + (-6.0 + 4.0 * r) / std::sqrt(rad));
}

inline double
smooth_cutoff_weight(const double h, const double h_inner, const double h_outer)
{
    if (h <= h_inner || h_outer <= h_inner) return (h <= h_outer) ? 1.0 : 0.0;
    if (h >= h_outer) return 0.0;
    const double t = (h - h_inner) / (h_outer - h_inner);
    return 1.0 - t * t * t * (10.0 + t * (-15.0 + 6.0 * t));
}

// Exact lubrication lift per unit length on the inner cylinder, Acheson [25] / Fai & Rycroft (2018) Sec. 4.2.
// Here surface_speed = r1 * omega, eps = (r2 - r1) / r1, lambda = x0 / (r1 * eps).
inline double
sommerfeld_eccentric_cylinder_lift(const double mu, const double surface_speed, const double eps, const double lambda)
{
    const double one_m_l2 = 1.0 - lambda * lambda;
    return 12.0 * M_PI * mu * surface_speed * lambda / (eps * eps * std::sqrt(one_m_l2) * (2.0 + lambda * lambda));
}

// Analytical lubrication pressure gradient dp/dtheta for eccentric rotating cylinders with narrowest gap at theta = 0.
inline double
sommerfeld_dp_dtheta(const double theta,
                     const double mu,
                     const double r1,
                     const double surface_speed,
                     const double eps,
                     const double lambda)
{
    const double c = r1 * eps;
    const double denom = 1.0 - lambda * std::cos(theta);
    const double h_star_ratio = 2.0 * (1.0 - lambda * lambda) / (2.0 + lambda * lambda);
    return (6.0 * mu * surface_speed * r1 / (c * c)) * (denom - h_star_ratio) / (denom * denom * denom);
}

// Reconstruct tangential velocity across the gap at height w in [0, h], Fai & Rycroft (2018) Eq. (34).
inline double
reconstruct_gap_tangential_velocity(const double w,
                                    const double h,
                                    const double mu,
                                    const double dp_ds,
                                    const double u0_par,
                                    const double uh_par)
{
    if (!(h > 0.0)) return 0.5 * (u0_par + uh_par);
    return (0.5 / mu) * w * (w - h) * dp_ds + w * ((uh_par - u0_par) / h) + u0_par;
}

inline void
compute_curve_geometry(const std::vector<Vec2d>& X,
                       const bool closed,
                       const Vec2d& domain_len,
                       const std::array<int, 2>& is_periodic,
                       std::vector<Vec2d>& T_param,
                       std::vector<double>& ds_edge,
                       std::vector<double>& ds_node)
{
    const int n = static_cast<int>(X.size());
    T_param.assign(n, { 0.0, 0.0 });
    ds_node.assign(n, 0.0);
    const int n_seg = closed ? n : std::max(0, n - 1);
    ds_edge.assign(n_seg, 0.0);
    if (n < 2) return;

    std::vector<Vec2d> edge_vec(n_seg, { 0.0, 0.0 });
    for (int s = 0; s < n_seg; ++s)
    {
        const int next = (s + 1) % n;
        edge_vec[s] = periodic_displacement(X[s], X[next], domain_len, is_periodic);
        ds_edge[s] = norm2(edge_vec[s]);
    }

    for (int k = 0; k < n; ++k)
    {
        if (closed)
        {
            const int prev_s = (k + n - 1) % n;
            const int next_s = k;
            const double len_p = ds_edge[next_s];
            const double len_m = ds_edge[prev_s];
            const double denom = len_p + len_m;
            if (denom > 0.0)
            {
                // Fai & Rycroft (2018) Eq. (53).
                T_param[k][0] = (edge_vec[next_s][0] * len_p + edge_vec[prev_s][0] * len_m) / denom;
                T_param[k][1] = (edge_vec[next_s][1] * len_p + edge_vec[prev_s][1] * len_m) / denom;
            }
            ds_node[k] = 0.5 * (len_p + len_m);
        }
        else if (k == 0)
        {
            T_param[k] = edge_vec[0];
            ds_node[k] = ds_edge[0];
        }
        else if (k == n - 1)
        {
            T_param[k] = edge_vec[n - 2];
            ds_node[k] = ds_edge[n - 2];
        }
        else
        {
            const double len_p = ds_edge[k];
            const double len_m = ds_edge[k - 1];
            const double denom = len_p + len_m;
            if (denom > 0.0)
            {
                T_param[k][0] = (edge_vec[k][0] * len_p + edge_vec[k - 1][0] * len_m) / denom;
                T_param[k][1] = (edge_vec[k][1] * len_p + edge_vec[k - 1][1] * len_m) / denom;
            }
            ds_node[k] = 0.5 * (len_p + len_m);
        }
    }
}

inline Vec2d
right_hand_unit_normal(const Vec2d& T_unit)
{
    return { -T_unit[1], T_unit[0] };
}

inline std::vector<Vec2d>
compute_cubic_hermite_derivatives(const std::vector<Vec2d>& Q, const std::vector<double>& ds_edge, const bool closed)
{
    const int n = static_cast<int>(Q.size());
    std::vector<Vec2d> dQ(n, { 0.0, 0.0 });
    if (n < 2) return dQ;

    const int n_seg = static_cast<int>(ds_edge.size());
    std::vector<Vec2d> d_edge(n_seg, { 0.0, 0.0 });
    for (int s = 0; s < n_seg; ++s)
    {
        const int next = (s + 1) % n;
        d_edge[s] = { Q[next][0] - Q[s][0], Q[next][1] - Q[s][1] };
    }

    for (int k = 0; k < n; ++k)
    {
        if (closed)
        {
            const int prev_s = (k + n - 1) % n;
            const int next_s = k;
            const double len_p = ds_edge[next_s];
            const double len_m = ds_edge[prev_s];
            const double denom = len_p + len_m;
            if (denom > 0.0)
            {
                dQ[k][0] = (d_edge[next_s][0] * len_p + d_edge[prev_s][0] * len_m) / denom;
                dQ[k][1] = (d_edge[next_s][1] * len_p + d_edge[prev_s][1] * len_m) / denom;
            }
        }
        else if (k == 0)
        {
            dQ[k] = d_edge[0];
        }
        else if (k == n - 1)
        {
            dQ[k] = d_edge[n - 2];
        }
        else
        {
            const double len_p = ds_edge[k];
            const double len_m = ds_edge[k - 1];
            const double denom = len_p + len_m;
            if (denom > 0.0)
            {
                dQ[k][0] = (d_edge[k][0] * len_p + d_edge[k - 1][0] * len_m) / denom;
                dQ[k][1] = (d_edge[k][1] * len_p + d_edge[k - 1][1] * len_m) / denom;
            }
        }
    }
    return dQ;
}

inline Vec2d
eval_cubic_hermite(const Vec2d& Q0, const Vec2d& Q1, const Vec2d& dQ0, const Vec2d& dQ1, const double s)
{
    const Vec2d dq = { Q1[0] - Q0[0], Q1[1] - Q0[1] };
    const Vec2d a0 = Q0;
    const Vec2d a1 = dQ0;
    const Vec2d a2 = { 3.0 * dq[0] - 2.0 * dQ0[0] - dQ1[0], 3.0 * dq[1] - 2.0 * dQ0[1] - dQ1[1] };
    const Vec2d a3 = { dQ0[0] + dQ1[0] - 2.0 * dq[0], dQ0[1] + dQ1[1] - 2.0 * dq[1] };
    return { a0[0] + s * (a1[0] + s * (a2[0] + s * a3[0])), a0[1] + s * (a1[1] + s * (a2[1] + s * a3[1])) };
}

inline double
solve_quadratic_robust_negative_branch(const double a, const double b, const double c)
{
    if (std::abs(a) <= 1.0e-14 * (std::abs(b) + std::abs(c) + 1.0))
    {
        return (std::abs(b) > 1.0e-30) ? (-c / b) : std::numeric_limits<double>::quiet_NaN();
    }
    const double disc = b * b - 4.0 * a * c;
    if (disc < 0.0) return std::numeric_limits<double>::quiet_NaN();
    const double sqrt_disc = std::sqrt(disc);
    const double root1 = (-b + sqrt_disc) / (2.0 * a);
    const double root2 = (-b - sqrt_disc) / (2.0 * a);
    // Use Citardauq / Press et al. [42] form to select the branch remaining finite as a -> 0.
    const double q = -0.5 * (b + std::copysign(sqrt_disc, b));
    const double s_citardauq = (std::abs(q) > 1.0e-30) ? (c / q) : root2;
    if (std::isfinite(s_citardauq))
    {
        // In Eq. (A.6), the (-b - sqrt(...)) branch corresponds to c / q when b >= 0 and q / a when b < 0.
        // Pick whichever finite root lies closer to [-0.35, 1.35], preferring root2 when both qualify.
        const bool in1 = (root1 >= -0.35 && root1 <= 1.35);
        const bool in2 = (root2 >= -0.35 && root2 <= 1.35);
        if (in2 && !in1) return root2;
        if (in1 && !in2) return root1;
        return (std::abs(b) > 0.0 && b >= 0.0) ? s_citardauq : root2;
    }
    return root2;
}

struct HeightHit
{
    bool found = false;
    int seg_idx = -1;
    double s = 0.0;
    double h = std::numeric_limits<double>::infinity();
    Vec2d X_proj = { 0.0, 0.0 };
    Vec2d T_other = { 0.0, 0.0 };
    Vec2d N_other = { 0.0, 0.0 };
};

// Optional coarse spatial hash grid on [x_lo, x_up] for O(1) candidate segment queries when h_search_max > 0.
struct SegmentSpatialHash
{
    Vec2d x_lo = { 0.0, 0.0 };
    Vec2d x_up = { 1.0, 1.0 };
    Vec2d domain_len = { 1.0, 1.0 };
    std::array<int, 2> is_periodic = { 0, 0 };
    double cell_size = 1.0;
    int nx = 1;
    int ny = 1;
    std::vector<std::vector<int>> buckets;

    void build(const std::vector<Vec2d>& X,
               const bool closed,
               const Vec2d& lo,
               const Vec2d& up,
               const std::array<int, 2>& periodic,
               const double bin_size)
    {
        x_lo = lo;
        x_up = up;
        domain_len = { up[0] - lo[0], up[1] - lo[1] };
        is_periodic = periodic;
        cell_size = std::max(bin_size, 1.0e-6 * std::max(domain_len[0], domain_len[1]));
        nx = std::max(1, std::min(128, static_cast<int>(std::ceil(domain_len[0] / cell_size))));
        ny = std::max(1, std::min(128, static_cast<int>(std::ceil(domain_len[1] / cell_size))));
        buckets.assign(static_cast<std::size_t>(nx * ny), {});

        const int n = static_cast<int>(X.size());
        const int n_seg = closed ? n : std::max(0, n - 1);
        for (int s = 0; s < n_seg; ++s)
        {
            const int next = (s + 1) % n;
            const Vec2d d = periodic_displacement(X[s], X[next], domain_len, is_periodic);
            const Vec2d mid = wrap_or_clamp_point({ X[s][0] + 0.5 * d[0], X[s][1] + 0.5 * d[1] }, x_lo, x_up, periodic);
            const int ix = std::max(0, std::min(nx - 1, static_cast<int>(std::floor((mid[0] - x_lo[0]) / cell_size))));
            const int iy = std::max(0, std::min(ny - 1, static_cast<int>(std::floor((mid[1] - x_lo[1]) / cell_size))));
            buckets[static_cast<std::size_t>(ix + nx * iy)].push_back(s);
        }
    }

    void
    query(const Vec2d& pt, const double radius, std::vector<int>& candidates, std::vector<int>& stamp, int mark) const
    {
        candidates.clear();
        const Vec2d p = wrap_or_clamp_point(pt, x_lo, x_up, is_periodic);
        const int ix0 = static_cast<int>(std::floor((p[0] - x_lo[0]) / cell_size));
        const int iy0 = static_cast<int>(std::floor((p[1] - x_lo[1]) / cell_size));
        const int rx = std::max(1, static_cast<int>(std::ceil(radius / cell_size)) + 1);
        const int ry = std::max(1, static_cast<int>(std::ceil(radius / cell_size)) + 1);
        const int dx_min = (2 * rx + 1 >= nx) ? 0 : -rx;
        const int dx_max = (2 * rx + 1 >= nx) ? (nx - 1) : rx;
        const int dy_min = (2 * ry + 1 >= ny) ? 0 : -ry;
        const int dy_max = (2 * ry + 1 >= ny) ? (ny - 1) : ry;

        for (int oy = dy_min; oy <= dy_max; ++oy)
        {
            int jy = (2 * ry + 1 >= ny) ? oy : (iy0 + oy);
            if (is_periodic[1])
            {
                jy = ((jy % ny) + ny) % ny;
            }
            else if (jy < 0 || jy >= ny)
            {
                continue;
            }
            for (int ox = dx_min; ox <= dx_max; ++ox)
            {
                int jx = (2 * rx + 1 >= nx) ? ox : (ix0 + ox);
                if (is_periodic[0])
                {
                    jx = ((jx % nx) + nx) % nx;
                }
                else if (jx < 0 || jx >= nx)
                {
                    continue;
                }
                for (const int seg : buckets[static_cast<std::size_t>(jx + nx * jy)])
                {
                    if (stamp[seg] != mark)
                    {
                        stamp[seg] = mark;
                        candidates.push_back(seg);
                    }
                }
            }
        }
    }
};

// Sec. 3.3 Eqs. (49)-(62): find minimum positive height along N0_unit above lower node X0_i onto upper cubic curve.
inline HeightHit
find_height_from_lower(const Vec2d& X0_i,
                       const Vec2d& T0_unit,
                       const Vec2d& N0_unit,
                       const std::vector<Vec2d>& Xh,
                       const std::vector<Vec2d>& Th_param,
                       const bool upper_closed,
                       const Vec2d& domain_len,
                       const std::array<int, 2>& is_periodic,
                       const double min_height_tol,
                       const double h_search_max,
                       const int max_newton_iters,
                       const double newton_tol,
                       const std::vector<int>& candidate_segs)
{
    HeightHit best;
    const int nh = static_cast<int>(Xh.size());
    if (nh < 2) return best;
    const int n_seg = upper_closed ? nh : (nh - 1);

    const bool use_candidates = !candidate_segs.empty() || h_search_max > 0.0;
    const int count = use_candidates ? static_cast<int>(candidate_segs.size()) : n_seg;
    for (int idx = 0; idx < count; ++idx)
    {
        const int j = use_candidates ? candidate_segs[idx] : idx;
        if (j < 0 || j >= n_seg) continue;
        const int jp = (j + 1) % nh;

        const Vec2d d = periodic_displacement(Xh[j], Xh[jp], domain_len, is_periodic);
        const double denom0 = dot2(d, T0_unit);
        if (std::abs(denom0) <= 1.0e-14 * (norm2(d) + 1.0e-14)) continue;

        const Vec2d r = periodic_displacement(X0_i, Xh[j], domain_len, is_periodic);
        const double s0 = -dot2(r, T0_unit) / denom0;
        if (!std::isfinite(s0) || s0 < -0.5 || s0 > 1.5) continue;

        // Relative cubic coefficients Eq. (54)-(57): X_h,j(s) - X_h,j = a1*s + a2*s^2 + a3*s^3.
        const Vec2d& a1 = Th_param[j];
        const Vec2d& T_j1 = Th_param[jp];
        const Vec2d a2 = { 3.0 * d[0] - 2.0 * a1[0] - T_j1[0], 3.0 * d[1] - 2.0 * a1[1] - T_j1[1] };
        const Vec2d a3 = { a1[0] + T_j1[0] - 2.0 * d[0], a1[1] + T_j1[1] - 2.0 * d[1] };

        double s = std::min(1.0, std::max(0.0, s0));
        bool converged = false;
        const double scale = std::max(1.0, norm2(d));
        for (int it = 0; it < max_newton_iters; ++it)
        {
            const Vec2d rel = { r[0] + s * (a1[0] + s * (a2[0] + s * a3[0])),
                                r[1] + s * (a1[1] + s * (a2[1] + s * a3[1])) };
            const double f = dot2(rel, T0_unit);
            if (std::abs(f) <= newton_tol * scale)
            {
                converged = true;
                break;
            }
            const Vec2d dX_ds = { a1[0] + s * (2.0 * a2[0] + 3.0 * a3[0] * s),
                                  a1[1] + s * (2.0 * a2[1] + 3.0 * a3[1] * s) };
            const double fp = dot2(dX_ds, T0_unit);
            if (std::abs(fp) <= 1.0e-14 * scale) break;
            const double ds = f / fp;
            s -= ds;
            if (!std::isfinite(s) || s < -0.5 || s > 1.5) break;
            if (std::abs(ds) <= newton_tol)
            {
                converged = true;
                break;
            }
        }
        if (!converged || s < -1.0e-9 || s > 1.0 + 1.0e-9) continue;
        s = std::min(1.0, std::max(0.0, s));

        const Vec2d rel = { r[0] + s * (a1[0] + s * (a2[0] + s * a3[0])),
                            r[1] + s * (a1[1] + s * (a2[1] + s * a3[1])) };
        const double h = dot2(rel, N0_unit);
        if (!(h > min_height_tol)) continue;
        if (h_search_max > 0.0 && h > h_search_max) continue;

        if (h < best.h)
        {
            const Vec2d T_s = { a1[0] + s * (2.0 * a2[0] + 3.0 * a3[0] * s),
                                a1[1] + s * (2.0 * a2[1] + 3.0 * a3[1] * s) };
            const double t_norm = norm2(T_s);
            if (!(t_norm > 0.0)) continue;
            Vec2d T_h = { T_s[0] / t_norm, T_s[1] / t_norm };
            Vec2d N_h = right_hand_unit_normal(T_h);
            // Align N_h so it points out of the gap in the same half-space as N0 (region h+).
            if (dot2(N_h, N0_unit) < 0.0)
            {
                T_h[0] = -T_h[0];
                T_h[1] = -T_h[1];
                N_h[0] = -N_h[0];
                N_h[1] = -N_h[1];
            }
            best.found = true;
            best.seg_idx = j;
            best.s = s;
            best.h = h;
            best.X_proj = { X0_i[0] + h * N0_unit[0], X0_i[1] + h * N0_unit[1] };
            best.T_other = T_h;
            best.N_other = N_h;
        }
    }
    return best;
}

// Appendix A Eqs. (A.1)-(A.9): find minimum positive height along lower cubic normal N0(s) below upper node Xh_j.
inline HeightHit
find_height_from_upper(const Vec2d& Xh_j,
                       const Vec2d& Th_param_j,
                       const std::vector<Vec2d>& X0,
                       const std::vector<Vec2d>& T0_param,
                       const bool lower_closed,
                       const int lower_normal_sign,
                       const Vec2d& domain_len,
                       const std::array<int, 2>& is_periodic,
                       const double min_height_tol,
                       const double h_search_max,
                       const int max_newton_iters,
                       const double newton_tol,
                       const std::vector<int>& candidate_segs)
{
    HeightHit best;
    const int n0 = static_cast<int>(X0.size());
    if (n0 < 2) return best;
    const int n_seg = lower_closed ? n0 : (n0 - 1);

    const double th_norm = norm2(Th_param_j);
    if (!(th_norm > 0.0)) return best;
    const Vec2d Th_unit_raw = { Th_param_j[0] / th_norm, Th_param_j[1] / th_norm };
    const Vec2d Nh_unit_raw = right_hand_unit_normal(Th_unit_raw);

    const bool use_candidates = !candidate_segs.empty() || h_search_max > 0.0;
    const int count = use_candidates ? static_cast<int>(candidate_segs.size()) : n_seg;
    for (int idx = 0; idx < count; ++idx)
    {
        const int i = use_candidates ? candidate_segs[idx] : idx;
        if (i < 0 || i >= n_seg) continue;
        const int ip = (i + 1) % n0;

        const Vec2d d = periodic_displacement(X0[i], X0[ip], domain_len, is_periodic);
        const Vec2d q = periodic_displacement(X0[i], Xh_j, domain_len, is_periodic);

        // Quadratic initial guess Eqs. (A.6)-(A.9): as^2 + bs + c = 0.
        const Vec2d& T0_0 = T0_param[i];
        const Vec2d& T0_1 = T0_param[ip];
        const Vec2d dT = { T0_1[0] - T0_0[0], T0_1[1] - T0_0[1] };
        const double qa = dot2(d, dT);
        const double qb = dot2(d, T0_0) - dot2(q, dT);
        const double qc = -dot2(q, T0_0);
        const double s0 = solve_quadratic_robust_negative_branch(qa, qb, qc);
        if (!std::isfinite(s0) || s0 < -0.5 || s0 > 1.5) continue;

        const Vec2d& a1 = T0_0;
        const Vec2d a2 = { 3.0 * d[0] - 2.0 * a1[0] - T0_1[0], 3.0 * d[1] - 2.0 * a1[1] - T0_1[1] };
        const Vec2d a3 = { a1[0] + T0_1[0] - 2.0 * d[0], a1[1] + T0_1[1] - 2.0 * d[1] };

        double s = std::min(1.0, std::max(0.0, s0));
        bool converged = false;
        const double scale = std::max(1.0, dot2(a1, a1));
        for (int it = 0; it < max_newton_iters; ++it)
        {
            const Vec2d rel = { s * (a1[0] + s * (a2[0] + s * a3[0])) - q[0],
                                s * (a1[1] + s * (a2[1] + s * a3[1])) - q[1] };
            const Vec2d Ts = { a1[0] + s * (2.0 * a2[0] + 3.0 * a3[0] * s),
                               a1[1] + s * (2.0 * a2[1] + 3.0 * a3[1] * s) };
            const double g = dot2(rel, Ts);
            if (std::abs(g) <= newton_tol * scale)
            {
                converged = true;
                break;
            }
            const Vec2d dTs = { 2.0 * a2[0] + 6.0 * a3[0] * s, 2.0 * a2[1] + 6.0 * a3[1] * s };
            const double gp = dot2(Ts, Ts) + dot2(rel, dTs);
            if (std::abs(gp) <= 1.0e-14 * scale) break;
            const double ds = g / gp;
            s -= ds;
            if (!std::isfinite(s) || s < -0.5 || s > 1.5) break;
            if (std::abs(ds) <= newton_tol)
            {
                converged = true;
                break;
            }
        }
        if (!converged || s < -1.0e-9 || s > 1.0 + 1.0e-9) continue;
        s = std::min(1.0, std::max(0.0, s));

        const Vec2d Ts = { a1[0] + s * (2.0 * a2[0] + 3.0 * a3[0] * s), a1[1] + s * (2.0 * a2[1] + 3.0 * a3[1] * s) };
        const double ts_norm = norm2(Ts);
        if (!(ts_norm > 0.0)) continue;

        const double sgn = (lower_normal_sign < 0) ? -1.0 : 1.0;
        const Vec2d T0_s = { sgn * Ts[0] / ts_norm, sgn * Ts[1] / ts_norm };
        const Vec2d N0_s = right_hand_unit_normal(T0_s);

        const Vec2d rel = { q[0] - s * (a1[0] + s * (a2[0] + s * a3[0])),
                            q[1] - s * (a1[1] + s * (a2[1] + s * a3[1])) };
        const double h = dot2(rel, N0_s);
        if (!(h > min_height_tol)) continue;
        if (h_search_max > 0.0 && h > h_search_max) continue;

        if (h < best.h)
        {
            Vec2d T_h = Th_unit_raw;
            Vec2d N_h = Nh_unit_raw;
            if (dot2(N_h, N0_s) < 0.0)
            {
                T_h[0] = -T_h[0];
                T_h[1] = -T_h[1];
                N_h[0] = -N_h[0];
                N_h[1] = -N_h[1];
            }
            best.found = true;
            best.seg_idx = i;
            best.s = s;
            best.h = h;
            best.X_proj = { Xh_j[0] - h * N0_s[0], Xh_j[1] - h * N0_s[1] };
            best.T_other = T0_s;
            best.N_other = N0_s;
        }
    }
    return best;
}

// Evaluate Fai & Rycroft (2018) Eq. (6) / Eq. (27): tangential velocity difference (U_h - U_0) . T_0.
inline double
compute_tangential_velocity_diff(const double h,
                                 const double mu,
                                 const Vec2d& T0,
                                 const Vec2d& N0,
                                 const Vec2d& Nh,
                                 const Vec2d& f0_traction,
                                 const Vec2d& fh_traction,
                                 const std::array<double, 4>& grad_u_0m,
                                 const std::array<double, 4>& grad_u_hp)
{
    const double n0_dot_nh = dot2(N0, Nh);
    // Align upper tangent sign with (T0 . Th) = (N0 . Nh) as derived in Eqs. (25)-(27).
    const Vec2d Th_aligned = { (n0_dot_nh >= 0.0 ? 1.0 : -1.0) * Nh[1], (n0_dot_nh >= 0.0 ? -1.0 : 1.0) * Nh[0] };
    const double f0_par = dot2(f0_traction, T0);
    const double fh_par = dot2(fh_traction, Th_aligned);

    // grad_u layout: [du/dx, du/dy, dv/dx, dv/dy].
    const Vec2d d_u_n0_0m = { N0[0] * grad_u_0m[0] + N0[1] * grad_u_0m[1],
                              N0[0] * grad_u_0m[2] + N0[1] * grad_u_0m[3] };
    const Vec2d d_u_n0_hp = { N0[0] * grad_u_hp[0] + N0[1] * grad_u_hp[1],
                              N0[0] * grad_u_hp[2] + N0[1] * grad_u_hp[3] };
    const double outer_deriv_term = dot2(d_u_n0_0m, T0) + dot2(d_u_n0_hp, T0);

    return 0.5 * h * ((n0_dot_nh * n0_dot_nh * fh_par - f0_par) / mu + outer_deriv_term);
}

// Compute Fai & Rycroft (2018) Eq. (7) / Eq. (33) along an ordered array of curve nodes using a compact 3-point
// conservative flux stencil for d_s((h^3/(24 mu)) d_s P_gap) and centered tangential differences.
// Step lengths ds_signed[k] hold signed increments along T_0 from node k to node (k + 1) mod N.
inline void
compute_normal_velocity_diff_1d(const std::vector<bool>& active,
                                const std::vector<double>& h,
                                const std::vector<double>& P_gap,
                                const std::vector<double>& U_avg_par,
                                const std::vector<double>& U_h_par,
                                const std::vector<double>& ds_signed,
                                const bool closed,
                                const double mu,
                                std::vector<double>& delta_U_perp)
{
    const int n = static_cast<int>(h.size());
    delta_U_perp.assign(n, 0.0);
    if (n < 2) return;

    auto wrap_idx = [n](const int k) { return ((k % n) + n) % n; };

    std::vector<double> A(n, 0.0);
    std::vector<double> M(n, 0.0);
    for (int i = 0; i < n; ++i)
    {
        if (!active[i]) continue;
        A[i] = (h[i] * h[i] * h[i]) / (24.0 * mu);
        M[i] = h[i] * U_avg_par[i];
    }

    for (int i = 0; i < n; ++i)
    {
        if (!active[i]) continue;

        const bool has_prev = (closed || i > 0) && active[wrap_idx(i - 1)];
        const bool has_next = (closed || i + 1 < n) && active[wrap_idx(i + 1)];
        if (!has_prev && !has_next) continue;

        const int im = wrap_idx(i - 1);
        const int ip = wrap_idx(i + 1);
        const double ds_m = has_prev ? ds_signed[im] : 0.0;
        const double ds_p = has_next ? ds_signed[i] : 0.0;
        const bool valid_m = has_prev && (std::abs(ds_m) > 1.0e-12);
        const bool valid_p = has_next && (std::abs(ds_p) > 1.0e-12);

        double div_pressure_term = 0.0;
        double dM_ds = 0.0;
        double dh_ds = 0.0;

        if (valid_m && valid_p)
        {
            const double ds_span = ds_m + ds_p;
            if (std::abs(ds_span) > 1.0e-12)
            {
                const double flux_p = 0.5 * (A[i] + A[ip]) * (P_gap[ip] - P_gap[i]) / ds_p;
                const double flux_m = 0.5 * (A[im] + A[i]) * (P_gap[i] - P_gap[im]) / ds_m;
                div_pressure_term = (flux_p - flux_m) / (0.5 * ds_span);

                // Non-uniform second-order centered first derivative at i.
                const double w_p = ds_m / (ds_p * ds_span);
                const double w_m = ds_p / (ds_m * ds_span);
                const double w_c = (ds_p - ds_m) / (ds_p * ds_m);
                dM_ds = w_p * M[ip] + w_c * M[i] - w_m * M[im];
                dh_ds = w_p * h[ip] + w_c * h[i] - w_m * h[im];
            }
        }
        else if (valid_p)
        {
            dM_ds = (M[ip] - M[i]) / ds_p;
            dh_ds = (h[ip] - h[i]) / ds_p;
        }
        else if (valid_m)
        {
            dM_ds = (M[i] - M[im]) / ds_m;
            dh_ds = (h[i] - h[im]) / ds_m;
        }

        delta_U_perp[i] = div_pressure_term - dM_ds + U_h_par[i] * dh_ds;
    }
}

#if (NDIM == 2)
// Evaluate exact 4-point Peskin delta derivatives (grad u^IB, Eq. 63-64) and pressure p^IB at sampling points across
// all MPI ranks by routing each sampling point to the unique owning patch interior.
inline void
evaluate_velocity_gradient_and_pressure_probes(const SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<2>>& hierarchy,
                                               const int u_data_idx,
                                               const int p_data_idx,
                                               const std::vector<Vec2d>& probes,
                                               std::vector<std::array<double, 4>>& grad_u_out,
                                               std::vector<double>& p_out,
                                               std::vector<bool>& valid_out)
{
    const std::size_t n_probes = probes.size();
    grad_u_out.assign(n_probes, { 0.0, 0.0, 0.0, 0.0 });
    p_out.assign(n_probes, 0.0);
    valid_out.assign(n_probes, false);
    if (n_probes == 0) return;

    const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<2>> grid_geom = hierarchy->getGridGeometry();
    TBOX_ASSERT(grid_geom->getDomainIsSingleBox());
    const SAMRAI::hier::Box<2>& coarse_domain = grid_geom->getPhysicalDomain()[0];
    const SAMRAI::hier::IntVector<2>& periodic_shift = grid_geom->getPeriodicShift();
    const double* const dom_x_lo = grid_geom->getXLower();
    const double* const dom_x_up = grid_geom->getXUpper();
    const Vec2d x_lo_dom = { dom_x_lo[0], dom_x_lo[1] };
    const Vec2d x_up_dom = { dom_x_up[0], dom_x_up[1] };
    const std::array<int, 2> is_periodic = { periodic_shift(0) > 0 ? 1 : 0, periodic_shift(1) > 0 ? 1 : 0 };

    std::vector<double> packed_vals(5 * n_probes, 0.0);
    std::vector<int> found_counts(n_probes, 0);

    const int finest_ln = hierarchy->getFinestLevelNumber();
    for (int ln = finest_ln; ln >= 0; --ln)
    {
        const SAMRAI::tbox::Pointer<SAMRAI::hier::PatchLevel<2>> level = hierarchy->getPatchLevel(ln);
        const SAMRAI::hier::IntVector<2>& ratio = level->getRatio();
        SAMRAI::hier::Box<2> level_domain = coarse_domain;
        level_domain.refine(ratio);
        const SAMRAI::hier::Index<2>& dom_lo_idx = level_domain.lower();
        const SAMRAI::hier::Index<2>& dom_up_idx = level_domain.upper();

        bool any_remaining = false;
        for (std::size_t m = 0; m < n_probes; ++m)
        {
            if (found_counts[m] == 0)
            {
                any_remaining = true;
                break;
            }
        }
        if (!any_remaining) break;

        std::vector<int> local_found(n_probes, 0);
        for (SAMRAI::hier::PatchLevel<2>::Iterator p_it(level); p_it; p_it++)
        {
            const SAMRAI::tbox::Pointer<SAMRAI::hier::Patch<2>> patch = level->getPatch(p_it());
            const SAMRAI::hier::Box<2>& patch_box = patch->getBox();
            const SAMRAI::hier::Index<2>& patch_lower = patch_box.lower();
            const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianPatchGeometry<2>> pgeom = patch->getPatchGeometry();
            const double* const x_lower = pgeom->getXLower();
            const double* const dx = pgeom->getDx();

            const SAMRAI::tbox::Pointer<SAMRAI::hier::PatchData<2>> u_patch_data = patch->getPatchData(u_data_idx);
            const SAMRAI::tbox::Pointer<SAMRAI::pdat::SideData<2, double>> u_sc_data = u_patch_data;
            const SAMRAI::tbox::Pointer<SAMRAI::pdat::CellData<2, double>> u_cc_data = u_patch_data;
            const SAMRAI::tbox::Pointer<SAMRAI::pdat::CellData<2, double>> p_cc_data = patch->getPatchData(p_data_idx);
            TBOX_ASSERT(u_sc_data || u_cc_data);
            TBOX_ASSERT(p_cc_data);
            TBOX_ASSERT(u_patch_data->getGhostCellWidth().min() >= 2);
            TBOX_ASSERT(p_cc_data->getGhostCellWidth().min() >= 2);

            for (std::size_t m = 0; m < n_probes; ++m)
            {
                if (found_counts[m] > 0 || local_found[m] > 0) continue;

                const Vec2d X_eval = wrap_or_clamp_point(probes[m], x_lo_dom, x_up_dom, is_periodic);
                SAMRAI::hier::Index<2> i_cell = IBTK::IndexUtilities::getCellIndex(X_eval.data(), grid_geom, ratio);
                for (int d = 0; d < 2; ++d)
                {
                    if (is_periodic[d])
                    {
                        const int n_cells = dom_up_idx(d) - dom_lo_idx(d) + 1;
                        i_cell(d) = dom_lo_idx(d) + (((i_cell(d) - dom_lo_idx(d)) % n_cells) + n_cells) % n_cells;
                    }
                    else
                    {
                        i_cell(d) = std::max(dom_lo_idx(d), std::min(dom_up_idx(d), i_cell(d)));
                    }
                }
                if (!patch_box.contains(i_cell)) continue;

                // Evaluate at the unwrapped location when inside ghost distance of a non-periodic boundary.
                Vec2d X_probe = probes[m];
                for (int d = 0; d < 2; ++d)
                {
                    if (is_periodic[d])
                    {
                        X_probe[d] = X_eval[d];
                    }
                }

                // Interpolate cell-centered pressure via 4-point Peskin kernel.
                const double x_cell_offset = (X_probe[0] - x_lower[0]) / dx[0] - 0.5;
                const double y_cell_offset = (X_probe[1] - x_lower[1]) / dx[1] - 0.5;
                const int i_c0 = patch_lower(0) + static_cast<int>(std::floor(x_cell_offset)) - 1;
                const int j_c0 = patch_lower(1) + static_cast<int>(std::floor(y_cell_offset)) - 1;
                double p_val = 0.0;
                const SAMRAI::hier::Box<2>& p_gbox = p_cc_data->getGhostBox();
                for (int jj = j_c0; jj <= j_c0 + 3; ++jj)
                {
                    const double ry =
                        (static_cast<double>(jj - patch_lower(1)) + 0.5) - (X_probe[1] - x_lower[1]) / dx[1];
                    const double wy = ib_4_delta(ry);
                    if (wy == 0.0) continue;
                    for (int ii = i_c0; ii <= i_c0 + 3; ++ii)
                    {
                        const SAMRAI::hier::Index<2> idx(ii, jj);
                        if (!p_gbox.contains(idx)) continue;
                        const double rx =
                            (static_cast<double>(ii - patch_lower(0)) + 0.5) - (X_probe[0] - x_lower[0]) / dx[0];
                        p_val += (*p_cc_data)(idx)*ib_4_delta(rx) * wy;
                    }
                }

                // Evaluate 2D gradient of velocity via Eq. (63)-(64).
                std::array<double, 4> grad_u = { 0.0, 0.0, 0.0, 0.0 };
                if (u_sc_data)
                {
                    const SAMRAI::hier::Box<2> ux_gbox = u_sc_data->getArrayData(0).getBox();
                    const SAMRAI::hier::Box<2> uy_gbox = u_sc_data->getArrayData(1).getBox();

                    const double x_u_off = (X_probe[0] - x_lower[0]) / dx[0];
                    const double y_u_off = (X_probe[1] - x_lower[1]) / dx[1] - 0.5;
                    const int i_u0 = patch_lower(0) + static_cast<int>(std::floor(x_u_off)) - 1;
                    const int j_u0 = patch_lower(1) + static_cast<int>(std::floor(y_u_off)) - 1;
                    for (int jj = j_u0; jj <= j_u0 + 3; ++jj)
                    {
                        const double ry =
                            (static_cast<double>(jj - patch_lower(1)) + 0.5) - (X_probe[1] - x_lower[1]) / dx[1];
                        const double phi_y = ib_4_delta(ry);
                        const double dphi_y = ib_4_delta_deriv(ry);
                        for (int ii = i_u0; ii <= i_u0 + 3; ++ii)
                        {
                            const SAMRAI::hier::Index<2> sidx(ii, jj);
                            if (!ux_gbox.contains(sidx)) continue;
                            const double rx =
                                static_cast<double>(ii - patch_lower(0)) - (X_probe[0] - x_lower[0]) / dx[0];
                            const double u_val = u_sc_data->getArrayData(0)(sidx, 0);
                            grad_u[0] -= u_val * (ib_4_delta_deriv(rx) / dx[0]) * phi_y;
                            grad_u[1] -= u_val * ib_4_delta(rx) * (dphi_y / dx[1]);
                        }
                    }

                    const double x_v_off = (X_probe[0] - x_lower[0]) / dx[0] - 0.5;
                    const double y_v_off = (X_probe[1] - x_lower[1]) / dx[1];
                    const int i_v0 = patch_lower(0) + static_cast<int>(std::floor(x_v_off)) - 1;
                    const int j_v0 = patch_lower(1) + static_cast<int>(std::floor(y_v_off)) - 1;
                    for (int jj = j_v0; jj <= j_v0 + 3; ++jj)
                    {
                        const double ry = static_cast<double>(jj - patch_lower(1)) - (X_probe[1] - x_lower[1]) / dx[1];
                        const double phi_y = ib_4_delta(ry);
                        const double dphi_y = ib_4_delta_deriv(ry);
                        for (int ii = i_v0; ii <= i_v0 + 3; ++ii)
                        {
                            const SAMRAI::hier::Index<2> sidx(ii, jj);
                            if (!uy_gbox.contains(sidx)) continue;
                            const double rx =
                                (static_cast<double>(ii - patch_lower(0)) + 0.5) - (X_probe[0] - x_lower[0]) / dx[0];
                            const double v_val = u_sc_data->getArrayData(1)(sidx, 0);
                            grad_u[2] -= v_val * (ib_4_delta_deriv(rx) / dx[0]) * phi_y;
                            grad_u[3] -= v_val * ib_4_delta(rx) * (dphi_y / dx[1]);
                        }
                    }
                }
                else
                {
                    const SAMRAI::hier::Box<2>& u_gbox = u_cc_data->getGhostBox();
                    for (int jj = j_c0; jj <= j_c0 + 3; ++jj)
                    {
                        const double ry =
                            (static_cast<double>(jj - patch_lower(1)) + 0.5) - (X_probe[1] - x_lower[1]) / dx[1];
                        const double phi_y = ib_4_delta(ry);
                        const double dphi_y = ib_4_delta_deriv(ry);
                        for (int ii = i_c0; ii <= i_c0 + 3; ++ii)
                        {
                            const SAMRAI::hier::Index<2> idx(ii, jj);
                            if (!u_gbox.contains(idx)) continue;
                            const double rx =
                                (static_cast<double>(ii - patch_lower(0)) + 0.5) - (X_probe[0] - x_lower[0]) / dx[0];
                            const double phi_x = ib_4_delta(rx);
                            const double dphi_x = ib_4_delta_deriv(rx);
                            const double u_val = (*u_cc_data)(idx, 0);
                            const double v_val = (*u_cc_data)(idx, 1);
                            grad_u[0] -= u_val * (dphi_x / dx[0]) * phi_y;
                            grad_u[1] -= u_val * phi_x * (dphi_y / dx[1]);
                            grad_u[2] -= v_val * (dphi_x / dx[0]) * phi_y;
                            grad_u[3] -= v_val * phi_x * (dphi_y / dx[1]);
                        }
                    }
                }

                local_found[m] = 1;
                packed_vals[5 * m + 0] = grad_u[0];
                packed_vals[5 * m + 1] = grad_u[1];
                packed_vals[5 * m + 2] = grad_u[2];
                packed_vals[5 * m + 3] = grad_u[3];
                packed_vals[5 * m + 4] = p_val;
            }
        }

        IBTK::IBTK_MPI::sumReduction(local_found.data(), static_cast<int>(n_probes));
        for (std::size_t m = 0; m < n_probes; ++m)
        {
            found_counts[m] += local_found[m];
        }
    }

    IBTK::IBTK_MPI::sumReduction(packed_vals.data(), static_cast<int>(5 * n_probes));
    for (std::size_t m = 0; m < n_probes; ++m)
    {
        if (found_counts[m] > 0)
        {
            valid_out[m] = true;
            const double inv = 1.0 / static_cast<double>(found_counts[m]);
            grad_u_out[m][0] = packed_vals[5 * m + 0] * inv;
            grad_u_out[m][1] = packed_vals[5 * m + 1] * inv;
            grad_u_out[m][2] = packed_vals[5 * m + 2] * inv;
            grad_u_out[m][3] = packed_vals[5 * m + 3] * inv;
            p_out[m] = packed_vals[5 * m + 4] * inv;
        }
    }
}
#endif // NDIM == 2
} // namespace IBLubrication

/*!
 * \brief Standalone two-dimensional IBMethod subclass implementing the Lubricated Immersed Boundary (LIB) method
 * of Fai & Rycroft (2018), J. Comput. Phys. 356:319-339.
 */
class LubricatedIBMethod : public IBMethod
{
public:
    LubricatedIBMethod(std::string object_name,
                       SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> input_db,
                       const bool register_for_restart = true)
        : IBMethod(std::move(object_name), input_db, register_for_restart)
    {
        const bool from_restart = SAMRAI::tbox::RestartManager::getManager()->isFromRestart();
        if (input_db && !from_restart)
        {
            readLubricationInput(input_db);
        }
        if (from_restart)
        {
            getLubricationFromRestart();
        }
        d_lub_params.validate();
    }

    void setLubricationParameters(const IBLubrication::LubricationParameters& params)
    {
        params.validate();
        d_lub_params = params;
    }

    const IBLubrication::LubricationParameters& getLubricationParameters() const
    {
        return d_lub_params;
    }

    void registerLubricationPair(const IBLubrication::LubricationPair& pair)
    {
        if (pair.lower_normal_sign != 1 && pair.lower_normal_sign != -1)
        {
            TBOX_ERROR(d_object_name << "::registerLubricationPair():\n"
                                     << "  lower_normal_sign must be +1 or -1\n");
        }
        if (pair.lower_structure_id < 0 && pair.lower_structure_name.empty())
        {
            TBOX_ERROR(d_object_name << "::registerLubricationPair():\n"
                                     << "  lower structure requires either name or non-negative id\n");
        }
        if (pair.upper_structure_id < 0 && pair.upper_structure_name.empty())
        {
            TBOX_ERROR(d_object_name << "::registerLubricationPair():\n"
                                     << "  upper structure requires either name or non-negative id\n");
        }
        d_lub_pairs.push_back(pair);
    }

    void clearLubricationPairs()
    {
        d_lub_pairs.clear();
    }

    const std::vector<IBLubrication::LubricationPair>& getLubricationPairs() const
    {
        return d_lub_pairs;
    }

    const IBLubrication::LubricationStats& getLastLubricationStats() const
    {
        return d_last_stats;
    }

    void registerEulerianVariables() override
    {
        IBMethod::registerEulerianVariables();
        if (!d_p_lub_var)
        {
            d_p_lub_var = new SAMRAI::pdat::CellVariable<NDIM, double>(d_object_name + "::p_lub");
            const SAMRAI::hier::IntVector<NDIM> p_ghosts(std::max(d_ghosts.max(), 2));
            registerVariable(d_p_lub_idx,
                             d_p_lub_var,
                             p_ghosts,
                             d_ib_solver->getScratchContext(),
                             /*register_for_restart*/ false);
        }
    }

    void registerEulerianCommunicationAlgorithms() override
    {
        IBMethod::registerEulerianCommunicationAlgorithms();
        TBOX_ASSERT(d_ib_solver);
        SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> hierarchy =
            d_hierarchy ? d_hierarchy : d_ib_solver->getPatchHierarchy();
        TBOX_ASSERT(hierarchy);
        SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<NDIM>> grid_geom = hierarchy->getGridGeometry();

        SAMRAI::tbox::Pointer<SAMRAI::xfer::RefineAlgorithm<NDIM>> p_ghostfill_alg =
            new SAMRAI::xfer::RefineAlgorithm<NDIM>();
        SAMRAI::tbox::Pointer<SAMRAI::xfer::RefineOperator<NDIM>> refine_op =
            grid_geom->lookupRefineOperator(d_p_lub_var, "LINEAR_REFINE");
        p_ghostfill_alg->registerRefine(d_p_lub_idx, d_p_lub_idx, d_p_lub_idx, refine_op);
        std::unique_ptr<SAMRAI::xfer::RefinePatchStrategy<NDIM>> p_phys_bdry_op;
        if (getINSHierarchyIntegrator()->getPressureBoundaryConditions() != nullptr)
        {
            p_phys_bdry_op = std::make_unique<IBTK::CartCellRobinPhysBdryOp>(
                d_p_lub_idx, getINSHierarchyIntegrator()->getPressureBoundaryConditions(), /*homogeneous_bc*/ false);
        }
        else
        {
            p_phys_bdry_op = std::make_unique<IBTK::CartExtrapPhysBdryOp>(d_p_lub_idx, "LINEAR");
        }
        registerGhostfillRefineAlgorithm(d_object_name + "::p_lub", p_ghostfill_alg, std::move(p_phys_bdry_op));

        SAMRAI::tbox::Pointer<SAMRAI::xfer::CoarsenAlgorithm<NDIM>> p_coarsen_alg =
            new SAMRAI::xfer::CoarsenAlgorithm<NDIM>();
        SAMRAI::tbox::Pointer<SAMRAI::xfer::CoarsenOperator<NDIM>> coarsen_op =
            grid_geom->lookupCoarsenOperator(d_p_lub_var, "CONSERVATIVE_COARSEN");
        p_coarsen_alg->registerCoarsen(d_p_lub_idx, d_p_lub_idx, coarsen_op);
        registerCoarsenAlgorithm(d_object_name + "::p_lub::CONSERVATIVE_COARSEN", p_coarsen_alg);
    }

    void putToDatabase(SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> db) override
    {
        IBMethod::putToDatabase(db);
        SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> lub_db = db->putDatabase("lubrication");
        lub_db->putBool("enabled", d_lub_params.enabled);
        lub_db->putDouble("outer_probe_distance_cells", d_lub_params.outer_probe_distance_cells);
        lub_db->putBool("use_cutoff", d_lub_params.use_cutoff);
        lub_db->putDouble("h_cutoff_inner_cells", d_lub_params.h_cutoff_inner_cells);
        lub_db->putDouble("h_cutoff_outer_cells", d_lub_params.h_cutoff_outer_cells);
        lub_db->putDouble("h_search_max_cells", d_lub_params.h_search_max_cells);
        lub_db->putBool("enable_normal_correction", d_lub_params.enable_normal_correction);
        lub_db->putDouble("min_height_tol", d_lub_params.min_height_tol);
        lub_db->putInteger("max_newton_iters", d_lub_params.max_newton_iters);
        lub_db->putDouble("newton_tol", d_lub_params.newton_tol);
        lub_db->putInteger("num_pairs", static_cast<int>(d_lub_pairs.size()));
        for (std::size_t p = 0; p < d_lub_pairs.size(); ++p)
        {
            const std::string pfx = "pair_" + std::to_string(p) + "_";
            lub_db->putString(pfx + "lower_name", d_lub_pairs[p].lower_structure_name);
            lub_db->putString(pfx + "upper_name", d_lub_pairs[p].upper_structure_name);
            lub_db->putInteger(pfx + "lower_id", d_lub_pairs[p].lower_structure_id);
            lub_db->putInteger(pfx + "upper_id", d_lub_pairs[p].upper_structure_id);
            lub_db->putBool(pfx + "lower_closed", d_lub_pairs[p].lower_closed);
            lub_db->putBool(pfx + "upper_closed", d_lub_pairs[p].upper_closed);
            lub_db->putInteger(pfx + "lower_normal_sign", d_lub_pairs[p].lower_normal_sign);
        }
    }

    void interpolateVelocity(
        const int u_data_idx,
        const std::vector<SAMRAI::tbox::Pointer<SAMRAI::xfer::CoarsenSchedule<NDIM>>>& u_synch_scheds,
        const std::vector<SAMRAI::tbox::Pointer<SAMRAI::xfer::RefineSchedule<NDIM>>>& u_ghost_fill_scheds,
        const double data_time) override
    {
        IBMethod::interpolateVelocity(u_data_idx, u_synch_scheds, u_ghost_fill_scheds, data_time);

        if (!d_lub_params.enabled || d_lub_pairs.empty()) return;
        d_lub_params.validate();

#if (NDIM != 2)
        TBOX_ERROR(d_object_name << "::interpolateVelocity():\n"
                                 << "  two-dimensional simulations are required\n");
        return;
#else
        if (d_interp_kernel_fcn != "IB_4")
        {
            TBOX_ERROR(d_object_name << "::interpolateVelocity():\n"
                                     << "  delta_fcn=\"" << d_interp_kernel_fcn
                                     << "\" is not supported; use \"IB_4\"\n");
        }

        INSHierarchyIntegrator* const ins_integrator = getINSHierarchyIntegrator();
        TBOX_ASSERT(ins_integrator);
        const double mu = ins_integrator->getStokesSpecifications()->getMu();
        if (!std::isfinite(mu) || !(mu > 0.0))
        {
            TBOX_ERROR(d_object_name << "::interpolateVelocity():\n"
                                     << "  invalid fluid viscosity mu=" << mu << "\n");
        }

        d_last_stats = IBLubrication::LubricationStats();

        const int coarsest_ln = 0;
        const int finest_ln = d_hierarchy->getFinestLevelNumber();

        // Populate pressure scratch patch data with ghost cells filled.
        SAMRAI::hier::VariableDatabase<NDIM>* var_db = SAMRAI::hier::VariableDatabase<NDIM>::getDatabase();
        const int p_new_idx = var_db->mapVariableAndContextToIndex(ins_integrator->getPressureVariable(),
                                                                   ins_integrator->getNewContext());
        const int p_current_idx = var_db->mapVariableAndContextToIndex(ins_integrator->getPressureVariable(),
                                                                       ins_integrator->getCurrentContext());

        std::vector<bool> deallocate_p_lub(finest_ln + 1, false);
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            SAMRAI::tbox::Pointer<SAMRAI::hier::PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            if (!level->checkAllocated(d_p_lub_idx))
            {
                level->allocatePatchData(d_p_lub_idx, data_time);
                deallocate_p_lub[ln] = true;
            }
            const int p_src_idx = level->checkAllocated(p_new_idx) ? p_new_idx : p_current_idx;
            if (!level->checkAllocated(p_src_idx))
            {
                TBOX_ERROR(d_object_name << "::interpolateVelocity():\n"
                                         << "  pressure patch data is not allocated on level " << ln << "\n");
            }
            for (SAMRAI::hier::PatchLevel<NDIM>::Iterator p_it(level); p_it; p_it++)
            {
                SAMRAI::tbox::Pointer<SAMRAI::hier::Patch<NDIM>> patch = level->getPatch(p_it());
                SAMRAI::tbox::Pointer<SAMRAI::pdat::CellData<NDIM, double>> dst = patch->getPatchData(d_p_lub_idx);
                SAMRAI::tbox::Pointer<SAMRAI::pdat::CellData<NDIM, double>> src = patch->getPatchData(p_src_idx);
                dst->copy(*src);
            }
        }

        const auto& p_coarsen_scheds = getCoarsenSchedules(d_object_name + "::p_lub::CONSERVATIVE_COARSEN");
        for (int ln = finest_ln; ln > coarsest_ln; --ln)
        {
            if (ln < static_cast<int>(p_coarsen_scheds.size()) && p_coarsen_scheds[ln])
            {
                p_coarsen_scheds[ln]->coarsenData();
            }
        }
        const auto& p_ghost_scheds = getGhostfillRefineSchedules(d_object_name + "::p_lub");
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            if (ln < static_cast<int>(p_ghost_scheds.size()) && p_ghost_scheds[ln])
            {
                p_ghost_scheds[ln]->fillData(data_time);
            }
        }

        std::vector<SAMRAI::tbox::Pointer<IBTK::LData>>*U_data = nullptr, *X_LE_data = nullptr;
        bool* X_LE_needs_ghost_fill = nullptr;
        getVelocityData(&U_data, data_time);
        getLECouplingPositionData(&X_LE_data, &X_LE_needs_ghost_fill, data_time);
        TBOX_ASSERT(U_data && X_LE_data);

        const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<NDIM>> grid_geom =
            d_hierarchy->getGridGeometry();
        const double* const x_lo_raw = grid_geom->getXLower();
        const double* const x_up_raw = grid_geom->getXUpper();
        const SAMRAI::hier::IntVector<NDIM>& periodic_shift = grid_geom->getPeriodicShift();
        const IBLubrication::Vec2d x_lo_dom = { x_lo_raw[0], x_lo_raw[1] };
        const IBLubrication::Vec2d x_up_dom = { x_up_raw[0], x_up_raw[1] };
        const IBLubrication::Vec2d domain_len = { x_up_raw[0] - x_lo_raw[0], x_up_raw[1] - x_lo_raw[1] };
        const std::array<int, 2> is_periodic = { periodic_shift(0) > 0 ? 1 : 0, periodic_shift(1) > 0 ? 1 : 0 };
        const double* const coarse_dx = grid_geom->getDx();

        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;

            SAMRAI::tbox::Pointer<SAMRAI::hier::PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            const SAMRAI::hier::IntVector<NDIM>& ratio = level->getRatio();
            const double dx_min = std::min(coarse_dx[0] / ratio(0), coarse_dx[1] / ratio(1));
            const double dx_max = std::max(coarse_dx[0] / ratio(0), coarse_dx[1] / ratio(1));
            const double delta_outer = d_lub_params.outer_probe_distance_cells * dx_max;
            const double h_search_max = d_lub_params.h_search_max_cells * dx_max;
            const double h_cut_inner = d_lub_params.h_cutoff_inner_cells * dx_max;
            const double h_cut_outer = d_lub_params.h_cutoff_outer_cells * dx_max;

            // Evaluate current Lagrangian force at (X_LE, U_IB, data_time) into a temporary LData without altering
            // IBMethod's internal force arrays.
            SAMRAI::tbox::Pointer<IBTK::LData> F_tmp =
                d_l_data_manager->createLData("F_lub_tmp", ln, NDIM, /*maintain_data*/ false);
            PetscErrorCode ierr = VecSet(F_tmp->getVec(), 0.0);
            IBTK_CHKERRQ(ierr);
            if (d_ib_force_fcn)
            {
                d_ib_force_fcn->computeLagrangianForce(
                    F_tmp, (*X_LE_data)[ln], (*U_data)[ln], d_hierarchy, ln, data_time, d_l_data_manager);
            }

            const std::vector<int> all_ids = d_l_data_manager->getLagrangianStructureIDs(ln);
            const SAMRAI::tbox::Pointer<IBTK::LMesh> mesh = d_l_data_manager->getLMesh(ln);
            const std::vector<IBTK::LNode*>& local_nodes = mesh->getLocalNodes();

            const unsigned int n_global_nodes = d_l_data_manager->getNumberOfNodes(ln);
            std::vector<double> global_X_U_F(static_cast<std::size_t>(6 * n_global_nodes), 0.0);
            {
                const double* const X_arr = (*X_LE_data)[ln]->getLocalFormVecArray()->data();
                const double* const U_arr = (*U_data)[ln]->getLocalFormVecArray()->data();
                const double* const F_arr = F_tmp->getLocalFormVecArray()->data();
                for (const IBTK::LNode* node : local_nodes)
                {
                    const int lag_idx = node->getLagrangianIndex();
                    const int loc_idx = node->getLocalPETScIndex();
                    const std::size_t base = static_cast<std::size_t>(6 * lag_idx);
                    global_X_U_F[base + 0] = X_arr[2 * loc_idx + 0];
                    global_X_U_F[base + 1] = X_arr[2 * loc_idx + 1];
                    global_X_U_F[base + 2] = U_arr[2 * loc_idx + 0];
                    global_X_U_F[base + 3] = U_arr[2 * loc_idx + 1];
                    global_X_U_F[base + 4] = F_arr[2 * loc_idx + 0];
                    global_X_U_F[base + 5] = F_arr[2 * loc_idx + 1];
                }
                (*X_LE_data)[ln]->restoreArrays();
                (*U_data)[ln]->restoreArrays();
                F_tmp->restoreArrays();
                IBTK::IBTK_MPI::sumReduction(global_X_U_F.data(), static_cast<int>(global_X_U_F.size()));
            }

            std::vector<IBLubrication::Vec2d> delta_U_accum(n_global_nodes, { 0.0, 0.0 });
            std::vector<double> weight_accum(n_global_nodes, 0.0);

            for (const IBLubrication::LubricationPair& pair : d_lub_pairs)
            {
                const int lower_id = (pair.lower_structure_id >= 0) ?
                                         pair.lower_structure_id :
                                         d_l_data_manager->getLagrangianStructureID(pair.lower_structure_name, ln);
                const int upper_id = (pair.upper_structure_id >= 0) ?
                                         pair.upper_structure_id :
                                         d_l_data_manager->getLagrangianStructureID(pair.upper_structure_name, ln);
                if (lower_id < 0 || upper_id < 0 || lower_id == upper_id) continue;
                if (std::find(all_ids.begin(), all_ids.end(), lower_id) == all_ids.end() ||
                    std::find(all_ids.begin(), all_ids.end(), upper_id) == all_ids.end())
                {
                    continue;
                }
                if (!d_l_data_manager->getLagrangianStructureIsActivated(lower_id, ln) ||
                    !d_l_data_manager->getLagrangianStructureIsActivated(upper_id, ln))
                {
                    continue;
                }

                const std::pair<int, int> lower_range =
                    d_l_data_manager->getLagrangianStructureIndexRange(lower_id, ln);
                const std::pair<int, int> upper_range =
                    d_l_data_manager->getLagrangianStructureIndexRange(upper_id, ln);
                const int n0 = lower_range.second - lower_range.first;
                const int nh = upper_range.second - upper_range.first;
                if (n0 < 2 || nh < 2) continue;

                auto extract_curve = [&](const std::pair<int, int>& range,
                                         const bool closed,
                                         std::vector<IBLubrication::Vec2d>& X,
                                         std::vector<IBLubrication::Vec2d>& U_ib,
                                         std::vector<IBLubrication::Vec2d>& F_nodal,
                                         std::vector<IBLubrication::Vec2d>& f_trac,
                                         std::vector<IBLubrication::Vec2d>& T_param,
                                         std::vector<double>& ds_edge,
                                         std::vector<double>& ds_node,
                                         std::vector<IBLubrication::Vec2d>& dU,
                                         std::vector<IBLubrication::Vec2d>& df)
                {
                    const int count = range.second - range.first;
                    X.resize(count);
                    U_ib.resize(count);
                    F_nodal.resize(count);
                    f_trac.resize(count);
                    for (int k = 0; k < count; ++k)
                    {
                        const std::size_t base = static_cast<std::size_t>(6 * (range.first + k));
                        X[k] = { global_X_U_F[base + 0], global_X_U_F[base + 1] };
                        U_ib[k] = { global_X_U_F[base + 2], global_X_U_F[base + 3] };
                        F_nodal[k] = { global_X_U_F[base + 4], global_X_U_F[base + 5] };
                    }
                    IBLubrication::compute_curve_geometry(
                        X, closed, domain_len, is_periodic, T_param, ds_edge, ds_node);
                    for (int k = 0; k < count; ++k)
                    {
                        const double inv_ds = (ds_node[k] > 0.0) ? (1.0 / ds_node[k]) : 0.0;
                        f_trac[k] = { F_nodal[k][0] * inv_ds, F_nodal[k][1] * inv_ds };
                    }
                    dU = IBLubrication::compute_cubic_hermite_derivatives(U_ib, ds_edge, closed);
                    df = IBLubrication::compute_cubic_hermite_derivatives(f_trac, ds_edge, closed);
                };

                std::vector<IBLubrication::Vec2d> X0, U0_ib, F0_nodal, f0_trac, T0_param, dU0, df0;
                std::vector<double> ds0_edge, ds0_node;
                extract_curve(lower_range,
                              pair.lower_closed,
                              X0,
                              U0_ib,
                              F0_nodal,
                              f0_trac,
                              T0_param,
                              ds0_edge,
                              ds0_node,
                              dU0,
                              df0);

                std::vector<IBLubrication::Vec2d> Xh, Uh_ib, Fh_nodal, fh_trac, Th_param, dUh, dfh;
                std::vector<double> dsh_edge, dsh_node;
                extract_curve(upper_range,
                              pair.upper_closed,
                              Xh,
                              Uh_ib,
                              Fh_nodal,
                              fh_trac,
                              Th_param,
                              dsh_edge,
                              dsh_node,
                              dUh,
                              dfh);

                // Precompute lower unit frames.
                const double sgn = (pair.lower_normal_sign < 0) ? -1.0 : 1.0;
                std::vector<IBLubrication::Vec2d> T0_unit(n0, { 1.0, 0.0 }), N0_unit(n0, { 0.0, 1.0 });
                for (int i = 0; i < n0; ++i)
                {
                    const double tn = IBLubrication::norm2(T0_param[i]);
                    if (tn > 0.0)
                    {
                        T0_unit[i] = { sgn * T0_param[i][0] / tn, sgn * T0_param[i][1] / tn };
                        N0_unit[i] = IBLubrication::right_hand_unit_normal(T0_unit[i]);
                    }
                }

                // Optional spatial hashes when h_search_max > 0.
                IBLubrication::SegmentSpatialHash lower_hash, upper_hash;
                std::vector<int> cand_buf, stamp0, stamph;
                if (h_search_max > 0.0)
                {
                    const double bin_sz = std::max(dx_max, 0.5 * h_search_max);
                    lower_hash.build(X0, pair.lower_closed, x_lo_dom, x_up_dom, is_periodic, bin_sz);
                    upper_hash.build(Xh, pair.upper_closed, x_lo_dom, x_up_dom, is_periodic, bin_sz);
                    stamp0.assign(n0, 0);
                    stamph.assign(nh, 0);
                }

                // 1) Compute heights above each lower node (Sec. 3.3).
                std::vector<IBLubrication::HeightHit> lower_hits(n0);
                int stamp_counter = 1;
                for (int i = 0; i < n0; ++i)
                {
                    if (h_search_max > 0.0)
                    {
                        upper_hash.query(X0[i], h_search_max + dx_max, cand_buf, stamph, stamp_counter++);
                    }
                    lower_hits[i] = IBLubrication::find_height_from_lower(X0[i],
                                                                          T0_unit[i],
                                                                          N0_unit[i],
                                                                          Xh,
                                                                          Th_param,
                                                                          pair.upper_closed,
                                                                          domain_len,
                                                                          is_periodic,
                                                                          d_lub_params.min_height_tol,
                                                                          h_search_max,
                                                                          d_lub_params.max_newton_iters,
                                                                          d_lub_params.newton_tol,
                                                                          cand_buf);
                }

                // 2) Compute heights below each upper node (Appendix A).
                std::vector<IBLubrication::HeightHit> upper_hits(nh);
                for (int j = 0; j < nh; ++j)
                {
                    if (h_search_max > 0.0)
                    {
                        lower_hash.query(Xh[j], h_search_max + dx_max, cand_buf, stamp0, stamp_counter++);
                    }
                    upper_hits[j] = IBLubrication::find_height_from_upper(Xh[j],
                                                                          Th_param[j],
                                                                          X0,
                                                                          T0_param,
                                                                          pair.lower_closed,
                                                                          pair.lower_normal_sign,
                                                                          domain_len,
                                                                          is_periodic,
                                                                          d_lub_params.min_height_tol,
                                                                          h_search_max,
                                                                          d_lub_params.max_newton_iters,
                                                                          d_lub_params.newton_tol,
                                                                          cand_buf);
                }

                // 3) Batch all outer evaluations into a single MPI collective call.
                std::vector<IBLubrication::Vec2d> probes;
                probes.reserve(static_cast<std::size_t>(2 * (n0 + nh)));
                std::vector<int> lower_probe_0m(n0, -1), lower_probe_hp(n0, -1);
                std::vector<int> upper_probe_0m(nh, -1), upper_probe_hp(nh, -1);

                for (int i = 0; i < n0; ++i)
                {
                    if (!lower_hits[i].found) continue;
                    lower_probe_0m[i] = static_cast<int>(probes.size());
                    probes.push_back(
                        { X0[i][0] - delta_outer * N0_unit[i][0], X0[i][1] - delta_outer * N0_unit[i][1] });
                    lower_probe_hp[i] = static_cast<int>(probes.size());
                    probes.push_back({ lower_hits[i].X_proj[0] + delta_outer * lower_hits[i].N_other[0],
                                       lower_hits[i].X_proj[1] + delta_outer * lower_hits[i].N_other[1] });
                }
                for (int j = 0; j < nh; ++j)
                {
                    if (!upper_hits[j].found) continue;
                    const double th_n = IBLubrication::norm2(Th_param[j]);
                    IBLubrication::Vec2d Th_j = { Th_param[j][0] / th_n, Th_param[j][1] / th_n };
                    IBLubrication::Vec2d Nh_j = IBLubrication::right_hand_unit_normal(Th_j);
                    if (IBLubrication::dot2(Nh_j, upper_hits[j].N_other) < 0.0)
                    {
                        Nh_j[0] = -Nh_j[0];
                        Nh_j[1] = -Nh_j[1];
                    }
                    upper_probe_0m[j] = static_cast<int>(probes.size());
                    probes.push_back({ upper_hits[j].X_proj[0] - delta_outer * upper_hits[j].N_other[0],
                                       upper_hits[j].X_proj[1] - delta_outer * upper_hits[j].N_other[1] });
                    upper_probe_hp[j] = static_cast<int>(probes.size());
                    probes.push_back({ Xh[j][0] + delta_outer * Nh_j[0], Xh[j][1] + delta_outer * Nh_j[1] });
                }

                std::vector<std::array<double, 4>> grad_u_probes;
                std::vector<double> p_probes;
                std::vector<bool> probe_valid;
                IBLubrication::evaluate_velocity_gradient_and_pressure_probes(
                    d_hierarchy, u_data_idx, d_p_lub_idx, probes, grad_u_probes, p_probes, probe_valid);

                auto get_weight = [&](const double h_val) -> double
                {
                    if (d_lub_params.use_cutoff)
                    {
                        return IBLubrication::smooth_cutoff_weight(h_val, h_cut_inner, h_cut_outer);
                    }
                    return 1.0;
                };

                // 4) Solve Eqs. (5)-(7) at lower nodes.
                std::vector<bool> active_low(n0, false);
                std::vector<double> h_low(n0, 0.0), P_low(n0, 0.0), U_avg_par_low(n0, 0.0), Uh_par_low(n0, 0.0);
                std::vector<double> dU_par_low(n0, 0.0), dU_perp_low(n0, 0.0), ds_signed_low(n0, 0.0);
                std::vector<IBLubrication::Vec2d> U_h_ib_at_low(n0, { 0.0, 0.0 });

                for (int i = 0; i < n0; ++i)
                {
                    ds_signed_low[i] = (i < static_cast<int>(ds0_edge.size())) ? (sgn * ds0_edge[i]) : 0.0;
                    const auto& hit = lower_hits[i];
                    if (!hit.found) continue;
                    const int p0 = lower_probe_0m[i];
                    const int ph = lower_probe_hp[i];
                    if (!probe_valid[p0] || !probe_valid[ph]) continue;

                    const int jp = (hit.seg_idx + 1) % nh;
                    const IBLubrication::Vec2d Uh_ib_s = IBLubrication::eval_cubic_hermite(
                        Uh_ib[hit.seg_idx], Uh_ib[jp], dUh[hit.seg_idx], dUh[jp], hit.s);
                    const IBLubrication::Vec2d fh_trac_s = IBLubrication::eval_cubic_hermite(
                        fh_trac[hit.seg_idx], fh_trac[jp], dfh[hit.seg_idx], dfh[jp], hit.s);

                    U_h_ib_at_low[i] = Uh_ib_s;
                    const IBLubrication::Vec2d U_sum_s = { Uh_ib_s[0] + U0_ib[i][0], Uh_ib_s[1] + U0_ib[i][1] };
                    const double u_sum_par = IBLubrication::dot2(U_sum_s, T0_unit[i]);
                    const double dU_par = IBLubrication::compute_tangential_velocity_diff(hit.h,
                                                                                          mu,
                                                                                          T0_unit[i],
                                                                                          N0_unit[i],
                                                                                          hit.N_other,
                                                                                          f0_trac[i],
                                                                                          fh_trac_s,
                                                                                          grad_u_probes[p0],
                                                                                          grad_u_probes[ph]);

                    active_low[i] = true;
                    h_low[i] = hit.h;
                    dU_par_low[i] = dU_par;
                    U_avg_par_low[i] = 0.5 * u_sum_par;
                    Uh_par_low[i] = 0.5 * (u_sum_par + dU_par);
                    const double f0_perp = IBLubrication::dot2(f0_trac[i], N0_unit[i]);
                    const double fh_perp = IBLubrication::dot2(fh_trac_s, hit.N_other);
                    P_low[i] = f0_perp - fh_perp + p_probes[ph] + p_probes[p0];
                }

                if (d_lub_params.enable_normal_correction)
                {
                    IBLubrication::compute_normal_velocity_diff_1d(active_low,
                                                                   h_low,
                                                                   P_low,
                                                                   U_avg_par_low,
                                                                   Uh_par_low,
                                                                   ds_signed_low,
                                                                   pair.lower_closed,
                                                                   mu,
                                                                   dU_perp_low);
                }

                for (int i = 0; i < n0; ++i)
                {
                    if (!active_low[i]) continue;
                    const double w = get_weight(h_low[i]);
                    if (!(w > 0.0)) continue;

                    const IBLubrication::Vec2d& Uh_ib_s = U_h_ib_at_low[i];
                    const double u0_ib_par = IBLubrication::dot2(U0_ib[i], T0_unit[i]);
                    const double uh_ib_par = IBLubrication::dot2(Uh_ib_s, T0_unit[i]);
                    const double corr_par = 0.5 * (uh_ib_par - u0_ib_par - dU_par_low[i]);

                    double corr_perp = 0.0;
                    if (d_lub_params.enable_normal_correction)
                    {
                        const double u0_ib_perp = IBLubrication::dot2(U0_ib[i], N0_unit[i]);
                        const double uh_ib_perp = IBLubrication::dot2(Uh_ib_s, N0_unit[i]);
                        corr_perp = 0.5 * (uh_ib_perp - u0_ib_perp - dU_perp_low[i]);
                    }

                    const int gid = lower_range.first + i;
                    delta_U_accum[gid][0] += w * (corr_par * T0_unit[i][0] + corr_perp * N0_unit[i][0]);
                    delta_U_accum[gid][1] += w * (corr_par * T0_unit[i][1] + corr_perp * N0_unit[i][1]);
                    weight_accum[gid] += w;
                    d_last_stats.min_height = std::min(d_last_stats.min_height, h_low[i]);
                    d_last_stats.max_height = std::max(d_last_stats.max_height, h_low[i]);
                    ++d_last_stats.num_active_lower_nodes;
                }

                // 5) Solve Eqs. (5)-(7) at upper nodes (Appendix A).
                std::vector<bool> active_up(nh, false);
                std::vector<double> h_up(nh, 0.0), P_up(nh, 0.0), U_avg_par_up(nh, 0.0), Uh_par_up(nh, 0.0);
                std::vector<double> dU_par_up(nh, 0.0), dU_perp_up(nh, 0.0), ds_signed_up(nh, 0.0);
                std::vector<IBLubrication::Vec2d> U0_ib_at_up(nh, { 0.0, 0.0 });
                std::vector<IBLubrication::Vec2d> Nh_aligned_up(nh, { 0.0, 1.0 });

                for (int j = 0; j < nh; ++j)
                {
                    const auto& hit = upper_hits[j];
                    if (!hit.found) continue;
                    const int p0 = upper_probe_0m[j];
                    const int ph = upper_probe_hp[j];
                    if (!probe_valid[p0] || !probe_valid[ph]) continue;

                    const int jp = (j + 1) % nh;
                    if (upper_hits[jp].found && (pair.upper_closed || j + 1 < nh))
                    {
                        const IBLubrication::Vec2d disp0 = IBLubrication::periodic_displacement(
                            hit.X_proj, upper_hits[jp].X_proj, domain_len, is_periodic);
                        const double ds_proj = IBLubrication::dot2(disp0, hit.T_other);
                        if (std::abs(ds_proj) > 1.0e-12 * dx_min)
                        {
                            ds_signed_up[j] = ds_proj;
                        }
                    }

                    const int ip = (hit.seg_idx + 1) % n0;
                    const IBLubrication::Vec2d U0_ib_s = IBLubrication::eval_cubic_hermite(
                        U0_ib[hit.seg_idx], U0_ib[ip], dU0[hit.seg_idx], dU0[ip], hit.s);
                    const IBLubrication::Vec2d f0_trac_s = IBLubrication::eval_cubic_hermite(
                        f0_trac[hit.seg_idx], f0_trac[ip], df0[hit.seg_idx], df0[ip], hit.s);

                    const double th_n = IBLubrication::norm2(Th_param[j]);
                    IBLubrication::Vec2d Th_j = { Th_param[j][0] / th_n, Th_param[j][1] / th_n };
                    IBLubrication::Vec2d Nh_j = IBLubrication::right_hand_unit_normal(Th_j);
                    if (IBLubrication::dot2(Nh_j, hit.N_other) < 0.0)
                    {
                        Nh_j[0] = -Nh_j[0];
                        Nh_j[1] = -Nh_j[1];
                    }

                    U0_ib_at_up[j] = U0_ib_s;
                    Nh_aligned_up[j] = Nh_j;
                    const IBLubrication::Vec2d U_sum_s = { Uh_ib[j][0] + U0_ib_s[0], Uh_ib[j][1] + U0_ib_s[1] };
                    const double u_sum_par = IBLubrication::dot2(U_sum_s, hit.T_other);
                    const double dU_par = IBLubrication::compute_tangential_velocity_diff(hit.h,
                                                                                          mu,
                                                                                          hit.T_other,
                                                                                          hit.N_other,
                                                                                          Nh_j,
                                                                                          f0_trac_s,
                                                                                          fh_trac[j],
                                                                                          grad_u_probes[p0],
                                                                                          grad_u_probes[ph]);

                    active_up[j] = true;
                    h_up[j] = hit.h;
                    dU_par_up[j] = dU_par;
                    U_avg_par_up[j] = 0.5 * u_sum_par;
                    Uh_par_up[j] = 0.5 * (u_sum_par + dU_par);
                    const double f0_perp = IBLubrication::dot2(f0_trac_s, hit.N_other);
                    const double fh_perp = IBLubrication::dot2(fh_trac[j], Nh_j);
                    P_up[j] = f0_perp - fh_perp + p_probes[ph] + p_probes[p0];
                }

                if (d_lub_params.enable_normal_correction)
                {
                    IBLubrication::compute_normal_velocity_diff_1d(active_up,
                                                                   h_up,
                                                                   P_up,
                                                                   U_avg_par_up,
                                                                   Uh_par_up,
                                                                   ds_signed_up,
                                                                   pair.upper_closed,
                                                                   mu,
                                                                   dU_perp_up);
                }

                for (int j = 0; j < nh; ++j)
                {
                    if (!active_up[j]) continue;
                    const double w = get_weight(h_up[j]);
                    if (!(w > 0.0)) continue;

                    const auto& hit = upper_hits[j];
                    const IBLubrication::Vec2d& U0_ib_s = U0_ib_at_up[j];
                    const double u0_ib_par = IBLubrication::dot2(U0_ib_s, hit.T_other);
                    const double uh_ib_par = IBLubrication::dot2(Uh_ib[j], hit.T_other);
                    const double corr_par = 0.5 * (u0_ib_par - uh_ib_par + dU_par_up[j]);

                    double corr_perp = 0.0;
                    if (d_lub_params.enable_normal_correction)
                    {
                        const double u0_ib_perp = IBLubrication::dot2(U0_ib_s, hit.N_other);
                        const double uh_ib_perp = IBLubrication::dot2(Uh_ib[j], hit.N_other);
                        corr_perp = 0.5 * (u0_ib_perp - uh_ib_perp + dU_perp_up[j]);
                    }

                    const int gid = upper_range.first + j;
                    delta_U_accum[gid][0] += w * (corr_par * hit.T_other[0] + corr_perp * hit.N_other[0]);
                    delta_U_accum[gid][1] += w * (corr_par * hit.T_other[1] + corr_perp * hit.N_other[1]);
                    weight_accum[gid] += w;
                    d_last_stats.min_height = std::min(d_last_stats.min_height, h_up[j]);
                    d_last_stats.max_height = std::max(d_last_stats.max_height, h_up[j]);
                    ++d_last_stats.num_active_upper_nodes;
                }
            }

            // Apply accumulated corrections to locally owned PETSc entries.
            double* const U_arr = (*U_data)[ln]->getLocalFormVecArray()->data();
            for (const IBTK::LNode* node : local_nodes)
            {
                const int lag_idx = node->getLagrangianIndex();
                const int loc_idx = node->getLocalPETScIndex();
                const double w_sum = weight_accum[lag_idx];
                if (!(w_sum > 0.0)) continue;
                const double scale = (w_sum > 1.0) ? (1.0 / w_sum) : 1.0;
                U_arr[2 * loc_idx + 0] += delta_U_accum[lag_idx][0] * scale;
                U_arr[2 * loc_idx + 1] += delta_U_accum[lag_idx][1] * scale;
            }
            (*U_data)[ln]->restoreArrays();
        }

        if (d_last_stats.num_active_lower_nodes == 0 && d_last_stats.num_active_upper_nodes == 0)
        {
            d_last_stats.min_height = 0.0;
        }

        resetAnchorPointValues(*U_data, coarsest_ln, finest_ln);
        if (!IBTK::rel_equal_eps(data_time, d_half_time))
        {
            std::vector<SAMRAI::tbox::Pointer<IBTK::LData>>* U_half_data = nullptr;
            getVelocityData(&U_half_data, d_half_time);
            reinitMidpointData(d_U_current_data, d_U_new_data, *U_half_data);
        }

        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            if (deallocate_p_lub[ln])
            {
                d_hierarchy->getPatchLevel(ln)->deallocatePatchData(d_p_lub_idx);
            }
        }
#endif
    }

private:
    void readLubricationInput(const SAMRAI::tbox::Pointer<SAMRAI::tbox::Database>& db)
    {
        if (db->keyExists("enable_lubrication")) d_lub_params.enabled = db->getBool("enable_lubrication");
        if (db->keyExists("outer_probe_distance_cells"))
            d_lub_params.outer_probe_distance_cells = db->getDouble("outer_probe_distance_cells");
        if (db->keyExists("use_cutoff")) d_lub_params.use_cutoff = db->getBool("use_cutoff");
        if (db->keyExists("h_cutoff_inner_cells"))
            d_lub_params.h_cutoff_inner_cells = db->getDouble("h_cutoff_inner_cells");
        if (db->keyExists("h_cutoff_outer_cells"))
            d_lub_params.h_cutoff_outer_cells = db->getDouble("h_cutoff_outer_cells");
        if (db->keyExists("h_search_max_cells")) d_lub_params.h_search_max_cells = db->getDouble("h_search_max_cells");
        if (db->keyExists("enable_normal_correction"))
            d_lub_params.enable_normal_correction = db->getBool("enable_normal_correction");
        if (db->keyExists("min_height_tol")) d_lub_params.min_height_tol = db->getDouble("min_height_tol");
        if (db->keyExists("max_newton_iters")) d_lub_params.max_newton_iters = db->getInteger("max_newton_iters");
        if (db->keyExists("newton_tol")) d_lub_params.newton_tol = db->getDouble("newton_tol");
    }

    void getLubricationFromRestart()
    {
        SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> restart_db =
            SAMRAI::tbox::RestartManager::getManager()->getRootDatabase();
        if (!restart_db->isDatabase(d_object_name)) return;
        SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> obj_db = restart_db->getDatabase(d_object_name);
        if (!obj_db->isDatabase("lubrication")) return;
        SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> lub_db = obj_db->getDatabase("lubrication");
        d_lub_params.enabled = lub_db->getBool("enabled");
        d_lub_params.outer_probe_distance_cells = lub_db->getDouble("outer_probe_distance_cells");
        d_lub_params.use_cutoff = lub_db->getBool("use_cutoff");
        d_lub_params.h_cutoff_inner_cells = lub_db->getDouble("h_cutoff_inner_cells");
        d_lub_params.h_cutoff_outer_cells = lub_db->getDouble("h_cutoff_outer_cells");
        d_lub_params.h_search_max_cells = lub_db->getDouble("h_search_max_cells");
        d_lub_params.enable_normal_correction = lub_db->getBool("enable_normal_correction");
        d_lub_params.min_height_tol = lub_db->getDouble("min_height_tol");
        d_lub_params.max_newton_iters = lub_db->getInteger("max_newton_iters");
        d_lub_params.newton_tol = lub_db->getDouble("newton_tol");
        const int num_pairs = lub_db->getInteger("num_pairs");
        d_lub_pairs.resize(num_pairs);
        for (int p = 0; p < num_pairs; ++p)
        {
            const std::string pfx = "pair_" + std::to_string(p) + "_";
            d_lub_pairs[p].lower_structure_name = lub_db->getString(pfx + "lower_name");
            d_lub_pairs[p].upper_structure_name = lub_db->getString(pfx + "upper_name");
            d_lub_pairs[p].lower_structure_id = lub_db->getInteger(pfx + "lower_id");
            d_lub_pairs[p].upper_structure_id = lub_db->getInteger(pfx + "upper_id");
            d_lub_pairs[p].lower_closed = lub_db->getBool(pfx + "lower_closed");
            d_lub_pairs[p].upper_closed = lub_db->getBool(pfx + "upper_closed");
            d_lub_pairs[p].lower_normal_sign = lub_db->getInteger(pfx + "lower_normal_sign");
        }
    }

    IBLubrication::LubricationParameters d_lub_params;
    std::vector<IBLubrication::LubricationPair> d_lub_pairs;
    IBLubrication::LubricationStats d_last_stats;
    SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> d_p_lub_var;
    int d_p_lub_idx = IBTK::invalid_index;
};
} // namespace IBAMR

#endif // included_IBAMR_IBLubrication
