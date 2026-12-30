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

#ifndef included_IBAMR_IBLubrication3d
#define included_IBAMR_IBLubrication3d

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
/*!
 * Geometry kernels and thin-film operators for the three-dimensional extension of the lubricated immersed boundary
 * method of Fai & Rycroft (2018). The physical model is the direct extension of their Eqs. (5)-(7), (27), and (33)
 * to a two-dimensional gap surface. The bicubic Hermite surface patches and the logical-grid surface operators are a
 * new three-dimensional numerical choice that is not part of the 2018 paper.
 */
namespace IBLubrication3d
{
using Vec3d = std::array<double, 3>;

/*!
 * Velocity gradient stored row by row: entry 3 * i + j contains du_i / dx_j.
 */
using Mat3d = std::array<double, 9>;

struct LubricationParameters
{
    bool enabled = true;
    // Fai & Rycroft (2018) Sec. 3.4 recommends outer velocity derivatives at 2-4 gridpoints from the boundary.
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
            TBOX_ERROR("IBAMR::IBLubrication3d::LubricationParameters::validate():\n"
                       << "  outer_probe_distance_cells=" << outer_probe_distance_cells << " must be finite and > 0\n");
        }
        if (!std::isfinite(h_cutoff_inner_cells) || h_cutoff_inner_cells < 0.0)
        {
            TBOX_ERROR("IBAMR::IBLubrication3d::LubricationParameters::validate():\n"
                       << "  h_cutoff_inner_cells=" << h_cutoff_inner_cells << " must be finite and >= 0\n");
        }
        if (!std::isfinite(h_cutoff_outer_cells) || h_cutoff_outer_cells < h_cutoff_inner_cells)
        {
            TBOX_ERROR("IBAMR::IBLubrication3d::LubricationParameters::validate():\n"
                       << "  h_cutoff_outer_cells=" << h_cutoff_outer_cells
                       << " must be finite and >= h_cutoff_inner_cells=" << h_cutoff_inner_cells << "\n");
        }
        if (!std::isfinite(h_search_max_cells) || h_search_max_cells < 0.0)
        {
            TBOX_ERROR("IBAMR::IBLubrication3d::LubricationParameters::validate():\n"
                       << "  h_search_max_cells=" << h_search_max_cells << " must be finite and >= 0\n");
        }
        if (!std::isfinite(min_height_tol) || !(min_height_tol > 0.0))
        {
            TBOX_ERROR("IBAMR::IBLubrication3d::LubricationParameters::validate():\n"
                       << "  min_height_tol=" << min_height_tol << " must be finite and > 0\n");
        }
        if (max_newton_iters <= 0)
        {
            TBOX_ERROR("IBAMR::IBLubrication3d::LubricationParameters::validate():\n"
                       << "  max_newton_iters=" << max_newton_iters << " must be > 0\n");
        }
        if (!std::isfinite(newton_tol) || !(newton_tol > 0.0))
        {
            TBOX_ERROR("IBAMR::IBLubrication3d::LubricationParameters::validate():\n"
                       << "  newton_tol=" << newton_tol << " must be finite and > 0\n");
        }
    }
};

/*!
 * Logical (i, j) layout of the nodes of one surface: node (i, j) has index i + ni * j within the structure. A closed
 * direction connects node ni - 1 (or nj - 1) back to node 0.
 */
struct SurfaceGrid
{
    int ni = 0;
    int nj = 0;
    bool closed_i = false;
    bool closed_j = false;

    int size() const
    {
        return ni * nj;
    }

    int index(const int i, const int j) const
    {
        return i + ni * j;
    }

    int numCellsI() const
    {
        return (ni < 2) ? 0 : (closed_i ? ni : ni - 1);
    }

    int numCellsJ() const
    {
        return (nj < 2) ? 0 : (closed_j ? nj : nj - 1);
    }

    int numCells() const
    {
        return numCellsI() * numCellsJ();
    }

    // Index of the neighbor of node k one step (step = +1 or -1) along logical direction dir, or -1 if none exists.
    int neighbor(const int k, const int dir, const int step) const
    {
        const int n = (dir == 0) ? ni : nj;
        const bool closed = (dir == 0) ? closed_i : closed_j;
        if (n < 2) return -1;
        int i = k % ni;
        int j = k / ni;
        int& m = (dir == 0) ? i : j;
        m += step;
        if (m < 0 || m >= n)
        {
            if (!closed) return -1;
            m = (m + n) % n;
        }
        return index(i, j);
    }
};

struct LubricationPair
{
    std::string lower_structure_name;
    std::string upper_structure_name;
    int lower_structure_id = -1;
    int upper_structure_id = -1;
    SurfaceGrid lower_grid;
    SurfaceGrid upper_grid;
    // The lower unit normal is lower_normal_sign * (X_i x X_j) / |X_i x X_j| and must point into the gap.
    int lower_normal_sign = 1;
};

struct LubricationStats
{
    double min_height = std::numeric_limits<double>::infinity();
    double max_height = 0.0;
    int num_active_lower_nodes = 0;
    int num_active_upper_nodes = 0;
};

inline Vec3d
add3(const Vec3d& a, const Vec3d& b)
{
    return { a[0] + b[0], a[1] + b[1], a[2] + b[2] };
}

inline Vec3d
sub3(const Vec3d& a, const Vec3d& b)
{
    return { a[0] - b[0], a[1] - b[1], a[2] - b[2] };
}

inline Vec3d
scale3(const double c, const Vec3d& a)
{
    return { c * a[0], c * a[1], c * a[2] };
}

inline double
dot3(const Vec3d& a, const Vec3d& b)
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline Vec3d
cross3(const Vec3d& a, const Vec3d& b)
{
    return { a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0] };
}

inline double
norm3(const Vec3d& a)
{
    return std::sqrt(dot3(a, a));
}

inline Vec3d
normalize3(const Vec3d& a)
{
    const double n = norm3(a);
    return (n > 0.0) ? scale3(1.0 / n, a) : Vec3d{ 0.0, 0.0, 0.0 };
}

// Projection (I - n n^T) v onto the plane orthogonal to the unit vector n.
inline Vec3d
project_tangent(const Vec3d& v, const Vec3d& n)
{
    return sub3(v, scale3(dot3(v, n), n));
}

// Product G n of a row-major velocity gradient with a vector, i.e. the directional derivative (n . grad) u.
inline Vec3d
directional_derivative(const Mat3d& G, const Vec3d& n)
{
    return { G[0] * n[0] + G[1] * n[1] + G[2] * n[2],
             G[3] * n[0] + G[4] * n[1] + G[5] * n[2],
             G[6] * n[0] + G[7] * n[1] + G[8] * n[2] };
}

inline Vec3d
periodic_displacement(const Vec3d& a, const Vec3d& b, const Vec3d& domain_len, const std::array<int, 3>& is_periodic)
{
    Vec3d d = sub3(b, a);
    for (int axis = 0; axis < 3; ++axis)
    {
        if (is_periodic[axis]) d[axis] -= domain_len[axis] * std::nearbyint(d[axis] / domain_len[axis]);
    }
    return d;
}

inline Vec3d
wrap_or_clamp_point(const Vec3d& x, const Vec3d& x_lo, const Vec3d& x_up, const std::array<int, 3>& is_periodic)
{
    Vec3d out = x;
    for (int axis = 0; axis < 3; ++axis)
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

// Exact lubrication lift per unit length on the inner cylinder, Fai & Rycroft (2018) Sec. 4.2, with
// surface_speed = r1 * omega, eps = (r2 - r1) / r1, and lambda = x0 / (r1 * eps).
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

// Leading-order Reynolds squeeze force on a sphere of radius a approaching a plane wall at speed V and gap h.
inline double
reynolds_sphere_plane_force(const double mu, const double a, const double V, const double h)
{
    return 6.0 * M_PI * mu * a * a * V / h;
}

// Cox & Brenner (1967) near-contact expansion of the same force: 6 pi mu a V (a/h + (1/5) ln(a/h) + 0.9713).
inline double
cox_brenner_sphere_plane_force(const double mu, const double a, const double V, const double h)
{
    return 6.0 * M_PI * mu * a * V * (a / h + 0.2 * std::log(a / h) + 0.9713);
}

// Node derivatives of a surface field along logical direction dir using the edge-length weighted average of the two
// adjacent edge differences, i.e. Fai & Rycroft (2018) Eq. (53) applied per direction. Here diff(a, b) returns
// Q_b - Q_a and len_dir[k] is the length of the edge from node k to its forward neighbor.
template <class DiffFcn>
inline void
compute_logical_derivatives(const SurfaceGrid& grid,
                            const int dir,
                            const std::vector<double>& len_dir,
                            const DiffFcn& diff,
                            std::vector<Vec3d>& dQ)
{
    const int n = grid.size();
    dQ.assign(n, { 0.0, 0.0, 0.0 });
    for (int k = 0; k < n; ++k)
    {
        const int km = grid.neighbor(k, dir, -1);
        const int kp = grid.neighbor(k, dir, +1);
        if (km >= 0 && kp >= 0)
        {
            const double len_p = len_dir[k];
            const double len_m = len_dir[km];
            const double denom = len_p + len_m;
            if (denom > 0.0)
            {
                dQ[k] = scale3(1.0 / denom, add3(scale3(len_p, diff(k, kp)), scale3(len_m, diff(km, k))));
            }
        }
        else if (kp >= 0)
        {
            dQ[k] = diff(k, kp);
        }
        else if (km >= 0)
        {
            dQ[k] = diff(km, k);
        }
    }
}

/*!
 * Bicubic Hermite description of a logically structured surface. Each quadrilateral cell between nodes (i, j) and
 * (i + 1, j + 1) is the tensor product of the cubic Hermite curves of Fai & Rycroft (2018) Eqs. (49)-(57), with node
 * derivatives X_i and X_j from compute_logical_derivatives() and the twist X_ij from the same rule applied to X_i
 * along j. Along a cell edge the patch reduces to the cubic curve of the 2018 paper.
 */
struct HermiteSurface
{
    SurfaceGrid grid;
    int normal_sign = 1;
    std::vector<Vec3d> X, Xi, Xj, Xij;
    // Forward edge lengths along i and j.
    std::vector<double> len_i, len_j;
    // Node arclength measures along i and j, node area element, and unit normal normal_sign * (X_i x X_j) / |.|.
    std::vector<double> ds_i, ds_j, area;
    std::vector<Vec3d> N;
    // Cell centers, bounding radii, and approximate unit normals for skipping distant cells.
    std::vector<Vec3d> cell_center, cell_normal;
    std::vector<double> cell_radius;

    std::array<int, 4> cellCorners(const int c) const
    {
        const int nci = grid.numCellsI();
        const int ci = c % nci;
        const int cj = c / nci;
        const int ci1 = (ci + 1) % grid.ni;
        const int cj1 = (cj + 1) % grid.nj;
        return { grid.index(ci, cj), grid.index(ci1, cj), grid.index(ci, cj1), grid.index(ci1, cj1) };
    }
};

// Corner data of one bicubic Hermite cell; corner m + 2 n corresponds to (s, t) = (m, n).
struct PatchCorners
{
    std::array<Vec3d, 4> Q, Qi, Qj, Qij;
};

struct PatchEval
{
    Vec3d P, Ps, Pt, Pss, Pst, Ptt;
};

inline void
hermite_basis(const double s, std::array<double, 4>& b, std::array<double, 4>& db, std::array<double, 4>& d2b)
{
    // Order: H0, H1 (value interpolants) and G0, G1 (derivative interpolants).
    b = { 1.0 - s * s * (3.0 - 2.0 * s), s * s * (3.0 - 2.0 * s), s * (1.0 - s) * (1.0 - s), s * s * (s - 1.0) };
    db = { 6.0 * s * (s - 1.0), 6.0 * s * (1.0 - s), 1.0 - 4.0 * s + 3.0 * s * s, s * (3.0 * s - 2.0) };
    d2b = { 12.0 * s - 6.0, 6.0 - 12.0 * s, 6.0 * s - 4.0, 6.0 * s - 2.0 };
}

inline PatchEval
eval_bicubic_hermite(const PatchCorners& pc, const double s, const double t)
{
    std::array<double, 4> bs, dbs, d2bs, bt, dbt, d2bt;
    hermite_basis(s, bs, dbs, d2bs);
    hermite_basis(t, bt, dbt, d2bt);
    PatchEval e;
    e.P = e.Ps = e.Pt = e.Pss = e.Pst = e.Ptt = { 0.0, 0.0, 0.0 };
    for (int n = 0; n < 2; ++n)
    {
        for (int m = 0; m < 2; ++m)
        {
            const int c = m + 2 * n;
            // Weights for value, s-derivative, t-derivative, and twist corner data.
            const std::array<const Vec3d*, 4> data = { &pc.Q[c], &pc.Qi[c], &pc.Qj[c], &pc.Qij[c] };
            const std::array<int, 4> s_basis = { m, 2 + m, m, 2 + m };
            const std::array<int, 4> t_basis = { n, n, 2 + n, 2 + n };
            for (int q = 0; q < 4; ++q)
            {
                const double ws = bs[s_basis[q]], wds = dbs[s_basis[q]], wd2s = d2bs[s_basis[q]];
                const double wt = bt[t_basis[q]], wdt = dbt[t_basis[q]], wd2t = d2bt[t_basis[q]];
                const Vec3d& v = *data[q];
                for (int d = 0; d < 3; ++d)
                {
                    e.P[d] += ws * wt * v[d];
                    e.Ps[d] += wds * wt * v[d];
                    e.Pt[d] += ws * wdt * v[d];
                    e.Pss[d] += wd2s * wt * v[d];
                    e.Pst[d] += wds * wdt * v[d];
                    e.Ptt[d] += ws * wd2t * v[d];
                }
            }
        }
    }
    return e;
}

inline void
build_hermite_surface(const std::vector<Vec3d>& X,
                      const SurfaceGrid& grid,
                      const int normal_sign,
                      const Vec3d& domain_len,
                      const std::array<int, 3>& is_periodic,
                      HermiteSurface& surf)
{
    const int n = grid.size();
    surf.grid = grid;
    surf.normal_sign = (normal_sign < 0) ? -1 : 1;
    surf.X = X;
    surf.len_i.assign(n, 0.0);
    surf.len_j.assign(n, 0.0);
    for (int k = 0; k < n; ++k)
    {
        const int ki = grid.neighbor(k, 0, +1);
        const int kj = grid.neighbor(k, 1, +1);
        if (ki >= 0) surf.len_i[k] = norm3(periodic_displacement(X[k], X[ki], domain_len, is_periodic));
        if (kj >= 0) surf.len_j[k] = norm3(periodic_displacement(X[k], X[kj], domain_len, is_periodic));
    }
    const auto pos_diff = [&](const int a, const int b)
    { return periodic_displacement(X[a], X[b], domain_len, is_periodic); };
    compute_logical_derivatives(grid, 0, surf.len_i, pos_diff, surf.Xi);
    compute_logical_derivatives(grid, 1, surf.len_j, pos_diff, surf.Xj);
    const auto twist_diff = [&](const int a, const int b) { return sub3(surf.Xi[b], surf.Xi[a]); };
    compute_logical_derivatives(grid, 1, surf.len_j, twist_diff, surf.Xij);

    surf.ds_i.assign(n, 0.0);
    surf.ds_j.assign(n, 0.0);
    surf.area.assign(n, 0.0);
    surf.N.assign(n, { 0.0, 0.0, 0.0 });
    for (int k = 0; k < n; ++k)
    {
        for (int dir = 0; dir < 2; ++dir)
        {
            const std::vector<double>& len = (dir == 0) ? surf.len_i : surf.len_j;
            const int km = grid.neighbor(k, dir, -1);
            const int kp = grid.neighbor(k, dir, +1);
            double ds = 0.0;
            if (km >= 0 && kp >= 0)
                ds = 0.5 * (len[k] + len[km]);
            else if (kp >= 0)
                ds = len[k];
            else if (km >= 0)
                ds = len[km];
            ((dir == 0) ? surf.ds_i : surf.ds_j)[k] = ds;
        }
        const Vec3d c = cross3(normalize3(surf.Xi[k]), normalize3(surf.Xj[k]));
        surf.area[k] = surf.ds_i[k] * surf.ds_j[k] * norm3(c);
        surf.N[k] = scale3(static_cast<double>(surf.normal_sign), normalize3(c));
    }

    const int n_cells = grid.numCells();
    surf.cell_center.assign(n_cells, { 0.0, 0.0, 0.0 });
    surf.cell_normal.assign(n_cells, { 0.0, 0.0, 0.0 });
    surf.cell_radius.assign(n_cells, 0.0);
    for (int c = 0; c < n_cells; ++c)
    {
        const std::array<int, 4> k = surf.cellCorners(c);
        std::array<Vec3d, 4> rel;
        Vec3d mean = { 0.0, 0.0, 0.0 };
        for (int q = 0; q < 4; ++q)
        {
            rel[q] = periodic_displacement(X[k[0]], X[k[q]], domain_len, is_periodic);
            mean = add3(mean, scale3(0.25, rel[q]));
        }
        double radius = 0.0;
        for (int q = 0; q < 4; ++q) radius = std::max(radius, norm3(sub3(rel[q], mean)));
        surf.cell_center[c] = add3(X[k[0]], mean);
        surf.cell_radius[c] = radius;
        const Vec3d e_s = add3(sub3(rel[1], rel[0]), sub3(rel[3], rel[2]));
        const Vec3d e_t = add3(sub3(rel[2], rel[0]), sub3(rel[3], rel[1]));
        surf.cell_normal[c] = scale3(static_cast<double>(surf.normal_sign), normalize3(cross3(e_s, e_t)));
    }
}

// Position corner data of cell c relative to its corner (0, 0).
inline PatchCorners
position_corners(const HermiteSurface& surf,
                 const int c,
                 const Vec3d& domain_len,
                 const std::array<int, 3>& is_periodic)
{
    const std::array<int, 4> k = surf.cellCorners(c);
    PatchCorners pc;
    for (int q = 0; q < 4; ++q)
    {
        pc.Q[q] = periodic_displacement(surf.X[k[0]], surf.X[k[q]], domain_len, is_periodic);
        pc.Qi[q] = surf.Xi[k[q]];
        pc.Qj[q] = surf.Xj[k[q]];
        pc.Qij[q] = surf.Xij[k[q]];
    }
    return pc;
}

// Bicubic Hermite data of a vector field defined at the nodes of a surface, using the surface edge-length weights.
struct HermiteField
{
    std::vector<Vec3d> Q, Qi, Qj, Qij;
};

inline HermiteField
build_hermite_field(const std::vector<Vec3d>& Q, const HermiteSurface& surf)
{
    HermiteField f;
    f.Q = Q;
    const auto diff = [&](const int a, const int b) { return sub3(Q[b], Q[a]); };
    compute_logical_derivatives(surf.grid, 0, surf.len_i, diff, f.Qi);
    compute_logical_derivatives(surf.grid, 1, surf.len_j, diff, f.Qj);
    const auto twist_diff = [&](const int a, const int b) { return sub3(f.Qi[b], f.Qi[a]); };
    compute_logical_derivatives(surf.grid, 1, surf.len_j, twist_diff, f.Qij);
    return f;
}

inline Vec3d
eval_hermite_field(const HermiteField& f, const HermiteSurface& surf, const int c, const double s, const double t)
{
    const std::array<int, 4> k = surf.cellCorners(c);
    PatchCorners pc;
    for (int q = 0; q < 4; ++q)
    {
        pc.Q[q] = f.Q[k[q]];
        pc.Qi[q] = f.Qi[k[q]];
        pc.Qj[q] = f.Qj[k[q]];
        pc.Qij[q] = f.Qij[k[q]];
    }
    return eval_bicubic_hermite(pc, s, t).P;
}

// Solve [a b c] x = r by Cramer's rule; returns false for a numerically singular system.
inline bool
solve3x3(const Vec3d& a, const Vec3d& b, const Vec3d& c, const Vec3d& r, Vec3d& x)
{
    const Vec3d bxc = cross3(b, c);
    const double det = dot3(a, bxc);
    if (!(std::abs(det) > 1.0e-14 * (norm3(a) * norm3(b) * norm3(c) + 1.0e-300))) return false;
    x = { dot3(r, bxc) / det, dot3(a, cross3(r, c)) / det, dot3(a, cross3(b, r)) / det };
    return true;
}

// Uniform bins of cell centers on the domain [x_lo, x_lo + domain_len] for local candidate cell queries.
struct CellSpatialHash
{
    Vec3d x_lo = { 0.0, 0.0, 0.0 };
    Vec3d domain_len = { 1.0, 1.0, 1.0 };
    std::array<int, 3> is_periodic = { 0, 0, 0 };
    Vec3d bin = { 1.0, 1.0, 1.0 };
    std::array<int, 3> nb = { 1, 1, 1 };
    std::vector<std::vector<int>> buckets;

    void build(const HermiteSurface& surf,
               const Vec3d& lo,
               const Vec3d& len,
               const std::array<int, 3>& periodic,
               const double bin_size)
    {
        x_lo = lo;
        domain_len = len;
        is_periodic = periodic;
        for (int d = 0; d < 3; ++d)
        {
            nb[d] =
                std::max(1, std::min(64, static_cast<int>(std::ceil(len[d] / std::max(bin_size, 1.0e-6 * len[d])))));
            bin[d] = len[d] / nb[d];
        }
        buckets.assign(static_cast<std::size_t>(nb[0] * nb[1] * nb[2]), {});
        const Vec3d x_up = add3(lo, len);
        for (int c = 0; c < static_cast<int>(surf.cell_center.size()); ++c)
        {
            const Vec3d p = wrap_or_clamp_point(surf.cell_center[c], x_lo, x_up, is_periodic);
            std::array<int, 3> b;
            for (int d = 0; d < 3; ++d)
            {
                b[d] = std::max(0, std::min(nb[d] - 1, static_cast<int>(std::floor((p[d] - x_lo[d]) / bin[d]))));
            }
            buckets[static_cast<std::size_t>(b[0] + nb[0] * (b[1] + nb[1] * b[2]))].push_back(c);
        }
    }

    // Cells whose centers lie in bins within the given radius of pt; stamp marks cells already returned.
    void
    query(const Vec3d& pt, const double radius, std::vector<int>& cells, std::vector<int>& stamp, const int mark) const
    {
        cells.clear();
        const Vec3d p = wrap_or_clamp_point(pt, x_lo, add3(x_lo, domain_len), is_periodic);
        std::array<int, 3> lo_b, hi_b, b0;
        for (int d = 0; d < 3; ++d)
        {
            b0[d] = static_cast<int>(std::floor((p[d] - x_lo[d]) / bin[d]));
            const int r = static_cast<int>(std::ceil(radius / bin[d]));
            lo_b[d] = (2 * r + 1 >= nb[d]) ? 0 : b0[d] - r;
            hi_b[d] = (2 * r + 1 >= nb[d]) ? nb[d] - 1 : b0[d] + r;
        }
        for (int bz = lo_b[2]; bz <= hi_b[2]; ++bz)
        {
            for (int by = lo_b[1]; by <= hi_b[1]; ++by)
            {
                for (int bx = lo_b[0]; bx <= hi_b[0]; ++bx)
                {
                    std::array<int, 3> b = { bx, by, bz };
                    bool inside = true;
                    for (int d = 0; d < 3; ++d)
                    {
                        if (is_periodic[d])
                            b[d] = ((b[d] % nb[d]) + nb[d]) % nb[d];
                        else if (b[d] < 0 || b[d] >= nb[d])
                            inside = false;
                    }
                    if (!inside) continue;
                    for (const int c : buckets[static_cast<std::size_t>(b[0] + nb[0] * (b[1] + nb[1] * b[2]))])
                    {
                        if (stamp[c] != mark)
                        {
                            stamp[c] = mark;
                            cells.push_back(c);
                        }
                    }
                }
            }
        }
    }
};

struct HeightHit
{
    bool found = false;
    int cell = -1;
    double s = 0.0;
    double t = 0.0;
    double h = std::numeric_limits<double>::infinity();
    // Point on the opposite surface, its unit normal (aligned with the lower normal), and the final residual norm.
    Vec3d X_proj = { 0.0, 0.0, 0.0 };
    Vec3d N_other = { 0.0, 0.0, 0.0 };
    double residual = 0.0;
};

inline bool
patch_parameter_in_range(const double s)
{
    return std::isfinite(s) && s >= -0.5 && s <= 1.5;
}

/*!
 * Minimum positive height h along the unit lower normal N0 above X0 to the upper bicubic surface: Newton's method in
 * (s, t, h) for X0 + h N0 = X_h(s, t), the three-dimensional analog of Fai & Rycroft (2018) Eqs. (59)-(62), started
 * from the intersection with the bilinear cell.
 */
inline HeightHit
find_height_from_lower(const Vec3d& X0,
                       const Vec3d& N0,
                       const HermiteSurface& upper,
                       const Vec3d& domain_len,
                       const std::array<int, 3>& is_periodic,
                       const double min_height_tol,
                       const double h_search_max,
                       const int max_newton_iters,
                       const double newton_tol,
                       const std::vector<int>* const candidate_cells = nullptr)
{
    HeightHit best;
    const int n_cand = candidate_cells ? static_cast<int>(candidate_cells->size()) : upper.grid.numCells();
    for (int idx = 0; idx < n_cand; ++idx)
    {
        const int c = candidate_cells ? (*candidate_cells)[idx] : idx;
        const Vec3d dc = periodic_displacement(X0, upper.cell_center[c], domain_len, is_periodic);
        const double along = dot3(dc, N0);
        const double rho = upper.cell_radius[c];
        if (norm3(sub3(dc, scale3(along, N0))) > 1.5 * rho || along < -rho) continue;
        if (h_search_max > 0.0 && along > h_search_max + rho) continue;

        const PatchCorners pc = position_corners(upper, c, domain_len, is_periodic);
        const Vec3d r = periodic_displacement(upper.X[upper.cellCorners(c)[0]], X0, domain_len, is_periodic);
        const Vec3d minus_n = scale3(-1.0, N0);
        Vec3d x0;
        if (!solve3x3(pc.Q[1], pc.Q[2], minus_n, r, x0)) continue;
        if (!patch_parameter_in_range(x0[0]) || !patch_parameter_in_range(x0[1])) continue;

        double s = std::min(1.0, std::max(0.0, x0[0]));
        double t = std::min(1.0, std::max(0.0, x0[1]));
        double h = x0[2];
        const double scale = std::max({ 1.0, norm3(pc.Q[1]), norm3(pc.Q[2]) });
        bool converged = false;
        double res = 0.0;
        for (int it = 0; it < max_newton_iters; ++it)
        {
            const PatchEval e = eval_bicubic_hermite(pc, s, t);
            const Vec3d R = sub3(sub3(e.P, r), scale3(h, N0));
            res = norm3(R);
            if (res <= newton_tol * scale)
            {
                converged = true;
                break;
            }
            Vec3d dx;
            if (!solve3x3(e.Ps, e.Pt, minus_n, R, dx)) break;
            s -= dx[0];
            t -= dx[1];
            h -= dx[2];
            if (!patch_parameter_in_range(s) || !patch_parameter_in_range(t) || !std::isfinite(h)) break;
            if (std::max(std::abs(dx[0]), std::abs(dx[1])) <= newton_tol && std::abs(dx[2]) <= newton_tol * scale)
            {
                converged = true;
                const PatchEval e1 = eval_bicubic_hermite(pc, s, t);
                res = norm3(sub3(sub3(e1.P, r), scale3(h, N0)));
                break;
            }
        }
        if (!converged || s < -1.0e-9 || s > 1.0 + 1.0e-9 || t < -1.0e-9 || t > 1.0 + 1.0e-9) continue;
        s = std::min(1.0, std::max(0.0, s));
        t = std::min(1.0, std::max(0.0, t));
        const PatchEval e = eval_bicubic_hermite(pc, s, t);
        // Fai & Rycroft (2018) Eq. (61).
        h = dot3(sub3(e.P, r), N0);
        if (!(h > min_height_tol)) continue;
        if (h_search_max > 0.0 && h > h_search_max) continue;
        if (h < best.h)
        {
            Vec3d N_h = normalize3(cross3(e.Ps, e.Pt));
            if (!(norm3(N_h) > 0.0)) continue;
            // Align N_h with N0 so that it points out of the gap (region h+).
            if (dot3(N_h, N0) < 0.0) N_h = scale3(-1.0, N_h);
            best.found = true;
            best.cell = c;
            best.s = s;
            best.t = t;
            best.h = h;
            best.X_proj = add3(X0, scale3(h, N0));
            best.N_other = N_h;
            best.residual = res;
        }
    }
    return best;
}

/*!
 * Minimum positive height below the upper node Xh along the lower normal N0(s, t) of the lower bicubic surface: the
 * three-dimensional analog of Fai & Rycroft (2018) Eq. (A.3), (X0(s, t) - Xh) . X0_s = (X0(s, t) - Xh) . X0_t = 0,
 * solved by Newton's method from the least-squares projection of Xh onto the bilinear cell.
 */
inline HeightHit
find_height_from_upper(const Vec3d& Xh,
                       const HermiteSurface& lower,
                       const Vec3d& domain_len,
                       const std::array<int, 3>& is_periodic,
                       const double min_height_tol,
                       const double h_search_max,
                       const int max_newton_iters,
                       const double newton_tol,
                       const std::vector<int>* const candidate_cells = nullptr)
{
    HeightHit best;
    const double sgn = (lower.normal_sign < 0) ? -1.0 : 1.0;
    const int n_cand = candidate_cells ? static_cast<int>(candidate_cells->size()) : lower.grid.numCells();
    for (int idx = 0; idx < n_cand; ++idx)
    {
        const int c = candidate_cells ? (*candidate_cells)[idx] : idx;
        const Vec3d dc = periodic_displacement(lower.cell_center[c], Xh, domain_len, is_periodic);
        const Vec3d& nc = lower.cell_normal[c];
        const double along = dot3(dc, nc);
        const double rho = lower.cell_radius[c];
        if (norm3(sub3(dc, scale3(along, nc))) > 1.5 * rho || along < -rho) continue;
        if (h_search_max > 0.0 && along > h_search_max + rho) continue;

        const PatchCorners pc = position_corners(lower, c, domain_len, is_periodic);
        const Vec3d q = periodic_displacement(lower.X[lower.cellCorners(c)[0]], Xh, domain_len, is_periodic);
        const Vec3d& e1 = pc.Q[1];
        const Vec3d& e2 = pc.Q[2];
        const double a11 = dot3(e1, e1), a12 = dot3(e1, e2), a22 = dot3(e2, e2);
        const double det0 = a11 * a22 - a12 * a12;
        if (!(std::abs(det0) > 1.0e-14 * (a11 * a22 + 1.0e-300))) continue;
        const double b1 = dot3(q, e1), b2 = dot3(q, e2);
        const double s0 = (a22 * b1 - a12 * b2) / det0;
        const double t0 = (a11 * b2 - a12 * b1) / det0;
        if (!patch_parameter_in_range(s0) || !patch_parameter_in_range(t0)) continue;

        double s = std::min(1.0, std::max(0.0, s0));
        double t = std::min(1.0, std::max(0.0, t0));
        const double scale = std::max({ 1.0, a11, a22 });
        bool converged = false;
        double res = 0.0;
        for (int it = 0; it < max_newton_iters; ++it)
        {
            const PatchEval e = eval_bicubic_hermite(pc, s, t);
            const Vec3d rel = sub3(e.P, q);
            const double g1 = dot3(rel, e.Ps);
            const double g2 = dot3(rel, e.Pt);
            res = std::max(std::abs(g1), std::abs(g2));
            if (res <= newton_tol * scale)
            {
                converged = true;
                break;
            }
            const double j11 = dot3(e.Ps, e.Ps) + dot3(rel, e.Pss);
            const double j12 = dot3(e.Ps, e.Pt) + dot3(rel, e.Pst);
            const double j22 = dot3(e.Pt, e.Pt) + dot3(rel, e.Ptt);
            const double det = j11 * j22 - j12 * j12;
            if (!(std::abs(det) > 1.0e-14 * (std::abs(j11 * j22) + 1.0e-300))) break;
            const double ds = (j22 * g1 - j12 * g2) / det;
            const double dt = (j11 * g2 - j12 * g1) / det;
            s -= ds;
            t -= dt;
            if (!patch_parameter_in_range(s) || !patch_parameter_in_range(t)) break;
            if (std::max(std::abs(ds), std::abs(dt)) <= newton_tol)
            {
                converged = true;
                break;
            }
        }
        if (!converged || s < -1.0e-9 || s > 1.0 + 1.0e-9 || t < -1.0e-9 || t > 1.0 + 1.0e-9) continue;
        s = std::min(1.0, std::max(0.0, s));
        t = std::min(1.0, std::max(0.0, t));
        const PatchEval e = eval_bicubic_hermite(pc, s, t);
        const Vec3d N0_st = scale3(sgn, normalize3(cross3(e.Ps, e.Pt)));
        if (!(norm3(N0_st) > 0.0)) continue;
        const double h = dot3(sub3(q, e.P), N0_st);
        if (!(h > min_height_tol)) continue;
        if (h_search_max > 0.0 && h > h_search_max) continue;
        if (h < best.h)
        {
            best.found = true;
            best.cell = c;
            best.s = s;
            best.t = t;
            best.h = h;
            best.X_proj = sub3(Xh, scale3(h, N0_st));
            best.N_other = N0_st;
            best.residual = res;
        }
    }
    return best;
}

/*!
 * Tangential velocity difference P_{T0}(U_h - U_0), the three-dimensional analog of Fai & Rycroft (2018) Eqs. (6)
 * and (27): (h / (2 mu)) P_{T0}[(N0 . Nh) P_{Nh} f_h - P_{N0} f_0] + (h / 2) P_{T0}[(N0 . grad) u|0- + (N0 . grad)
 * u|h+], where f = F / J is the traction and P_n = I - n n^T. Nh must point out of the gap.
 */
inline Vec3d
compute_tangential_velocity_diff(const double h,
                                 const double mu,
                                 const Vec3d& N0,
                                 const Vec3d& Nh,
                                 const Vec3d& f0_traction,
                                 const Vec3d& fh_traction,
                                 const Mat3d& grad_u_0m,
                                 const Mat3d& grad_u_hp)
{
    // The upper jump [(N0 . grad) u]_h = -(N0 . Nh) P_{Nh} f_h / mu gives (N0 . Nh)^2 along the slope direction and
    // (N0 . Nh) along N0 x Nh; in two dimensions only the first direction exists.
    const Vec3d jump_term =
        sub3(scale3(dot3(N0, Nh), project_tangent(fh_traction, Nh)), project_tangent(f0_traction, N0));
    const Vec3d outer_term = add3(directional_derivative(grad_u_0m, N0), directional_derivative(grad_u_hp, N0));
    return project_tangent(add3(scale3(0.5 * h / mu, jump_term), scale3(0.5 * h, outer_term)), N0);
}

/*!
 * Normal velocity difference div_s((h^3 / (24 mu)) grad_s P_gap) - div_s(h U_avg) + U_h . grad_s h (Fai & Rycroft
 * 2018, Eqs. 7 and 33) using a general curvilinear surface stencil, reducing to the two-dimensional stencil when one
 * logical direction is uniform. Steps are projected onto the tangent plane when project_steps is true.
 */
inline void
compute_normal_velocity_diff(const SurfaceGrid& grid,
                             const std::vector<bool>& active,
                             const std::vector<Vec3d>& Y,
                             const std::vector<Vec3d>& N,
                             const std::vector<double>& h,
                             const std::vector<double>& P_gap,
                             const std::vector<Vec3d>& U_avg,
                             const std::vector<Vec3d>& U_h,
                             const Vec3d& domain_len,
                             const std::array<int, 3>& is_periodic,
                             const bool project_steps,
                             const double mu,
                             std::vector<double>& delta_U_perp)
{
    const int n = grid.size();
    delta_U_perp.assign(n, 0.0);
    if (n < 2) return;

    // Active logical neighbors, covariant basis vectors e_d = dY / d(index_d), metric tensor, and Jacobian J.
    std::array<std::vector<int>, 2> nb_m, nb_p;
    std::array<std::vector<Vec3d>, 2> e;
    for (int d = 0; d < 2; ++d)
    {
        nb_m[d].assign(n, -1);
        nb_p[d].assign(n, -1);
        e[d].assign(n, { 0.0, 0.0, 0.0 });
    }
    std::vector<double> g00(n, 0.0), g01(n, 0.0), g11(n, 0.0), J(n, 0.0);
    std::vector<bool> valid_J(n, false);
    for (int k = 0; k < n; ++k)
    {
        if (!active[k]) continue;
        for (int d = 0; d < 2; ++d)
        {
            const int km = grid.neighbor(k, d, -1);
            const int kp = grid.neighbor(k, d, +1);
            Vec3d em = { 0.0, 0.0, 0.0 }, ep = { 0.0, 0.0, 0.0 };
            if (km >= 0 && active[km])
            {
                em = periodic_displacement(Y[km], Y[k], domain_len, is_periodic);
                if (project_steps) em = project_tangent(em, N[k]);
                if (norm3(em) > 1.0e-12) nb_m[d][k] = km;
            }
            if (kp >= 0 && active[kp])
            {
                ep = periodic_displacement(Y[k], Y[kp], domain_len, is_periodic);
                if (project_steps) ep = project_tangent(ep, N[k]);
                if (norm3(ep) > 1.0e-12) nb_p[d][k] = kp;
            }
            if (nb_m[d][k] >= 0 && nb_p[d][k] >= 0)
                e[d][k] = scale3(0.5, add3(em, ep));
            else if (nb_p[d][k] >= 0)
                e[d][k] = ep;
            else if (nb_m[d][k] >= 0)
                e[d][k] = em;
        }
        g00[k] = dot3(e[0][k], e[0][k]);
        g01[k] = dot3(e[0][k], e[1][k]);
        g11[k] = dot3(e[1][k], e[1][k]);
        J[k] = norm3(cross3(e[0][k], e[1][k]));
        const double scale_J = std::sqrt(g00[k] * g11[k]);
        valid_J[k] = (scale_J > 0.0) && (J[k] > 1.0e-12 * scale_J);
    }

    // Centered or one-sided logical index derivative using neighbors passing mask[m].
    const auto logical_deriv =
        [&](const int k, const int d, const std::vector<double>& F, const std::vector<bool>& mask)
    {
        const int km = (nb_m[d][k] >= 0 && mask[nb_m[d][k]]) ? nb_m[d][k] : -1;
        const int kp = (nb_p[d][k] >= 0 && mask[nb_p[d][k]]) ? nb_p[d][k] : -1;
        if (km >= 0 && kp >= 0) return 0.5 * (F[kp] - F[km]);
        if (kp >= 0) return F[kp] - F[k];
        if (km >= 0) return F[k] - F[km];
        return 0.0;
    };

    std::vector<double> A(n, 0.0);
    std::array<std::vector<double>, 2> dP, dh, M;
    for (int d = 0; d < 2; ++d)
    {
        dP[d].assign(n, 0.0);
        dh[d].assign(n, 0.0);
        M[d].assign(n, 0.0);
    }
    for (int k = 0; k < n; ++k)
    {
        if (!active[k]) continue;
        A[k] = (h[k] * h[k] * h[k]) / (24.0 * mu);
        for (int d = 0; d < 2; ++d)
        {
            dP[d][k] = logical_deriv(k, d, P_gap, active);
            dh[d][k] = logical_deriv(k, d, h, active);
        }
        if (!valid_J[k]) continue;
        const Vec3d U_avg_t = project_tangent(U_avg[k], N[k]);
        const double u0 = dot3(U_avg_t, e[0][k]);
        const double u1 = dot3(U_avg_t, e[1][k]);
        M[0][k] = (h[k] / J[k]) * (g11[k] * u0 - g01[k] * u1);
        M[1][k] = (h[k] / J[k]) * (-g01[k] * u0 + g00[k] * u1);
    }

    const auto face_flux = [&](const int d, const int a_k, const int b_k) -> std::pair<bool, double>
    {
        Vec3d edge = periodic_displacement(Y[a_k], Y[b_k], domain_len, is_periodic);
        Vec3d ef0 = (d == 0) ? edge : scale3(0.5, add3(e[0][a_k], e[0][b_k]));
        Vec3d ef1 = (d == 1) ? edge : scale3(0.5, add3(e[1][a_k], e[1][b_k]));
        if (project_steps)
        {
            const Vec3d N_f = normalize3(add3(N[a_k], N[b_k]));
            if (norm3(N_f) > 0.0)
            {
                ef0 = project_tangent(ef0, N_f);
                ef1 = project_tangent(ef1, N_f);
            }
        }
        const double g00f = dot3(ef0, ef0), g01f = dot3(ef0, ef1), g11f = dot3(ef1, ef1);
        const double Jf = norm3(cross3(ef0, ef1));
        const double scale_Jf = std::sqrt(g00f * g11f);
        if (!(scale_Jf > 0.0) || !(Jf > 1.0e-12 * scale_Jf)) return { false, 0.0 };
        const double Af = 0.5 * (A[a_k] + A[b_k]);
        if (d == 0)
        {
            const double dP_t = 0.5 * (dP[1][a_k] + dP[1][b_k]);
            return { true, (Af / Jf) * (g11f * (P_gap[b_k] - P_gap[a_k]) - g01f * dP_t) };
        }
        const double dP_t = 0.5 * (dP[0][a_k] + dP[0][b_k]);
        return { true, (Af / Jf) * (-g01f * dP_t + g00f * (P_gap[b_k] - P_gap[a_k])) };
    };

    for (int k = 0; k < n; ++k)
    {
        if (!valid_J[k]) continue;
        double div_pressure = 0.0;
        double div_M = 0.0;
        for (int d = 0; d < 2; ++d)
        {
            const int km = nb_m[d][k], kp = nb_p[d][k];
            if (km >= 0 && kp >= 0 && valid_J[km] && valid_J[kp])
            {
                const auto fp = face_flux(d, k, kp);
                const auto fm = face_flux(d, km, k);
                if (fp.first && fm.first) div_pressure += (fp.second - fm.second) / J[k];
            }
            div_M += logical_deriv(k, d, M[d], valid_J) / J[k];
        }
        const Vec3d Uh_t = project_tangent(U_h[k], N[k]);
        const double uh0 = dot3(Uh_t, e[0][k]);
        const double uh1 = dot3(Uh_t, e[1][k]);
        const double Uh_grad_h =
            ((g11[k] * uh0 - g01[k] * uh1) * dh[0][k] + (-g01[k] * uh0 + g00[k] * uh1) * dh[1][k]) / (J[k] * J[k]);
        delta_U_perp[k] = div_pressure - div_M + Uh_grad_h;
    }
}

#if (NDIM == 3)
// Evaluate exact 4-point Peskin delta derivatives (grad u^IB, Eqs. 63-64) and pressure p^IB at sampling points across
// all MPI ranks by routing each sampling point to the unique owning patch interior.
inline void
evaluate_velocity_gradient_and_pressure(const SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<3>>& hierarchy,
                                        const int u_data_idx,
                                        const int p_data_idx,
                                        const std::vector<Vec3d>& points,
                                        std::vector<Mat3d>& grad_u_out,
                                        std::vector<double>& p_out,
                                        std::vector<bool>& valid_out)
{
    const std::size_t n_points = points.size();
    Mat3d zero_mat;
    zero_mat.fill(0.0);
    grad_u_out.assign(n_points, zero_mat);
    p_out.assign(n_points, 0.0);
    valid_out.assign(n_points, false);
    if (n_points == 0) return;

    const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<3>> grid_geom = hierarchy->getGridGeometry();
    TBOX_ASSERT(grid_geom->getDomainIsSingleBox());
    const SAMRAI::hier::Box<3>& coarse_domain = grid_geom->getPhysicalDomain()[0];
    const SAMRAI::hier::IntVector<3>& periodic_shift = grid_geom->getPeriodicShift();
    const double* const dom_x_lo = grid_geom->getXLower();
    const double* const dom_x_up = grid_geom->getXUpper();
    const Vec3d x_lo_dom = { dom_x_lo[0], dom_x_lo[1], dom_x_lo[2] };
    const Vec3d x_up_dom = { dom_x_up[0], dom_x_up[1], dom_x_up[2] };
    const std::array<int, 3> is_periodic = { periodic_shift(0) > 0 ? 1 : 0,
                                             periodic_shift(1) > 0 ? 1 : 0,
                                             periodic_shift(2) > 0 ? 1 : 0 };

    constexpr int n_vals = 10;
    std::vector<double> packed_vals(n_vals * n_points, 0.0);
    std::vector<int> found_counts(n_points, 0);

    const int finest_ln = hierarchy->getFinestLevelNumber();
    for (int ln = finest_ln; ln >= 0; --ln)
    {
        if (std::find(found_counts.begin(), found_counts.end(), 0) == found_counts.end()) break;
        const SAMRAI::tbox::Pointer<SAMRAI::hier::PatchLevel<3>> level = hierarchy->getPatchLevel(ln);
        const SAMRAI::hier::IntVector<3>& ratio = level->getRatio();
        SAMRAI::hier::Box<3> level_domain = coarse_domain;
        level_domain.refine(ratio);
        const SAMRAI::hier::Index<3>& dom_lo_idx = level_domain.lower();
        const SAMRAI::hier::Index<3>& dom_up_idx = level_domain.upper();

        std::vector<int> local_found(n_points, 0);
        for (SAMRAI::hier::PatchLevel<3>::Iterator p_it(level); p_it; p_it++)
        {
            const SAMRAI::tbox::Pointer<SAMRAI::hier::Patch<3>> patch = level->getPatch(p_it());
            const SAMRAI::hier::Box<3>& patch_box = patch->getBox();
            const SAMRAI::hier::Index<3>& patch_lower = patch_box.lower();
            const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianPatchGeometry<3>> pgeom = patch->getPatchGeometry();
            const double* const x_lower = pgeom->getXLower();
            const double* const dx = pgeom->getDx();

            const SAMRAI::tbox::Pointer<SAMRAI::hier::PatchData<3>> u_patch_data = patch->getPatchData(u_data_idx);
            const SAMRAI::tbox::Pointer<SAMRAI::pdat::SideData<3, double>> u_sc_data = u_patch_data;
            const SAMRAI::tbox::Pointer<SAMRAI::pdat::CellData<3, double>> u_cc_data = u_patch_data;
            const SAMRAI::tbox::Pointer<SAMRAI::pdat::CellData<3, double>> p_cc_data = patch->getPatchData(p_data_idx);
            TBOX_ASSERT(u_sc_data || u_cc_data);
            TBOX_ASSERT(p_cc_data);
            TBOX_ASSERT(u_patch_data->getGhostCellWidth().min() >= 2);
            TBOX_ASSERT(p_cc_data->getGhostCellWidth().min() >= 2);

            for (std::size_t m = 0; m < n_points; ++m)
            {
                if (found_counts[m] > 0 || local_found[m] > 0) continue;

                const Vec3d X_eval = wrap_or_clamp_point(points[m], x_lo_dom, x_up_dom, is_periodic);
                SAMRAI::hier::Index<3> i_cell = IBTK::IndexUtilities::getCellIndex(X_eval.data(), grid_geom, ratio);
                for (int d = 0; d < 3; ++d)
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
                Vec3d X_pt = points[m];
                for (int d = 0; d < 3; ++d)
                {
                    if (is_periodic[d]) X_pt[d] = X_eval[d];
                }
                Vec3d xi;
                for (int d = 0; d < 3; ++d) xi[d] = (X_pt[d] - x_lower[d]) / dx[d];

                // Tensor-product 4-point weights and derivative weights for data staggered by offset[d] cells.
                const auto weights = [&](const Vec3d& offset,
                                         std::array<int, 3>& i0,
                                         std::array<std::array<double, 4>, 3>& phi,
                                         std::array<std::array<double, 4>, 3>& dphi)
                {
                    for (int d = 0; d < 3; ++d)
                    {
                        i0[d] = patch_lower(d) + static_cast<int>(std::floor(xi[d] - offset[d])) - 1;
                        for (int a = 0; a < 4; ++a)
                        {
                            const double r = static_cast<double>(i0[d] + a - patch_lower(d)) + offset[d] - xi[d];
                            phi[d][a] = ib_4_delta(r);
                            dphi[d][a] = ib_4_delta_deriv(r);
                        }
                    }
                };

                std::array<int, 3> i0;
                std::array<std::array<double, 4>, 3> phi, dphi;
                weights({ 0.5, 0.5, 0.5 }, i0, phi, dphi);
                double p_val = 0.0;
                Mat3d grad_u = zero_mat;
                const SAMRAI::hier::Box<3>& p_gbox = p_cc_data->getGhostBox();
                for (int c = 0; c < 4; ++c)
                {
                    for (int b = 0; b < 4; ++b)
                    {
                        for (int a = 0; a < 4; ++a)
                        {
                            const SAMRAI::hier::Index<3> idx(i0[0] + a, i0[1] + b, i0[2] + c);
                            if (p_gbox.contains(idx)) p_val += (*p_cc_data)(idx)*phi[0][a] * phi[1][b] * phi[2][c];
                            if (u_cc_data && u_cc_data->getGhostBox().contains(idx))
                            {
                                // Fai & Rycroft (2018) Eq. (63): grad u = -sum u grad(delta_h(x - X)).
                                const std::array<double, 3> w = { dphi[0][a] / dx[0] * phi[1][b] * phi[2][c],
                                                                  phi[0][a] * dphi[1][b] / dx[1] * phi[2][c],
                                                                  phi[0][a] * phi[1][b] * dphi[2][c] / dx[2] };
                                for (int comp = 0; comp < 3; ++comp)
                                {
                                    const double u_val = (*u_cc_data)(idx, comp);
                                    for (int dd = 0; dd < 3; ++dd) grad_u[3 * comp + dd] -= u_val * w[dd];
                                }
                            }
                        }
                    }
                }
                if (u_sc_data)
                {
                    for (int comp = 0; comp < 3; ++comp)
                    {
                        Vec3d offset = { 0.5, 0.5, 0.5 };
                        offset[comp] = 0.0;
                        weights(offset, i0, phi, dphi);
                        const SAMRAI::pdat::ArrayData<3, double>& u_arr = u_sc_data->getArrayData(comp);
                        const SAMRAI::hier::Box<3>& u_gbox = u_arr.getBox();
                        for (int c = 0; c < 4; ++c)
                        {
                            for (int b = 0; b < 4; ++b)
                            {
                                for (int a = 0; a < 4; ++a)
                                {
                                    const SAMRAI::hier::Index<3> idx(i0[0] + a, i0[1] + b, i0[2] + c);
                                    if (!u_gbox.contains(idx)) continue;
                                    const double u_val = u_arr(idx, 0);
                                    grad_u[3 * comp + 0] -= u_val * dphi[0][a] / dx[0] * phi[1][b] * phi[2][c];
                                    grad_u[3 * comp + 1] -= u_val * phi[0][a] * dphi[1][b] / dx[1] * phi[2][c];
                                    grad_u[3 * comp + 2] -= u_val * phi[0][a] * phi[1][b] * dphi[2][c] / dx[2];
                                }
                            }
                        }
                    }
                }

                local_found[m] = 1;
                for (int q = 0; q < 9; ++q) packed_vals[n_vals * m + q] = grad_u[q];
                packed_vals[n_vals * m + 9] = p_val;
            }
        }

        IBTK::IBTK_MPI::sumReduction(local_found.data(), static_cast<int>(n_points));
        for (std::size_t m = 0; m < n_points; ++m) found_counts[m] += local_found[m];
    }

    IBTK::IBTK_MPI::sumReduction(packed_vals.data(), static_cast<int>(n_vals * n_points));
    for (std::size_t m = 0; m < n_points; ++m)
    {
        if (found_counts[m] > 0)
        {
            valid_out[m] = true;
            const double inv = 1.0 / static_cast<double>(found_counts[m]);
            for (int q = 0; q < 9; ++q) grad_u_out[m][q] = packed_vals[n_vals * m + q] * inv;
            p_out[m] = packed_vals[n_vals * m + 9] * inv;
        }
    }
}
#endif // NDIM == 3
} // namespace IBLubrication3d

/*!
 * \brief Three-dimensional IBMethod subclass extending the Lubricated Immersed Boundary method of Fai & Rycroft (2018).
 *
 * Physics follows Eqs. (5)-(7); bicubic Hermite heights and surface operators are a new three-dimensional
 * discretization on IBLubrication3d::SurfaceGrid surfaces. NDIM == 3 and IB_4 are required.
 */
class LubricatedIBMethod3d : public IBMethod
{
public:
    LubricatedIBMethod3d(std::string object_name,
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

    /*!
     * Set the lubrication parameters after validating them.
     */
    void setLubricationParameters(const IBLubrication3d::LubricationParameters& params)
    {
        params.validate();
        d_lub_params = params;
    }

    /*!
     * Return the lubrication parameters.
     */
    const IBLubrication3d::LubricationParameters& getLubricationParameters() const
    {
        return d_lub_params;
    }

    /*!
     * Register a pair of surfaces separated by a thin gap. The lower normal must point into the gap.
     */
    void registerLubricationPair(const IBLubrication3d::LubricationPair& pair)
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
        if (pair.lower_grid.ni < 2 || pair.lower_grid.nj < 2 || pair.upper_grid.ni < 2 || pair.upper_grid.nj < 2)
        {
            TBOX_ERROR(d_object_name << "::registerLubricationPair():\n"
                                     << "  each surface grid requires at least two nodes in each logical direction\n");
        }
        d_lub_pairs.push_back(pair);
    }

    /*!
     * Remove all registered pairs.
     */
    void clearLubricationPairs()
    {
        d_lub_pairs.clear();
    }

    /*!
     * Return the registered pairs.
     */
    const std::vector<IBLubrication3d::LubricationPair>& getLubricationPairs() const
    {
        return d_lub_pairs;
    }

    /*!
     * Return gap statistics from the most recent velocity interpolation.
     */
    const IBLubrication3d::LubricationStats& getLastLubricationStats() const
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
            const IBLubrication3d::LubricationPair& pair = d_lub_pairs[p];
            const std::string pfx = "pair_" + std::to_string(p) + "_";
            lub_db->putString(pfx + "lower_name", pair.lower_structure_name);
            lub_db->putString(pfx + "upper_name", pair.upper_structure_name);
            lub_db->putInteger(pfx + "lower_id", pair.lower_structure_id);
            lub_db->putInteger(pfx + "upper_id", pair.upper_structure_id);
            lub_db->putInteger(pfx + "lower_normal_sign", pair.lower_normal_sign);
            putGrid(lub_db, pfx + "lower_", pair.lower_grid);
            putGrid(lub_db, pfx + "upper_", pair.upper_grid);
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

#if (NDIM != 3)
        TBOX_ERROR(d_object_name << "::interpolateVelocity():\n"
                                 << "  three-dimensional simulations are required\n");
#else
        if (d_interp_kernel_fcn != "IB_4")
        {
            TBOX_ERROR(d_object_name << "::interpolateVelocity():\n"
                                     << "  delta_fcn=\"" << d_interp_kernel_fcn
                                     << "\" is not supported; use \"IB_4\"\n");
        }
        computeLubricationCorrection(u_data_idx, data_time);
#endif
    }

private:
#if (NDIM == 3)
    void computeLubricationCorrection(const int u_data_idx, const double data_time)
    {
        using namespace IBLubrication3d;
        INSHierarchyIntegrator* const ins_integrator = getINSHierarchyIntegrator();
        TBOX_ASSERT(ins_integrator);
        const double mu = ins_integrator->getStokesSpecifications()->getMu();
        if (!std::isfinite(mu) || !(mu > 0.0))
        {
            TBOX_ERROR(d_object_name << "::interpolateVelocity():\n"
                                     << "  invalid fluid viscosity mu=" << mu << "\n");
        }

        d_last_stats = LubricationStats();
        const int coarsest_ln = 0;
        const int finest_ln = d_hierarchy->getFinestLevelNumber();
        const std::vector<bool> deallocate_p_lub = fillLubricationPressure(data_time);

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
        const Vec3d domain_len = { x_up_raw[0] - x_lo_raw[0], x_up_raw[1] - x_lo_raw[1], x_up_raw[2] - x_lo_raw[2] };
        const std::array<int, 3> is_periodic = { periodic_shift(0) > 0 ? 1 : 0,
                                                 periodic_shift(1) > 0 ? 1 : 0,
                                                 periodic_shift(2) > 0 ? 1 : 0 };
        const double* const coarse_dx = grid_geom->getDx();

        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;

            SAMRAI::tbox::Pointer<SAMRAI::hier::PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            const SAMRAI::hier::IntVector<NDIM>& ratio = level->getRatio();
            double dx_max = 0.0;
            for (int d = 0; d < 3; ++d) dx_max = std::max(dx_max, coarse_dx[d] / ratio(d));
            const double delta_outer = d_lub_params.outer_probe_distance_cells * dx_max;
            const double h_search_max = d_lub_params.h_search_max_cells * dx_max;
            const double h_cut_inner = d_lub_params.h_cutoff_inner_cells * dx_max;
            const double h_cut_outer = d_lub_params.h_cutoff_outer_cells * dx_max;
            const auto get_weight = [&](const double h_val) -> double
            { return d_lub_params.use_cutoff ? smooth_cutoff_weight(h_val, h_cut_inner, h_cut_outer) : 1.0; };

            // Evaluate the current Lagrangian force at (X_LE, U_IB, data_time) into a temporary LData without
            // altering the force arrays of IBMethod.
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
            std::vector<double> global_X_U_F(static_cast<std::size_t>(9 * n_global_nodes), 0.0);
            {
                const double* const X_arr = (*X_LE_data)[ln]->getLocalFormVecArray()->data();
                const double* const U_arr = (*U_data)[ln]->getLocalFormVecArray()->data();
                const double* const F_arr = F_tmp->getLocalFormVecArray()->data();
                for (const IBTK::LNode* node : local_nodes)
                {
                    const std::size_t base = static_cast<std::size_t>(9 * node->getLagrangianIndex());
                    const int loc_idx = node->getLocalPETScIndex();
                    for (int d = 0; d < 3; ++d)
                    {
                        global_X_U_F[base + d] = X_arr[3 * loc_idx + d];
                        global_X_U_F[base + 3 + d] = U_arr[3 * loc_idx + d];
                        global_X_U_F[base + 6 + d] = F_arr[3 * loc_idx + d];
                    }
                }
                (*X_LE_data)[ln]->restoreArrays();
                (*U_data)[ln]->restoreArrays();
                F_tmp->restoreArrays();
                IBTK::IBTK_MPI::sumReduction(global_X_U_F.data(), static_cast<int>(global_X_U_F.size()));
            }

            std::vector<Vec3d> delta_U_accum(n_global_nodes, { 0.0, 0.0, 0.0 });
            std::vector<double> weight_accum(n_global_nodes, 0.0);

            for (const LubricationPair& pair : d_lub_pairs)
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
                if (n0 != pair.lower_grid.size() || nh != pair.upper_grid.size())
                {
                    TBOX_ERROR(d_object_name << "::interpolateVelocity():\n"
                                             << "  surface grid sizes " << pair.lower_grid.size() << " and "
                                             << pair.upper_grid.size() << " do not match structure sizes " << n0
                                             << " and " << nh << "\n");
                }

                // Surface positions, IB velocities, tractions F / J, and their bicubic Hermite data.
                struct SurfaceState
                {
                    HermiteSurface surf;
                    std::vector<Vec3d> U_ib, f_trac;
                    HermiteField U_field, f_field;
                };
                const auto extract_surface =
                    [&](const std::pair<int, int>& range, const SurfaceGrid& grid, const int normal_sign)
                {
                    SurfaceState st;
                    const int count = range.second - range.first;
                    std::vector<Vec3d> X(count), F(count);
                    st.U_ib.resize(count);
                    st.f_trac.resize(count);
                    for (int k = 0; k < count; ++k)
                    {
                        const std::size_t base = static_cast<std::size_t>(9 * (range.first + k));
                        for (int d = 0; d < 3; ++d)
                        {
                            X[k][d] = global_X_U_F[base + d];
                            st.U_ib[k][d] = global_X_U_F[base + 3 + d];
                            F[k][d] = global_X_U_F[base + 6 + d];
                        }
                    }
                    build_hermite_surface(X, grid, normal_sign, domain_len, is_periodic, st.surf);
                    for (int k = 0; k < count; ++k)
                    {
                        const double inv_area = (st.surf.area[k] > 0.0) ? (1.0 / st.surf.area[k]) : 0.0;
                        st.f_trac[k] = scale3(inv_area, F[k]);
                    }
                    st.U_field = build_hermite_field(st.U_ib, st.surf);
                    st.f_field = build_hermite_field(st.f_trac, st.surf);
                    return st;
                };
                const SurfaceState lo = extract_surface(lower_range, pair.lower_grid, pair.lower_normal_sign);
                const SurfaceState up = extract_surface(upper_range, pair.upper_grid, 1);
                const std::vector<Vec3d>& N0 = lo.surf.N;

                // 1) Heights above each lower node and below each upper node (Sec. 3.3 and Appendix A analogs).
                // With h_search_max > 0, only cells binned near the node are candidates.
                CellSpatialHash lower_hash, upper_hash;
                std::vector<int> cand, stamp_lo, stamp_up;
                double rho_max = 0.0;
                for (const double r : lo.surf.cell_radius) rho_max = std::max(rho_max, r);
                for (const double r : up.surf.cell_radius) rho_max = std::max(rho_max, r);
                const double query_radius = h_search_max + 2.5 * rho_max;
                const bool use_hash = h_search_max > 0.0;
                if (use_hash)
                {
                    const Vec3d x_lo_dom = { x_lo_raw[0], x_lo_raw[1], x_lo_raw[2] };
                    const double bin_size = dx_max;
                    lower_hash.build(lo.surf, x_lo_dom, domain_len, is_periodic, bin_size);
                    upper_hash.build(up.surf, x_lo_dom, domain_len, is_periodic, bin_size);
                    stamp_lo.assign(lo.surf.cell_center.size(), 0);
                    stamp_up.assign(up.surf.cell_center.size(), 0);
                }
                int stamp_counter = 1;
                std::vector<HeightHit> lower_hits(n0), upper_hits(nh);
                for (int i = 0; i < n0; ++i)
                {
                    if (use_hash) upper_hash.query(lo.surf.X[i], query_radius, cand, stamp_up, stamp_counter++);
                    lower_hits[i] = find_height_from_lower(lo.surf.X[i],
                                                           N0[i],
                                                           up.surf,
                                                           domain_len,
                                                           is_periodic,
                                                           d_lub_params.min_height_tol,
                                                           h_search_max,
                                                           d_lub_params.max_newton_iters,
                                                           d_lub_params.newton_tol,
                                                           use_hash ? &cand : nullptr);
                }
                std::vector<Vec3d> Nh_aligned(nh, { 0.0, 0.0, 0.0 });
                for (int j = 0; j < nh; ++j)
                {
                    if (use_hash) lower_hash.query(up.surf.X[j], query_radius, cand, stamp_lo, stamp_counter++);
                    upper_hits[j] = find_height_from_upper(up.surf.X[j],
                                                           lo.surf,
                                                           domain_len,
                                                           is_periodic,
                                                           d_lub_params.min_height_tol,
                                                           h_search_max,
                                                           d_lub_params.max_newton_iters,
                                                           d_lub_params.newton_tol,
                                                           use_hash ? &cand : nullptr);
                    Nh_aligned[j] = up.surf.N[j];
                    if (upper_hits[j].found && dot3(Nh_aligned[j], upper_hits[j].N_other) < 0.0)
                    {
                        Nh_aligned[j] = scale3(-1.0, Nh_aligned[j]);
                    }
                }

                // 2) Batch all outer evaluations into a single collective call.
                std::vector<Vec3d> points;
                points.reserve(static_cast<std::size_t>(2 * (n0 + nh)));
                std::vector<int> lower_pt_0m(n0, -1), lower_pt_hp(n0, -1), upper_pt_0m(nh, -1), upper_pt_hp(nh, -1);
                for (int i = 0; i < n0; ++i)
                {
                    if (!lower_hits[i].found) continue;
                    lower_pt_0m[i] = static_cast<int>(points.size());
                    points.push_back(sub3(lo.surf.X[i], scale3(delta_outer, N0[i])));
                    lower_pt_hp[i] = static_cast<int>(points.size());
                    points.push_back(add3(lower_hits[i].X_proj, scale3(delta_outer, lower_hits[i].N_other)));
                }
                for (int j = 0; j < nh; ++j)
                {
                    if (!upper_hits[j].found) continue;
                    upper_pt_0m[j] = static_cast<int>(points.size());
                    points.push_back(sub3(upper_hits[j].X_proj, scale3(delta_outer, upper_hits[j].N_other)));
                    upper_pt_hp[j] = static_cast<int>(points.size());
                    points.push_back(add3(up.surf.X[j], scale3(delta_outer, Nh_aligned[j])));
                }
                std::vector<Mat3d> grad_u_pts;
                std::vector<double> p_pts;
                std::vector<bool> pt_valid;
                evaluate_velocity_gradient_and_pressure(
                    d_hierarchy, u_data_idx, d_p_lub_idx, points, grad_u_pts, p_pts, pt_valid);

                // 3) Thin-film relative velocities at the nodes of one surface. Quantities "self" belong to the
                // node and "other" to its hit on the opposite surface.
                struct GapState
                {
                    std::vector<bool> active;
                    std::vector<double> h, P;
                    std::vector<Vec3d> Y, N, dU_t, U_avg, U_h, U_other;
                    std::vector<double> dU_perp;
                };
                const auto solve_gap = [&](const bool is_lower,
                                           const SurfaceState& self,
                                           const SurfaceState& other,
                                           const std::vector<HeightHit>& hits,
                                           const std::vector<int>& pt_0m,
                                           const std::vector<int>& pt_hp,
                                           const SurfaceGrid& grid)
                {
                    const int n = grid.size();
                    GapState g;
                    g.active.assign(n, false);
                    g.h.assign(n, 0.0);
                    g.P.assign(n, 0.0);
                    g.Y.assign(n, { 0.0, 0.0, 0.0 });
                    g.N.assign(n, { 0.0, 0.0, 1.0 });
                    g.dU_t = g.U_avg = g.U_h = g.U_other = g.Y;
                    for (int k = 0; k < n; ++k)
                    {
                        const HeightHit& hit = hits[k];
                        if (!hit.found || !pt_valid[pt_0m[k]] || !pt_valid[pt_hp[k]]) continue;
                        const Vec3d U_o = eval_hermite_field(other.U_field, other.surf, hit.cell, hit.s, hit.t);
                        const Vec3d f_o = eval_hermite_field(other.f_field, other.surf, hit.cell, hit.s, hit.t);
                        // Lower frame: N0 and the traction on each surface.
                        const Vec3d n0 = is_lower ? N0[k] : hit.N_other;
                        const Vec3d nh = is_lower ? hit.N_other : Nh_aligned[k];
                        const Vec3d& f0 = is_lower ? self.f_trac[k] : f_o;
                        const Vec3d& fh = is_lower ? f_o : self.f_trac[k];
                        const Vec3d dU_t = compute_tangential_velocity_diff(
                            hit.h, mu, n0, nh, f0, fh, grad_u_pts[pt_0m[k]], grad_u_pts[pt_hp[k]]);
                        const Vec3d U_sum_t = project_tangent(add3(self.U_ib[k], U_o), n0);
                        g.active[k] = true;
                        g.h[k] = hit.h;
                        g.Y[k] = is_lower ? self.surf.X[k] : hit.X_proj;
                        g.N[k] = n0;
                        g.dU_t[k] = dU_t;
                        g.U_avg[k] = scale3(0.5, U_sum_t);
                        g.U_h[k] = scale3(0.5, add3(U_sum_t, dU_t));
                        g.U_other[k] = U_o;
                        // Twice the gap pressure from Eqs. (31)-(32).
                        g.P[k] = dot3(f0, n0) - dot3(fh, nh) + p_pts[pt_hp[k]] + p_pts[pt_0m[k]];
                    }
                    if (d_lub_params.enable_normal_correction)
                    {
                        compute_normal_velocity_diff(grid,
                                                     g.active,
                                                     g.Y,
                                                     g.N,
                                                     g.h,
                                                     g.P,
                                                     g.U_avg,
                                                     g.U_h,
                                                     domain_len,
                                                     is_periodic,
                                                     /*project_steps*/ !is_lower,
                                                     mu,
                                                     g.dU_perp);
                    }
                    else
                    {
                        g.dU_perp.assign(n, 0.0);
                    }
                    return g;
                };

                // 4) Replace U_h - U_0 at each node with the thin-film value while preserving U_h + U_0.
                const auto apply_corrections = [&](const bool is_lower,
                                                   const SurfaceState& self,
                                                   const GapState& g,
                                                   const int range_first,
                                                   int& num_active)
                {
                    const double sgn = is_lower ? 1.0 : -1.0;
                    for (int k = 0; k < static_cast<int>(g.active.size()); ++k)
                    {
                        if (!g.active[k]) continue;
                        const double w = get_weight(g.h[k]);
                        if (!(w > 0.0)) continue;
                        // Relative IB velocity U_h^IB - U_0^IB seen from this node.
                        const Vec3d rel_ib = scale3(sgn, sub3(g.U_other[k], self.U_ib[k]));
                        Vec3d corr = scale3(0.5 * sgn, sub3(project_tangent(rel_ib, g.N[k]), g.dU_t[k]));
                        if (d_lub_params.enable_normal_correction)
                        {
                            const double corr_perp = 0.5 * sgn * (dot3(rel_ib, g.N[k]) - g.dU_perp[k]);
                            corr = add3(corr, scale3(corr_perp, g.N[k]));
                        }
                        const int gid = range_first + k;
                        delta_U_accum[gid] = add3(delta_U_accum[gid], scale3(w, corr));
                        weight_accum[gid] += w;
                        d_last_stats.min_height = std::min(d_last_stats.min_height, g.h[k]);
                        d_last_stats.max_height = std::max(d_last_stats.max_height, g.h[k]);
                        ++num_active;
                    }
                };

                const GapState g_low = solve_gap(true, lo, up, lower_hits, lower_pt_0m, lower_pt_hp, pair.lower_grid);
                apply_corrections(true, lo, g_low, lower_range.first, d_last_stats.num_active_lower_nodes);
                const GapState g_up = solve_gap(false, up, lo, upper_hits, upper_pt_0m, upper_pt_hp, pair.upper_grid);
                apply_corrections(false, up, g_up, upper_range.first, d_last_stats.num_active_upper_nodes);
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
                for (int d = 0; d < 3; ++d) U_arr[3 * loc_idx + d] += delta_U_accum[lag_idx][d] * scale;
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
            if (deallocate_p_lub[ln]) d_hierarchy->getPatchLevel(ln)->deallocatePatchData(d_p_lub_idx);
        }
    }
#endif

    // Copy the current pressure into the scratch pressure and fill its ghost cells; returns the levels on which the
    // scratch data were allocated by this call.
    std::vector<bool> fillLubricationPressure(const double data_time)
    {
        INSHierarchyIntegrator* const ins_integrator = getINSHierarchyIntegrator();
        const int coarsest_ln = 0;
        const int finest_ln = d_hierarchy->getFinestLevelNumber();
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
        return deallocate_p_lub;
    }

    static void putGrid(const SAMRAI::tbox::Pointer<SAMRAI::tbox::Database>& db,
                        const std::string& pfx,
                        const IBLubrication3d::SurfaceGrid& grid)
    {
        db->putInteger(pfx + "ni", grid.ni);
        db->putInteger(pfx + "nj", grid.nj);
        db->putBool(pfx + "closed_i", grid.closed_i);
        db->putBool(pfx + "closed_j", grid.closed_j);
    }

    static IBLubrication3d::SurfaceGrid getGrid(const SAMRAI::tbox::Pointer<SAMRAI::tbox::Database>& db,
                                                const std::string& pfx)
    {
        IBLubrication3d::SurfaceGrid grid;
        grid.ni = db->getInteger(pfx + "ni");
        grid.nj = db->getInteger(pfx + "nj");
        grid.closed_i = db->getBool(pfx + "closed_i");
        grid.closed_j = db->getBool(pfx + "closed_j");
        return grid;
    }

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
            IBLubrication3d::LubricationPair& pair = d_lub_pairs[p];
            pair.lower_structure_name = lub_db->getString(pfx + "lower_name");
            pair.upper_structure_name = lub_db->getString(pfx + "upper_name");
            pair.lower_structure_id = lub_db->getInteger(pfx + "lower_id");
            pair.upper_structure_id = lub_db->getInteger(pfx + "upper_id");
            pair.lower_normal_sign = lub_db->getInteger(pfx + "lower_normal_sign");
            pair.lower_grid = getGrid(lub_db, pfx + "lower_");
            pair.upper_grid = getGrid(lub_db, pfx + "upper_");
        }
    }

    // Lubrication parameters, registered pairs, last statistics, and the scratch pressure with filled ghost cells.
    IBLubrication3d::LubricationParameters d_lub_params;
    std::vector<IBLubrication3d::LubricationPair> d_lub_pairs;
    IBLubrication3d::LubricationStats d_last_stats;
    SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> d_p_lub_var;
    int d_p_lub_idx = IBTK::invalid_index;
};
} // namespace IBAMR

#endif // included_IBAMR_IBLubrication3d
