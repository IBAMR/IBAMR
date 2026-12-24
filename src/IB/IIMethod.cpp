// ---------------------------------------------------------------------
//
// Copyright (c) 2018 - 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/IIMethod.h>
#include <ibamr/INSHierarchyIntegrator.h>
#include <ibamr/ibamr_utilities.h>

#include <ibtk/FEDataInterpolation.h>
#include <ibtk/FEDataManager.h>
#include <ibtk/IBTK_CHKERRQ.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/IndexUtilities.h>
#include <ibtk/LEInteractor.h>
#include <ibtk/RobinPhysBdryPatchStrategy.h>
#include <ibtk/SAMRAIDataCache.h>
#include <ibtk/SAMRAIGhostDataAccumulator.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/libmesh_utilities.h>

#include <tbox/Array.h>
#include <tbox/Database.h>
#include <tbox/MathUtilities.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>
#include <tbox/RestartManager.h>
#include <tbox/SAMRAI_MPI.h>
#include <tbox/Utilities.h>

#include <libmesh/boundary_info.h>
#include <libmesh/compare_types.h>
#include <libmesh/dense_vector.h>
#include <libmesh/dof_map.h>
#include <libmesh/edge.h>
#include <libmesh/elem.h>
#include <libmesh/enum_fe_family.h>
#include <libmesh/enum_order.h>
#include <libmesh/enum_parallel_type.h>
#include <libmesh/enum_quadrature_type.h>
#include <libmesh/enum_xdr_mode.h>
#include <libmesh/equation_systems.h>
#include <libmesh/face.h>
#include <libmesh/fe_base.h>
#include <libmesh/fe_type.h>
#include <libmesh/fem_context.h>
#include <libmesh/id_types.h>
#include <libmesh/libmesh_common.h>
#include <libmesh/libmesh_config.h>
#include <libmesh/libmesh_version.h>
#include <libmesh/mesh_base.h>
#include <libmesh/node.h>
#include <libmesh/numeric_vector.h>
#include <libmesh/petsc_vector.h>
#include <libmesh/point.h>
#include <libmesh/quadrature.h>
#include <libmesh/string_to_enum.h>
#include <libmesh/system.h>
#include <libmesh/tensor_value.h>
#include <libmesh/type_vector.h>
#include <libmesh/variant_filter_iterator.h>
#include <libmesh/vector_value.h>

#include <petscvec.h>

#include <BasePatchHierarchy.h>
#include <BasePatchLevel.h>
#include <Box.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <CellIndex.h>
#include <GriddingAlgorithm.h>
#include <HierarchyDataOpsManager.h>
#include <HierarchyDataOpsReal.h>
#include <Index.h>
#include <IntVector.h>
#include <LoadBalancer.h>
#include <Patch.h>
#include <PatchData.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <RefineSchedule.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideIndex.h>
#include <Variable.h>
#include <VariableDatabase.h>

#include <ibamr/namespaces.h> // IWYU pragma: keep

IBTK_DISABLE_EXTRA_WARNINGS
#include <boost/geometry/geometries/box.hpp>
#include <boost/geometry/geometries/point.hpp>
#include <boost/geometry/index/rtree.hpp>
#include <boost/multi_array.hpp>
IBTK_ENABLE_EXTRA_WARNINGS

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <ostream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace SAMRAI
{
namespace xfer
{
template <int DIM>
class CoarsenSchedule;
} // namespace xfer
} // namespace SAMRAI

using namespace libMesh;

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
static Timer* t_preprocess_integrate_data;
static Timer* t_postprocess_integrate_data;
static Timer* t_interpolate_velocity;
static Timer* t_compute_lagrangian_force;
static Timer* t_spread_force;
static Timer* t_add_workload_estimate;
static Timer* t_begin_data_redistribution;
static Timer* t_end_data_redistribution;
static Timer* t_apply_gradient_detector;
// Version of IIMethod restart file data.
static const int IIM_VERSION = 5;

std::string
libmesh_restart_file_name(const std::string& object_name,
                          const std::string& restart_dump_dirname,
                          unsigned int time_step_number,
                          unsigned int part,
                          const std::string& extension)
{
    std::ostringstream file_name_prefix;
    file_name_prefix << restart_dump_dirname << "/libmesh_data_" << object_name << "_part_" << part << "."
                     << std::setw(6) << std::setfill('0') << std::right << time_step_number << "." << extension;
    return file_name_prefix.str();
}

#if (NDIM == 2)
// Linear segment in two spatial dimensions with endpoint velocity-gradient jumps
// (Facci, Sun, and Griffith, J. Comput. Phys. 567 (2026) 115303).
struct Segment2D
{
    unsigned int part = 0;
    libMesh::dof_id_type elem_id = libMesh::DofObject::invalid_id;
    int periodic_shift_id = 0;
    libMesh::Point p0;
    libMesh::Point p1;
    libMesh::VectorValue<double> normal;
    std::array<std::array<double, 2>, 2> du_jump_0{ { { { 0.0, 0.0 } }, { { 0.0, 0.0 } } } };
    std::array<std::array<double, 2>, 2> du_jump_1{ { { { 0.0, 0.0 } }, { { 0.0, 0.0 } } } };
};

// Spatial R-tree index over segments in two spatial dimensions for fast
// stencil ray-intersection queries.
class SegmentIndex2D
{
public:
    using Point2D = boost::geometry::model::point<double, 2, boost::geometry::cs::cartesian>;
    using Box2D = boost::geometry::model::box<Point2D>;
    using Entry = std::pair<Box2D, std::size_t>;
    using RTree = boost::geometry::index::rtree<Entry, boost::geometry::index::rstar<16>>;

    void build(std::vector<Segment2D> segments)
    {
        d_segments = std::move(segments);
        std::vector<Entry> entries;
        entries.reserve(d_segments.size());
        for (std::size_t idx = 0; idx < d_segments.size(); ++idx)
        {
            const Segment2D& seg = d_segments[idx];
            const double min_x = std::min(seg.p0(0), seg.p1(0));
            const double min_y = std::min(seg.p0(1), seg.p1(1));
            const double max_x = std::max(seg.p0(0), seg.p1(0));
            const double max_y = std::max(seg.p0(1), seg.p1(1));
            entries.emplace_back(Box2D(Point2D(min_x, min_y), Point2D(max_x, max_y)), idx);
        }
        d_rtree = RTree(entries.begin(), entries.end());
    }

    bool empty() const
    {
        return d_segments.empty();
    }

    const Segment2D& segment(const std::size_t idx) const
    {
        return d_segments[idx];
    }

    void queryBox(const libMesh::Point& lo, const libMesh::Point& hi, std::vector<std::size_t>& out_indices) const
    {
        out_indices.clear();
        if (d_segments.empty()) return;
        const Box2D query_box(Point2D(lo(0), lo(1)), Point2D(hi(0), hi(1)));
        std::vector<Entry> matches;
        d_rtree.query(boost::geometry::index::intersects(query_box), std::back_inserter(matches));
        out_indices.reserve(matches.size());
        for (const Entry& entry : matches)
        {
            out_indices.push_back(entry.second);
        }
    }

private:
    std::vector<Segment2D> d_segments;
    RTree d_rtree;
};

// Intersect x(t) = r_0 + t * r with seg, returning true for t in (0, 1) and xi in [-1, 1].
bool
intersect_segment_2d(const libMesh::Point& ray_origin,
                     const libMesh::VectorValue<double>& ray_vec,
                     const Segment2D& seg,
                     double& t_ray,
                     double& xi_seg,
                     const double endpoint_tol = 1.0e-12)
{
    const double rx = ray_vec(0);
    const double ry = ray_vec(1);
    const double ex = seg.p1(0) - seg.p0(0);
    const double ey = seg.p1(1) - seg.p0(1);

    const double ray_len = std::hypot(rx, ry);
    const double seg_len = std::hypot(ex, ey);
    const double denom = rx * ey - ry * ex;
    if (std::abs(denom) <= 1.0e-14 * ray_len * seg_len)
    {
        return false;
    }

    const double dx0 = seg.p0(0) - ray_origin(0);
    const double dy0 = seg.p0(1) - ray_origin(1);

    t_ray = (dx0 * ey - dy0 * ex) / denom;
    if (!(t_ray > 1.0e-12 && t_ray < 1.0))
    {
        return false;
    }

    const double s = (dx0 * ry - dy0 * rx) / denom;
    if (s < -endpoint_tol || s > 1.0 + endpoint_tol)
    {
        return false;
    }

    const double s_clamped = std::clamp(s, 0.0, 1.0);
    xi_seg = 2.0 * s_clamped - 1.0;
    return true;
} // intersect_segment_2d

// Accumulate secondary velocity-gradient jump corrections along (x_corner - alpha_k)
// across all distinct segment crossings strictly between alpha_k and x_corner.
double
compute_secondary_velocity_correction_2d(const SegmentIndex2D& index,
                                         const unsigned int self_part,
                                         const libMesh::dof_id_type self_elem_id,
                                         const libMesh::Point& alpha_k,
                                         const libMesh::Point& x_corner,
                                         const int comp,
                                         const double mu,
                                         const double dedup_tol = 1.0e-9)
{
    if (index.empty()) return 0.0;

    const libMesh::VectorValue<double> ray(x_corner(0) - alpha_k(0), x_corner(1) - alpha_k(1), 0.0);
    const double ray_len = std::hypot(ray(0), ray(1));
    if (ray_len <= 1.0e-14) return 0.0;

    const double pad = std::max(1.0e-12 * std::max(1.0, ray_len), dedup_tol);
    const libMesh::Point lo(std::min(alpha_k(0), x_corner(0)) - pad, std::min(alpha_k(1), x_corner(1)) - pad, 0.0);
    const libMesh::Point hi(std::max(alpha_k(0), x_corner(0)) + pad, std::max(alpha_k(1), x_corner(1)) + pad, 0.0);

    std::vector<std::size_t> candidate_indices;
    index.queryBox(lo, hi, candidate_indices);
    if (candidate_indices.empty()) return 0.0;

    struct RayHit
    {
        double t_ray;
        double xi_seg;
        libMesh::Point x_hit;
        double crossing_sign;
        std::size_t seg_idx;
        unsigned int part;
        libMesh::dof_id_type elem_id;
        int periodic_shift_id;
    };

    std::vector<RayHit> hits;
    hits.reserve(candidate_indices.size());

    for (const std::size_t seg_idx : candidate_indices)
    {
        const Segment2D& seg = index.segment(seg_idx);
        if (seg.part == self_part && seg.elem_id == self_elem_id && seg.periodic_shift_id == 0)
        {
            continue;
        }

        double t_ray = 0.0;
        double xi_seg = 0.0;
        if (!intersect_segment_2d(alpha_k, ray, seg, t_ray, xi_seg))
        {
            continue;
        }

        const double rn = ray(0) * seg.normal(0) + ray(1) * seg.normal(1);
        if (std::abs(rn) <= 1.0e-14 * ray_len)
        {
            continue;
        }

        const libMesh::Point x_hit(alpha_k(0) + t_ray * ray(0), alpha_k(1) + t_ray * ray(1), 0.0);
        const double crossing_sign = (rn > 0.0) ? 1.0 : -1.0;
        hits.push_back(
            RayHit{ t_ray, xi_seg, x_hit, crossing_sign, seg_idx, seg.part, seg.elem_id, seg.periodic_shift_id });
    }

    if (hits.empty()) return 0.0;

    // Sort deterministically by ray parameter and element identity.
    std::sort(hits.begin(),
              hits.end(),
              [](const RayHit& a, const RayHit& b)
              {
                  if (a.t_ray != b.t_ray) return a.t_ray < b.t_ray;
                  return std::tie(a.part, a.elem_id, a.periodic_shift_id, a.seg_idx) <
                         std::tie(b.part, b.elem_id, b.periodic_shift_id, b.seg_idx);
              });

    std::vector<RayHit> accepted;
    accepted.reserve(hits.size());
    for (const RayHit& hit : hits)
    {
        bool duplicate = false;
        for (const RayHit& prev : accepted)
        {
            if (prev.part == hit.part && prev.crossing_sign == hit.crossing_sign)
            {
                const double dist = std::hypot(hit.x_hit(0) - prev.x_hit(0), hit.x_hit(1) - prev.x_hit(1));
                if (dist <= dedup_tol)
                {
                    duplicate = true;
                    break;
                }
            }
        }
        if (!duplicate)
        {
            accepted.push_back(hit);
        }
    }

    double secondary_corr = 0.0;
    for (const RayHit& hit : accepted)
    {
        const Segment2D& seg = index.segment(hit.seg_idx);
        const double w0 = 0.5 * (1.0 - hit.xi_seg);
        const double w1 = 0.5 * (1.0 + hit.xi_seg);
        const double mu_du_dx = w0 * seg.du_jump_0[comp][0] + w1 * seg.du_jump_1[comp][0];
        const double mu_du_dy = w0 * seg.du_jump_0[comp][1] + w1 * seg.du_jump_1[comp][1];
        const double dx_rem = x_corner(0) - hit.x_hit(0);
        const double dy_rem = x_corner(1) - hit.x_hit(1);
        secondary_corr += hit.crossing_sign * (mu_du_dx * dx_rem + mu_du_dy * dy_rem) / mu;
    }

    return secondary_corr;
} // compute_secondary_velocity_correction_2d

std::vector<SegmentIndex2D>
build_patch_segment_indices_2d(const std::string& object_name,
                               Pointer<PatchHierarchy<NDIM>> hierarchy,
                               const std::vector<FEDataManager*>& fe_data_managers,
                               const std::vector<PetscVector<double>*>& x_vecs,
                               const std::vector<PetscVector<double>*>& x_ghost_vecs,
                               const std::vector<std::array<PetscVector<double>*, NDIM>>& du_jump_half_vecs,
                               const std::vector<std::array<PetscVector<double>*, NDIM>>& du_jump_ghost_vecs)
{
    const unsigned int num_parts = static_cast<unsigned int>(fe_data_managers.size());
    const int level_num = fe_data_managers[0]->getFinestPatchLevelNumber();
    Pointer<PatchLevel<NDIM>> seg_level = hierarchy->getPatchLevel(level_num);
    const Pointer<CartesianGridGeometry<NDIM>> grid_geom = seg_level->getGridGeometry();
    const IntVector<NDIM> periodic_shift = grid_geom->getPeriodicShift();
    const bool has_periodic = periodic_shift.max() > 0;
    const double* const x_lo_dom = grid_geom->getXLower();
    const double* const x_up_dom = grid_geom->getXUpper();
    const std::array<double, 2> domain_len = { { x_up_dom[0] - x_lo_dom[0], x_up_dom[1] - x_lo_dom[1] } };

    std::vector<std::vector<double>> x_global(has_periodic ? num_parts : 0);
    std::vector<std::array<std::vector<double>, NDIM>> du_global(has_periodic ? num_parts : 0);

    for (unsigned int p2 = 0; p2 < num_parts; ++p2)
    {
        TBOX_ASSERT(fe_data_managers[p2]->getFinestPatchLevelNumber() == level_num);
        TBOX_ASSERT(x_vecs[p2]);
        copy_and_synch(*x_vecs[p2], *x_ghost_vecs[p2]);
        x_ghost_vecs[p2]->close();
        if (has_periodic)
        {
            x_vecs[p2]->localize(x_global[p2]);
        }
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            copy_and_synch(*du_jump_half_vecs[p2][axis], *du_jump_ghost_vecs[p2][axis]);
            du_jump_ghost_vecs[p2][axis]->close();
            if (has_periodic)
            {
                du_jump_half_vecs[p2][axis]->localize(du_global[p2][axis]);
            }
        }
    }

    const int num_local_patches = seg_level->getProcessorMapping().getNumberOfLocalIndices();
    std::vector<std::vector<Segment2D>> patch_segments(num_local_patches);

    const std::vector<libMesh::Point> ref_pts_edge2 = { libMesh::Point(-1.0, 0.0, 0.0), libMesh::Point(1.0, 0.0, 0.0) };
    const std::vector<libMesh::Point> ref_pts_edge3 = { libMesh::Point(-1.0, 0.0, 0.0),
                                                        libMesh::Point(0.0, 0.0, 0.0),
                                                        libMesh::Point(1.0, 0.0, 0.0) };

    for (unsigned int p2 = 0; p2 < num_parts; ++p2)
    {
        EquationSystems* es_p2 = fe_data_managers[p2]->getEquationSystems();
        const MeshBase& mesh_p2 = es_p2->get_mesh();
        System& x_sys_p2 = es_p2->get_system(IIMethod::COORDS_SYSTEM_NAME);
        const FEType x_fe_type_p2 = x_sys_p2.get_dof_map().variable_type(0);
        FEDataManager::SystemDofMapCache& x_cache_p2 =
            *fe_data_managers[p2]->getDofMapCache(IIMethod::COORDS_SYSTEM_NAME);
        System& du0_sys_p2 = es_p2->get_system(IIMethod::VELOCITY_JUMP_SYSTEM_NAME[0]);
        const FEType du_fe_type_p2 = du0_sys_p2.get_dof_map().variable_type(0);
        std::array<FEDataManager::SystemDofMapCache*, NDIM> du_cache_p2;
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            du_cache_p2[axis] = fe_data_managers[p2]->getDofMapCache(IIMethod::VELOCITY_JUMP_SYSTEM_NAME[axis]);
        }

        std::unique_ptr<FEBase> fe_x_p2 = FEBase::build(1, x_fe_type_p2);
        const auto& phi_x_p2 = fe_x_p2->get_phi();
        std::unique_ptr<FEBase> fe_du_p2 = FEBase::build(1, du_fe_type_p2);
        const auto& phi_du_p2 = fe_du_p2->get_phi();

        boost::multi_array<double, 2> x_elem;
        std::array<boost::multi_array<double, 2>, NDIM> du_elem;
        std::vector<std::vector<unsigned int>> x_dofs_p2(NDIM);
        std::array<std::vector<std::vector<unsigned int>>, NDIM> du_dofs_p2;
        for (unsigned int axis = 0; axis < NDIM; ++axis) du_dofs_p2[axis].resize(NDIM);

        const auto append_elem_segments = [&](Elem* const elem,
                                              const bool from_global,
                                              std::vector<Segment2D>& dst,
                                              const double pad_lo_x,
                                              const double pad_lo_y,
                                              const double pad_hi_x,
                                              const double pad_hi_y,
                                              const bool include_unshifted)
        {
            const std::vector<libMesh::Point>* eval_pts = nullptr;
            if (elem->type() == libMesh::EDGE2)
            {
                eval_pts = &ref_pts_edge2;
            }
            else if (elem->type() == libMesh::EDGE3)
            {
                eval_pts = &ref_pts_edge3;
            }
            else
            {
                TBOX_ERROR(
                    object_name << "::interpolateVelocity():\n"
                                << "  use_near_contact_u_interp_correction supports EDGE2 and EDGE3 elements only\n");
            }

            for (unsigned int d = 0; d < NDIM; ++d)
            {
                x_cache_p2.dof_indices(elem, x_dofs_p2[d], d);
            }
            const unsigned int n_x_nodes = elem->n_nodes();
            if (from_global)
            {
                x_elem.resize(boost::extents[n_x_nodes][NDIM]);
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    for (unsigned int k = 0; k < n_x_nodes; ++k)
                    {
                        x_elem[k][d] = x_global[p2][x_dofs_p2[d][k]];
                    }
                }
            }
            else
            {
                get_values_for_interpolation(x_elem, *x_ghost_vecs[p2], x_dofs_p2);
            }

            for (unsigned int axis = 0; axis < NDIM; ++axis)
            {
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    du_cache_p2[axis]->dof_indices(elem, du_dofs_p2[axis][d], d);
                }
                const unsigned int n_du_nodes = static_cast<unsigned int>(du_dofs_p2[axis][0].size());
                if (from_global)
                {
                    du_elem[axis].resize(boost::extents[n_du_nodes][NDIM]);
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        for (unsigned int k = 0; k < n_du_nodes; ++k)
                        {
                            du_elem[axis][k][d] = du_global[p2][axis][du_dofs_p2[axis][d][k]];
                        }
                    }
                }
                else
                {
                    get_values_for_interpolation(du_elem[axis], *du_jump_ghost_vecs[p2][axis], du_dofs_p2[axis]);
                }
            }

            fe_x_p2->reinit(elem, eval_pts);
            fe_du_p2->reinit(elem, eval_pts);
            const unsigned int n_pts = static_cast<unsigned int>(eval_pts->size());
            const unsigned int n_du_nodes = static_cast<unsigned int>(du_dofs_p2[0][0].size());

            std::vector<libMesh::Point> pts(n_pts);
            std::vector<std::array<std::array<double, 2>, 2>> jumps(n_pts);
            for (unsigned int q = 0; q < n_pts; ++q)
            {
                for (unsigned int d = 0; d < 2; ++d)
                {
                    double xv = 0.0;
                    for (unsigned int k = 0; k < n_x_nodes; ++k) xv += x_elem[k][d] * phi_x_p2[k][q];
                    pts[q](d) = xv;
                }
                pts[q](2) = 0.0;
                for (unsigned int axis = 0; axis < 2; ++axis)
                {
                    for (unsigned int d = 0; d < 2; ++d)
                    {
                        double jv = 0.0;
                        for (unsigned int k = 0; k < n_du_nodes; ++k) jv += du_elem[axis][k][d] * phi_du_p2[k][q];
                        jumps[q][axis][d] = jv;
                    }
                }
            }

            for (unsigned int sub = 0; sub + 1 < n_pts; ++sub)
            {
                Segment2D base_seg;
                base_seg.part = p2;
                base_seg.elem_id = elem->id();
                base_seg.periodic_shift_id = 0;
                base_seg.p0 = pts[sub];
                base_seg.p1 = pts[sub + 1];
                base_seg.normal = (base_seg.p1 - base_seg.p0).cross(VectorValue<double>(0.0, 0.0, 1.0)).unit();
                base_seg.du_jump_0 = jumps[sub];
                base_seg.du_jump_1 = jumps[sub + 1];

                if (include_unshifted)
                {
                    dst.push_back(base_seg);
                }
                if (has_periodic && !include_unshifted)
                {
                    const int sx_lo = periodic_shift(0) ? -1 : 0;
                    const int sx_hi = periodic_shift(0) ? 1 : 0;
                    const int sy_lo = periodic_shift(1) ? -1 : 0;
                    const int sy_hi = periodic_shift(1) ? 1 : 0;
                    for (int sx = sx_lo; sx <= sx_hi; ++sx)
                    {
                        for (int sy = sy_lo; sy <= sy_hi; ++sy)
                        {
                            if (sx == 0 && sy == 0) continue;
                            const double ox = static_cast<double>(sx) * domain_len[0];
                            const double oy = static_cast<double>(sy) * domain_len[1];
                            const libMesh::Point q0(base_seg.p0(0) + ox, base_seg.p0(1) + oy, 0.0);
                            const libMesh::Point q1(base_seg.p1(0) + ox, base_seg.p1(1) + oy, 0.0);
                            const double s_lo_x = std::min(q0(0), q1(0));
                            const double s_hi_x = std::max(q0(0), q1(0));
                            const double s_lo_y = std::min(q0(1), q1(1));
                            const double s_hi_y = std::max(q0(1), q1(1));
                            if (s_hi_x >= pad_lo_x && s_lo_x <= pad_hi_x && s_hi_y >= pad_lo_y && s_lo_y <= pad_hi_y)
                            {
                                Segment2D img_seg = base_seg;
                                img_seg.periodic_shift_id = (sx + 1) * 3 + (sy + 1) + 1;
                                img_seg.p0 = q0;
                                img_seg.p1 = q1;
                                dst.push_back(img_seg);
                            }
                        }
                    }
                }
            }
        };

        int lp = 0;
        for (PatchLevel<NDIM>::Iterator p_it(seg_level); p_it; p_it++, ++lp)
        {
            const Pointer<Patch<NDIM>> patch = seg_level->getPatch(p_it());
            const Pointer<CartesianPatchGeometry<NDIM>> patch_geom = patch->getPatchGeometry();
            const double* const patch_dx = patch_geom->getDx();
            const double* const patch_x_lo = patch_geom->getXLower();
            const double* const patch_x_up = patch_geom->getXUpper();
            const double pad_lo_x = patch_x_lo[0] - 1.5 * patch_dx[0];
            const double pad_lo_y = patch_x_lo[1] - 1.5 * patch_dx[1];
            const double pad_hi_x = patch_x_up[0] + 1.5 * patch_dx[0];
            const double pad_hi_y = patch_x_up[1] + 1.5 * patch_dx[1];

            const std::vector<Elem*>& elems_p2 = fe_data_managers[p2]->getActivePatchElementMap()[lp];
            for (Elem* const elem : elems_p2)
            {
                append_elem_segments(elem,
                                     /*from_global*/ false,
                                     patch_segments[lp],
                                     pad_lo_x,
                                     pad_lo_y,
                                     pad_hi_x,
                                     pad_hi_y,
                                     /*include_unshifted*/ true);
            }

            if (has_periodic)
            {
                const bool touches_periodic =
                    (periodic_shift(0) && (std::abs(patch_x_lo[0] - x_lo_dom[0]) <= 2.0 * patch_dx[0] ||
                                           std::abs(patch_x_up[0] - x_up_dom[0]) <= 2.0 * patch_dx[0])) ||
                    (periodic_shift(1) && (std::abs(patch_x_lo[1] - x_lo_dom[1]) <= 2.0 * patch_dx[1] ||
                                           std::abs(patch_x_up[1] - x_up_dom[1]) <= 2.0 * patch_dx[1]));
                if (touches_periodic)
                {
                    for (auto el_it = mesh_p2.active_elements_begin(); el_it != mesh_p2.active_elements_end(); ++el_it)
                    {
                        Elem* const elem = *el_it;
                        double bx_lo = std::numeric_limits<double>::max();
                        double by_lo = std::numeric_limits<double>::max();
                        double bx_hi = -std::numeric_limits<double>::max();
                        double by_hi = -std::numeric_limits<double>::max();
                        const auto& x_dofs = x_cache_p2.dof_indices(elem);
                        for (unsigned int k = 0; k < elem->n_nodes(); ++k)
                        {
                            const unsigned int dof_x = x_dofs[0][k];
                            const unsigned int dof_y = x_dofs[1][k];
                            bx_lo = std::min(bx_lo, x_global[p2][dof_x]);
                            bx_hi = std::max(bx_hi, x_global[p2][dof_x]);
                            by_lo = std::min(by_lo, x_global[p2][dof_y]);
                            by_hi = std::max(by_hi, x_global[p2][dof_y]);
                        }
                        const bool near_dom_bdry =
                            (periodic_shift(0) &&
                             (bx_lo - x_lo_dom[0] <= 2.0 * patch_dx[0] || x_up_dom[0] - bx_hi <= 2.0 * patch_dx[0])) ||
                            (periodic_shift(1) &&
                             (by_lo - x_lo_dom[1] <= 2.0 * patch_dx[1] || x_up_dom[1] - by_hi <= 2.0 * patch_dx[1]));
                        if (near_dom_bdry)
                        {
                            append_elem_segments(elem,
                                                 /*from_global*/ true,
                                                 patch_segments[lp],
                                                 pad_lo_x,
                                                 pad_lo_y,
                                                 pad_hi_x,
                                                 pad_hi_y,
                                                 /*include_unshifted*/ false);
                        }
                    }
                }
            }
        }
    }

    std::vector<SegmentIndex2D> patch_segment_indices(num_local_patches);
    for (int lp = 0; lp < num_local_patches; ++lp)
    {
        patch_segment_indices[lp].build(std::move(patch_segments[lp]));
    }
    return patch_segment_indices;
}
#elif (NDIM == 3)
// Linear triangle in three spatial dimensions with vertex velocity-gradient jumps
// (Facci, Sun, and Griffith, J. Comput. Phys. 567 (2026) 115303).
struct Triangle3D
{
    unsigned int part = 0;
    libMesh::dof_id_type elem_id = libMesh::DofObject::invalid_id;
    int periodic_shift_id = 0;
    libMesh::Point p0;
    libMesh::Point p1;
    libMesh::Point p2;
    libMesh::VectorValue<double> normal;
    std::array<std::array<double, 3>, 3> du_jump_0{
        { { { 0.0, 0.0, 0.0 } }, { { 0.0, 0.0, 0.0 } }, { { 0.0, 0.0, 0.0 } } }
    };
    std::array<std::array<double, 3>, 3> du_jump_1{
        { { { 0.0, 0.0, 0.0 } }, { { 0.0, 0.0, 0.0 } }, { { 0.0, 0.0, 0.0 } } }
    };
    std::array<std::array<double, 3>, 3> du_jump_2{
        { { { 0.0, 0.0, 0.0 } }, { { 0.0, 0.0, 0.0 } }, { { 0.0, 0.0, 0.0 } } }
    };
};

// Spatial R-tree index over surface triangles in three spatial dimensions.
class TriangleIndex3D
{
public:
    using Point3D = boost::geometry::model::point<double, 3, boost::geometry::cs::cartesian>;
    using Box3D = boost::geometry::model::box<Point3D>;
    using Entry = std::pair<Box3D, std::size_t>;
    using RTree = boost::geometry::index::rtree<Entry, boost::geometry::index::rstar<16>>;

    void build(std::vector<Triangle3D> triangles)
    {
        d_triangles = std::move(triangles);
        std::vector<Entry> entries;
        entries.reserve(d_triangles.size());
        for (std::size_t idx = 0; idx < d_triangles.size(); ++idx)
        {
            const Triangle3D& tri = d_triangles[idx];
            const double min_x = std::min({ tri.p0(0), tri.p1(0), tri.p2(0) });
            const double min_y = std::min({ tri.p0(1), tri.p1(1), tri.p2(1) });
            const double min_z = std::min({ tri.p0(2), tri.p1(2), tri.p2(2) });
            const double max_x = std::max({ tri.p0(0), tri.p1(0), tri.p2(0) });
            const double max_y = std::max({ tri.p0(1), tri.p1(1), tri.p2(1) });
            const double max_z = std::max({ tri.p0(2), tri.p1(2), tri.p2(2) });
            entries.emplace_back(Box3D(Point3D(min_x, min_y, min_z), Point3D(max_x, max_y, max_z)), idx);
        }
        d_rtree = RTree(entries.begin(), entries.end());
    }

    bool empty() const
    {
        return d_triangles.empty();
    }

    const Triangle3D& triangle(const std::size_t idx) const
    {
        return d_triangles[idx];
    }

    void queryBox(const libMesh::Point& lo, const libMesh::Point& hi, std::vector<std::size_t>& out_indices) const
    {
        out_indices.clear();
        if (d_triangles.empty())
        {
            return;
        }
        const Box3D query_box(Point3D(lo(0), lo(1), lo(2)), Point3D(hi(0), hi(1), hi(2)));
        for (auto it = d_rtree.qbegin(boost::geometry::index::intersects(query_box)); it != d_rtree.qend(); ++it)
        {
            out_indices.push_back(it->second);
        }
    }

private:
    std::vector<Triangle3D> d_triangles;
    RTree d_rtree;
};

struct RayHit3D
{
    double t_ray;
    double u_bary;
    double v_bary;
    libMesh::Point x_hit;
    double crossing_sign;
    std::size_t tri_idx;
    unsigned int part;
    libMesh::dof_id_type elem_id;
    int periodic_shift_id;
};

struct SecondaryCorrScratch3D
{
    std::vector<std::size_t> candidate_indices;
    std::vector<RayHit3D> hits;
    std::vector<RayHit3D> accepted;
};

// Intersect ray_origin + t * ray_vec with tri, returning true for t in (0, 1).
bool
intersect_triangle_3d(const libMesh::Point& ray_origin,
                      const libMesh::VectorValue<double>& ray_vec,
                      const Triangle3D& tri,
                      double& t_ray,
                      double& u_bary,
                      double& v_bary,
                      const double edge_tol = 1.0e-12)
{
    const libMesh::VectorValue<double> e1 = tri.p1 - tri.p0;
    const libMesh::VectorValue<double> e2 = tri.p2 - tri.p0;
    const double area2 = e1.cross(e2).norm();
    const double ray_len = ray_vec.norm();
    if (area2 <= 1.0e-14 || ray_len <= 1.0e-14)
    {
        return false;
    }

    const libMesh::VectorValue<double> h_vec = ray_vec.cross(e2);
    const double det = e1 * h_vec;
    if (std::abs(det) <= 1.0e-14 * ray_len * area2)
    {
        return false;
    }

    const double inv_det = 1.0 / det;
    const libMesh::VectorValue<double> s_vec = ray_origin - tri.p0;
    const double u = (s_vec * h_vec) * inv_det;
    if (u < -edge_tol || u > 1.0 + edge_tol)
    {
        return false;
    }

    const libMesh::VectorValue<double> q_vec = s_vec.cross(e1);
    const double v = (ray_vec * q_vec) * inv_det;
    if (v < -edge_tol || u + v > 1.0 + edge_tol)
    {
        return false;
    }

    t_ray = (e2 * q_vec) * inv_det;
    if (!(t_ray > 1.0e-12 && t_ray < 1.0))
    {
        return false;
    }

    double u_c = std::clamp(u, 0.0, 1.0);
    double v_c = std::clamp(v, 0.0, 1.0);
    const double uv_sum = u_c + v_c;
    if (uv_sum > 1.0)
    {
        u_c /= uv_sum;
        v_c /= uv_sum;
    }
    u_bary = u_c;
    v_bary = v_c;
    return true;
} // intersect_triangle_3d

// Accumulate secondary velocity-gradient jump corrections along (x_corner - alpha_k)
// across all distinct triangle crossings strictly between alpha_k and x_corner.
double
compute_secondary_velocity_correction_3d(const TriangleIndex3D& index,
                                         const unsigned int self_part,
                                         const libMesh::dof_id_type self_elem_id,
                                         const libMesh::Point& alpha_k,
                                         const libMesh::Point& x_corner,
                                         const int comp,
                                         const double mu,
                                         SecondaryCorrScratch3D& scratch,
                                         const double dedup_tol = 1.0e-9)
{
    if (index.empty())
    {
        return 0.0;
    }

    const libMesh::VectorValue<double> ray = x_corner - alpha_k;
    const double ray_len = ray.norm();
    if (ray_len <= 1.0e-14)
    {
        return 0.0;
    }

    const double pad = std::max(1.0e-12 * std::max(1.0, ray_len), dedup_tol);
    const libMesh::Point lo(std::min(alpha_k(0), x_corner(0)) - pad,
                            std::min(alpha_k(1), x_corner(1)) - pad,
                            std::min(alpha_k(2), x_corner(2)) - pad);
    const libMesh::Point hi(std::max(alpha_k(0), x_corner(0)) + pad,
                            std::max(alpha_k(1), x_corner(1)) + pad,
                            std::max(alpha_k(2), x_corner(2)) + pad);

    index.queryBox(lo, hi, scratch.candidate_indices);
    if (scratch.candidate_indices.empty())
    {
        return 0.0;
    }

    scratch.hits.clear();
    for (const std::size_t tri_idx : scratch.candidate_indices)
    {
        const Triangle3D& tri = index.triangle(tri_idx);
        if (tri.part == self_part && tri.elem_id == self_elem_id && tri.periodic_shift_id == 0)
        {
            continue;
        }

        double t_ray = 0.0;
        double u_bary = 0.0;
        double v_bary = 0.0;
        if (!intersect_triangle_3d(alpha_k, ray, tri, t_ray, u_bary, v_bary))
        {
            continue;
        }

        const double rn = ray * tri.normal;
        if (std::abs(rn) <= 1.0e-14 * ray_len)
        {
            continue;
        }

        const libMesh::Point x_hit = alpha_k + t_ray * ray;
        const double crossing_sign = (rn > 0.0) ? 1.0 : -1.0;
        scratch.hits.push_back(RayHit3D{
            t_ray, u_bary, v_bary, x_hit, crossing_sign, tri_idx, tri.part, tri.elem_id, tri.periodic_shift_id });
    }

    if (scratch.hits.empty())
    {
        return 0.0;
    }

    // Sort deterministically by ray parameter and element identity.
    std::sort(scratch.hits.begin(),
              scratch.hits.end(),
              [](const RayHit3D& a, const RayHit3D& b)
              {
                  if (a.t_ray != b.t_ray)
                  {
                      return a.t_ray < b.t_ray;
                  }
                  return std::tie(a.part, a.elem_id, a.periodic_shift_id, a.tri_idx) <
                         std::tie(b.part, b.elem_id, b.periodic_shift_id, b.tri_idx);
              });

    scratch.accepted.clear();
    for (const RayHit3D& hit : scratch.hits)
    {
        bool duplicate = false;
        for (const RayHit3D& prev : scratch.accepted)
        {
            if (prev.part == hit.part && prev.crossing_sign == hit.crossing_sign)
            {
                if ((hit.x_hit - prev.x_hit).norm() <= dedup_tol)
                {
                    duplicate = true;
                    break;
                }
            }
        }
        if (!duplicate)
        {
            scratch.accepted.push_back(hit);
        }
    }

    double secondary_corr = 0.0;
    for (const RayHit3D& hit : scratch.accepted)
    {
        const Triangle3D& tri = index.triangle(hit.tri_idx);
        const double w1 = hit.u_bary;
        const double w2 = hit.v_bary;
        const double w0 = 1.0 - w1 - w2;
        double corr_num = 0.0;
        for (unsigned int d = 0; d < 3; ++d)
        {
            const double mu_du_dd =
                w0 * tri.du_jump_0[comp][d] + w1 * tri.du_jump_1[comp][d] + w2 * tri.du_jump_2[comp][d];
            corr_num += mu_du_dd * (x_corner(d) - hit.x_hit(d));
        }
        secondary_corr += hit.crossing_sign * corr_num / mu;
    }

    return secondary_corr;
} // compute_secondary_velocity_correction_3d

std::vector<TriangleIndex3D>
build_patch_triangle_indices_3d(const std::string& object_name,
                                Pointer<PatchHierarchy<NDIM>> hierarchy,
                                const std::vector<FEDataManager*>& fe_data_managers,
                                const std::vector<PetscVector<double>*>& x_vecs,
                                const std::vector<PetscVector<double>*>& x_ghost_vecs,
                                const std::vector<std::array<PetscVector<double>*, NDIM>>& du_jump_half_vecs,
                                const std::vector<std::array<PetscVector<double>*, NDIM>>& du_jump_ghost_vecs)
{
    const unsigned int num_parts = static_cast<unsigned int>(fe_data_managers.size());
    const int level_num = fe_data_managers[0]->getFinestPatchLevelNumber();
    Pointer<PatchLevel<NDIM>> tri_level = hierarchy->getPatchLevel(level_num);
    const Pointer<CartesianGridGeometry<NDIM>> grid_geom = tri_level->getGridGeometry();
    const IntVector<NDIM> periodic_shift = grid_geom->getPeriodicShift();
    const bool has_periodic = periodic_shift.max() > 0;
    const double* const x_lo_dom = grid_geom->getXLower();
    const double* const x_up_dom = grid_geom->getXUpper();
    const std::array<double, 3> domain_len = {
        { x_up_dom[0] - x_lo_dom[0], x_up_dom[1] - x_lo_dom[1], x_up_dom[2] - x_lo_dom[2] }
    };

    std::vector<std::vector<double>> x_global(has_periodic ? num_parts : 0);
    std::vector<std::array<std::vector<double>, NDIM>> du_global(has_periodic ? num_parts : 0);

    for (unsigned int p2 = 0; p2 < num_parts; ++p2)
    {
        TBOX_ASSERT(fe_data_managers[p2]->getFinestPatchLevelNumber() == level_num);
        TBOX_ASSERT(x_vecs[p2]);
        copy_and_synch(*x_vecs[p2], *x_ghost_vecs[p2]);
        x_ghost_vecs[p2]->close();
        if (has_periodic)
        {
            x_vecs[p2]->localize(x_global[p2]);
        }
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            copy_and_synch(*du_jump_half_vecs[p2][axis], *du_jump_ghost_vecs[p2][axis]);
            du_jump_ghost_vecs[p2][axis]->close();
            if (has_periodic)
            {
                du_jump_half_vecs[p2][axis]->localize(du_global[p2][axis]);
            }
        }
    }

    const int num_local_patches = tri_level->getProcessorMapping().getNumberOfLocalIndices();
    std::vector<std::vector<Triangle3D>> patch_triangles(num_local_patches);

    const std::vector<libMesh::Point> ref_pts_tri3 = { libMesh::Point(0.0, 0.0, 0.0),
                                                       libMesh::Point(1.0, 0.0, 0.0),
                                                       libMesh::Point(0.0, 1.0, 0.0) };
    const std::vector<std::array<unsigned int, 3>> sub_tris_tri3 = { { { 0, 1, 2 } } };

    const std::vector<libMesh::Point> ref_pts_tri6 = { libMesh::Point(0.0, 0.0, 0.0), libMesh::Point(1.0, 0.0, 0.0),
                                                       libMesh::Point(0.0, 1.0, 0.0), libMesh::Point(0.5, 0.0, 0.0),
                                                       libMesh::Point(0.5, 0.5, 0.0), libMesh::Point(0.0, 0.5, 0.0) };
    const std::vector<std::array<unsigned int, 3>> sub_tris_tri6 = {
        { { 0, 3, 5 } }, { { 3, 1, 4 } }, { { 5, 4, 2 } }, { { 3, 4, 5 } }
    };

    const std::vector<libMesh::Point> ref_pts_quad4 = { libMesh::Point(-1.0, -1.0, 0.0),
                                                        libMesh::Point(1.0, -1.0, 0.0),
                                                        libMesh::Point(1.0, 1.0, 0.0),
                                                        libMesh::Point(-1.0, 1.0, 0.0),
                                                        libMesh::Point(0.0, 0.0, 0.0) };
    const std::vector<std::array<unsigned int, 3>> sub_tris_quad4 = {
        { { 0, 1, 4 } }, { { 1, 2, 4 } }, { { 2, 3, 4 } }, { { 3, 0, 4 } }
    };

    const std::vector<libMesh::Point> ref_pts_quad9 = { libMesh::Point(-1.0, -1.0, 0.0), libMesh::Point(1.0, -1.0, 0.0),
                                                        libMesh::Point(1.0, 1.0, 0.0),   libMesh::Point(-1.0, 1.0, 0.0),
                                                        libMesh::Point(0.0, -1.0, 0.0),  libMesh::Point(1.0, 0.0, 0.0),
                                                        libMesh::Point(0.0, 1.0, 0.0),   libMesh::Point(-1.0, 0.0, 0.0),
                                                        libMesh::Point(0.0, 0.0, 0.0) };
    const std::vector<std::array<unsigned int, 3>> sub_tris_quad9 = { { { 0, 4, 8 } }, { { 0, 8, 7 } }, { { 4, 1, 5 } },
                                                                      { { 4, 5, 8 } }, { { 8, 5, 2 } }, { { 8, 2, 6 } },
                                                                      { { 7, 8, 6 } }, { { 7, 6, 3 } } };

    for (unsigned int p2 = 0; p2 < num_parts; ++p2)
    {
        EquationSystems* es_p2 = fe_data_managers[p2]->getEquationSystems();
        const MeshBase& mesh_p2 = es_p2->get_mesh();
        System& x_sys_p2 = es_p2->get_system(IIMethod::COORDS_SYSTEM_NAME);
        const FEType x_fe_type_p2 = x_sys_p2.get_dof_map().variable_type(0);
        FEDataManager::SystemDofMapCache& x_cache_p2 =
            *fe_data_managers[p2]->getDofMapCache(IIMethod::COORDS_SYSTEM_NAME);
        System& du0_sys_p2 = es_p2->get_system(IIMethod::VELOCITY_JUMP_SYSTEM_NAME[0]);
        const FEType du_fe_type_p2 = du0_sys_p2.get_dof_map().variable_type(0);
        std::array<FEDataManager::SystemDofMapCache*, NDIM> du_cache_p2;
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            du_cache_p2[axis] = fe_data_managers[p2]->getDofMapCache(IIMethod::VELOCITY_JUMP_SYSTEM_NAME[axis]);
        }

        std::unique_ptr<FEBase> fe_x_p2 = FEBase::build(2, x_fe_type_p2);
        const auto& phi_x_p2 = fe_x_p2->get_phi();
        std::unique_ptr<FEBase> fe_du_p2 = FEBase::build(2, du_fe_type_p2);
        const auto& phi_du_p2 = fe_du_p2->get_phi();

        boost::multi_array<double, 2> x_elem;
        std::array<boost::multi_array<double, 2>, NDIM> du_elem;

        const auto append_elem_triangles = [&](Elem* const elem,
                                               const bool from_global,
                                               std::vector<Triangle3D>& dst,
                                               const std::array<double, 3>& pad_lo,
                                               const std::array<double, 3>& pad_hi,
                                               const bool include_unshifted)
        {
            const std::vector<libMesh::Point>* eval_pts = nullptr;
            const std::vector<std::array<unsigned int, 3>>* sub_tris = nullptr;
            if (elem->type() == libMesh::TRI3)
            {
                eval_pts = &ref_pts_tri3;
                sub_tris = &sub_tris_tri3;
            }
            else if (elem->type() == libMesh::TRI6)
            {
                eval_pts = &ref_pts_tri6;
                sub_tris = &sub_tris_tri6;
            }
            else if (elem->type() == libMesh::QUAD4)
            {
                eval_pts = &ref_pts_quad4;
                sub_tris = &sub_tris_quad4;
            }
            else if (elem->type() == libMesh::QUAD9)
            {
                eval_pts = &ref_pts_quad9;
                sub_tris = &sub_tris_quad9;
            }
            else
            {
                TBOX_ERROR(object_name << "::interpolateVelocity():\n"
                                       << "  use_near_contact_u_interp_correction supports TRI3, TRI6, QUAD4, and "
                                          "QUAD9 elements only\n");
            }

            const auto& x_dofs = x_cache_p2.dof_indices(elem);
            const unsigned int n_x_nodes = static_cast<unsigned int>(x_dofs[0].size());
            if (from_global)
            {
                x_elem.resize(boost::extents[n_x_nodes][NDIM]);
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    for (unsigned int k = 0; k < n_x_nodes; ++k)
                    {
                        x_elem[k][d] = x_global[p2][x_dofs[d][k]];
                    }
                }
            }
            else
            {
                get_values_for_interpolation(x_elem, *x_ghost_vecs[p2], x_dofs);
            }

            unsigned int n_du_nodes = 0;
            for (unsigned int axis = 0; axis < NDIM; ++axis)
            {
                const auto& du_dofs = du_cache_p2[axis]->dof_indices(elem);
                n_du_nodes = static_cast<unsigned int>(du_dofs[0].size());
                if (from_global)
                {
                    du_elem[axis].resize(boost::extents[n_du_nodes][NDIM]);
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        for (unsigned int k = 0; k < n_du_nodes; ++k)
                        {
                            du_elem[axis][k][d] = du_global[p2][axis][du_dofs[d][k]];
                        }
                    }
                }
                else
                {
                    get_values_for_interpolation(du_elem[axis], *du_jump_ghost_vecs[p2][axis], du_dofs);
                }
            }

            fe_x_p2->reinit(elem, eval_pts);
            fe_du_p2->reinit(elem, eval_pts);
            const unsigned int n_pts = static_cast<unsigned int>(eval_pts->size());

            std::vector<libMesh::Point> pts(n_pts);
            std::vector<std::array<std::array<double, 3>, 3>> jumps(n_pts);
            for (unsigned int q = 0; q < n_pts; ++q)
            {
                for (unsigned int d = 0; d < 3; ++d)
                {
                    double xv = 0.0;
                    for (unsigned int k = 0; k < n_x_nodes; ++k)
                    {
                        xv += x_elem[k][d] * phi_x_p2[k][q];
                    }
                    pts[q](d) = xv;
                }
                for (unsigned int axis = 0; axis < 3; ++axis)
                {
                    for (unsigned int d = 0; d < 3; ++d)
                    {
                        double jv = 0.0;
                        for (unsigned int k = 0; k < n_du_nodes; ++k)
                        {
                            jv += du_elem[axis][k][d] * phi_du_p2[k][q];
                        }
                        jumps[q][axis][d] = jv;
                    }
                }
            }

            for (const auto& tri_ids : *sub_tris)
            {
                Triangle3D base_tri;
                base_tri.part = p2;
                base_tri.elem_id = elem->id();
                base_tri.periodic_shift_id = 0;
                base_tri.p0 = pts[tri_ids[0]];
                base_tri.p1 = pts[tri_ids[1]];
                base_tri.p2 = pts[tri_ids[2]];
                const libMesh::VectorValue<double> cross = (base_tri.p1 - base_tri.p0).cross(base_tri.p2 - base_tri.p0);
                const double cross_norm = cross.norm();
                if (cross_norm <= 1.0e-14)
                {
                    continue;
                }
                base_tri.normal = cross / cross_norm;
                base_tri.du_jump_0 = jumps[tri_ids[0]];
                base_tri.du_jump_1 = jumps[tri_ids[1]];
                base_tri.du_jump_2 = jumps[tri_ids[2]];

                if (include_unshifted)
                {
                    dst.push_back(base_tri);
                }
                if (has_periodic && !include_unshifted)
                {
                    const int sx_lo = periodic_shift(0) ? -1 : 0;
                    const int sx_hi = periodic_shift(0) ? 1 : 0;
                    const int sy_lo = periodic_shift(1) ? -1 : 0;
                    const int sy_hi = periodic_shift(1) ? 1 : 0;
                    const int sz_lo = periodic_shift(2) ? -1 : 0;
                    const int sz_hi = periodic_shift(2) ? 1 : 0;
                    for (int sx = sx_lo; sx <= sx_hi; ++sx)
                    {
                        for (int sy = sy_lo; sy <= sy_hi; ++sy)
                        {
                            for (int sz = sz_lo; sz <= sz_hi; ++sz)
                            {
                                if (sx == 0 && sy == 0 && sz == 0)
                                {
                                    continue;
                                }
                                const libMesh::Point offset(static_cast<double>(sx) * domain_len[0],
                                                            static_cast<double>(sy) * domain_len[1],
                                                            static_cast<double>(sz) * domain_len[2]);
                                const libMesh::Point q0 = base_tri.p0 + offset;
                                const libMesh::Point q1 = base_tri.p1 + offset;
                                const libMesh::Point q2 = base_tri.p2 + offset;
                                bool overlaps = true;
                                for (unsigned int d = 0; d < 3; ++d)
                                {
                                    const double b_lo = std::min({ q0(d), q1(d), q2(d) });
                                    const double b_hi = std::max({ q0(d), q1(d), q2(d) });
                                    if (b_hi < pad_lo[d] || b_lo > pad_hi[d])
                                    {
                                        overlaps = false;
                                        break;
                                    }
                                }
                                if (overlaps)
                                {
                                    Triangle3D img_tri = base_tri;
                                    img_tri.periodic_shift_id = (sx + 1) * 9 + (sy + 1) * 3 + (sz + 1) + 1;
                                    img_tri.p0 = q0;
                                    img_tri.p1 = q1;
                                    img_tri.p2 = q2;
                                    dst.push_back(img_tri);
                                }
                            }
                        }
                    }
                }
            }
        };

        int lp = 0;
        for (PatchLevel<NDIM>::Iterator p_it(tri_level); p_it; p_it++, ++lp)
        {
            const Pointer<Patch<NDIM>> patch = tri_level->getPatch(p_it());
            const Pointer<CartesianPatchGeometry<NDIM>> patch_geom = patch->getPatchGeometry();
            const double* const patch_dx = patch_geom->getDx();
            const double* const patch_x_lo = patch_geom->getXLower();
            const double* const patch_x_up = patch_geom->getXUpper();
            const std::array<double, 3> pad_lo = { { patch_x_lo[0] - 1.5 * patch_dx[0],
                                                     patch_x_lo[1] - 1.5 * patch_dx[1],
                                                     patch_x_lo[2] - 1.5 * patch_dx[2] } };
            const std::array<double, 3> pad_hi = { { patch_x_up[0] + 1.5 * patch_dx[0],
                                                     patch_x_up[1] + 1.5 * patch_dx[1],
                                                     patch_x_up[2] + 1.5 * patch_dx[2] } };

            const std::vector<Elem*>& elems_p2 = fe_data_managers[p2]->getActivePatchElementMap()[lp];
            for (Elem* const elem : elems_p2)
            {
                append_elem_triangles(
                    elem, /*from_global*/ false, patch_triangles[lp], pad_lo, pad_hi, /*include_unshifted*/ true);
            }

            if (has_periodic)
            {
                bool touches_periodic = false;
                for (unsigned int d = 0; d < 3; ++d)
                {
                    if (periodic_shift(d) && (std::abs(patch_x_lo[d] - x_lo_dom[d]) <= 2.0 * patch_dx[d] ||
                                              std::abs(patch_x_up[d] - x_up_dom[d]) <= 2.0 * patch_dx[d]))
                    {
                        touches_periodic = true;
                        break;
                    }
                }
                if (touches_periodic)
                {
                    for (auto el_it = mesh_p2.active_elements_begin(); el_it != mesh_p2.active_elements_end(); ++el_it)
                    {
                        Elem* const elem = *el_it;
                        std::array<double, 3> b_lo = { { std::numeric_limits<double>::max(),
                                                         std::numeric_limits<double>::max(),
                                                         std::numeric_limits<double>::max() } };
                        std::array<double, 3> b_hi = { { -std::numeric_limits<double>::max(),
                                                         -std::numeric_limits<double>::max(),
                                                         -std::numeric_limits<double>::max() } };
                        const auto& x_dofs = x_cache_p2.dof_indices(elem);
                        for (unsigned int k = 0; k < x_dofs[0].size(); ++k)
                        {
                            for (unsigned int d = 0; d < 3; ++d)
                            {
                                const double val = x_global[p2][x_dofs[d][k]];
                                b_lo[d] = std::min(b_lo[d], val);
                                b_hi[d] = std::max(b_hi[d], val);
                            }
                        }
                        bool near_dom_bdry = false;
                        for (unsigned int d = 0; d < 3; ++d)
                        {
                            if (periodic_shift(d) && (b_lo[d] - x_lo_dom[d] <= 2.0 * patch_dx[d] ||
                                                      x_up_dom[d] - b_hi[d] <= 2.0 * patch_dx[d]))
                            {
                                near_dom_bdry = true;
                                break;
                            }
                        }
                        if (near_dom_bdry)
                        {
                            append_elem_triangles(elem,
                                                  /*from_global*/ true,
                                                  patch_triangles[lp],
                                                  pad_lo,
                                                  pad_hi,
                                                  /*include_unshifted*/ false);
                        }
                    }
                }
            }
        }
    }

    std::vector<TriangleIndex3D> patch_triangle_indices(num_local_patches);
    for (int lp = 0; lp < num_local_patches; ++lp)
    {
        patch_triangle_indices[lp].build(std::move(patch_triangles[lp]));
    }
    return patch_triangle_indices;
}
#endif
} // namespace

const std::string IIMethod::COORDS_SYSTEM_NAME = "coordinates system";
const std::string IIMethod::COORD_MAPPING_SYSTEM_NAME = "coordinate mapping system";
const std::string IIMethod::FORCE_SYSTEM_NAME = "IB force system";
const std::string IIMethod::VELOCITY_SYSTEM_NAME = "velocity system";
const std::string IIMethod::NORMAL_VELOCITY_SYSTEM_NAME = "normal velocity system";
const std::string IIMethod::TANGENTIAL_VELOCITY_SYSTEM_NAME = "tangential velocity system";
const std::string IIMethod::VELOCITY_OLD_SYSTEM_NAME = "velocity old system";
const std::string IIMethod::PRESSURE_JUMP_SYSTEM_NAME = "[[p]] system";
const std::string IIMethod::WSS_IN_SYSTEM_NAME = "One sided interior wall shear stress system";
const std::string IIMethod::WSS_OUT_SYSTEM_NAME = "One sided exterior wall shear stress system";
const std::string IIMethod::PRESSURE_IN_SYSTEM_NAME = "One sided interior pressure system";
const std::string IIMethod::PRESSURE_OUT_SYSTEM_NAME = "One sided exterior pressure system";
const std::string IIMethod::TAU_IN_SYSTEM_NAME = "Interior traction system";
const std::string IIMethod::TAU_OUT_SYSTEM_NAME = "Exterior traction system";
const std::array<std::string, NDIM> IIMethod::VELOCITY_JUMP_SYSTEM_NAME = { { "velocity [[du]] jump system",
                                                                              "velocity [[dv]] jump system"
#if (NDIM == 3)
                                                                              ,
                                                                              "velocity [[dw]] jump system"
#endif
} };

/////////////////////////////// PUBLIC ///////////////////////////////////////

IIMethod::IIMethod(const std::string& object_name,
                   Pointer<Database> input_db,
                   MeshBase* mesh,
                   int max_level_number,
                   bool register_for_restart,
                   const std::string& restart_read_dirname,
                   unsigned int restart_restore_number)
{
    commonConstructor(object_name,
                      input_db,
                      std::vector<MeshBase*>(1, mesh),
                      max_level_number,
                      register_for_restart,
                      restart_read_dirname,
                      restart_restore_number);
    return;
} // IIMethod

IIMethod::IIMethod(const std::string& object_name,
                   Pointer<Database> input_db,
                   const std::vector<MeshBase*>& meshes,
                   int max_level_number,
                   bool register_for_restart,
                   const std::string& restart_read_dirname,
                   unsigned int restart_restore_number)
    : d_num_parts(static_cast<int>(meshes.size()))
{
    commonConstructor(object_name,
                      input_db,
                      meshes,
                      max_level_number,
                      register_for_restart,
                      restart_read_dirname,
                      restart_restore_number);
    return;
} // IIMethod

IIMethod::~IIMethod()
{
    d_p_ghost_fill_schedule.setNull();
    d_ghost_data_accumulator.reset();
    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        delete d_equation_systems[part];
    }
    if (d_registered_for_restart)
    {
        RestartManager::getManager()->unregisterRestartItem(d_object_name);
        d_registered_for_restart = false;
    }
    return;
} // ~IIMethod

FEDataManager*
IIMethod::getFEDataManager(const unsigned int part) const
{
    TBOX_ASSERT(d_fe_equation_systems_initialized);
    TBOX_ASSERT(part < d_num_parts);
    return d_fe_data_managers[part];
} // getFEDataManager

void
IIMethod::registerDisconElemFamilyForTraction(const unsigned int part,
                                              libMesh::FEFamily fe_family,
                                              libMesh::Order fe_order)
{
    TBOX_ASSERT(!d_fe_equation_systems_initialized);
    TBOX_ASSERT(part < d_num_parts);
    if ((fe_family == L2_LAGRANGE && fe_order == FIRST) || (fe_family == MONOMIAL && fe_order == CONSTANT) ||
        (fe_family == MONOMIAL && fe_order == FIRST))
    {
        d_traction_fe_family[part] = fe_family;
        d_traction_fe_order[part] = fe_order;
    }
    else
    {
        TBOX_ERROR("Unsupported FE family type: " << fe_family << " with FE order:" << fe_order
                                                  << " for the discontinuous traction \n");
    }
    return;
} // registerDisconElemFamilyForTraction

void
IIMethod::registerDisconElemFamilyForPressureJump(const unsigned int part,
                                                  libMesh::FEFamily fe_family,
                                                  libMesh::Order fe_order)
{
    TBOX_ASSERT(!d_fe_equation_systems_initialized);
    TBOX_ASSERT(part < d_num_parts);
    if ((fe_family == L2_LAGRANGE && fe_order == FIRST) || (fe_family == MONOMIAL && fe_order == CONSTANT) ||
        (fe_family == MONOMIAL && fe_order == FIRST))
    {
        d_pressure_jump_fe_family[part] = fe_family;
        d_pressure_jump_fe_order[part] = fe_order;
    }
    else if (fe_family == LAGRANGE)
    {
        d_pressure_jump_fe_family[part] = d_fe_family[part];
        d_pressure_jump_fe_order[part] = d_fe_order[part];
    }
    else
    {
        TBOX_ERROR("Unsupported FE family type: " << fe_family << " with FE order:" << fe_order
                                                  << "for discontinuous pressure jump \n");
    }
    return;
} // registerDisconElemFamilyForPressureJump

void
IIMethod::registerDisconElemFamilyForViscousJump(const unsigned int part,
                                                 libMesh::FEFamily fe_family,
                                                 libMesh::Order fe_order)
{
    TBOX_ASSERT(!d_fe_equation_systems_initialized);
    TBOX_ASSERT(part < d_num_parts);
    // Currently the jumps and traction use the same discontinuous FE representation.
    // The acceptable options are either FIRST order L2_LAGRANGE or CONSTANT MONOMIAL.
    if ((fe_family == L2_LAGRANGE && fe_order == FIRST) || (fe_family == MONOMIAL && fe_order == CONSTANT) ||
        (fe_family == MONOMIAL && fe_order == FIRST))
    {
        d_viscous_jump_fe_family[part] = fe_family;
        d_viscous_jump_fe_order[part] = fe_order;
    }
    else if (fe_family == LAGRANGE)
    {
        d_viscous_jump_fe_family[part] = d_fe_family[part];
        d_viscous_jump_fe_order[part] = d_fe_order[part];
    }
    else
    {
        TBOX_ERROR("Unsupported FE family type: " << fe_family << " with FE order:" << fe_order
                                                  << "for discontinuous viscous jumps \n");
    }
    return;
} // registerDisconElemFamilyForViscousJump

void
IIMethod::registerTangentialVelocityMotion(const unsigned int part)
{
    TBOX_ASSERT(part < d_num_parts);
    d_use_tangential_velocity[part] = true;
    return;
} // registerTangentialVelocityMotion

void
IIMethod::registerPressureJumpNormalization(const unsigned int part)
{
    TBOX_ASSERT(part < d_num_parts);
    TBOX_ASSERT(d_use_pressure_jump_conditions);
    d_normalize_pressure_jump[part] = true;
    return;
} // registerPressureJumpNormalization

void
IIMethod::registerInitialCoordinateMappingFunction(const CoordinateMappingFcnData& data, const unsigned int part)
{
    TBOX_ASSERT(part < d_num_parts);
    d_coordinate_mapping_fcn_data[part] = data;
    return;
} // registerInitialCoordinateMappingFunction

void
IIMethod::registerInitialVelocityFunction(const InitialVelocityFcnData& data, const unsigned int part)
{
    TBOX_ASSERT(part < d_num_parts);
    d_initial_velocity_fcn_data[part] = data;
    return;
} // registerInitialVelocityFunction

void
IIMethod::registerLagSurfacePressureFunction(const LagSurfacePressureFcnData& data, const unsigned int part)
{
    TBOX_ASSERT(part < d_num_parts);
    d_lag_surface_pressure_fcn_data[part] = data;
    return;
} // registerLagSurfacePressureFunction

void
IIMethod::registerLagSurfaceForceFunction(const LagSurfaceForceFcnData& data, const unsigned int part)
{
    TBOX_ASSERT(part < d_num_parts);
    d_lag_surface_force_fcn_data[part] = data;
    return;
} // registerLagSurfaceForceFunction

const VectorValue<double>&
IIMethod::getSurfaceForceIntegral(const unsigned int part) const
{
    TBOX_ASSERT(part < d_num_parts);
    return d_lag_surface_force_integral[part];
} // getSurfaceForceIntegral

const IntVector<NDIM>&
IIMethod::getMinimumGhostCellWidth() const
{
    return d_ghosts;
} // getMinimumGhostCellWidth

void
IIMethod::setupTagBuffer(Array<int>& tag_buffer, Pointer<GriddingAlgorithm<NDIM>> gridding_alg) const
{
    const int finest_hier_ln = gridding_alg->getMaxLevels() - 1;
    const int tsize = tag_buffer.size();
    tag_buffer.resizeArray(finest_hier_ln);
    for (int i = tsize; i < finest_hier_ln; ++i) tag_buffer[i] = 0;
    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        const int gcw = d_fe_data_managers[part]->getGhostCellWidth().max();
        const int tag_ln = d_fe_data_managers[part]->getFinestPatchLevelNumber() - 1;
        if (tag_ln >= 0 && tag_ln < finest_hier_ln)
        {
            tag_buffer[tag_ln] = std::max(tag_buffer[tag_ln], gcw);
        }
    }
    for (int ln = finest_hier_ln - 2; ln >= 0; --ln)
    {
        tag_buffer[ln] =
            std::max(tag_buffer[ln], tag_buffer[ln + 1] / gridding_alg->getRatioToCoarserLevel(ln + 1).max() + 1);
    }
    return;
} // setupTagBuffer

void
IIMethod::preprocessIntegrateData(double current_time, double new_time, int /*num_cycles*/)
{
    IBAMR_TIMER_START(t_preprocess_integrate_data);
    d_current_time = current_time;
    d_new_time = new_time;
    d_half_time = current_time + 0.5 * (new_time - current_time);

    // Extract the FE data.
    d_X_systems.resize(d_num_parts);
    d_X_current_vecs.resize(d_num_parts);
    d_X_new_vecs.resize(d_num_parts);
    d_X_half_vecs.resize(d_num_parts);
    d_X_IB_ghost_vecs.resize(d_num_parts);

    d_U_systems.resize(d_num_parts);
    d_U_current_vecs.resize(d_num_parts);
    d_U_new_vecs.resize(d_num_parts);
    d_U_half_vecs.resize(d_num_parts);

    if (d_multistep_n_previous_steps > 0)
    {
        d_U_old_systems.resize(d_num_parts);
        d_U_old_vecs.resize(d_num_parts);
    }

    d_U_n_systems.resize(d_num_parts);
    d_U_n_current_vecs.resize(d_num_parts);
    d_U_n_new_vecs.resize(d_num_parts);
    d_U_n_half_vecs.resize(d_num_parts);

    d_U_t_systems.resize(d_num_parts);
    d_U_t_current_vecs.resize(d_num_parts);
    d_U_t_new_vecs.resize(d_num_parts);
    d_U_t_half_vecs.resize(d_num_parts);

    d_F_systems.resize(d_num_parts);
    d_F_half_vecs.resize(d_num_parts);
    d_F_IB_ghost_vecs.resize(d_num_parts);

    d_P_jump_systems.resize(d_num_parts);
    d_P_jump_half_vecs.resize(d_num_parts);
    d_P_jump_IB_ghost_vecs.resize(d_num_parts);

    d_P_in_systems.resize(d_num_parts);
    d_P_in_half_vecs.resize(d_num_parts);
    d_P_in_IB_ghost_vecs.resize(d_num_parts);

    d_P_out_systems.resize(d_num_parts);
    d_P_out_half_vecs.resize(d_num_parts);
    d_P_out_IB_ghost_vecs.resize(d_num_parts);

    d_DU_jump_systems.resize(d_num_parts);
    d_DU_jump_half_vecs.resize(d_num_parts);
    d_DU_jump_IB_ghost_vecs.resize(d_num_parts);

    d_WSS_in_systems.resize(d_num_parts);
    d_WSS_in_half_vecs.resize(d_num_parts);
    d_WSS_in_IB_ghost_vecs.resize(d_num_parts);

    d_WSS_out_systems.resize(d_num_parts);
    d_WSS_out_half_vecs.resize(d_num_parts);
    d_WSS_out_IB_ghost_vecs.resize(d_num_parts);

    d_TAU_in_systems.resize(d_num_parts);
    d_TAU_in_half_vecs.resize(d_num_parts);
    d_TAU_in_IB_ghost_vecs.resize(d_num_parts);

    d_TAU_out_systems.resize(d_num_parts);
    d_TAU_out_half_vecs.resize(d_num_parts);
    d_TAU_out_IB_ghost_vecs.resize(d_num_parts);

    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        d_X_systems[part] = &d_equation_systems[part]->get_system(COORDS_SYSTEM_NAME);
        d_X_current_vecs[part] = dynamic_cast<PetscVector<double>*>(d_X_systems[part]->current_local_solution.get());
        d_X_new_vecs[part] = dynamic_cast<PetscVector<double>*>(
            d_X_current_vecs[part]->clone().release()); // WARNING: must be manually deleted
        d_X_half_vecs[part] = dynamic_cast<PetscVector<double>*>(
            d_X_current_vecs[part]->clone().release()); // WARNING: must be manually deleted
        IBTK_DISABLE_EXTRA_WARNINGS
        // Disable warnings so we can call a deprecated function
        d_X_IB_ghost_vecs[part] = dynamic_cast<PetscVector<double>*>(
            d_fe_data_managers[part]->buildGhostedCoordsVector(/*localize_data*/ false));
        IBTK_ENABLE_EXTRA_WARNINGS

        d_U_systems[part] = &d_equation_systems[part]->get_system(VELOCITY_SYSTEM_NAME);
        d_U_current_vecs[part] = dynamic_cast<PetscVector<double>*>(d_U_systems[part]->current_local_solution.get());
        d_U_new_vecs[part] = dynamic_cast<PetscVector<double>*>(
            d_U_current_vecs[part]->clone().release()); // WARNING: must be manually deleted
        d_U_half_vecs[part] = dynamic_cast<PetscVector<double>*>(
            d_U_current_vecs[part]->clone().release()); // WARNING: must be manually deleted
        if (d_multistep_n_previous_steps > 0)
        {
            d_U_old_systems[part] = &d_equation_systems[part]->get_system(VELOCITY_OLD_SYSTEM_NAME);
            d_U_old_vecs[part] =
                dynamic_cast<PetscVector<double>*>(d_U_old_systems[part]->current_local_solution.get());
        }

        d_U_n_systems[part] = &d_equation_systems[part]->get_system(NORMAL_VELOCITY_SYSTEM_NAME);
        d_U_n_current_vecs[part] =
            dynamic_cast<PetscVector<double>*>(d_U_n_systems[part]->current_local_solution.get());
        d_U_n_new_vecs[part] = dynamic_cast<PetscVector<double>*>(
            d_U_n_current_vecs[part]->clone().release()); // WARNING: must be manually deleted
        d_U_n_half_vecs[part] = dynamic_cast<PetscVector<double>*>(
            d_U_n_current_vecs[part]->clone().release()); // WARNING: must be manually deleted

        d_U_t_systems[part] = &d_equation_systems[part]->get_system(TANGENTIAL_VELOCITY_SYSTEM_NAME);
        d_U_t_current_vecs[part] =
            dynamic_cast<PetscVector<double>*>(d_U_t_systems[part]->current_local_solution.get());
        d_U_t_new_vecs[part] = dynamic_cast<PetscVector<double>*>(
            d_U_t_current_vecs[part]->clone().release()); // WARNING: must be manually deleted
        d_U_t_half_vecs[part] = dynamic_cast<PetscVector<double>*>(
            d_U_t_current_vecs[part]->clone().release()); // WARNING: must be manually deleted

        d_F_systems[part] = &d_equation_systems[part]->get_system(FORCE_SYSTEM_NAME);
        d_F_half_vecs[part] = dynamic_cast<PetscVector<double>*>(d_F_systems[part]->current_local_solution.get());
        // Same here and below
        IBTK_DISABLE_EXTRA_WARNINGS
        d_F_IB_ghost_vecs[part] = dynamic_cast<PetscVector<double>*>(
            d_fe_data_managers[part]->buildGhostedSolutionVector(FORCE_SYSTEM_NAME, /*localize_data*/ false));
        IBTK_ENABLE_EXTRA_WARNINGS

        if (d_use_pressure_jump_conditions)
        {
            d_P_jump_systems[part] = &d_equation_systems[part]->get_system(PRESSURE_JUMP_SYSTEM_NAME);
            d_P_jump_half_vecs[part] =
                dynamic_cast<PetscVector<double>*>(d_P_jump_systems[part]->current_local_solution.get());
            IBTK_DISABLE_EXTRA_WARNINGS
            d_P_jump_IB_ghost_vecs[part] =
                dynamic_cast<PetscVector<double>*>(d_fe_data_managers[part]->buildGhostedSolutionVector(
                    PRESSURE_JUMP_SYSTEM_NAME, /*localize_data*/ false));
            IBTK_ENABLE_EXTRA_WARNINGS

            IBTK_DISABLE_EXTRA_WARNINGS
            d_P_in_systems[part] = &d_equation_systems[part]->get_system(PRESSURE_IN_SYSTEM_NAME);
            d_P_in_half_vecs[part] =
                dynamic_cast<PetscVector<double>*>(d_P_in_systems[part]->current_local_solution.get());
            d_P_in_IB_ghost_vecs[part] = dynamic_cast<PetscVector<double>*>(
                d_fe_data_managers[part]->buildGhostedSolutionVector(PRESSURE_IN_SYSTEM_NAME, /*localize_data*/ false));
            IBTK_ENABLE_EXTRA_WARNINGS

            IBTK_DISABLE_EXTRA_WARNINGS
            d_P_out_systems[part] = &d_equation_systems[part]->get_system(PRESSURE_OUT_SYSTEM_NAME);
            d_P_out_half_vecs[part] =
                dynamic_cast<PetscVector<double>*>(d_P_out_systems[part]->current_local_solution.get());
            d_P_out_IB_ghost_vecs[part] =
                dynamic_cast<PetscVector<double>*>(d_fe_data_managers[part]->buildGhostedSolutionVector(
                    PRESSURE_OUT_SYSTEM_NAME, /*localize_data*/ false));
            IBTK_ENABLE_EXTRA_WARNINGS
        }

        if (d_use_velocity_jump_conditions)
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                d_DU_jump_systems[part][d] = &d_equation_systems[part]->get_system(VELOCITY_JUMP_SYSTEM_NAME[d]);
                d_DU_jump_half_vecs[part][d] =
                    dynamic_cast<PetscVector<double>*>(d_DU_jump_systems[part][d]->current_local_solution.get());
                IBTK_DISABLE_EXTRA_WARNINGS
                d_DU_jump_IB_ghost_vecs[part][d] =
                    dynamic_cast<PetscVector<double>*>(d_fe_data_managers[part]->buildGhostedSolutionVector(
                        VELOCITY_JUMP_SYSTEM_NAME[d], /*localize_data*/ false));
                IBTK_ENABLE_EXTRA_WARNINGS
            }
            if (d_use_u_interp_correction)
            {
                d_WSS_in_systems[part] = &d_equation_systems[part]->get_system(WSS_IN_SYSTEM_NAME);
                d_WSS_in_half_vecs[part] =
                    dynamic_cast<PetscVector<double>*>(d_WSS_in_systems[part]->current_local_solution.get());
                IBTK_DISABLE_EXTRA_WARNINGS
                d_WSS_in_IB_ghost_vecs[part] = dynamic_cast<PetscVector<double>*>(
                    d_fe_data_managers[part]->buildGhostedSolutionVector(WSS_IN_SYSTEM_NAME, /*localize_data*/ false));
                IBTK_ENABLE_EXTRA_WARNINGS

                d_WSS_out_systems[part] = &d_equation_systems[part]->get_system(WSS_OUT_SYSTEM_NAME);
                IBTK_DISABLE_EXTRA_WARNINGS
                d_WSS_out_half_vecs[part] =
                    dynamic_cast<PetscVector<double>*>(d_WSS_out_systems[part]->current_local_solution.get());
                d_WSS_out_IB_ghost_vecs[part] = dynamic_cast<PetscVector<double>*>(
                    d_fe_data_managers[part]->buildGhostedSolutionVector(WSS_OUT_SYSTEM_NAME, /*localize_data*/ false));
                IBTK_ENABLE_EXTRA_WARNINGS
            }
        }
        if (d_use_velocity_jump_conditions && d_use_pressure_jump_conditions && d_use_u_interp_correction)
        {
            d_TAU_in_systems[part] = &d_equation_systems[part]->get_system(TAU_IN_SYSTEM_NAME);
            d_TAU_in_half_vecs[part] =
                dynamic_cast<PetscVector<double>*>(d_TAU_in_systems[part]->current_local_solution.get());
            IBTK_DISABLE_EXTRA_WARNINGS
            d_TAU_in_IB_ghost_vecs[part] = dynamic_cast<PetscVector<double>*>(
                d_fe_data_managers[part]->buildGhostedSolutionVector(TAU_IN_SYSTEM_NAME, /*localize_data*/ false));
            IBTK_ENABLE_EXTRA_WARNINGS

            d_TAU_out_systems[part] = &d_equation_systems[part]->get_system(TAU_OUT_SYSTEM_NAME);
            d_TAU_out_half_vecs[part] =
                dynamic_cast<PetscVector<double>*>(d_TAU_out_systems[part]->current_local_solution.get());
            IBTK_DISABLE_EXTRA_WARNINGS
            d_TAU_out_IB_ghost_vecs[part] = dynamic_cast<PetscVector<double>*>(
                d_fe_data_managers[part]->buildGhostedSolutionVector(TAU_OUT_SYSTEM_NAME, /*localize_data*/ false));
            IBTK_ENABLE_EXTRA_WARNINGS
        }

        // Initialize X^{n+1/2} and X^{n+1} to equal X^{n}, and initialize
        // U^{n+1/2} and U^{n+1} to equal U^{n}.
        *d_X_current_vecs[part] = *d_X_systems[part]->solution;
        *d_X_new_vecs[part] = *d_X_current_vecs[part];
        *d_X_half_vecs[part] = *d_X_current_vecs[part];

        *d_U_current_vecs[part] = *d_U_systems[part]->solution;
        *d_U_new_vecs[part] = *d_U_current_vecs[part];
        *d_U_half_vecs[part] = *d_U_current_vecs[part];
        if (d_multistep_n_previous_steps > 0)
        {
            *d_U_old_vecs[part] = *d_U_old_systems[part]->solution;
        }

        *d_U_n_current_vecs[part] = *d_U_n_systems[part]->solution;
        *d_U_n_new_vecs[part] = *d_U_n_current_vecs[part];
        *d_U_n_half_vecs[part] = *d_U_n_current_vecs[part];

        *d_U_t_current_vecs[part] = *d_U_t_systems[part]->solution;
        *d_U_t_new_vecs[part] = *d_U_t_current_vecs[part];
        *d_U_t_half_vecs[part] = *d_U_t_current_vecs[part];

        *d_F_half_vecs[part] = *d_F_systems[part]->solution;

        if (d_use_pressure_jump_conditions)
        {
            *d_P_jump_half_vecs[part] = *d_P_jump_systems[part]->solution;
            *d_P_in_half_vecs[part] = *d_P_in_systems[part]->solution;
            *d_P_out_half_vecs[part] = *d_P_out_systems[part]->solution;
        }

        if (d_use_velocity_jump_conditions)
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                *d_DU_jump_half_vecs[part][d] = *d_DU_jump_systems[part][d]->solution;
            }
            if (d_use_u_interp_correction)
            {
                *d_WSS_in_half_vecs[part] = *d_WSS_in_systems[part]->solution;
                *d_WSS_out_half_vecs[part] = *d_WSS_out_systems[part]->solution;
            }
        }
        if (d_use_velocity_jump_conditions && d_use_pressure_jump_conditions && d_use_u_interp_correction)
        {
            *d_TAU_in_half_vecs[part] = *d_TAU_in_systems[part]->solution;
            *d_TAU_out_half_vecs[part] = *d_TAU_out_systems[part]->solution;
        }
    }
    IBAMR_TIMER_STOP(t_preprocess_integrate_data);
    return;
} // preprocessIntegrateData

void
IIMethod::postprocessIntegrateData(double current_time, double new_time, int /*num_cycles*/)
{
    IBAMR_TIMER_START(t_postprocess_integrate_data);
    std::vector<std::vector<libMesh::PetscVector<double>*>> vec_collection_update = {
        d_U_new_vecs, d_X_new_vecs, d_U_n_new_vecs, d_U_t_new_vecs, d_F_half_vecs
    };
    if (d_multistep_n_previous_steps > 0)
    {
        vec_collection_update.push_back(d_U_old_vecs);
    }
    if (d_use_pressure_jump_conditions)
    {
        vec_collection_update.push_back(d_P_jump_half_vecs);
        vec_collection_update.push_back(d_P_in_half_vecs);
        vec_collection_update.push_back(d_P_out_half_vecs);
    }
    if (d_use_velocity_jump_conditions && d_use_u_interp_correction)
    {
        vec_collection_update.push_back(d_WSS_in_half_vecs);
        vec_collection_update.push_back(d_WSS_out_half_vecs);
    }
    if (d_compute_fluid_traction)
    {
        vec_collection_update.push_back(d_TAU_in_half_vecs);
        vec_collection_update.push_back(d_TAU_out_half_vecs);
    }
    if (d_multistep_n_previous_steps > 0)
    {
        for (unsigned part = 0; part < d_num_parts; ++part)
        {
            int ierr = VecCopy(d_U_current_vecs[part]->vec(), d_U_old_vecs[part]->vec());
            IBTK_CHKERRQ(ierr);
        }
    }
    batch_vec_ghost_update(vec_collection_update, INSERT_VALUES, SCATTER_FORWARD);

    if (d_multistep_n_previous_steps > 0)
    {
        d_dt_old.push_front(new_time - current_time);
        if (d_dt_old.size() > static_cast<size_t>(d_multistep_n_previous_steps)) d_dt_old.pop_back();
    }
    if (d_compute_fluid_traction)
    {
        // Evaluate the fluid forces on the interface.
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        const int p_data_idx = var_db->mapVariableAndContextToIndex(getINSHierarchyIntegrator()->getPressureVariable(),
                                                                    getINSHierarchyIntegrator()->getScratchContext());
        calculateInterfacialFluidForces(p_data_idx, d_new_time); // TODO: Should this be half_time?
    }

    // Update the coordinate mapping dX = X - s.
    for (unsigned part = 0; part < d_num_parts; ++part)
    {
        // Reset time-dependent Lagrangian data.
        *d_X_systems[part]->solution = *d_X_new_vecs[part];
        *d_X_systems[part]->current_local_solution = *d_X_new_vecs[part];
        delete d_X_new_vecs[part];
        delete d_X_half_vecs[part];
        if (d_multistep_n_previous_steps > 0)
        {
            *d_U_old_systems[part]->solution = *d_U_old_vecs[part];
        }
        *d_U_systems[part]->solution = *d_U_new_vecs[part];
        *d_U_systems[part]->current_local_solution = *d_U_new_vecs[part];
        delete d_U_new_vecs[part];
        delete d_U_half_vecs[part];

        *d_U_n_systems[part]->solution = *d_U_n_new_vecs[part];
        *d_U_n_systems[part]->current_local_solution = *d_U_n_new_vecs[part];
        delete d_U_n_new_vecs[part];
        delete d_U_n_half_vecs[part];

        *d_U_t_systems[part]->solution = *d_U_t_new_vecs[part];
        *d_U_t_systems[part]->current_local_solution = *d_U_t_new_vecs[part];
        delete d_U_t_new_vecs[part];
        delete d_U_t_half_vecs[part];

        *d_F_systems[part]->solution = *d_F_half_vecs[part];
        *d_F_systems[part]->current_local_solution = *d_F_half_vecs[part];

        if (d_use_pressure_jump_conditions)
        {
            *d_P_jump_systems[part]->solution = *d_P_jump_half_vecs[part];
            *d_P_jump_systems[part]->current_local_solution = *d_P_jump_half_vecs[part];
            *d_P_in_systems[part]->solution = *d_P_in_half_vecs[part];
            *d_P_in_systems[part]->current_local_solution = *d_P_in_half_vecs[part];
            *d_P_out_systems[part]->solution = *d_P_out_half_vecs[part];
            *d_P_out_systems[part]->current_local_solution = *d_P_out_half_vecs[part];
        }

        if (d_use_velocity_jump_conditions)
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                *d_DU_jump_systems[part][d]->solution = *d_DU_jump_half_vecs[part][d];
                *d_DU_jump_systems[part][d]->current_local_solution = *d_DU_jump_half_vecs[part][d];
            }
            if (d_use_u_interp_correction)
            {
                *d_WSS_in_systems[part]->solution = *d_WSS_in_half_vecs[part];
                *d_WSS_in_systems[part]->current_local_solution = *d_WSS_in_half_vecs[part];
                *d_WSS_out_systems[part]->solution = *d_WSS_out_half_vecs[part];
                *d_WSS_out_systems[part]->current_local_solution = *d_WSS_out_half_vecs[part];
            }
        }
        if (d_use_pressure_jump_conditions && d_use_velocity_jump_conditions && d_use_u_interp_correction)
        {
            *d_TAU_in_systems[part]->solution = *d_TAU_in_half_vecs[part];
            *d_TAU_in_systems[part]->current_local_solution = *d_TAU_in_half_vecs[part];
            *d_TAU_out_systems[part]->solution = *d_TAU_out_half_vecs[part];
            *d_TAU_out_systems[part]->current_local_solution = *d_TAU_out_half_vecs[part];
        }

        // Update the coordinate mapping dX = X - s.
        updateCoordinateMapping(part);
    }

    d_X_systems.clear();
    d_X_current_vecs.clear();
    d_X_new_vecs.clear();
    d_X_half_vecs.clear();
    d_X_IB_ghost_vecs.clear();

    d_U_systems.clear();
    d_U_current_vecs.clear();
    d_U_new_vecs.clear();
    d_U_half_vecs.clear();

    d_U_old_systems.clear();
    d_U_old_vecs.clear();

    d_U_n_systems.clear();
    d_U_n_current_vecs.clear();
    d_U_n_new_vecs.clear();
    d_U_n_half_vecs.clear();

    d_U_t_systems.clear();
    d_U_t_current_vecs.clear();
    d_U_t_new_vecs.clear();
    d_U_t_half_vecs.clear();

    d_F_systems.clear();
    d_F_half_vecs.clear();
    d_F_IB_ghost_vecs.clear();

    d_P_jump_systems.clear();
    d_P_jump_half_vecs.clear();
    d_P_jump_IB_ghost_vecs.clear();

    d_DU_jump_systems.clear();
    d_DU_jump_half_vecs.clear();
    d_DU_jump_IB_ghost_vecs.clear();

    d_WSS_in_systems.clear();
    d_WSS_in_half_vecs.clear();
    d_WSS_in_IB_ghost_vecs.clear();

    d_WSS_out_systems.clear();
    d_WSS_out_half_vecs.clear();
    d_WSS_out_IB_ghost_vecs.clear();

    d_P_in_systems.clear();
    d_P_in_half_vecs.clear();
    d_P_in_IB_ghost_vecs.clear();

    d_P_out_systems.clear();
    d_P_out_half_vecs.clear();
    d_P_out_IB_ghost_vecs.clear();

    d_TAU_in_systems.clear();
    d_TAU_in_half_vecs.clear();
    d_TAU_in_IB_ghost_vecs.clear();

    d_TAU_out_systems.clear();
    d_TAU_out_half_vecs.clear();
    d_TAU_out_IB_ghost_vecs.clear();

    // Reset the current time step interval.
    d_current_time = std::numeric_limits<double>::quiet_NaN();
    d_new_time = std::numeric_limits<double>::quiet_NaN();
    d_half_time = std::numeric_limits<double>::quiet_NaN();
    IBAMR_TIMER_STOP(t_postprocess_integrate_data);
    return;
} // postprocessIntegrateData

void
IIMethod::interpolateVelocity(const int u_data_idx,
                              const std::vector<Pointer<CoarsenSchedule<NDIM>>>& u_synch_scheds,
                              const std::vector<Pointer<RefineSchedule<NDIM>>>& u_ghost_fill_scheds,
                              const double data_time)
{
    if (!d_use_velocity_jump_conditions && d_use_u_interp_correction)
        TBOX_ERROR(
            " use_velocity_jump_conditions must be also true "
            "whenever use_u_interp_correction = true...\n");
    IBAMR_TIMER_START(t_interpolate_velocity);
    const double mu = getINSHierarchyIntegrator()->getStokesSpecifications()->getMu();
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    const int coarsest_ln = 0;
    for (int ln = finest_ln; ln > coarsest_ln; --ln)
    {
        if (ln < static_cast<int>(u_synch_scheds.size()) && u_synch_scheds[ln])
        {
            u_synch_scheds[ln]->coarsenData();
        }
    }

    // Communicate ghost data.
    for (const auto& u_ghost_fill_sched : u_ghost_fill_scheds)
    {
        if (u_ghost_fill_sched) u_ghost_fill_sched->fillData(data_time);
    }

    std::vector<std::vector<libMesh::PetscVector<double>*>> vec_collection_update = { d_X_IB_ghost_vecs };

    if (MathUtilities<double>::equalEps(data_time, d_current_time))
    {
        vec_collection_update.push_back(d_X_current_vecs);
        vec_collection_update.push_back(d_U_current_vecs);
        vec_collection_update.push_back(d_U_n_current_vecs);
        vec_collection_update.push_back(d_U_t_current_vecs);
    }
    else if (MathUtilities<double>::equalEps(data_time, d_half_time))
    {
        vec_collection_update.push_back(d_X_half_vecs);
        vec_collection_update.push_back(d_U_half_vecs);
        vec_collection_update.push_back(d_U_n_half_vecs);
        vec_collection_update.push_back(d_U_t_half_vecs);
    }
    else if (MathUtilities<double>::equalEps(data_time, d_new_time))
    {
        vec_collection_update.push_back(d_X_new_vecs);
        vec_collection_update.push_back(d_U_new_vecs);
        vec_collection_update.push_back(d_U_n_new_vecs);
        vec_collection_update.push_back(d_U_t_new_vecs);
    }

    if (d_use_u_interp_correction)
    {
        for (unsigned part = 0; part < d_num_parts; ++part)
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                vec_collection_update.push_back({ d_DU_jump_half_vecs[part][d], d_DU_jump_IB_ghost_vecs[part][d] });
            }
        }
    }
    batch_vec_ghost_update(vec_collection_update, INSERT_VALUES, SCATTER_FORWARD);

#if (NDIM == 2)
    std::vector<SegmentIndex2D> patch_segment_indices;
    if (d_use_near_contact_u_interp_correction)
    {
        const std::vector<PetscVector<double>*>* active_x_vecs = nullptr;
        if (MathUtilities<double>::equalEps(data_time, d_current_time))
        {
            active_x_vecs = &d_X_current_vecs;
        }
        else if (MathUtilities<double>::equalEps(data_time, d_half_time))
        {
            active_x_vecs = &d_X_half_vecs;
        }
        else if (MathUtilities<double>::equalEps(data_time, d_new_time))
        {
            active_x_vecs = &d_X_new_vecs;
        }
        TBOX_ASSERT(active_x_vecs);
        patch_segment_indices = build_patch_segment_indices_2d(d_object_name,
                                                               d_hierarchy,
                                                               d_fe_data_managers,
                                                               *active_x_vecs,
                                                               d_X_IB_ghost_vecs,
                                                               d_DU_jump_half_vecs,
                                                               d_DU_jump_IB_ghost_vecs);
    }
#elif (NDIM == 3)
    std::vector<TriangleIndex3D> patch_triangle_indices;
    if (d_use_near_contact_u_interp_correction)
    {
        const std::vector<PetscVector<double>*>* active_x_vecs = nullptr;
        if (MathUtilities<double>::equalEps(data_time, d_current_time))
        {
            active_x_vecs = &d_X_current_vecs;
        }
        else if (MathUtilities<double>::equalEps(data_time, d_half_time))
        {
            active_x_vecs = &d_X_half_vecs;
        }
        else if (MathUtilities<double>::equalEps(data_time, d_new_time))
        {
            active_x_vecs = &d_X_new_vecs;
        }
        TBOX_ASSERT(active_x_vecs);
        patch_triangle_indices = build_patch_triangle_indices_3d(d_object_name,
                                                                 d_hierarchy,
                                                                 d_fe_data_managers,
                                                                 *active_x_vecs,
                                                                 d_X_IB_ghost_vecs,
                                                                 d_DU_jump_half_vecs,
                                                                 d_DU_jump_IB_ghost_vecs);
    }
#endif

    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        NumericVector<double>* U_vec = nullptr;
        NumericVector<double>* U_n_vec = nullptr;
        NumericVector<double>* U_t_vec = nullptr;
        NumericVector<double>* X_vec = nullptr;
        NumericVector<double>* X_ghost_vec = d_X_IB_ghost_vecs[part];
        const std::array<PetscVector<double>*, NDIM> DU_jump_ghost_vec = {
            d_use_u_interp_correction ? d_DU_jump_IB_ghost_vecs[part][0] : nullptr,
            d_use_u_interp_correction ? d_DU_jump_IB_ghost_vecs[part][1] : nullptr,
#if (NDIM == 3)
            d_use_u_interp_correction ? d_DU_jump_IB_ghost_vecs[part][2] : nullptr,
#endif
        };
        if (MathUtilities<double>::equalEps(data_time, d_current_time))
        {
            U_vec = d_U_current_vecs[part];
            U_n_vec = d_U_n_current_vecs[part];
            U_t_vec = d_U_t_current_vecs[part];
            X_vec = d_X_current_vecs[part];
        }
        else if (MathUtilities<double>::equalEps(data_time, d_half_time))
        {
            U_vec = d_U_half_vecs[part];
            U_n_vec = d_U_n_half_vecs[part];
            U_t_vec = d_U_t_half_vecs[part];
            X_vec = d_X_half_vecs[part];
        }
        else if (MathUtilities<double>::equalEps(data_time, d_new_time))
        {
            U_vec = d_U_new_vecs[part];
            U_n_vec = d_U_n_new_vecs[part];
            U_t_vec = d_U_t_new_vecs[part];
            X_vec = d_X_new_vecs[part];
        }
        copy_and_synch(*X_vec, *X_ghost_vec);

        NumericVector<double>* WSS_in_vec = d_use_u_interp_correction ? d_WSS_in_half_vecs[part] : nullptr;
        NumericVector<double>* WSS_out_vec = d_use_u_interp_correction ? d_WSS_out_half_vecs[part] : nullptr;

        // Extract the mesh.
        EquationSystems* equation_systems = d_fe_data_managers[part]->getEquationSystems();
        const MeshBase& mesh = equation_systems->get_mesh();
        const unsigned int dim = mesh.mesh_dimension();
        std::unique_ptr<QBase> qrule;

        // Extract the FE systems and DOF maps, and setup the FE object.
        System& U_system = *d_U_systems[part];
        const DofMap& U_dof_map = U_system.get_dof_map();
        FEDataManager::SystemDofMapCache& U_dof_map_cache =
            *d_fe_data_managers[part]->getDofMapCache(VELOCITY_SYSTEM_NAME);
        System& X_system = equation_systems->get_system(COORDS_SYSTEM_NAME);
        const DofMap& X_dof_map = X_system.get_dof_map();
        FEDataManager::SystemDofMapCache& X_dof_map_cache =
            *d_fe_data_managers[part]->getDofMapCache(COORDS_SYSTEM_NAME);
        std::vector<std::vector<unsigned int>> U_dof_indices(NDIM);
        std::vector<std::vector<unsigned int>> X_dof_indices(NDIM);
        FEType U_fe_type = U_dof_map.variable_type(0);
        for (unsigned d = 0; d < NDIM; ++d) TBOX_ASSERT(U_dof_map.variable_type(d) == U_fe_type);
        FEType X_fe_type = X_dof_map.variable_type(0);
        for (unsigned d = 0; d < NDIM; ++d) TBOX_ASSERT(X_dof_map.variable_type(d) == X_fe_type);
        TBOX_ASSERT(U_fe_type == X_fe_type);

        std::array<System*, NDIM> DU_jump_system;
        std::array<const DofMap*, NDIM> DU_jump_dof_map;
        std::array<FEDataManager::SystemDofMapCache*, NDIM> DU_jump_dof_map_cache;
        std::array<std::vector<std::vector<unsigned int>>, NDIM> DU_jump_dof_indices;
        FEType DU_jump_fe_type;
        std::vector<std::vector<unsigned int>> WSS_out_dof_indices(NDIM);
        System* WSS_out_system;
        const DofMap* WSS_out_dof_map = nullptr;
        FEDataManager::SystemDofMapCache* WSS_out_dof_map_cache = nullptr;

        std::vector<std::vector<unsigned int>> WSS_in_dof_indices(NDIM);
        System* WSS_in_system;
        const DofMap* WSS_in_dof_map = nullptr;
        FEDataManager::SystemDofMapCache* WSS_in_dof_map_cache = nullptr;

        if (d_use_u_interp_correction)
        {
            for (unsigned int i = 0; i < NDIM; ++i)
            {
                DU_jump_system[i] = &equation_systems->get_system(VELOCITY_JUMP_SYSTEM_NAME[i]);
                DU_jump_dof_map[i] = &DU_jump_system[i]->get_dof_map();
                DU_jump_dof_map_cache[i] = d_fe_data_managers[part]->getDofMapCache(VELOCITY_JUMP_SYSTEM_NAME[i]);
                DU_jump_fe_type = DU_jump_dof_map[i]->variable_type(0);
                for (unsigned int j = 0; j < NDIM; ++j)
                {
                    TBOX_ASSERT(DU_jump_dof_map[i]->variable_type(j) == DU_jump_fe_type);
                }
                DU_jump_dof_indices[i].resize(NDIM);
            }

            WSS_out_system = &equation_systems->get_system(WSS_OUT_SYSTEM_NAME);
            WSS_out_dof_map = &WSS_out_system->get_dof_map();
            WSS_out_dof_map_cache = d_fe_data_managers[part]->getDofMapCache(WSS_OUT_SYSTEM_NAME);
            FEType WSS_out_fe_type = WSS_out_dof_map->variable_type(0);
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                TBOX_ASSERT(WSS_out_dof_map->variable_type(d) == WSS_out_fe_type);
            }

            WSS_in_system = &equation_systems->get_system(WSS_IN_SYSTEM_NAME);
            WSS_in_dof_map = &WSS_in_system->get_dof_map();
            WSS_in_dof_map_cache = d_fe_data_managers[part]->getDofMapCache(WSS_IN_SYSTEM_NAME);
            FEType WSS_in_fe_type = WSS_in_dof_map->variable_type(0);
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                TBOX_ASSERT(WSS_in_dof_map->variable_type(d) == WSS_in_fe_type);
            }
        }
        FEType fe_type = U_fe_type;
        std::unique_ptr<FEBase> fe_X = FEBase::build(dim, fe_type);
        const std::vector<double>& JxW = fe_X->get_JxW();
        const std::vector<std::vector<double>>& phi_X = fe_X->get_phi();
        std::array<const std::vector<std::vector<double>>*, NDIM - 1> dphi_dxi;
        dphi_dxi[0] = &fe_X->get_dphidxi();
        if (NDIM > 2) dphi_dxi[1] = &fe_X->get_dphideta();

        FEType fe_DU_jump_type = DU_jump_fe_type;
        std::unique_ptr<FEBase> fe_DU_jump = FEBase::build(dim, fe_DU_jump_type);
        const std::vector<double>& JxW_jump = fe_DU_jump->get_JxW();
        const std::vector<std::vector<double>>& phi_DU_jump = fe_DU_jump->get_phi();

        X_ghost_vec->close();

        // Loop over the patches to interpolate values to the element quadrature
        // points from the grid, then use these values to compute the projection
        // of the interpolated velocity field onto the FE basis functions.
        std::unique_ptr<NumericVector<double>> U_rhs_vec = U_vec->zero_clone();
        std::vector<DenseVector<double>> U_rhs_e(NDIM);
        std::unique_ptr<NumericVector<double>> U_n_rhs_vec = U_n_vec->zero_clone();
        std::vector<DenseVector<double>> U_n_rhs_e(NDIM);
        std::unique_ptr<NumericVector<double>> U_t_rhs_vec = U_t_vec->zero_clone();
        std::vector<DenseVector<double>> U_t_rhs_e(NDIM);

        std::unique_ptr<NumericVector<double>> WSS_out_rhs_vec =
            (d_use_u_interp_correction ? WSS_out_vec->zero_clone() : std::unique_ptr<NumericVector<double>>());
        DenseVector<double> WSS_out_rhs_e[NDIM];

        std::unique_ptr<NumericVector<double>> WSS_in_rhs_vec =
            (d_use_u_interp_correction ? WSS_in_vec->zero_clone() : std::unique_ptr<NumericVector<double>>());
        DenseVector<double> WSS_in_rhs_e[NDIM];

        boost::multi_array<double, 2> x_node;
        std::array<boost::multi_array<double, 2>, NDIM> DU_jump_node;
        std::vector<double> U_qp, U_in_qp, U_out_qp, WSS_in_qp, WSS_out_qp, n_qp, x_qp, x_in_qp, x_out_qp;
        std::vector<libMesh::dof_id_type> elem_id_qp;
        std::array<std::vector<double>, NDIM> DU_jump_qp;
        VectorValue<double> U, WSS_in, WSS_out, U_n, U_t, n;
        std::array<VectorValue<double>, 2> dx_dxi;

        Pointer<PatchLevel<NDIM>> level =
            d_hierarchy->getPatchLevel(d_fe_data_managers[part]->getFinestPatchLevelNumber());
        int local_patch_num = 0;
        for (PatchLevel<NDIM>::Iterator p(level); p; p++, ++local_patch_num)
        {
            // The relevant collection of elements.
            const std::vector<Elem*>& patch_elems =
                d_fe_data_managers[part]->getActivePatchElementMap()[local_patch_num];
            const size_t num_active_patch_elems = patch_elems.size();
            if (!num_active_patch_elems) continue;
            const Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            const Pointer<CartesianPatchGeometry<NDIM>> patch_geom = patch->getPatchGeometry();
            const double* const patch_dx = patch_geom->getDx();
            const double patch_dx_min = *std::min_element(patch_dx, patch_dx + NDIM);
            const double* const patch_x_lower = patch_geom->getXLower();
            const double* const patch_x_upper = patch_geom->getXUpper();

            double diag_dis = 0.0;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                diag_dis += patch_dx[d] * patch_dx[d];
            }
            const double dh = d_wss_calc_width * sqrt(diag_dis);
            const int u_ghost_num = static_cast<int>(ceil(2.0 * dh / patch_dx_min));

            // Setup vectors to store the values of U, DU_j, x, and n at the
            // quadrature points.
            unsigned int n_qpoints_patch = 0;
            for (unsigned int e_idx = 0; e_idx < num_active_patch_elems; ++e_idx)
            {
                Elem* const elem = patch_elems[e_idx];
                for (unsigned int axis = 0; axis < NDIM; ++axis)
                {
                    X_dof_map_cache.dof_indices(elem, X_dof_indices[axis], axis);
                }
                get_values_for_interpolation(x_node, *X_ghost_vec, X_dof_indices);
                FEDataManager::updateInterpQuadratureRule(qrule, d_default_interp_spec, elem, x_node, patch_dx_min);
                n_qpoints_patch += qrule->n_points();
            }

            if (!n_qpoints_patch) continue;
            U_qp.resize(NDIM * n_qpoints_patch);
            WSS_in_qp.resize(NDIM * n_qpoints_patch);
            WSS_out_qp.resize(NDIM * n_qpoints_patch);
            U_in_qp.resize(NDIM * n_qpoints_patch);
            U_out_qp.resize(NDIM * n_qpoints_patch);
            x_qp.resize(NDIM * n_qpoints_patch);
            x_in_qp.resize(NDIM * n_qpoints_patch);
            x_out_qp.resize(NDIM * n_qpoints_patch);
            n_qp.resize(NDIM * n_qpoints_patch);
            if (d_use_near_contact_u_interp_correction)
            {
                elem_id_qp.assign(n_qpoints_patch, libMesh::DofObject::invalid_id);
            }
            for (unsigned int axis = 0; axis < NDIM; ++axis)
            {
                DU_jump_qp[axis].resize(NDIM * n_qpoints_patch);
            }
            std::fill(U_qp.begin(), U_qp.end(), 0.0);
            std::fill(U_in_qp.begin(), U_in_qp.end(), 0.0);
            std::fill(U_out_qp.begin(), U_out_qp.end(), 0.0);
            std::fill(WSS_in_qp.begin(), WSS_in_qp.end(), 0.0);
            std::fill(WSS_out_qp.begin(), WSS_out_qp.end(), 0.0);

            // Loop over the elements and compute the positions of the quadrature points.
            qrule.reset();
            unsigned int qp_offset = 0;
            for (unsigned int e_idx = 0; e_idx < num_active_patch_elems; ++e_idx)
            {
                Elem* const elem = patch_elems[e_idx];
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    X_dof_map_cache.dof_indices(elem, X_dof_indices[d], d);
                }
                get_values_for_interpolation(x_node, *X_ghost_vec, X_dof_indices);
                if (d_use_u_interp_correction)
                {
                    for (unsigned int axis = 0; axis < NDIM; ++axis)
                    {
                        for (unsigned int d = 0; d < NDIM; ++d)
                        {
                            DU_jump_dof_map_cache[axis]->dof_indices(elem, DU_jump_dof_indices[axis][d], d);
                        }
                        get_values_for_interpolation(
                            DU_jump_node[axis], *DU_jump_ghost_vec[axis], DU_jump_dof_indices[axis]);
                    }
                }
                const bool qrule_changed =
                    FEDataManager::updateInterpQuadratureRule(qrule, d_default_interp_spec, elem, x_node, patch_dx_min);
                if (qrule_changed) fe_X->attach_quadrature_rule(qrule.get());
                fe_X->reinit(elem);
                if (d_use_u_interp_correction)
                {
                    if (qrule_changed) fe_DU_jump->attach_quadrature_rule(qrule.get());
                    fe_DU_jump->reinit(elem);
                }
                const unsigned int n_nodes = elem->n_nodes();
                const unsigned int n_nodes_jump = d_use_u_interp_correction ? DU_jump_dof_indices[0][0].size() : 0.0;
                const unsigned int n_qpoints = qrule->n_points();

                // Zero out the values prior to accumulation.
                double* x_begin = &x_qp[NDIM * qp_offset];
                std::fill(x_begin, x_begin + NDIM * n_qpoints, 0.0);

                double* x_in_begin = &x_in_qp[NDIM * qp_offset];
                std::fill(x_in_begin, x_in_begin + NDIM * n_qpoints, 0.0);

                double* x_out_begin = &x_out_qp[NDIM * qp_offset];
                std::fill(x_out_begin, x_out_begin + NDIM * n_qpoints, 0.0);

                double* n_begin = &n_qp[NDIM * qp_offset];
                std::fill(n_begin, n_begin + NDIM * n_qpoints, 0.0);

                for (unsigned int axis = 0; axis < NDIM; ++axis)
                {
                    double* DU_jump_begin = &DU_jump_qp[axis][NDIM * qp_offset];
                    std::fill(DU_jump_begin, DU_jump_begin + NDIM * n_qpoints, 0.0);
                }
                // Interpolate x, du, and dv at the quadrature points via
                // accumulation, e.g., x(qp) = sum_k x_k * phi_k(qp) for each
                // qp.
                for (unsigned int qp = 0; qp < n_qpoints; ++qp)
                {
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        for (unsigned int k = 0; k < n_nodes; ++k)
                        {
                            const double& p = phi_X[k][qp];
                            x_qp[NDIM * (qp_offset + qp) + d] += x_node[k][d] * p;
                        }
                    }
                    if (d_use_u_interp_correction)
                    {
                        for (unsigned int axis = 0; axis < NDIM; ++axis)
                        {
                            for (unsigned int d = 0; d < NDIM; ++d)
                            {
                                for (unsigned int k = 0; k < n_nodes_jump; ++k)
                                {
                                    const double& p2 = phi_DU_jump[k][qp];
                                    DU_jump_qp[axis][NDIM * (qp_offset + qp) + d] += DU_jump_node[axis][k][d] * p2;
                                }
                            }
                        }
                    }
                }
                for (unsigned int qp = 0; qp < n_qpoints; ++qp)
                {
                    for (unsigned int l = 0; l < NDIM - 1; ++l)
                    {
                        interpolate(dx_dxi[l], qp, x_node, *dphi_dxi[l]);
                    }
                    if (NDIM == 2)
                    {
                        dx_dxi[1] = VectorValue<double>(0.0, 0.0, 1.0);
                    }
                    n = (dx_dxi[0].cross(dx_dxi[1])).unit();
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        n_qp[NDIM * (qp_offset + qp) + d] = n(d);
                        x_in_qp[NDIM * (qp_offset + qp) + d] = x_qp[NDIM * (qp_offset + qp) + d] - n(d) * dh;
                        x_out_qp[NDIM * (qp_offset + qp) + d] = x_qp[NDIM * (qp_offset + qp) + d] + n(d) * dh;
                    }
                    if (d_use_near_contact_u_interp_correction)
                    {
                        elem_id_qp[qp_offset + qp] = elem->id();
                    }
                }
                qp_offset += n_qpoints;
            }
            // Interpolate values from the Cartesian grid patch to the
            // quadrature points.
            //
            // NOTE: Values are interpolated only to those quadrature points
            // that are within the patch interior.
            const Box<NDIM>& interp_box = patch->getBox();
            Pointer<PatchData<NDIM>> u_data = patch->getPatchData(u_data_idx);

            const Box<NDIM> ghost_box = Box<NDIM>::grow(patch->getBox(), IntVector<NDIM>(u_ghost_num));

            Pointer<CellData<NDIM, double>> u_cc_data = u_data;
            if (u_cc_data)
            {
                LEInteractor::interpolate(
                    U_qp, NDIM, x_qp, NDIM, u_cc_data, patch, interp_box, d_default_interp_spec.kernel_fcn);
            }
            Pointer<SideData<NDIM, double>> u_sc_data = u_data;
            if (u_sc_data && !d_use_u_interp_correction)
            {
                LEInteractor::interpolate(
                    U_qp, NDIM, x_qp, NDIM, u_sc_data, patch, interp_box, d_default_interp_spec.kernel_fcn);
            }
            else if (u_sc_data && d_use_u_interp_correction)
            {
                if (d_use_near_contact_u_interp_correction)
                {
                    const int required_gcw =
                        std::max(1,
                                 static_cast<int>(std::ceil(dh / patch_dx_min)) +
                                     LEInteractor::getMinimumGhostWidth(d_default_interp_spec.kernel_fcn));
                    if (u_sc_data->getGhostCellWidth().min() < required_gcw)
                    {
                        TBOX_ERROR(d_object_name << "::interpolateVelocity():\n"
                                                 << "  the velocity ghost cell width "
                                                 << u_sc_data->getGhostCellWidth().min() << " is less than "
                                                 << required_gcw
                                                 << ", the width that use_near_contact_u_interp_correction requires\n"
                                                 << "  increase min_ghost_cell_width\n");
                    }
                }

                LEInteractor::interpolate(
                    U_in_qp, NDIM, x_in_qp, NDIM, u_sc_data, patch, ghost_box, d_default_interp_spec.kernel_fcn);

                LEInteractor::interpolate(
                    U_out_qp, NDIM, x_out_qp, NDIM, u_sc_data, patch, ghost_box, d_default_interp_spec.kernel_fcn);

                const IntVector<NDIM>& u_gcw = u_sc_data->getGhostCellWidth();
                const int u_depth = u_sc_data->getDepth();
                TBOX_ASSERT(u_depth == 1);

                // Keep the quadrature points that are inside the interpolation box.
                std::vector<int> local_indices;
                for (unsigned int k = 0; k < n_qpoints_patch; ++k)
                {
                    const double* const x = &x_qp[NDIM * k];
                    const hier::Index<NDIM> i = IndexUtilities::getCellIndex(x, patch_geom, patch_box);
                    if (interp_box.contains(i)) local_indices.push_back(k);
                }
                if (local_indices.empty()) continue;
                hier::Index<NDIM> ic_lower, ic_upper, ic_center;
                std::array<std::array<double, 2>, NDIM> w, wr;
                std::vector<double> U_axis(n_qpoints_patch, 0.0);
                std::vector<double> U_axis_o(n_qpoints_patch, 0.0);
                Box<NDIM> side_boxes[NDIM];

                for (int axis = 0; axis < NDIM; ++axis)
                {
                    side_boxes[axis] = SideGeometry<NDIM>::toSideBox(patch_box, axis);
                }
                for (unsigned int axis = 0; axis < NDIM; ++axis)
                {
                    IBTK::Point x_lower_axis, x_upper_axis;

                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        x_lower_axis[d] = patch_x_lower[d];
                        x_upper_axis[d] = patch_x_upper[d];
                    }
                    x_lower_axis[axis] -= 0.5 * patch_dx[axis];
                    x_upper_axis[axis] += 0.5 * patch_dx[axis];

                    const hier::Index<NDIM>& ilower = side_boxes[axis].lower();
                    const hier::Index<NDIM>& iupper = side_boxes[axis].upper();

                    typedef boost::multi_array_types::extent_range range;
                    boost::const_multi_array_ref<double, NDIM> u_sc_data_array(
                        u_sc_data->getPointer(axis),
                        (boost::extents[range(ilower[0] - u_gcw[0], iupper[0] + u_gcw[0] + 1)]
                                       [range(ilower[1] - u_gcw[1], iupper[1] + u_gcw[1] + 1)]
#if (NDIM == 3)
                                       [range(ilower[2] - u_gcw[2], iupper[2] + u_gcw[2] + 1)]
#endif
                         ),
                        boost::fortran_storage_order());

#if (NDIM == 3)
                    SecondaryCorrScratch3D scratch_3d;
#endif
                    for (unsigned int k = 0; k < local_indices.size(); ++k)
                    {
                        const int s = local_indices[k];
                        IBTK::Point x, x_cell;
                        const double* const dx = patch_dx;
                        for (unsigned int d = 0; d < NDIM; ++d)
                        {
                            x[d] = x_qp[s * NDIM + d];
                            ic_center[d] =
                                ilower[d] + static_cast<int>(std::round((x[d] - x_lower_axis[d]) / dx[d] - 0.5));
                            x_cell[d] = x_lower_axis[d] + ((ic_center[d] - ilower[d]) + 0.5) * dx[d];
                            if (x[d] <= x_cell[d])
                            {
                                ic_lower[d] = ic_center[d] - 1;
                                ic_upper[d] = ic_center[d];
                            }
                            else
                            {
                                ic_lower[d] = ic_center[d];
                                ic_upper[d] = ic_center[d] + 1;
                            }

                            if (x[d] <= x_cell[d])
                            {
                                w[d][0] = (x_cell[d] - x[d]) / dx[d];
                            }
                            else
                            {
                                w[d][0] = 1.0 + (x_cell[d] - x[d]) / dx[d];
                            }
                            w[d][1] = 1.0 - w[d][0];
                            wr[d][0] = +w[d][0];
                            wr[d][1] = -w[d][1];
                        }

                        boost::multi_array<double, NDIM + 1> Ujump(
                            boost::extents[range(ic_lower[0], ic_upper[0] + 1)][range(ic_lower[1], ic_upper[1] + 1)]
#if (NDIM == 3)
                                          [range(ic_lower[2], ic_upper[2] + 1)]
#endif
                                          [range(0, NDIM)]);

                        boost::multi_array<double, NDIM + 1> interpCoeff(
                            boost::extents[range(ic_lower[0], ic_upper[0] + 1)][range(ic_lower[1], ic_upper[1] + 1)]
#if (NDIM == 3)
                                          [range(ic_lower[2], ic_upper[2] + 1)]
#endif
                                          [range(0, NDIM)]);

                        VectorValue<double> norm_vec, du_jump, coeff_vec, wrc;
                        // Loop over indices to calculate the interp coefficients (Lower=0, Upper=1)

                        for (int d = 0; d < NDIM; ++d) norm_vec(d) = n_qp[s * NDIM + d];

                        Box<NDIM> stencil_box(ic_lower, ic_upper);

                        for (int d = 0; d < NDIM; ++d)
                        {
                            for (BoxIterator<NDIM> b(stencil_box); b; b++)
                            {
                                const hier::Index<NDIM>& ic = b();
                                for (int j = 0; j < NDIM; ++j) wrc(j) = wr[j][ic_upper[j] - ic[j]];
#if (NDIM == 2)
                                interpCoeff[ic[0]][ic[1]][d] = (norm_vec * wrc) * norm_vec(d);
#endif
#if (NDIM == 3)
                                interpCoeff[ic[0]][ic[1]][ic[2]][d] = (norm_vec * wrc) * norm_vec(d);
#endif
                            }
                        }

                        for (int d = 0; d < NDIM; ++d)
                        {
                            for (BoxIterator<NDIM> b(stencil_box); b; b++)
                            {
                                const hier::Index<NDIM>& ic = b();
                                for (int j = 0; j < NDIM; ++j)
                                {
                                    du_jump(j) = DU_jump_qp[d][s * NDIM + j];
                                    wrc(j) = wr[j][ic_upper[j] - ic[j]];
                                }
#if (NDIM == 2)
                                // Use velocity correction term from
                                // https://epubs.siam.org/doi/abs/10.1137/080712970
                                if (d_use_near_contact_u_interp_correction)
                                {
                                    const double corr = dx[0] * wr[0][ic_upper[0] - ic[0]] * du_jump(0) +
                                                        dx[1] * wr[1][ic_upper[1] - ic[1]] * du_jump(1);
                                    Ujump[ic[0]][ic[1]][d] =
                                        w[0][ic[0] - ic_lower[0]] * w[1][ic[1] - ic_lower[1]] * corr;
                                }
                                else
                                {
                                    Ujump[ic[0]][ic[1]][d] =
                                        dx[0] * w[0][ic[0] - ic_lower[0]] * w[1][ic[1] - ic_lower[1]] * (wrc * du_jump);
                                }

#endif

#if (NDIM == 3)

                                // Use velocity correction term from
                                // https://epubs.siam.org/doi/abs/10.1137/080712970
                                if (d_use_near_contact_u_interp_correction)
                                {
                                    const double corr = dx[0] * wr[0][ic_upper[0] - ic[0]] * du_jump(0) +
                                                        dx[1] * wr[1][ic_upper[1] - ic[1]] * du_jump(1) +
                                                        dx[2] * wr[2][ic_upper[2] - ic[2]] * du_jump(2);
                                    Ujump[ic[0]][ic[1]][ic[2]][d] = w[0][ic[0] - ic_lower[0]] *
                                                                    w[1][ic[1] - ic_lower[1]] *
                                                                    w[2][ic[2] - ic_lower[2]] * corr;
                                }
                                else
                                {
                                    Ujump[ic[0]][ic[1]][ic[2]][d] = dx[0] * w[0][ic[0] - ic_lower[0]] *
                                                                    w[1][ic[1] - ic_lower[1]] *
                                                                    w[2][ic[2] - ic_lower[2]] * (wrc * du_jump);
                                }

#endif
                            }
                        }
                        // Accumulate the value of U at the current location.
                        U_axis[s] = 0.0;

                        for (BoxIterator<NDIM> b(stencil_box); b; b++)
                        {
                            const hier::Index<NDIM>& ic = b();
#if (NDIM == 2)

                            const double w_cell = w[0][ic[0] - ic_lower[0]] * w[1][ic[1] - ic_lower[1]];
                            U_axis[s] += w_cell * u_sc_data_array[ic[0]][ic[1]];
                            const double nproj = d_use_near_contact_u_interp_correction ?
                                                     (n_qp[s * NDIM + 0] * dx[0] * wr[0][ic_upper[0] - ic[0]] +
                                                      n_qp[s * NDIM + 1] * dx[1] * wr[1][ic_upper[1] - ic[1]]) :
                                                     (n_qp[s * NDIM + 0] * wr[0][ic_upper[0] - ic[0]] +
                                                      n_qp[s * NDIM + 1] * wr[1][ic_upper[1] - ic[1]]);
                            if (d_use_u_interp_correction)
                            {
                                const double CC = (nproj > 0.0) ? Ujump[ic[0]][ic[1]][axis] : 0.0;
                                U_axis[s] -= CC / mu;
                                if (d_use_near_contact_u_interp_correction)
                                {
                                    const libMesh::Point alpha_k(x[0], x[1], 0.0);
                                    const libMesh::Point x_corner(
                                        x_lower_axis[0] + (static_cast<double>(ic[0] - ilower[0]) + 0.5) * dx[0],
                                        x_lower_axis[1] + (static_cast<double>(ic[1] - ilower[1]) + 0.5) * dx[1],
                                        0.0);
                                    const double dedup_tol = std::min(d_fuzzy_tol, 1.0e-6) * patch_dx_min;
                                    const double CC_sec =
                                        compute_secondary_velocity_correction_2d(patch_segment_indices[local_patch_num],
                                                                                 part,
                                                                                 elem_id_qp[s],
                                                                                 alpha_k,
                                                                                 x_corner,
                                                                                 static_cast<int>(axis),
                                                                                 mu,
                                                                                 dedup_tol);
                                    U_axis[s] -= w_cell * CC_sec;
                                }
                            }
#endif
#if (NDIM == 3)

                            const double w_cell =
                                w[0][ic[0] - ic_lower[0]] * w[1][ic[1] - ic_lower[1]] * w[2][ic[2] - ic_lower[2]];
                            U_axis[s] += w_cell * u_sc_data_array[ic[0]][ic[1]][ic[2]];
                            const double nproj = d_use_near_contact_u_interp_correction ?
                                                     (n_qp[s * NDIM + 0] * dx[0] * wr[0][ic_upper[0] - ic[0]] +
                                                      n_qp[s * NDIM + 1] * dx[1] * wr[1][ic_upper[1] - ic[1]] +
                                                      n_qp[s * NDIM + 2] * dx[2] * wr[2][ic_upper[2] - ic[2]]) :
                                                     (n_qp[s * NDIM + 0] * wr[0][ic_upper[0] - ic[0]] +
                                                      n_qp[s * NDIM + 1] * wr[1][ic_upper[1] - ic[1]] +
                                                      n_qp[s * NDIM + 2] * wr[2][ic_upper[2] - ic[2]]);
                            if (d_use_u_interp_correction)
                            {
                                const double CC = (nproj > 0.0) ? Ujump[ic[0]][ic[1]][ic[2]][axis] : 0.0;
                                U_axis[s] -= CC / mu;
                                if (d_use_near_contact_u_interp_correction)
                                {
                                    const libMesh::Point alpha_k(x[0], x[1], x[2]);
                                    const libMesh::Point x_corner(
                                        x_lower_axis[0] + (static_cast<double>(ic[0] - ilower[0]) + 0.5) * dx[0],
                                        x_lower_axis[1] + (static_cast<double>(ic[1] - ilower[1]) + 0.5) * dx[1],
                                        x_lower_axis[2] + (static_cast<double>(ic[2] - ilower[2]) + 0.5) * dx[2]);
                                    const double dedup_tol = std::min(d_fuzzy_tol, 1.0e-6) * patch_dx_min;
                                    const double CC_sec = compute_secondary_velocity_correction_3d(
                                        patch_triangle_indices[local_patch_num],
                                        part,
                                        elem_id_qp[s],
                                        alpha_k,
                                        x_corner,
                                        static_cast<int>(axis),
                                        mu,
                                        scratch_3d,
                                        dedup_tol);
                                    U_axis[s] -= w_cell * CC_sec;
                                }
                            }
#endif
                        }
                    }
                    if (d_use_u_interp_correction)
                    {
                        for (unsigned int k = 0; k < local_indices.size(); ++k)
                        {
                            U_qp[NDIM * local_indices[k] + axis] = U_axis[local_indices[k]];
                            if (dh != 0.0)
                            {
                                WSS_in_qp[NDIM * local_indices[k] + axis] =
                                    mu * (1.0 / dh) *
                                    (U_in_qp[NDIM * local_indices[k] + axis] - U_qp[NDIM * local_indices[k] + axis]);

                                double du_dn_jump = 0.0;
                                for (int dd = 0; dd < NDIM; ++dd)
                                {
                                    du_dn_jump += DU_jump_qp[axis][NDIM * local_indices[k] + dd] *
                                                  n_qp[NDIM * local_indices[k] + dd];
                                }
                                WSS_out_qp[NDIM * local_indices[k] + axis] =
                                    (1.0 - d_exterior_calc_coef) *
                                        (du_dn_jump - WSS_in_qp[NDIM * local_indices[k] + axis]) +
                                    d_exterior_calc_coef * mu * (1.0 / dh) *
                                        (U_out_qp[NDIM * local_indices[k] + axis] -
                                         U_qp[NDIM * local_indices[k] + axis]);
                            }
                            else
                            {
                                TBOX_ERROR(d_object_name << ": The width for the wall shear stress hasn't been set up!"
                                                         << std::endl);
                            }
                        }
                    }
                }
            }
            // Loop over the elements and accumulate the right-hand-side values.
            qrule.reset();
            qp_offset = 0;
            for (unsigned int e_idx = 0; e_idx < num_active_patch_elems; ++e_idx)
            {
                Elem* const elem = patch_elems[e_idx];
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    U_dof_map_cache.dof_indices(elem, U_dof_indices[d], d);
                    U_rhs_e[d].resize(static_cast<int>(U_dof_indices[d].size()));
                    U_n_rhs_e[d].resize(static_cast<int>(U_dof_indices[d].size()));
                    U_t_rhs_e[d].resize(static_cast<int>(U_dof_indices[d].size()));
                    X_dof_map_cache.dof_indices(elem, X_dof_indices[d], d);
                    if (d_use_u_interp_correction)
                    {
                        WSS_out_dof_map_cache->dof_indices(elem, WSS_out_dof_indices[d], d);
                        WSS_out_rhs_e[d].resize(static_cast<int>(WSS_out_dof_indices[d].size()));

                        WSS_in_dof_map_cache->dof_indices(elem, WSS_in_dof_indices[d], d);
                        WSS_in_rhs_e[d].resize(static_cast<int>(WSS_in_dof_indices[d].size()));
                    }
                }
                get_values_for_interpolation(x_node, *X_ghost_vec, X_dof_indices);
                const bool qrule_changed =
                    FEDataManager::updateInterpQuadratureRule(qrule, d_default_interp_spec, elem, x_node, patch_dx_min);
                if (qrule_changed) fe_X->attach_quadrature_rule(qrule.get());

                fe_X->reinit(elem);
                if (d_use_u_interp_correction)
                {
                    if (qrule_changed)
                    {
                        fe_DU_jump->attach_quadrature_rule(qrule.get());
                    }
                    fe_DU_jump->reinit(elem);
                }
                const unsigned int n_qpoints = qrule->n_points();
                const size_t n_basis = U_dof_indices[0].size();
                const size_t n_basis_jump = WSS_in_dof_indices[0].size();

                for (unsigned int qp = 0; qp < n_qpoints; ++qp)
                {
                    for (unsigned int k = 0; k < NDIM - 1; ++k)
                    {
                        interpolate(dx_dxi[k], qp, x_node, *dphi_dxi[k]);
                    }
                    if (NDIM == 2)
                    {
                        dx_dxi[1] = VectorValue<double>(0.0, 0.0, 1.0);
                    }
                    n = (dx_dxi[0].cross(dx_dxi[1])).unit();
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        U(d) = U_qp[NDIM * (qp_offset + qp) + d];
                        if (d_use_u_interp_correction)
                        {
                            WSS_in(d) = WSS_in_qp[NDIM * (qp_offset + qp) + d];
                            WSS_out(d) = WSS_out_qp[NDIM * (qp_offset + qp) + d];
                        }
                    }
                    U_n = (U * n) * n;
                    U_t = U - U_n;
                    for (unsigned int k = 0; k < n_basis; ++k)
                    {
                        const double p_JxW = phi_X[k][qp] * JxW[qp];
                        for (unsigned int d = 0; d < NDIM; ++d)
                        {
                            U_rhs_e[d](k) += U(d) * p_JxW;
                            U_n_rhs_e[d](k) += U_n(d) * p_JxW;
                            U_t_rhs_e[d](k) += U_t(d) * p_JxW;
                        }
                    }
                    if (d_use_u_interp_correction)
                    {
                        for (unsigned int k = 0; k < n_basis_jump; ++k)
                        {
                            const double p_JxW_jump = phi_DU_jump[k][qp] * JxW_jump[qp];
                            for (unsigned int d = 0; d < NDIM; ++d)
                            {
                                WSS_in_rhs_e[d](k) += WSS_in(d) * p_JxW_jump;
                                WSS_out_rhs_e[d](k) += WSS_out(d) * p_JxW_jump;
                            }
                        }
                    }
                }
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    U_dof_map.constrain_element_vector(U_rhs_e[d], U_dof_indices[d]);
                    U_dof_map.constrain_element_vector(U_n_rhs_e[d], U_dof_indices[d]);
                    U_dof_map.constrain_element_vector(U_t_rhs_e[d], U_dof_indices[d]);
                    U_rhs_vec->add_vector(U_rhs_e[d], U_dof_indices[d]);
                    U_n_rhs_vec->add_vector(U_n_rhs_e[d], U_dof_indices[d]);
                    U_t_rhs_vec->add_vector(U_t_rhs_e[d], U_dof_indices[d]);
                    if (d_use_u_interp_correction)
                    {
                        WSS_out_dof_map->constrain_element_vector(WSS_out_rhs_e[d], WSS_out_dof_indices[d]);
                        WSS_out_rhs_vec->add_vector(WSS_out_rhs_e[d], WSS_out_dof_indices[d]);
                        WSS_in_dof_map->constrain_element_vector(WSS_in_rhs_e[d], WSS_in_dof_indices[d]);
                        WSS_in_rhs_vec->add_vector(WSS_in_rhs_e[d], WSS_in_dof_indices[d]);
                    }
                }
                qp_offset += n_qpoints;
            }
        }
        U_rhs_vec->close();
        U_n_rhs_vec->close();
        U_t_rhs_vec->close();

        if (d_use_u_interp_correction)
        {
            WSS_in_rhs_vec->close();
            d_fe_data_managers[part]->computeL2Projection(
                *WSS_in_vec, *WSS_in_rhs_vec, WSS_IN_SYSTEM_NAME, d_default_interp_spec.use_consistent_mass_matrix);
            WSS_in_vec->close();

            WSS_out_rhs_vec->close();
            d_fe_data_managers[part]->computeL2Projection(
                *WSS_out_vec, *WSS_out_rhs_vec, WSS_OUT_SYSTEM_NAME, d_default_interp_spec.use_consistent_mass_matrix);
            WSS_out_vec->close();
        }

        // Solve for the nodal values.
        d_fe_data_managers[part]->computeL2Projection(
            *U_vec, *U_rhs_vec, VELOCITY_SYSTEM_NAME, d_default_interp_spec.use_consistent_mass_matrix);
        U_vec->close();
        d_fe_data_managers[part]->computeL2Projection(
            *U_n_vec, *U_n_rhs_vec, VELOCITY_SYSTEM_NAME, d_default_interp_spec.use_consistent_mass_matrix);
        U_n_vec->close();
        d_fe_data_managers[part]->computeL2Projection(
            *U_t_vec, *U_t_rhs_vec, VELOCITY_SYSTEM_NAME, d_default_interp_spec.use_consistent_mass_matrix);
        U_t_vec->close();
        if (d_use_u_interp_correction)
        {
            for (unsigned int d = 0; d < NDIM; ++d) d_DU_jump_IB_ghost_vecs[part][d]->close();
        }
        d_X_IB_ghost_vecs[part]->close();
    }
    IBAMR_TIMER_STOP(t_interpolate_velocity);
    return;
} // interpolateVelocity

void
IIMethod::computeFluidTraction(const double data_time, unsigned int part)
{
    batch_vec_ghost_update({ d_WSS_in_half_vecs[part],
                             d_WSS_out_half_vecs[part],
                             d_P_in_half_vecs[part],
                             d_P_out_half_vecs[part],
                             d_TAU_in_half_vecs[part],
                             d_TAU_out_half_vecs[part],
                             d_X_new_vecs[part] },
                           INSERT_VALUES,
                           SCATTER_FORWARD);
    NumericVector<double>* WSS_in_vec = nullptr;
    NumericVector<double>* WSS_in_ghost_vec = d_WSS_in_IB_ghost_vecs[part];

    NumericVector<double>* WSS_out_vec = nullptr;
    NumericVector<double>* WSS_out_ghost_vec = d_WSS_out_IB_ghost_vecs[part];

    NumericVector<double>* P_in_vec = nullptr;
    NumericVector<double>* P_in_ghost_vec = d_P_in_IB_ghost_vecs[part];

    NumericVector<double>* P_out_vec = nullptr;
    NumericVector<double>* P_out_ghost_vec = d_P_out_IB_ghost_vecs[part];

    NumericVector<double>* TAU_in_vec = d_TAU_in_half_vecs[part];
    NumericVector<double>* TAU_out_vec = d_TAU_out_half_vecs[part];

    NumericVector<double>* X_vec = nullptr;

    if (MathUtilities<double>::equalEps(data_time, d_current_time))
    {
        X_vec = d_X_current_vecs[part];
    }
    else if (MathUtilities<double>::equalEps(data_time, d_half_time))
    {
        X_vec = d_X_half_vecs[part];
    }
    else if (MathUtilities<double>::equalEps(data_time, d_new_time))
    {
        X_vec = d_X_new_vecs[part];
    }
    NumericVector<double>* X_ghost_vec = d_X_IB_ghost_vecs[part];
    copy_and_synch(*X_vec, *X_ghost_vec);

    WSS_in_vec = d_WSS_in_half_vecs[part];
    copy_and_synch(*WSS_in_vec, *WSS_in_ghost_vec);

    WSS_out_vec = d_WSS_out_half_vecs[part];
    copy_and_synch(*WSS_out_vec, *WSS_out_ghost_vec);

    P_in_vec = d_P_in_half_vecs[part];
    copy_and_synch(*P_in_vec, *P_in_ghost_vec);

    P_out_vec = d_P_out_half_vecs[part];
    copy_and_synch(*P_out_vec, *P_out_ghost_vec);

    std::unique_ptr<NumericVector<double>> TAU_in_rhs_vec = TAU_in_vec->zero_clone();
    std::array<DenseVector<double>, NDIM> TAU_in_rhs_e;

    std::unique_ptr<NumericVector<double>> TAU_out_rhs_vec = TAU_out_vec->zero_clone();
    std::array<DenseVector<double>, NDIM> TAU_out_rhs_e;

    // Extract the FE systems and DOF maps, and setup the FE objects.
    EquationSystems* equation_systems = d_fe_data_managers[part]->getEquationSystems();
    const MeshBase& mesh = equation_systems->get_mesh();
    const unsigned int dim = mesh.mesh_dimension();
    std::unique_ptr<QBase> qrule;

    System& X_system = equation_systems->get_system(COORDS_SYSTEM_NAME);
    const DofMap& X_dof_map = X_system.get_dof_map();
    FEDataManager::SystemDofMapCache& X_dof_map_cache = *d_fe_data_managers[part]->getDofMapCache(COORDS_SYSTEM_NAME);
    FEType X_fe_type = X_dof_map.variable_type(0);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        TBOX_ASSERT(X_dof_map.variable_type(d) == X_fe_type);
    }

    System& P_in_system = equation_systems->get_system(PRESSURE_IN_SYSTEM_NAME);
    const DofMap& P_in_dof_map = P_in_system.get_dof_map();
    FEDataManager::SystemDofMapCache& P_in_dof_map_cache =
        *d_fe_data_managers[part]->getDofMapCache(PRESSURE_IN_SYSTEM_NAME);
    FEType P_in_fe_type = P_in_dof_map.variable_type(0);

    System& P_out_system = equation_systems->get_system(PRESSURE_OUT_SYSTEM_NAME);
    const DofMap& P_out_dof_map = P_out_system.get_dof_map();
    FEDataManager::SystemDofMapCache& P_out_dof_map_cache =
        *d_fe_data_managers[part]->getDofMapCache(PRESSURE_OUT_SYSTEM_NAME);
    FEType P_out_fe_type = P_out_dof_map.variable_type(0);

    System& WSS_in_system = equation_systems->get_system(WSS_IN_SYSTEM_NAME);
    const DofMap& WSS_in_dof_map = WSS_in_system.get_dof_map();
    FEDataManager::SystemDofMapCache& WSS_in_dof_map_cache =
        *d_fe_data_managers[part]->getDofMapCache(WSS_IN_SYSTEM_NAME);
    FEType WSS_in_fe_type = WSS_in_dof_map.variable_type(0);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        TBOX_ASSERT(WSS_in_dof_map.variable_type(d) == WSS_in_fe_type);
    }

    System& WSS_out_system = equation_systems->get_system(WSS_OUT_SYSTEM_NAME);
    const DofMap& WSS_out_dof_map = WSS_out_system.get_dof_map();
    FEDataManager::SystemDofMapCache& WSS_out_dof_map_cache =
        *d_fe_data_managers[part]->getDofMapCache(WSS_OUT_SYSTEM_NAME);
    FEType WSS_out_fe_type = WSS_out_dof_map.variable_type(0);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        TBOX_ASSERT(WSS_out_dof_map.variable_type(d) == WSS_out_fe_type);
    }

    System& TAU_in_system = equation_systems->get_system(TAU_IN_SYSTEM_NAME);
    const DofMap& TAU_in_dof_map = TAU_in_system.get_dof_map();
    FEDataManager::SystemDofMapCache& TAU_in_dof_map_cache =
        *d_fe_data_managers[part]->getDofMapCache(TAU_IN_SYSTEM_NAME);
    FEType TAU_in_fe_type = TAU_in_dof_map.variable_type(0);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        TBOX_ASSERT(TAU_in_dof_map.variable_type(d) == TAU_in_fe_type);
    }

    System& TAU_out_system = equation_systems->get_system(TAU_OUT_SYSTEM_NAME);
    const DofMap& TAU_out_dof_map = TAU_out_system.get_dof_map();
    FEDataManager::SystemDofMapCache& TAU_out_dof_map_cache =
        *d_fe_data_managers[part]->getDofMapCache(TAU_OUT_SYSTEM_NAME);
    FEType TAU_out_fe_type = TAU_out_dof_map.variable_type(0);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        TBOX_ASSERT(TAU_out_dof_map.variable_type(d) == TAU_out_fe_type);
    }
    TBOX_ASSERT(P_out_fe_type == P_in_fe_type);

    std::unique_ptr<FEBase> fe_X = FEBase::build(dim, X_fe_type);
    const std::vector<double>& JxW = fe_X->get_JxW();
    const std::vector<std::vector<double>>& phi_X = fe_X->get_phi();
    std::array<const std::vector<std::vector<double>>*, NDIM - 1> dphi_dxi_X;
    dphi_dxi_X[0] = &fe_X->get_dphidxi();
    if (NDIM > 2) dphi_dxi_X[1] = &fe_X->get_dphideta();

    std::unique_ptr<FEBase> fe_P = FEBase::build(dim, P_out_fe_type);
    const std::vector<std::vector<double>>& phi_P = fe_P->get_phi();

    std::unique_ptr<FEBase> fe_tau = FEBase::build(dim, TAU_out_fe_type);
    const std::vector<std::vector<double>>& phi_tau = fe_tau->get_phi();

    std::unique_ptr<FEBase> fe_wss = FEBase::build(dim, WSS_out_fe_type);
    const std::vector<std::vector<double>>& phi_wss = fe_wss->get_phi();

    X_ghost_vec->close();
    PetscVector<double>* X_petsc_vec = static_cast<PetscVector<double>*>(X_ghost_vec);
    Vec X_global_vec = X_petsc_vec->vec();
    Vec X_local_vec;
    VecGhostGetLocalForm(X_global_vec, &X_local_vec);
    double* X_local_soln;
    VecGetArray(X_local_vec, &X_local_soln);
    std::unique_ptr<NumericVector<double>> X0_vec = X_petsc_vec->clone();
    copy_and_synch(X_system.get_vector("INITIAL_COORDINATES"), *X0_vec);
    X0_vec->close();

    const std::vector<std::vector<Elem*>>& active_patch_element_map =
        d_fe_data_managers[part]->getActivePatchElementMap();

    boost::multi_array<double, 2> x_node, X_node, WSS_in_node, WSS_out_node, n_qp_node, TAU_in_node, TAU_out_node;
    boost::multi_array<double, 1> P_in_node, P_out_node;
    std::vector<double> x_in_qp, x_out_qp, x_qp;
    std::vector<double> P_in_qp, P_out_qp, Normal_qp, WSS_in_qp, WSS_out_qp, TAU_in_qp, TAU_out_qp;
    std::array<VectorValue<double>, 2> dX_dxi, dx_dxi;
    VectorValue<double> n, N, x, X;

    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(d_fe_data_managers[part]->getFinestPatchLevelNumber());
    const Pointer<CartesianGridGeometry<NDIM>> grid_geom = level->getGridGeometry();
    int local_patch_num = 0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++, ++local_patch_num)
    {
        // The relevant collection of elements.
        const std::vector<Elem*>& patch_elems = active_patch_element_map[local_patch_num];
        const size_t num_active_patch_elems = patch_elems.size();
        if (!num_active_patch_elems) continue;
        const Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const Pointer<CartesianPatchGeometry<NDIM>> patch_geom = patch->getPatchGeometry();
        const double* const patch_dx = patch_geom->getDx();
        const double patch_dx_min = *std::min_element(patch_dx, patch_dx + NDIM);

        const Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();

        unsigned int n_qp_patch = 0;
        for (unsigned int e_idx = 0; e_idx < num_active_patch_elems; ++e_idx)
        {
            Elem* const elem = patch_elems[e_idx];
            const auto& X_dof_indices = X_dof_map_cache.dof_indices(elem);
            get_values_for_interpolation(x_node, *X_petsc_vec, X_local_soln, X_dof_indices);
            FEDataManager::updateInterpQuadratureRule(qrule, d_default_interp_spec, elem, x_node, patch_dx_min);
            n_qp_patch += qrule->n_points();
        }

        if (!n_qp_patch) continue;
        P_in_qp.resize(n_qp_patch);
        P_out_qp.resize(n_qp_patch);
        x_qp.resize(NDIM * n_qp_patch);
        WSS_in_qp.resize(NDIM * n_qp_patch);
        WSS_out_qp.resize(NDIM * n_qp_patch);

        TAU_in_qp.resize(NDIM * n_qp_patch);
        TAU_out_qp.resize(NDIM * n_qp_patch);
        Normal_qp.resize(NDIM * n_qp_patch);
        std::fill(Normal_qp.begin(), Normal_qp.end(), 0.0);
        std::fill(x_qp.begin(), x_qp.end(), 0.0);
        std::fill(WSS_in_qp.begin(), WSS_in_qp.end(), 0.0);
        std::fill(WSS_out_qp.begin(), WSS_out_qp.end(), 0.0);
        std::fill(P_in_qp.begin(), P_in_qp.end(), 0.0);
        std::fill(P_out_qp.begin(), P_out_qp.end(), 0.0);
        std::fill(TAU_in_qp.begin(), TAU_in_qp.end(), 0.0);
        std::fill(TAU_out_qp.begin(), TAU_out_qp.end(), 0.0);

        // Loop over the elements and compute the positions of the quadrature points.
        qrule.reset();
        unsigned int qp_offset = 0;
        std::vector<libMesh::dof_id_type> dof_id_scratch_P_in;
        std::vector<libMesh::dof_id_type> dof_id_scratch_P_out;
        for (unsigned int e_idx = 0; e_idx < num_active_patch_elems; ++e_idx)
        {
            Elem* const elem = patch_elems[e_idx];
            const auto& X_dof_indices = X_dof_map_cache.dof_indices(elem);
            const auto& WSS_in_dof_indices = WSS_in_dof_map_cache.dof_indices(elem);
            const auto& WSS_out_dof_indices = WSS_out_dof_map_cache.dof_indices(elem);
            const auto& P_in_dof_indices = P_in_dof_map_cache.dof_indices(elem);
            const auto& P_out_dof_indices = P_out_dof_map_cache.dof_indices(elem);
            get_values_for_interpolation(x_node, *X_petsc_vec, X_local_soln, X_dof_indices);
            get_values_for_interpolation(WSS_in_node, *WSS_in_ghost_vec, WSS_in_dof_indices);
            get_values_for_interpolation(WSS_out_node, *WSS_out_ghost_vec, WSS_out_dof_indices);

            copy_dof_ids_to_vector(0, P_in_dof_indices, dof_id_scratch_P_in);
            get_values_for_interpolation(P_in_node, *P_in_ghost_vec, dof_id_scratch_P_in);
            copy_dof_ids_to_vector(0, P_out_dof_indices, dof_id_scratch_P_out);
            get_values_for_interpolation(P_out_node, *P_out_ghost_vec, dof_id_scratch_P_out);
            get_values_for_interpolation(X_node, *X0_vec, X_dof_indices);

            const bool qrule_changed =
                FEDataManager::updateInterpQuadratureRule(qrule, d_default_interp_spec, elem, x_node, patch_dx_min);
            if (qrule_changed)
            {
                fe_X->attach_quadrature_rule(qrule.get());
                fe_P->attach_quadrature_rule(qrule.get());
                fe_tau->attach_quadrature_rule(qrule.get());
                fe_wss->attach_quadrature_rule(qrule.get());
            }
            fe_X->reinit(elem);
            fe_P->reinit(elem);
            fe_tau->reinit(elem);
            fe_wss->reinit(elem);

            const unsigned int n_node = elem->n_nodes();
            const unsigned int n_node_wss = WSS_out_dof_indices[0].size();
            const unsigned int n_node_p = P_in_dof_indices[0].size();
            const unsigned int n_qp = qrule->n_points();

            // Zero out the values of X, du, and dv prior to accumulation.
            double* x_begin = &x_qp[NDIM * qp_offset];
            std::fill(x_begin, x_begin + NDIM * n_qp, 0.0);

            double* Normal_begin = &Normal_qp[NDIM * qp_offset];
            std::fill(Normal_begin, Normal_begin + NDIM * n_qp, 0.0);

            double* WSS_in_begin = &WSS_in_qp[NDIM * qp_offset];
            std::fill(WSS_in_begin, WSS_in_begin + NDIM * n_qp, 0.0);

            double* WSS_out_begin = &WSS_out_qp[NDIM * qp_offset];
            std::fill(WSS_out_begin, WSS_out_begin + NDIM * n_qp, 0.0);

            double* TAU_in_begin = &TAU_in_qp[NDIM * qp_offset];
            std::fill(TAU_in_begin, TAU_in_begin + NDIM * n_qp, 0.0);

            double* TAU_out_begin = &TAU_out_qp[NDIM * qp_offset];
            std::fill(TAU_out_begin, TAU_out_begin + NDIM * n_qp, 0.0);

            double* P_in_begin = &P_in_qp[qp_offset];
            std::fill(P_in_begin, P_in_begin + n_qp, 0.0);

            double* P_out_begin = &P_out_qp[qp_offset];
            std::fill(P_out_begin, P_out_begin + n_qp, 0.0);

            for (unsigned int qp = 0; qp < n_qp; ++qp)
            {
                interpolate(X, qp, X_node, phi_X);
                interpolate(x, qp, x_node, phi_X);
                for (unsigned int k = 0; k < NDIM - 1; ++k)
                {
                    interpolate(dX_dxi[k], qp, X_node, *dphi_dxi_X[k]);
                    interpolate(dx_dxi[k], qp, x_node, *dphi_dxi_X[k]);
                }
                if (NDIM == 2)
                {
                    dX_dxi[1] = dx_dxi[1] = VectorValue<double>(0.0, 0.0, 1.0);
                }

                // Construct unit vectors in the reference and current
                // configurations.
                N = dX_dxi[0].cross(dX_dxi[1]);
                const double dA = N.norm();
                N = N.unit();
                n = dx_dxi[0].cross(dx_dxi[1]);
                const double da = n.norm();
                n = n.unit();

                for (unsigned int i = 0; i < NDIM; ++i)
                {
                    for (unsigned int k = 0; k < n_node; ++k)
                    {
                        const double& p_X = phi_X[k][qp];
                        x_qp[NDIM * (qp_offset + qp) + i] += x_node[k][i] * p_X;
                    }
                    for (unsigned int k = 0; k < n_node_wss; ++k)
                    {
                        const double& p_P = phi_wss[k][qp];
                        WSS_in_qp[NDIM * (qp_offset + qp) + i] += (da / dA) * WSS_in_node[k][i] * p_P;
                        WSS_out_qp[NDIM * (qp_offset + qp) + i] += (da / dA) * WSS_out_node[k][i] * p_P;
                    }
                    Normal_qp[NDIM * (qp_offset + qp) + i] = n(i);
                }

                for (unsigned int k = 0; k < n_node_p; ++k)
                {
                    const double& p_P = phi_P[k][qp];
                    P_in_qp[qp_offset + qp] += (da / dA) * P_in_node[k] * p_P;
                    P_out_qp[qp_offset + qp] += (da / dA) * P_out_node[k] * p_P;
                }
            }
            qp_offset += n_qp;
        }

        const Box<NDIM>& interp_box = patch->getBox();
        std::vector<int> local_indices;
        local_indices.clear();
        const int upper_bound = n_qp_patch;
        if (upper_bound == 0) return;

        local_indices.reserve(upper_bound);
        for (unsigned int k = 0; k < n_qp_patch; ++k)
        {
            const double* const XX = &x_qp[NDIM * k];
            const hier::Index<NDIM> i = IndexUtilities::getCellIndex(XX, patch_geom, interp_box);
            if (interp_box.contains(i)) local_indices.push_back(k);
        }

        const unsigned int nindices = static_cast<int>(local_indices.size());

        if (!local_indices.empty())
        {
            for (unsigned int axis = 0; axis < NDIM; ++axis)
            {
                for (unsigned int k = 0; k < nindices; ++k)
                {
                    // calculate both the interior and exterior fluid tracitons (tau)
                    TAU_in_qp[NDIM * local_indices[k] + axis] =
                        WSS_in_qp[NDIM * local_indices[k] + axis] -
                        P_in_qp[local_indices[k]] * Normal_qp[NDIM * local_indices[k] + axis];

                    TAU_out_qp[NDIM * local_indices[k] + axis] =
                        WSS_out_qp[NDIM * local_indices[k] + axis] -
                        P_out_qp[local_indices[k]] * Normal_qp[NDIM * local_indices[k] + axis];
                }
            }
        }

        // Loop over the elements and accumulate the right-hand-side values.
        qrule.reset();
        qp_offset = 0;
        std::vector<libMesh::dof_id_type> dof_id_in_scratch;
        std::vector<libMesh::dof_id_type> dof_id_out_scratch;
        for (unsigned int e_idx = 0; e_idx < num_active_patch_elems; ++e_idx)
        {
            Elem* const elem = patch_elems[e_idx];
            const auto& X_dof_indices = X_dof_map_cache.dof_indices(elem);
            const auto& TAU_in_dof_indices = TAU_in_dof_map_cache.dof_indices(elem);
            const auto& TAU_out_dof_indices = TAU_out_dof_map_cache.dof_indices(elem);

            for (unsigned int i = 0; i < NDIM; ++i)
            {
                TAU_in_rhs_e[i].resize(static_cast<int>(TAU_in_dof_indices[i].size()));
                TAU_out_rhs_e[i].resize(static_cast<int>(TAU_out_dof_indices[i].size()));
            }

            get_values_for_interpolation(x_node, *X_petsc_vec, X_local_soln, X_dof_indices);
            const bool qrule_changed =
                FEDataManager::updateInterpQuadratureRule(qrule, d_default_interp_spec, elem, x_node, patch_dx_min);
            if (qrule_changed)
            {
                fe_X->attach_quadrature_rule(qrule.get());
                fe_P->attach_quadrature_rule(qrule.get());
                fe_tau->attach_quadrature_rule(qrule.get());
                fe_wss->attach_quadrature_rule(qrule.get());
            }
            fe_X->reinit(elem);
            fe_P->reinit(elem);
            fe_tau->reinit(elem);
            fe_wss->reinit(elem);
            const unsigned int n_qp = qrule->n_points();
            const size_t n_basis2 = TAU_out_dof_indices[0].size();
            for (unsigned int qp = 0; qp < n_qp; ++qp)
            {
                const int idx = NDIM * (qp_offset + qp);
                for (unsigned int k = 0; k < n_basis2; ++k)
                {
                    const double p_JxW = phi_tau[k][qp] * JxW[qp];
                    for (unsigned int i = 0; i < NDIM; ++i)
                    {
                        TAU_in_rhs_e[i](k) += TAU_in_qp[idx + i] * p_JxW;
                        TAU_out_rhs_e[i](k) += TAU_out_qp[idx + i] * p_JxW;
                    }
                }
            }
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                copy_dof_ids_to_vector(d, TAU_in_dof_indices, dof_id_in_scratch);
                TAU_in_dof_map.constrain_element_vector(TAU_in_rhs_e[d], dof_id_in_scratch);
                TAU_in_rhs_vec->add_vector(TAU_in_rhs_e[d], dof_id_in_scratch);

                copy_dof_ids_to_vector(d, TAU_out_dof_indices, dof_id_out_scratch);
                TAU_out_dof_map.constrain_element_vector(TAU_out_rhs_e[d], dof_id_out_scratch);
                TAU_out_rhs_vec->add_vector(TAU_out_rhs_e[d], dof_id_out_scratch);
            }
            qp_offset += n_qp;
        }
    }

    TAU_in_rhs_vec->close();
    TAU_out_rhs_vec->close();

    d_fe_data_managers[part]->computeL2Projection(
        *TAU_in_vec, *TAU_in_rhs_vec, TAU_IN_SYSTEM_NAME, d_default_interp_spec.use_consistent_mass_matrix);
    TAU_in_vec->close();

    d_fe_data_managers[part]->computeL2Projection(
        *TAU_out_vec, *TAU_out_rhs_vec, TAU_OUT_SYSTEM_NAME, d_default_interp_spec.use_consistent_mass_matrix);
    TAU_out_vec->close();

    d_X_half_vecs[part]->close();
    d_X_current_vecs[part]->close();
    d_X_new_vecs[part]->close();
    d_TAU_in_half_vecs[part]->close();
    d_WSS_in_half_vecs[part]->close();
    d_P_in_half_vecs[part]->close();
    d_TAU_out_half_vecs[part]->close();
    d_WSS_out_half_vecs[part]->close();
    d_P_out_half_vecs[part]->close();

    VecRestoreArray(X_local_vec, &X_local_soln);
    VecGhostRestoreLocalForm(X_global_vec, &X_local_vec);

    d_WSS_in_IB_ghost_vecs[part]->close();
    d_WSS_out_IB_ghost_vecs[part]->close();

    d_P_in_IB_ghost_vecs[part]->close();
    d_P_out_IB_ghost_vecs[part]->close();
    d_X_IB_ghost_vecs[part]->close();

    return;
} // computeFluidTraction

void
IIMethod::extrapolatePressureForTraction(const int p_data_idx, const double data_time, unsigned int part)
{
    batch_vec_ghost_update(
        { d_P_out_half_vecs[part], d_P_jump_half_vecs[part], d_P_in_half_vecs[part], d_X_new_vecs[part] },
        INSERT_VALUES,
        SCATTER_FORWARD);

    Pointer<PatchHierarchy<NDIM>> patch_hierarchy = d_fe_data_managers[part]->getPatchHierarchy();

    NumericVector<double>* P_in_vec = d_P_in_half_vecs[part];
    NumericVector<double>* P_out_vec = d_P_out_half_vecs[part];
    NumericVector<double>* P_jump_ghost_vec = d_P_jump_IB_ghost_vecs[part];
    NumericVector<double>* X_vec = nullptr;
    NumericVector<double>* X_ghost_vec = d_X_IB_ghost_vecs[part];

    std::unique_ptr<NumericVector<double>> P_in_rhs_vec = (*P_in_vec).zero_clone();
    P_in_rhs_vec->zero();
    DenseVector<double> P_in_rhs_e;

    std::unique_ptr<NumericVector<double>> P_out_rhs_vec = (*P_out_vec).zero_clone();
    P_out_rhs_vec->zero();
    DenseVector<double> P_out_rhs_e;

    if (MathUtilities<double>::equalEps(data_time, d_current_time))
    {
        X_vec = d_X_current_vecs[part];
    }
    else if (MathUtilities<double>::equalEps(data_time, d_half_time))
    {
        X_vec = d_X_half_vecs[part];
    }
    else if (MathUtilities<double>::equalEps(data_time, d_new_time))
    {
        X_vec = d_X_new_vecs[part];
    }
    copy_and_synch(*X_vec, *X_ghost_vec);

    // Extract the FE systems and DOF maps, and setup the FE object.
    EquationSystems* equation_systems = d_fe_data_managers[part]->getEquationSystems();
    const MeshBase& mesh = equation_systems->get_mesh();
    const unsigned int dim = mesh.mesh_dimension();
    std::unique_ptr<QBase> qrule;

    System& X_system = equation_systems->get_system(COORDS_SYSTEM_NAME);
    DofMap& X_dof_map = X_system.get_dof_map();
    std::vector<std::vector<unsigned int>> X_dof_indices(NDIM);
    FEType X_fe_type = X_dof_map.variable_type(0);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        TBOX_ASSERT(X_dof_map.variable_type(d) == X_fe_type);
    }

    FEDataManager::SystemDofMapCache& P_jump_dof_map_cache =
        *d_fe_data_managers[part]->getDofMapCache(PRESSURE_JUMP_SYSTEM_NAME);
    std::vector<unsigned int> P_jump_dof_indices;
    std::unique_ptr<FEBase> fe_X = FEBase::build(dim, X_fe_type);
    const std::vector<double>& JxW = fe_X->get_JxW();
    const std::vector<std::vector<double>>& phi_X = fe_X->get_phi();
    std::array<const std::vector<std::vector<double>>*, NDIM - 1> dphi_dxi_X;
    dphi_dxi_X[0] = &fe_X->get_dphidxi();
    if (NDIM > 2) dphi_dxi_X[1] = &fe_X->get_dphideta();

    System& P_in_system = equation_systems->get_system(PRESSURE_IN_SYSTEM_NAME);
    const DofMap& P_in_dof_map = P_in_system.get_dof_map();
    FEDataManager::SystemDofMapCache& P_in_dof_map_cache =
        *d_fe_data_managers[part]->getDofMapCache(PRESSURE_IN_SYSTEM_NAME);
    std::vector<unsigned int> P_in_dof_indices;

    System& P_out_system = equation_systems->get_system(PRESSURE_OUT_SYSTEM_NAME);
    const DofMap& P_out_dof_map = P_out_system.get_dof_map();
    FEDataManager::SystemDofMapCache& P_out_dof_map_cache =
        *d_fe_data_managers[part]->getDofMapCache(PRESSURE_OUT_SYSTEM_NAME);
    FEType P_out_fe_type = P_out_dof_map.variable_type(0);
    std::vector<unsigned int> P_out_dof_indices;

    std::unique_ptr<FEBase> fe_P = FEBase::build(dim, P_out_fe_type);
    const std::vector<std::vector<double>>& phi_P = fe_P->get_phi();

    const std::vector<std::vector<Elem*>>& active_patch_element_map =
        d_fe_data_managers[part]->getActivePatchElementMap();

    boost::multi_array<double, 2> x_node;
    std::vector<double> x_qp, x_in_qp, x_out_qp;
    boost::multi_array<double, 1> P_jump_node;
    std::vector<double> P_i_qp, P_o_qp, P_in_qp, P_out_qp, P_jump_qp, N_qp;
    std::array<VectorValue<double>, 2> dx_dxi;

    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(d_fe_data_managers[part]->getFinestPatchLevelNumber());
    const Pointer<CartesianGridGeometry<NDIM>> grid_geom = level->getGridGeometry();
    VectorValue<double> tau1, tau2, n;
    X_ghost_vec->close();
    int local_patch_num = 0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++, ++local_patch_num)
    {
        // The relevant collection of elements.
        const std::vector<Elem*>& patch_elems = active_patch_element_map[local_patch_num];
        const size_t num_active_patch_elems = patch_elems.size();
        if (!num_active_patch_elems) continue;
        const Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const Pointer<CartesianPatchGeometry<NDIM>> patch_geom = patch->getPatchGeometry();
        const double* const patch_dx = patch_geom->getDx();
        const double patch_dx_min = *std::min_element(patch_dx, patch_dx + NDIM);

        const Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
        const double* const dx = pgeom->getDx();

        double diag_dis = 0.0;
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            diag_dis += dx[d] * dx[d];
        }

        if (d_p_calc_width == 0)
        {
            TBOX_ERROR(d_object_name << ": The width for the interfacial pressure calc hasn't been set up!"
                                     << std::endl);
        }
        const double dh = d_p_calc_width * sqrt(diag_dis);

        const int p_ghost_num = static_cast<int>(ceil(2.0 * dh / patch_dx_min));

        // Setup vectors to store the values of U and X at the quadrature
        // points.
        //
        // All this loop is doing is computing the total number of quadraturee
        // points associated with all of the elements we are currently
        // processing.  That number is n_qp_patch.
        unsigned int n_qp_patch = 0;
        for (unsigned int e_idx = 0; e_idx < num_active_patch_elems; ++e_idx)
        {
            Elem* const elem = patch_elems[e_idx];
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                X_dof_map.dof_indices(elem, X_dof_indices[d], d);
            }
            get_values_for_interpolation(x_node, *X_ghost_vec, X_dof_indices);

            FEDataManager::updateInterpQuadratureRule(qrule, d_default_interp_spec, elem, x_node, patch_dx_min);

            n_qp_patch += qrule->n_points();
        }

        if (!n_qp_patch) continue;
        P_jump_qp.resize(n_qp_patch);
        P_i_qp.resize(n_qp_patch);
        P_o_qp.resize(n_qp_patch);
        P_in_qp.resize(n_qp_patch);
        P_out_qp.resize(n_qp_patch);
        x_in_qp.resize(NDIM * n_qp_patch);
        x_out_qp.resize(NDIM * n_qp_patch);
        x_qp.resize(NDIM * n_qp_patch);
        N_qp.resize(NDIM * n_qp_patch);
        std::fill(P_i_qp.begin(), P_i_qp.end(), 0.0);
        std::fill(P_o_qp.begin(), P_o_qp.end(), 0.0);
        std::fill(P_in_qp.begin(), P_in_qp.end(), 0.0);
        std::fill(P_out_qp.begin(), P_out_qp.end(), 0.0);
        std::fill(P_jump_qp.begin(), P_jump_qp.end(), 0.0);
        std::fill(N_qp.begin(), N_qp.end(), 0.0);

        // Loop over the elements and compute the positions of the quadrature points.
        qrule.reset();
        unsigned int qp_offset = 0;
        for (unsigned int e_idx = 0; e_idx < num_active_patch_elems; ++e_idx)
        {
            Elem* const elem = patch_elems[e_idx];
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                X_dof_map.dof_indices(elem, X_dof_indices[d], d);
            }
            get_values_for_interpolation(x_node, *X_ghost_vec, X_dof_indices);

            P_jump_dof_map_cache.dof_indices(elem, P_jump_dof_indices);
            get_values_for_interpolation(P_jump_node, *P_jump_ghost_vec, P_jump_dof_indices);

            const bool qrule_changed =
                FEDataManager::updateInterpQuadratureRule(qrule, d_default_interp_spec, elem, x_node, patch_dx_min);

            if (qrule_changed)
            {
                fe_X->attach_quadrature_rule(qrule.get());
                fe_P->attach_quadrature_rule(qrule.get());
            }
            fe_X->reinit(elem);
            fe_P->reinit(elem);

            const unsigned int n_node = elem->n_nodes();
            const unsigned int n_node_jump = P_jump_dof_indices.size();
            const unsigned int n_qp = qrule->n_points();

            // Zero out the values of X, du, and dv prior to accumulation.
            double* x_begin = &x_qp[NDIM * qp_offset];
            std::fill(x_begin, x_begin + NDIM * n_qp, 0.0);

            double* x_in_begin = &x_in_qp[NDIM * qp_offset];
            std::fill(x_in_begin, x_in_begin + NDIM * n_qp, 0.0);

            double* x_out_begin = &x_out_qp[NDIM * qp_offset];
            std::fill(x_out_begin, x_out_begin + NDIM * n_qp, 0.0);

            double* N_begin = &N_qp[NDIM * qp_offset];
            std::fill(N_begin, N_begin + NDIM * n_qp, 0.0);

            // Interpolate X, du, and dv at all of the quadrature points
            // via accumulation, i.e., X(qp) = sum_k X_k * phi_k(qp) for
            // each qp.

            for (unsigned int qp = 0; qp < n_qp; ++qp)
            {
                for (unsigned int k = 0; k < NDIM - 1; ++k)
                {
                    interpolate(dx_dxi[k], qp, x_node, *dphi_dxi_X[k]);
                }
                if (NDIM == 2)
                {
                    dx_dxi[1] = VectorValue<double>(0.0, 0.0, 1.0);
                }
                n = (dx_dxi[0].cross(dx_dxi[1])).unit();

                for (unsigned int i = 0; i < NDIM; ++i)
                {
                    for (unsigned int k = 0; k < n_node; ++k)
                    {
                        const double& p_X = phi_X[k][qp];
                        x_qp[NDIM * (qp_offset + qp) + i] += x_node[k][i] * p_X;
                    }
                    N_qp[NDIM * (qp_offset + qp) + i] = n(i);
                    // Note that here we calculate the pressure on one side as the jump plus the pressure on the other
                    // side.
                    x_in_qp[NDIM * (qp_offset + qp) + i] = x_qp[NDIM * (qp_offset + qp) + i] - n(i) * dh;
                    x_out_qp[NDIM * (qp_offset + qp) + i] = x_qp[NDIM * (qp_offset + qp) + i] + n(i) * dh;
                }
                for (unsigned int k = 0; k < n_node_jump; ++k)
                {
                    const double& p_P = phi_P[k][qp];

                    P_jump_qp[qp_offset + qp] += P_jump_node[k] * p_P;
                }
            }
            qp_offset += n_qp;
        }
        // Interpolate values from the Cartesian grid patch to the quadrature
        // points.
        // Note: Values are interpolated only to those quadrature points that
        // are within the patch interior

        const Box<NDIM>& interp_box = patch->getBox();

        Pointer<CellData<NDIM, double>> p_data = patch->getPatchData(p_data_idx);

        const Box<NDIM> ghost_box = Box<NDIM>::grow(patch->getBox(), IntVector<NDIM>(p_ghost_num));

        LEInteractor::interpolate(P_i_qp, 1, x_in_qp, NDIM, p_data, patch, ghost_box, d_default_interp_spec.kernel_fcn);

        LEInteractor::interpolate(
            P_o_qp, 1, x_out_qp, NDIM, p_data, patch, ghost_box, d_default_interp_spec.kernel_fcn);

        std::vector<int> local_indices;
        local_indices.clear();
        const int upper_bound = n_qp_patch;
        if (upper_bound == 0) return;

        local_indices.reserve(upper_bound);
        for (unsigned int k = 0; k < n_qp_patch; ++k)
        {
            const double* const xx = &x_qp[NDIM * k];
            const hier::Index<NDIM> i = IndexUtilities::getCellIndex(xx, patch_geom, interp_box);
            if (interp_box.contains(i)) local_indices.push_back(k);
        }

        const unsigned int nindices = static_cast<int>(local_indices.size());

        if (!local_indices.empty())
        {
            for (unsigned int k = 0; k < nindices; ++k)
            {
                P_out_qp[local_indices[k]] =
                    (1.0 - d_exterior_calc_coef) * (P_jump_qp[local_indices[k]] + P_i_qp[local_indices[k]]) +
                    d_exterior_calc_coef * P_o_qp[local_indices[k]];
                P_in_qp[local_indices[k]] = P_i_qp[local_indices[k]];
            }
        }

        // Loop over the elements and accumulate the right-hand-side values.
        qrule.reset();
        qp_offset = 0;
        for (unsigned int e_idx = 0; e_idx < num_active_patch_elems; ++e_idx)
        {
            Elem* const elem = patch_elems[e_idx];

            P_in_dof_map_cache.dof_indices(elem, P_in_dof_indices);
            P_in_rhs_e.resize(static_cast<int>(P_in_dof_indices.size()));

            P_out_dof_map_cache.dof_indices(elem, P_out_dof_indices);
            P_out_rhs_e.resize(static_cast<int>(P_out_dof_indices.size()));

            for (unsigned int d = 0; d < NDIM; ++d)
            {
                X_dof_map.dof_indices(elem, X_dof_indices[d], d);
            }
            get_values_for_interpolation(x_node, *X_ghost_vec, X_dof_indices);
            const bool qrule_changed =
                FEDataManager::updateInterpQuadratureRule(qrule, d_default_interp_spec, elem, x_node, patch_dx_min);
            if (qrule_changed)
            {
                fe_X->attach_quadrature_rule(qrule.get());
                fe_P->attach_quadrature_rule(qrule.get());
            }

            fe_X->reinit(elem);
            fe_P->reinit(elem);

            const unsigned int n_qp = qrule->n_points();
            const size_t n_basis2 = P_out_dof_indices.size();
            for (unsigned int qp = 0; qp < n_qp; ++qp)
            {
                const int idx = qp_offset + qp;
                for (unsigned int k = 0; k < n_basis2; ++k)
                {
                    const double p_JxW = phi_P[k][qp] * JxW[qp];
                    P_in_rhs_e(k) += P_in_qp[idx] * p_JxW;
                    P_out_rhs_e(k) += P_out_qp[idx] * p_JxW;
                }
            }

            P_in_dof_map.constrain_element_vector(P_in_rhs_e, P_in_dof_indices);
            P_in_rhs_vec->add_vector(P_in_rhs_e, P_in_dof_indices);

            P_out_dof_map.constrain_element_vector(P_out_rhs_e, P_out_dof_indices);
            P_out_rhs_vec->add_vector(P_out_rhs_e, P_out_dof_indices);

            qp_offset += n_qp;
        }
    }
    P_in_rhs_vec->close();
    P_out_rhs_vec->close();

    d_fe_data_managers[part]->computeL2Projection(
        *P_in_vec, *P_in_rhs_vec, PRESSURE_IN_SYSTEM_NAME, d_default_interp_spec.use_consistent_mass_matrix);
    P_in_vec->close();

    d_fe_data_managers[part]->computeL2Projection(
        *P_out_vec, *P_out_rhs_vec, PRESSURE_OUT_SYSTEM_NAME, d_default_interp_spec.use_consistent_mass_matrix);
    P_out_vec->close();

    d_X_half_vecs[part]->close();
    d_X_current_vecs[part]->close();
    d_X_new_vecs[part]->close();

    d_P_in_half_vecs[part]->close();
    d_P_out_half_vecs[part]->close();
    d_X_IB_ghost_vecs[part]->close();
    d_P_jump_IB_ghost_vecs[part]->close();

    return;

} // extrapolatePressureForTraction

void
IIMethod::calculateInterfacialFluidForces(const int p_data_idx, double data_time)
{
    if (d_compute_fluid_traction &&
        (!d_use_pressure_jump_conditions || !d_use_velocity_jump_conditions || !d_use_u_interp_correction))
    {
        TBOX_ERROR(d_object_name << ": To compute the traction all jump corrections need to be turned on!"
                                 << std::endl);
    }

    if (!d_p_ghost_fill_schedule)
    {
        const int finest_ln = d_hierarchy->getFinestLevelNumber();
        RefineAlgorithm<NDIM> ghost_fill_alg_p;
        ghost_fill_alg_p.registerRefine(d_p_scratch_idx, p_data_idx, d_p_scratch_idx, nullptr);
        d_p_ghost_fill_schedule = ghost_fill_alg_p.createSchedule(d_hierarchy->getPatchLevel(finest_ln));
        d_p_ghost_fill_source_idx = p_data_idx;
    }
    else if (d_p_ghost_fill_source_idx != p_data_idx)
    {
        TBOX_ERROR(d_object_name << "::calculateInterfacialFluidForces():\n"
                                 << "  p_data_idx changed from " << d_p_ghost_fill_source_idx << " to " << p_data_idx
                                 << " without a regrid\n"
                                 << "  Pass the same patch data index on every call between regrids\n");
    }

    d_p_ghost_fill_schedule->fillData(data_time);
    for (unsigned part = 0; part < d_num_parts; ++part)
    {
        extrapolatePressureForTraction(d_p_scratch_idx, data_time, part);
        computeFluidTraction(data_time, part);
    }

} // calculateInterfacialFluidForces
void
IIMethod::setUseMultistepTimeStepping(const unsigned int n_previous_steps)
{
    TBOX_ASSERT(n_previous_steps == 1);
    d_multistep_n_previous_steps = n_previous_steps;
    return;
} // setUseMultistepTimeStepping

void
IIMethod::forwardEulerStep(const double current_time, const double new_time)
{
    const double dt = new_time - current_time;
    int ierr;
    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        if (d_use_direct_forcing)
        {
            ierr = VecCopy(d_X_current_vecs[part]->vec(), d_X_new_vecs[part]->vec());
            IBTK_CHKERRQ(ierr);
        }
        else if (d_use_tangential_velocity[part])
        {
            ierr =
                VecWAXPY(d_X_new_vecs[part]->vec(), dt, d_U_t_current_vecs[part]->vec(), d_X_current_vecs[part]->vec());
            IBTK_CHKERRQ(ierr);
        }
        else
        {
            ierr =
                VecWAXPY(d_X_new_vecs[part]->vec(), dt, d_U_current_vecs[part]->vec(), d_X_current_vecs[part]->vec());
            IBTK_CHKERRQ(ierr);
        }
        ierr = VecAXPBYPCZ(
            d_X_half_vecs[part]->vec(), 0.5, 0.5, 0.0, d_X_current_vecs[part]->vec(), d_X_new_vecs[part]->vec());
        IBTK_CHKERRQ(ierr);
        d_X_new_vecs[part]->close();
        d_X_half_vecs[part]->close();
    }
    return;
} // forwardEulerStep

void
IIMethod::midpointStep(const double current_time, const double new_time)
{
    const double dt = new_time - current_time;
    int ierr;
    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        if (d_use_direct_forcing)
        {
            ierr = VecCopy(d_X_current_vecs[part]->vec(), d_X_new_vecs[part]->vec());
            IBTK_CHKERRQ(ierr);
        }
        else if (d_use_tangential_velocity[part])
        {
            ierr = VecWAXPY(d_X_new_vecs[part]->vec(), dt, d_U_t_half_vecs[part]->vec(), d_X_current_vecs[part]->vec());
            IBTK_CHKERRQ(ierr);
        }
        else
        {
            ierr = VecWAXPY(d_X_new_vecs[part]->vec(), dt, d_U_half_vecs[part]->vec(), d_X_current_vecs[part]->vec());
            IBTK_CHKERRQ(ierr);
        }
        ierr = VecAXPBYPCZ(
            d_X_half_vecs[part]->vec(), 0.5, 0.5, 0.0, d_X_current_vecs[part]->vec(), d_X_new_vecs[part]->vec());
        IBTK_CHKERRQ(ierr);
        d_X_new_vecs[part]->close();
        d_X_half_vecs[part]->close();
    }
    return;
} // midpointStep

void
IIMethod::trapezoidalStep(const double current_time, const double new_time)
{
    const double dt = new_time - current_time;
    int ierr;
    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        if (d_use_direct_forcing)
        {
            ierr = VecCopy(d_X_current_vecs[part]->vec(), d_X_new_vecs[part]->vec());
            IBTK_CHKERRQ(ierr);
        }
        else if (d_use_tangential_velocity[part])
        {
            ierr = VecWAXPY(
                d_X_new_vecs[part]->vec(), 0.5 * dt, d_U_t_current_vecs[part]->vec(), d_X_current_vecs[part]->vec());
            IBTK_CHKERRQ(ierr);
            ierr = VecAXPY(d_X_new_vecs[part]->vec(), 0.5 * dt, d_U_t_new_vecs[part]->vec());
            IBTK_CHKERRQ(ierr);
        }
        else
        {
            ierr = VecWAXPY(
                d_X_new_vecs[part]->vec(), 0.5 * dt, d_U_current_vecs[part]->vec(), d_X_current_vecs[part]->vec());
            IBTK_CHKERRQ(ierr);
            ierr = VecAXPY(d_X_new_vecs[part]->vec(), 0.5 * dt, d_U_new_vecs[part]->vec());
            IBTK_CHKERRQ(ierr);
        }
        ierr = VecAXPBYPCZ(
            d_X_half_vecs[part]->vec(), 0.5, 0.5, 0.0, d_X_current_vecs[part]->vec(), d_X_new_vecs[part]->vec());
        IBTK_CHKERRQ(ierr);
        d_X_new_vecs[part]->close();
        d_X_half_vecs[part]->close();
    }
    return;
} // trapezoidalStep
void
IIMethod::AB2Step(const double current_time, const double new_time)
{
    if (getINSHierarchyIntegrator()->getIntegratorStep() == 0)
    {
        forwardEulerStep(current_time, new_time);
        return;
    }

    const double dt = new_time - current_time;
    const double omega = dt / d_dt_old[0];
    const double b1 = 1.0 + 0.5 * omega;
    const double b2 = -0.5 * omega;

    for (unsigned int part = 0; part < d_meshes.size(); ++part)
    {
        int ierr;
        ierr =
            VecWAXPY(d_X_new_vecs[part]->vec(), b1 * dt, d_U_current_vecs[part]->vec(), d_X_current_vecs[part]->vec());

        IBTK_CHKERRQ(ierr);
        ierr = VecAXPY(d_X_new_vecs[part]->vec(), b2 * dt, d_U_old_vecs[part]->vec());
        IBTK_CHKERRQ(ierr);
        ierr = VecAXPBYPCZ(
            d_X_half_vecs[part]->vec(), 0.5, 0.5, 0.0, d_X_current_vecs[part]->vec(), d_X_new_vecs[part]->vec());
        IBTK_CHKERRQ(ierr);
        d_X_new_vecs[part]->close();
        d_X_half_vecs[part]->close();
    }
    return;
} // AB2Step

void
IIMethod::computeLagrangianForce(const double data_time)
{
    IBAMR_TIMER_START(t_compute_lagrangian_force);
    TBOX_ASSERT(MathUtilities<double>::equalEps(data_time, d_current_time) ||
                MathUtilities<double>::equalEps(data_time, d_half_time) ||
                MathUtilities<double>::equalEps(data_time, d_new_time));
    if (MathUtilities<double>::equalEps(data_time, d_current_time))
    {
        batch_vec_ghost_update(d_X_current_vecs, INSERT_VALUES, SCATTER_FORWARD);
    }
    else if (MathUtilities<double>::equalEps(data_time, d_half_time))
    {
        batch_vec_ghost_update(d_X_half_vecs, INSERT_VALUES, SCATTER_FORWARD);
    }
    else if (MathUtilities<double>::equalEps(data_time, d_new_time))
    {
        batch_vec_ghost_update(d_X_new_vecs, INSERT_VALUES, SCATTER_FORWARD);
    }
    for (unsigned part = 0; part < d_num_parts; ++part)
    {
        EquationSystems* equation_systems = d_fe_data_managers[part]->getEquationSystems();
        MeshBase& mesh = equation_systems->get_mesh();
        const unsigned int dim = mesh.mesh_dimension();

        // Setup global and elemental right-hand-side vectors.
        NumericVector<double>* F_vec = d_F_half_vecs[part];
        std::unique_ptr<NumericVector<double>> F_rhs_vec = F_vec->zero_clone();
        std::array<DenseVector<double>, NDIM> F_rhs_e;
        VectorValue<double>& F_integral = d_lag_surface_force_integral[part];
        F_integral.zero();

        // Setup global and elemental right-hand-side vectors.
        NumericVector<double>* X_vec = nullptr;
        if (MathUtilities<double>::equalEps(data_time, d_current_time))
        {
            X_vec = d_X_current_vecs[part];
        }
        else if (MathUtilities<double>::equalEps(data_time, d_half_time))
        {
            X_vec = d_X_half_vecs[part];
        }
        else if (MathUtilities<double>::equalEps(data_time, d_new_time))
        {
            X_vec = d_X_new_vecs[part];
        }

        double surface_area = 0.0;

        NumericVector<double>* P_jump_vec = d_use_pressure_jump_conditions ? d_P_jump_half_vecs[part] : nullptr;
        std::unique_ptr<NumericVector<double>> P_jump_rhs_vec;
        DenseVector<double> P_jump_rhs_e;
        if (d_use_pressure_jump_conditions)
        {
            P_jump_rhs_vec = P_jump_vec->zero_clone();
        }
        double P_jump_rhs_integral = 0.0;

        std::array<NumericVector<double>*, NDIM> DU_jump_vec;
        std::array<std::unique_ptr<NumericVector<double>>, NDIM> DU_jump_rhs_vec;
        std::array<std::array<DenseVector<double>, NDIM>, NDIM> DU_jump_rhs_e;
        if (d_use_velocity_jump_conditions)
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                DU_jump_vec[d] = d_DU_jump_half_vecs[part][d];
                DU_jump_rhs_vec[d] = DU_jump_vec[d]->zero_clone();
            }
        }

        // Extract the FE systems and DOF maps, and setup the FE objects.
        System& F_system = equation_systems->get_system(FORCE_SYSTEM_NAME);
        const DofMap& F_dof_map = F_system.get_dof_map();
        FEDataManager::SystemDofMapCache& F_dof_map_cache =
            *d_fe_data_managers[part]->getDofMapCache(FORCE_SYSTEM_NAME);
        FEType F_fe_type = F_dof_map.variable_type(0);
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            TBOX_ASSERT(F_dof_map.variable_type(d) == F_fe_type);
        }

        System& X_system = equation_systems->get_system(COORDS_SYSTEM_NAME);
        const DofMap& X_dof_map = X_system.get_dof_map();
        FEDataManager::SystemDofMapCache& X_dof_map_cache =
            *d_fe_data_managers[part]->getDofMapCache(COORDS_SYSTEM_NAME);
        FEType X_fe_type = X_dof_map.variable_type(0);
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            TBOX_ASSERT(X_dof_map.variable_type(d) == X_fe_type);
        }
        TBOX_ASSERT(X_fe_type == F_fe_type);
        NumericVector<double>& X0_vec = X_system.get_vector("INITIAL_COORDINATES");
        System* P_jump_system;
        const DofMap* P_jump_dof_map = nullptr;
        FEDataManager::SystemDofMapCache* P_jump_dof_map_cache = nullptr;
        FEType P_jump_fe_type;
        if (d_use_pressure_jump_conditions)
        {
            P_jump_system = &equation_systems->get_system(PRESSURE_JUMP_SYSTEM_NAME);
            P_jump_dof_map = &P_jump_system->get_dof_map();
            P_jump_dof_map_cache = d_fe_data_managers[part]->getDofMapCache(PRESSURE_JUMP_SYSTEM_NAME);
            P_jump_fe_type = P_jump_dof_map->variable_type(0);
        }

        std::array<System*, NDIM> DU_jump_system;
        std::array<DofMap*, NDIM> DU_jump_dof_map;
        std::array<FEDataManager::SystemDofMapCache*, NDIM> DU_jump_dof_map_cache;
        FEType DU_jump_fe_type;
        if (d_use_velocity_jump_conditions)
        {
            for (unsigned int i = 0; i < NDIM; ++i)
            {
                DU_jump_system[i] = &equation_systems->get_system(VELOCITY_JUMP_SYSTEM_NAME[i]);
                DU_jump_dof_map[i] = &DU_jump_system[i]->get_dof_map();
                DU_jump_dof_map_cache[i] = d_fe_data_managers[part]->getDofMapCache(VELOCITY_JUMP_SYSTEM_NAME[i]);
            }
            DU_jump_fe_type = DU_jump_dof_map[0]->variable_type(0);
            for (unsigned int i = 0; i < NDIM; ++i)
            {
                for (unsigned int j = 0; j < NDIM; ++j)
                {
                    TBOX_ASSERT(DU_jump_dof_map[i]->variable_type(j) == DU_jump_fe_type);
                }
            }
        }

        std::unique_ptr<QBase> qrule = QBase::build(d_default_quad_type[part], dim, d_default_quad_order[part]);

        std::unique_ptr<FEBase> fe_X = FEBase::build(dim, X_fe_type);
        fe_X->attach_quadrature_rule(qrule.get());
        const std::vector<double>& JxW = fe_X->get_JxW();
        const std::vector<std::vector<double>>& phi_X = fe_X->get_phi();
        std::array<const std::vector<std::vector<double>>*, NDIM - 1> dphi_dxi_X;
        dphi_dxi_X[0] = &fe_X->get_dphidxi();
        if (NDIM > 2) dphi_dxi_X[1] = &fe_X->get_dphideta();

        FEType fe_jump_type = INVALID_FE;
        if (d_use_pressure_jump_conditions)
        {
            fe_jump_type = P_jump_fe_type;
        }
        else
        {
            fe_jump_type = DU_jump_fe_type;
        }

        std::unique_ptr<FEBase> fe_jump = FEBase::build(dim, fe_jump_type);
        fe_jump->attach_quadrature_rule(qrule.get());
        const std::vector<std::vector<double>>& phi_jump = fe_jump->get_phi();

        FEDataInterpolation fe_interpolator(dim, d_fe_data_managers[part]->getFEData());
        fe_interpolator.attachQuadratureRule(qrule.get());

        std::vector<size_t> surface_force_fcn_system_idxs;
        fe_interpolator.setupInterpolatedSystemDataIndexes(
            surface_force_fcn_system_idxs, d_lag_surface_force_fcn_data[part].system_data, equation_systems);
        std::vector<size_t> surface_pressure_fcn_system_idxs;
        fe_interpolator.setupInterpolatedSystemDataIndexes(
            surface_pressure_fcn_system_idxs, d_lag_surface_pressure_fcn_data[part].system_data, equation_systems);
        fe_interpolator.init();

        std::vector<const std::vector<double>*> surface_force_var_data, surface_pressure_var_data;
        std::vector<const std::vector<VectorValue<double>>*> surface_force_grad_var_data,
            surface_pressure_grad_var_data;

        // Loop over the elements to compute the right-hand side vector.
        boost::multi_array<double, 2> X_node, x_node;
        double DU[NDIM][NDIM];
        TensorValue<double> FF;
        VectorValue<double> F, F_b, F_s, F_qp, N, X, n, x;
        std::array<VectorValue<double>, 2> dX_dxi, dx_dxi;
        std::vector<libMesh::dof_id_type> dof_id_scratch;
        const auto el_begin = mesh.active_local_elements_begin();
        const auto el_end = mesh.active_local_elements_end();
        for (auto el_it = el_begin; el_it != el_end; ++el_it)
        {
            auto elem = *el_it;
            const auto& F_dof_indices = F_dof_map_cache.dof_indices(elem);
            const auto& X_dof_indices = X_dof_map_cache.dof_indices(elem);

            for (unsigned int d = 0; d < NDIM; ++d)
            {
                F_rhs_e[d].resize(static_cast<int>(F_dof_indices[d].size()));
            }
            if (d_use_pressure_jump_conditions)
            {
                const auto& P_jump_dof_indices = P_jump_dof_map_cache->dof_indices(elem);
                P_jump_rhs_e.resize(static_cast<int>(P_jump_dof_indices[0].size()));
            }

            if (d_use_velocity_jump_conditions)
            {
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    const auto& DU_jump_dof_indices = DU_jump_dof_map_cache[d]->dof_indices(elem);
                    for (unsigned int k = 0; k < NDIM; ++k)
                    {
                        DU_jump_rhs_e[d][k].resize(static_cast<int>(DU_jump_dof_indices[k].size()));
                    }
                }
            }

            fe_X->reinit(elem);

            fe_interpolator.reinit(elem);
            fe_interpolator.collectDataForInterpolation(elem);
            fe_interpolator.interpolate(elem);

            if (d_use_pressure_jump_conditions || d_use_velocity_jump_conditions)
            {
                fe_jump->reinit(elem);
            }

            get_values_for_interpolation(x_node, *X_vec, X_dof_indices);
            get_values_for_interpolation(X_node, X0_vec, X_dof_indices);
            const unsigned int n_qpoints = qrule->n_points();
            const size_t n_basis = phi_X.size();
            const size_t n_basis2 = phi_jump.size();
            for (unsigned int qp = 0; qp < n_qpoints; ++qp)
            {
                interpolate(X, qp, X_node, phi_X);
                interpolate(x, qp, x_node, phi_X);
                for (unsigned int k = 0; k < NDIM - 1; ++k)
                {
                    interpolate(dX_dxi[k], qp, X_node, *dphi_dxi_X[k]);
                    interpolate(dx_dxi[k], qp, x_node, *dphi_dxi_X[k]);
                }
                if (NDIM == 2)
                {
                    dX_dxi[1] = VectorValue<double>(0.0, 0.0, 1.0);
                    dx_dxi[1] = VectorValue<double>(0.0, 0.0, 1.0);
                }

                // Construct unit vectors in the reference and current
                // configurations.
                N = dX_dxi[0].cross(dX_dxi[1]);
                const double dA = N.norm();
                N = N.unit();
                n = dx_dxi[0].cross(dx_dxi[1]);
                const double da = n.norm();
                n = n.unit();

                F.zero();

                if (d_lag_surface_pressure_fcn_data[part].fcn)
                {
                    // Compute the value of the pressure at the quadrature point
                    // and add the corresponding force to the right-hand-side
                    // vector.
                    double P = 0;
                    fe_interpolator.setInterpolatedDataPointers(surface_pressure_var_data,
                                                                surface_pressure_grad_var_data,
                                                                surface_pressure_fcn_system_idxs,
                                                                elem,
                                                                qp);
                    d_lag_surface_pressure_fcn_data[part].fcn(P,
                                                              n,
                                                              N,
                                                              FF,
                                                              x,
                                                              X,
                                                              elem,
                                                              /*side*/ 0,
                                                              surface_pressure_var_data,
                                                              surface_pressure_grad_var_data,
                                                              data_time,
                                                              d_lag_surface_pressure_fcn_data[part].ctx);
                    F -= P * n * da / dA;
                }

                if (d_lag_surface_force_fcn_data[part].fcn)
                {
                    // Compute the value of the surface force at the quadrature
                    // point and add the corresponding force to the
                    // right-hand-side vector.
                    fe_interpolator.setInterpolatedDataPointers(
                        surface_force_var_data, surface_force_grad_var_data, surface_force_fcn_system_idxs, elem, qp);
                    d_lag_surface_force_fcn_data[part].fcn(F_s,
                                                           n,
                                                           N,
                                                           FF,
                                                           x,
                                                           X,
                                                           elem,
                                                           /*side*/ 0,
                                                           surface_force_var_data,
                                                           surface_force_grad_var_data,
                                                           data_time,
                                                           d_lag_surface_force_fcn_data[part].ctx);
                    F += F_s;
                }

                const double P_j = F * n * dA / da;
                for (unsigned int i = 0; i < NDIM; ++i)
                    for (unsigned int k = 0; k < NDIM; ++k)
                        DU[i][k] = -(dA / da) * (F(i) - F * n * n(i)) * n(k); // [Ux] , [Uy], [Uz]

                for (unsigned int d = 0; d < NDIM; ++d) F_integral(d) += F(d) * JxW[qp];

                // Remote the part of the force that has been already included in the jump

                if (d_use_pressure_jump_conditions && !d_use_velocity_jump_conditions)
                {
                    F -= (F * n) * n;
                }
                if (!d_use_pressure_jump_conditions && d_use_velocity_jump_conditions)
                {
                    F = (F * n) * n;
                }
                if (d_use_pressure_jump_conditions && d_use_velocity_jump_conditions)
                {
                    F = 0.0;
                }

                // Add the boundary forces to the right-hand-side vector.
                for (unsigned int k = 0; k < n_basis; ++k)
                {
                    F_qp = F * phi_X[k][qp] * JxW[qp];
                    for (unsigned int i = 0; i < NDIM; ++i)
                    {
                        F_rhs_e[i](k) += F_qp(i);
                    }
                }
                for (unsigned int k = 0; k < n_basis2; ++k)
                {
                    if (d_use_pressure_jump_conditions)
                    {
                        P_jump_rhs_e(k) += P_j * phi_jump[k][qp] * JxW[qp];
                    }
                    if (d_use_velocity_jump_conditions)
                    {
                        for (unsigned int i = 0; i < NDIM; ++i)
                        {
                            for (unsigned int j = 0; j < NDIM; ++j)
                            {
                                DU_jump_rhs_e[i][j](k) += DU[i][j] * phi_jump[k][qp] * JxW[qp];
                            }
                        }
                    }
                }
                if (d_use_pressure_jump_conditions)
                {
                    P_jump_rhs_integral += P_j * JxW[qp];
                    surface_area += JxW[qp];
                }
            }

            // Apply constraints (e.g., enforce periodic boundary conditions)
            // and add the elemental contributions to the global vector.
            for (unsigned int i = 0; i < NDIM; ++i)
            {
                copy_dof_ids_to_vector(i, F_dof_indices, dof_id_scratch);
                F_dof_map.constrain_element_vector(F_rhs_e[i], dof_id_scratch);
                F_rhs_vec->add_vector(F_rhs_e[i], dof_id_scratch);
                if (d_use_velocity_jump_conditions)
                {
                    const auto& DU_jump_dof_indices = DU_jump_dof_map_cache[i]->dof_indices(elem);
                    for (unsigned int k = 0; k < NDIM; ++k)
                    {
                        copy_dof_ids_to_vector(k, DU_jump_dof_indices, dof_id_scratch);
                        DU_jump_dof_map[i]->constrain_element_vector(DU_jump_rhs_e[i][k], dof_id_scratch);
                        DU_jump_rhs_vec[i]->add_vector(DU_jump_rhs_e[i][k], dof_id_scratch);
                    }
                }
            }
            if (d_use_pressure_jump_conditions)
            {
                const auto& P_jump_dof_indices = P_jump_dof_map_cache->dof_indices(elem);
                copy_dof_ids_to_vector(0, P_jump_dof_indices, dof_id_scratch);
                P_jump_dof_map->constrain_element_vector(P_jump_rhs_e, dof_id_scratch);
                P_jump_rhs_vec->add_vector(P_jump_rhs_e, dof_id_scratch);
            }
        }

        IBTK_MPI::sumReduction<double>({ { &F_integral(0), NDIM }, { &P_jump_rhs_integral, 1 }, { &surface_area, 1 } });

        // Solve for F.
        F_rhs_vec->close();
        d_fe_data_managers[part]->computeL2Projection(
            *F_vec, *F_rhs_vec, FORCE_SYSTEM_NAME, d_default_interp_spec.use_consistent_mass_matrix);
        F_vec->close();
        if (d_use_pressure_jump_conditions)
        {
            P_jump_rhs_vec->close();
            d_fe_data_managers[part]->computeL2Projection(*P_jump_vec,
                                                          *P_jump_rhs_vec,
                                                          PRESSURE_JUMP_SYSTEM_NAME,
                                                          d_default_interp_spec.use_consistent_mass_matrix);
            if (d_normalize_pressure_jump[part]) P_jump_vec->add(-P_jump_rhs_integral / surface_area);
            P_jump_vec->close();
        }
        if (d_use_velocity_jump_conditions)
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                DU_jump_rhs_vec[d]->close();
                d_fe_data_managers[part]->computeL2Projection(*DU_jump_vec[d],
                                                              *DU_jump_rhs_vec[d],
                                                              VELOCITY_JUMP_SYSTEM_NAME[d],
                                                              d_default_interp_spec.use_consistent_mass_matrix);
                DU_jump_vec[d]->close();
            }
        }
    }
    IBAMR_TIMER_STOP(t_compute_lagrangian_force);
    return;
} // computeLagrangianForce

void
IIMethod::spreadForce(const int f_data_idx,
                      RobinPhysBdryPatchStrategy* f_phys_bdry_op,
                      const std::vector<Pointer<RefineSchedule<NDIM>>>& /*f_prolongation_scheds*/,
                      const double data_time)
{
    IBAMR_TIMER_START(t_spread_force);
    TBOX_ASSERT(MathUtilities<double>::equalEps(data_time, d_current_time) ||
                MathUtilities<double>::equalEps(data_time, d_half_time) ||
                MathUtilities<double>::equalEps(data_time, d_new_time));

    std::vector<std::vector<libMesh::PetscVector<double>*>> vec_collection_update = { d_X_IB_ghost_vecs,
                                                                                      d_F_IB_ghost_vecs,
                                                                                      d_F_half_vecs };
    if (MathUtilities<double>::equalEps(data_time, d_current_time))
    {
        vec_collection_update.push_back(d_X_current_vecs);
    }
    else if (MathUtilities<double>::equalEps(data_time, d_half_time))
    {
        vec_collection_update.push_back(d_X_half_vecs);
    }
    else if (MathUtilities<double>::equalEps(data_time, d_new_time))
    {
        vec_collection_update.push_back(d_X_new_vecs);
    }

    if (d_use_pressure_jump_conditions)
    {
        vec_collection_update.push_back(d_P_jump_IB_ghost_vecs);
        vec_collection_update.push_back(d_P_jump_half_vecs);
    }

    if (d_use_velocity_jump_conditions)
    {
        for (unsigned part = 0; part < d_num_parts; ++part)
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                vec_collection_update.push_back({ d_DU_jump_half_vecs[part][d], d_DU_jump_IB_ghost_vecs[part][d] });
            }
        }
    }

    batch_vec_ghost_update(vec_collection_update, INSERT_VALUES, SCATTER_FORWARD);

    // Spread into a zeroed scratch index. The forces spread into patch ghost
    // regions are then summed into the patches that own those cells before the
    // result is added to f_data_idx. The ghost values of f_data_idx itself are
    // not used since they are not initialized on entry.
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    const auto f_scratch_data_idx = d_eulerian_data_cache->getCachedPatchDataIndex(f_data_idx);
    Pointer<hier::Variable<NDIM>> f_var;
    VariableDatabase<NDIM>::getDatabase()->mapIndexToVariable(f_data_idx, f_var);
    auto f_data_ops = HierarchyDataOpsManager<NDIM>::getManager()->getOperationsDouble(f_var, d_hierarchy, true);
    f_data_ops->resetLevels(0, finest_ln);
    f_data_ops->setToScalar(f_scratch_data_idx, 0.0, /*interior_only*/ false);

    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        PetscVector<double>* X_vec = nullptr;
        if (MathUtilities<double>::equalEps(data_time, d_current_time))
        {
            X_vec = d_X_current_vecs[part];
        }
        else if (MathUtilities<double>::equalEps(data_time, d_half_time))
        {
            X_vec = d_X_half_vecs[part];
        }
        else if (MathUtilities<double>::equalEps(data_time, d_new_time))
        {
            X_vec = d_X_new_vecs[part];
        }
        PetscVector<double>* X_ghost_vec = d_X_IB_ghost_vecs[part];
        PetscVector<double>* F_vec = d_F_half_vecs[part];
        PetscVector<double>* F_ghost_vec = d_F_IB_ghost_vecs[part];
        X_vec->localize(*X_ghost_vec);
        F_vec->localize(*F_ghost_vec);
        d_fe_data_managers[part]->spread(f_scratch_data_idx, *F_ghost_vec, *X_ghost_vec, FORCE_SYSTEM_NAME);
    }

    // Apply the transpose of the physical boundary fill to the forces spread
    // outside the physical domain. This must precede the accumulation, which
    // ignores ghost cells that do not correspond to degrees of freedom.
    if (f_phys_bdry_op)
    {
        f_phys_bdry_op->setPatchDataIndex(f_scratch_data_idx);
        for (int ln = 0; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                const Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<PatchData<NDIM>> f_data = patch->getPatchData(f_scratch_data_idx);
                f_phys_bdry_op->accumulateFromPhysicalBoundaryData(*patch, data_time, f_data->getGhostCellWidth());
            }
        }
        f_phys_bdry_op->setPatchDataIndex(f_data_idx);
    }

    // Sum the forces spread into patch ghost regions into the owning patches.
    if (!d_ghost_data_accumulator)
    {
        // Use the ghost width that the data actually has, since it may be wider
        // than the one required by this class.
        const Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(finest_ln);
        const IntVector<NDIM> gcw =
            level->getPatchDescriptor()->getPatchDataFactory(f_scratch_data_idx)->getGhostCellWidth();
        d_ghost_data_accumulator = std::make_unique<SAMRAIGhostDataAccumulator>(d_hierarchy, f_var, gcw, 0, finest_ln);
    }
    d_ghost_data_accumulator->accumulateGhostData(f_scratch_data_idx);
    f_data_ops->add(f_data_idx, f_data_idx, f_scratch_data_idx);

    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        PetscVector<double>* X_ghost_vec = d_X_IB_ghost_vecs[part];
        PetscVector<double>* P_jump_ghost_vec = nullptr;
        std::array<PetscVector<double>*, NDIM> DU_jump_ghost_vec;
        std::array<PetscVector<double>*, NDIM> DU_jump_vec;
        if (d_use_pressure_jump_conditions)
        {
            PetscVector<double>* P_jump_vec = d_P_jump_half_vecs[part];
            P_jump_ghost_vec = d_P_jump_IB_ghost_vecs[part];
            P_jump_vec->localize(*P_jump_ghost_vec);
        }
        if (d_use_velocity_jump_conditions)
        {
            for (auto d = 0; d < NDIM; ++d)
            {
                DU_jump_ghost_vec[d] = d_DU_jump_IB_ghost_vecs[part][d];
                DU_jump_vec[d] = d_DU_jump_half_vecs[part][d];
                DU_jump_vec[d]->localize(*DU_jump_ghost_vec[d]);
            }
        }
        if (d_use_pressure_jump_conditions || d_use_velocity_jump_conditions)
        {
            imposeJumpConditions(f_data_idx, *P_jump_ghost_vec, DU_jump_ghost_vec, *X_ghost_vec, data_time, part);
        }
        if (d_use_velocity_jump_conditions)
        {
            for (unsigned int d = 0; d < NDIM; ++d) d_DU_jump_IB_ghost_vecs[part][d]->close();
        }
        if (d_use_pressure_jump_conditions)
        {
            d_P_jump_IB_ghost_vecs[part]->close();
        }

        d_F_IB_ghost_vecs[part]->close();
        d_X_IB_ghost_vecs[part]->close();
    }
    IBAMR_TIMER_STOP(t_spread_force);
    return;
} // spreadForce

FEDataManager::InterpSpec
IIMethod::getDefaultInterpSpec() const
{
    return d_default_interp_spec;
} // getDefaultInterpSpec

FEDataManager::SpreadSpec
IIMethod::getDefaultSpreadSpec() const
{
    return d_default_spread_spec;
} // getDefaultSpreadSpec

void
IIMethod::setInterpSpec(const FEDataManager::InterpSpec& interp_spec, const unsigned int part)
{
    TBOX_ASSERT(!d_fe_equation_systems_initialized);
    TBOX_ASSERT(part < d_num_parts);
    d_interp_spec[part] = interp_spec;
    return;
} // setInterpSpec

void
IIMethod::setSpreadSpec(const FEDataManager::SpreadSpec& spread_spec, const unsigned int part)
{
    TBOX_ASSERT(!d_fe_equation_systems_initialized);
    TBOX_ASSERT(part < d_num_parts);
    d_spread_spec[part] = spread_spec;
    return;
} // setSpreadSpec

void
IIMethod::initializeFEEquationSystems()
{
    if (d_fe_equation_systems_initialized) return;

    const bool from_restart = RestartManager::getManager()->isFromRestart();

    // Create the FE data managers that manage mappings between the FE mesh
    // parts and the Cartesian grid.
    d_equation_systems.resize(d_num_parts, nullptr);
    d_fe_data_managers.resize(d_num_parts, nullptr);
    IntVector<NDIM> min_ghost_width(0);
    if (!d_eulerian_data_cache) d_eulerian_data_cache = std::make_unique<SAMRAIDataCache>();
    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        // Create FE equation systems objects and corresponding variables.
        d_equation_systems[part] = new EquationSystems(*d_meshes[part]);
        EquationSystems* equation_systems = d_equation_systems[part];
        auto fe_data = std::make_shared<FEData>(
            d_object_name + "::FEdata::" + std::to_string(part), *equation_systems, d_registered_for_restart);

        // Create FE data managers.
        const std::string manager_name = "IIMethod FEDataManager::" + std::to_string(part);
        Pointer<InputDatabase> fe_data_manager_db(new InputDatabase(manager_name + "::input_db"));

        d_fe_data_managers[part] = FEDataManager::getManager(fe_data,
                                                             manager_name,
                                                             fe_data_manager_db,
                                                             d_max_level_number + 1,
                                                             d_interp_spec[part],
                                                             d_spread_spec[part],
                                                             d_default_workload_spec,
                                                             min_ghost_width,
                                                             d_eulerian_data_cache);
        d_ghosts = IntVector<NDIM>::max(d_ghosts, d_fe_data_managers[part]->getGhostCellWidth());
        d_fe_data_managers[part]->setCurrentCoordinatesSystemName(COORDS_SYSTEM_NAME);
        if (from_restart)
        {
            const std::string& file_name = libmesh_restart_file_name(d_object_name,
                                                                     d_libmesh_restart_read_dir,
                                                                     d_libmesh_restart_restore_number,
                                                                     part,
                                                                     d_libmesh_restart_file_extension);
            const XdrMODE xdr_mode = (d_libmesh_restart_file_extension == "xdr" ? DECODE : READ);
            const int read_mode =
                EquationSystems::READ_HEADER | EquationSystems::READ_DATA | EquationSystems::READ_ADDITIONAL_DATA;
            equation_systems->read(file_name, xdr_mode, read_mode, /*partition_agnostic*/ true);
        }
        else
        {
            // vector FE systems:
            std::vector<std::string> vector_system_names{
                COORDS_SYSTEM_NAME,          COORD_MAPPING_SYSTEM_NAME,       VELOCITY_SYSTEM_NAME,
                NORMAL_VELOCITY_SYSTEM_NAME, TANGENTIAL_VELOCITY_SYSTEM_NAME, FORCE_SYSTEM_NAME
            };
            std::vector<std::string> vector_variable_prefixes{ "X", "dX", "U", "U_n", "U_t", "F" };
            std::vector<libMesh::FEFamily> vector_fe_family(vector_system_names.size(), d_fe_family[part]);
            std::vector<libMesh::Order> vector_fe_order(vector_system_names.size(), d_fe_order[part]);

            if (d_multistep_n_previous_steps > 0)
            {
                vector_system_names.push_back(VELOCITY_OLD_SYSTEM_NAME);
                vector_variable_prefixes.push_back("U_old");
                vector_fe_family.push_back(d_fe_family[part]);
                vector_fe_order.push_back(d_fe_order[part]);
            }

            if (d_use_velocity_jump_conditions)
            {
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    vector_system_names.push_back(VELOCITY_JUMP_SYSTEM_NAME[d]);
                    vector_variable_prefixes.push_back("DU_jump_" + std::to_string(d));
                    vector_fe_family.push_back(d_viscous_jump_fe_family[part]);
                    vector_fe_order.push_back(d_viscous_jump_fe_order[part]);
                }
                if (d_use_u_interp_correction)
                {
                    vector_system_names.push_back(WSS_IN_SYSTEM_NAME);
                    vector_variable_prefixes.push_back("WSS_in");
                    vector_fe_family.push_back(d_viscous_jump_fe_family[part]);
                    vector_fe_order.push_back(d_viscous_jump_fe_order[part]);

                    vector_system_names.push_back(WSS_OUT_SYSTEM_NAME);
                    vector_variable_prefixes.push_back("WSS_out");
                    vector_fe_family.push_back(d_viscous_jump_fe_family[part]);
                    vector_fe_order.push_back(d_viscous_jump_fe_order[part]);
                }
                if (d_use_pressure_jump_conditions && d_use_u_interp_correction)
                {
                    vector_system_names.push_back(TAU_IN_SYSTEM_NAME);
                    vector_variable_prefixes.push_back("TAU_IN");
                    vector_fe_family.push_back(d_traction_fe_family[part]);
                    vector_fe_order.push_back(d_traction_fe_order[part]);

                    vector_system_names.push_back(TAU_OUT_SYSTEM_NAME);
                    vector_variable_prefixes.push_back("TAU_OUT");
                    vector_fe_family.push_back(d_traction_fe_family[part]);
                    vector_fe_order.push_back(d_traction_fe_order[part]);
                }
            }

            for (std::size_t i = 0; i < vector_system_names.size(); ++i)
            {
                auto& system = equation_systems->add_system<System>(vector_system_names[i]);
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    system.add_variable(
                        vector_variable_prefixes[i] + "_" + std::to_string(d), vector_fe_order[i], vector_fe_family[i]);
                }
            }

            equation_systems->get_system(COORDS_SYSTEM_NAME)
                .add_vector("INITIAL_COORDINATES", /*projections*/ true, GHOSTED);

            // scalar FE systems:
            if (d_use_pressure_jump_conditions)
            {
                System& P_jump_system = equation_systems->add_system<System>(PRESSURE_JUMP_SYSTEM_NAME);
                System& P_in_system = equation_systems->add_system<System>(PRESSURE_IN_SYSTEM_NAME);
                System& P_out_system = equation_systems->add_system<System>(PRESSURE_OUT_SYSTEM_NAME);
                P_jump_system.add_variable("P_jump_", d_pressure_jump_fe_order[part], d_pressure_jump_fe_family[part]);
                P_in_system.add_variable("P_in_", d_pressure_jump_fe_order[part], d_pressure_jump_fe_family[part]);
                P_out_system.add_variable("P_out_", d_pressure_jump_fe_order[part], d_pressure_jump_fe_family[part]);
            }
        }

        const std::vector<std::string> system_names{ COORDS_SYSTEM_NAME };
        const std::vector<std::string> vector_names{ "INITIAL_COORDINATES" };
        IBTK::setup_system_vectors(equation_systems, system_names, vector_names, from_restart);
    }
    d_fe_equation_systems_initialized = true;
    return;
} // initializeFEEquationSystems

void
IIMethod::initializeFEData()
{
    if (d_fe_data_initialized) return;
    initializeFEEquationSystems();
    const bool from_restart = RestartManager::getManager()->isFromRestart();
    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        // Initialize FE equation systems.
        EquationSystems* equation_systems = d_equation_systems[part];
        if (from_restart)
        {
            equation_systems->reinit();
        }
        else
        {
            equation_systems->init();
            initializeCoordinates(part);
            initializeVelocity(part);
        }
        updateCoordinateMapping(part);

        // Assemble systems.
        auto& X_system = equation_systems->get_system<System>(COORDS_SYSTEM_NAME);
        auto& dX_system = equation_systems->get_system<System>(COORD_MAPPING_SYSTEM_NAME);
        auto& U_system = equation_systems->get_system<System>(VELOCITY_SYSTEM_NAME);
        auto& U_n_system = equation_systems->get_system<System>(NORMAL_VELOCITY_SYSTEM_NAME);
        auto& U_t_system = equation_systems->get_system<System>(TANGENTIAL_VELOCITY_SYSTEM_NAME);
        auto& F_system = equation_systems->get_system<System>(FORCE_SYSTEM_NAME);

        X_system.assemble_before_solve = false;
        X_system.assemble();

        dX_system.assemble_before_solve = false;
        dX_system.assemble();

        U_system.assemble_before_solve = false;
        U_system.assemble();

        if (d_multistep_n_previous_steps > 0)
        {
            auto& U_old_system = equation_systems->get_system<System>(VELOCITY_OLD_SYSTEM_NAME);
            U_old_system.assemble_before_solve = false;
            U_old_system.assemble();
        }

        U_n_system.assemble_before_solve = false;
        U_n_system.assemble();

        U_t_system.assemble_before_solve = false;
        U_t_system.assemble();

        F_system.assemble_before_solve = false;
        F_system.assemble();

        if (d_use_pressure_jump_conditions)
        {
            System& P_jump_system = equation_systems->get_system<System>(PRESSURE_JUMP_SYSTEM_NAME);
            P_jump_system.assemble_before_solve = false;
            P_jump_system.assemble();

            System& P_in_system = equation_systems->get_system<System>(PRESSURE_IN_SYSTEM_NAME);
            P_in_system.assemble_before_solve = false;
            P_in_system.assemble();

            System& P_out_system = equation_systems->get_system<System>(PRESSURE_OUT_SYSTEM_NAME);
            P_out_system.assemble_before_solve = false;
            P_out_system.assemble();
        }

        if (d_use_velocity_jump_conditions)
        {
            std::array<System*, NDIM> DU_jump_system;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                DU_jump_system[d] = &equation_systems->get_system<System>(VELOCITY_JUMP_SYSTEM_NAME[d]);
                DU_jump_system[d]->assemble_before_solve = false;
                DU_jump_system[d]->assemble();
            }
            if (d_use_u_interp_correction)
            {
                System& WSS_in_system = equation_systems->get_system<System>(WSS_IN_SYSTEM_NAME);
                WSS_in_system.assemble_before_solve = false;
                WSS_in_system.assemble();

                System& WSS_out_system = equation_systems->get_system<System>(WSS_OUT_SYSTEM_NAME);
                WSS_out_system.assemble_before_solve = false;
                WSS_out_system.assemble();
            }
        }

        if (d_use_pressure_jump_conditions && d_use_velocity_jump_conditions && d_use_u_interp_correction)
        {
            System& TAU_in_system = equation_systems->get_system<System>(TAU_IN_SYSTEM_NAME);
            TAU_in_system.assemble_before_solve = false;
            TAU_in_system.assemble();

            System& TAU_out_system = equation_systems->get_system<System>(TAU_OUT_SYSTEM_NAME);
            TAU_out_system.assemble_before_solve = false;
            TAU_out_system.assemble();
        }
    }
    d_fe_data_initialized = true;
    return;
} // initializeFEData

void
IIMethod::registerEulerianVariables()
{
    d_p_var = new CellVariable<NDIM, double>(d_object_name + "::p");
    registerVariable(d_p_scratch_idx, d_p_var, d_ghosts);
    return;
} // registerEulerianVariables

void
IIMethod::initializePatchHierarchy(Pointer<PatchHierarchy<NDIM>> hierarchy,
                                   Pointer<GriddingAlgorithm<NDIM>> gridding_alg,
                                   int /*u_data_idx*/,
                                   const std::vector<Pointer<CoarsenSchedule<NDIM>>>& /*u_synch_scheds*/,
                                   const std::vector<Pointer<RefineSchedule<NDIM>>>& /*u_ghost_fill_scheds*/,
                                   int /*integrator_step*/,
                                   double /*init_data_time*/,
                                   bool /*initial_time*/)
{
    // Cache pointers to the patch hierarchy and gridding algorithm.
    d_hierarchy = hierarchy;
    d_gridding_alg = gridding_alg;

    if (d_use_u_interp_correction || d_compute_fluid_traction)
    {
        // The points x_qp -/+ n dh are at most ceil(dh / dx_min) cells from a quadrature point in the patch, and the
        // kernel reads getMinimumGhostWidth() - 1 more cells. dh / dx_min depends on the level if a refinement ratio
        // differs between directions, so take the largest width over all levels.
        const Pointer<CartesianGridGeometry<NDIM>> grid_geom = hierarchy->getGridGeometry();
        const double* const dx_coarsest = grid_geom->getDx();
        std::vector<std::pair<std::string, double>> calc_widths;
        if (d_use_u_interp_correction) calc_widths.emplace_back("wss_calc_width", d_wss_calc_width);
        if (d_compute_fluid_traction) calc_widths.emplace_back("p_calc_width", d_p_calc_width);
        for (const auto& calc_width : calc_widths)
        {
            int required_gcw = 0;
            IntVector<NDIM> ratio(1);
            for (int ln = 0; ln < gridding_alg->getMaxLevels(); ++ln)
            {
                if (ln > 0) ratio *= gridding_alg->getRatioToCoarserLevel(ln);
                double diag_dis = 0.0;
                double dx_min = std::numeric_limits<double>::max();
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    const double dx = dx_coarsest[d] / static_cast<double>(ratio(d));
                    diag_dis += dx * dx;
                    dx_min = std::min(dx_min, dx);
                }
                required_gcw = std::max(required_gcw,
                                        static_cast<int>(std::ceil(calc_width.second * std::sqrt(diag_dis) / dx_min)) +
                                            LEInteractor::getMinimumGhostWidth(d_default_interp_spec.kernel_fcn) - 1);
            }
            if (d_ghosts.min() < required_gcw)
            {
                TBOX_ERROR(d_object_name << "::initializePatchHierarchy():\n"
                                         << "  the ghost cell width " << d_ghosts.min() << " is less than "
                                         << required_gcw << ", the width that " << calc_width.first << " = "
                                         << calc_width.second << " requires\n"
                                         << "  increase min_ghost_cell_width\n");
            }
        }
    }

    // Initialize the FE data manager.
    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        d_fe_data_managers[part]->reinitElementMappings();
    }
    d_eulerian_data_cache->setPatchHierarchy(hierarchy);
    d_eulerian_data_cache->resetLevels(0, hierarchy->getFinestLevelNumber()); // TODO: implement
                                                                              // this->getFinestPatchLevelNumber()

    d_is_initialized = true;
    return;
} // initializePatchHierarchy

void
IIMethod::addWorkloadEstimate(Pointer<PatchHierarchy<NDIM>> hierarchy, const int workload_data_idx)
{
    IBAMR_TIMER_START(t_add_workload_estimate);
    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        d_fe_data_managers[part]->addWorkloadEstimate(hierarchy, workload_data_idx);
    }
    IBAMR_TIMER_STOP(t_add_workload_estimate);
    return;
} // addWorkloadEstimate

void
IIMethod::beginDataRedistribution(Pointer<PatchHierarchy<NDIM>> /*hierarchy*/,
                                  Pointer<GriddingAlgorithm<NDIM>> /*gridding_alg*/)
{
    IBAMR_TIMER_START(t_begin_data_redistribution);
    // clear data that is specific to the current patch hierarchy
    d_ghost_data_accumulator.reset();
    d_p_ghost_fill_schedule.setNull();
    d_p_ghost_fill_source_idx = IBTK::invalid_index;
    IBAMR_TIMER_STOP(t_begin_data_redistribution);
    return;
} // beginDataRedistribution

void
IIMethod::endDataRedistribution(Pointer<PatchHierarchy<NDIM>> /*hierarchy*/,
                                Pointer<GriddingAlgorithm<NDIM>> /*gridding_alg*/)
{
    IBAMR_TIMER_START(t_end_data_redistribution);
    if (d_is_initialized)
    {
        for (unsigned int part = 0; part < d_num_parts; ++part)
        {
            d_fe_data_managers[part]->reinitElementMappings();
        }
    }
    IBAMR_TIMER_STOP(t_end_data_redistribution);
    return;
} // endDataRedistribution

void
IIMethod::initializeLevelData(Pointer<BasePatchHierarchy<NDIM>> hierarchy,
                              int /*level_number*/,
                              double /*init_data_time*/,
                              bool /*can_be_refined*/,
                              bool /*initial_time*/,
                              Pointer<BasePatchLevel<NDIM>> /*old_level*/,
                              bool /*allocate_data*/)
{
    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        d_fe_data_managers[part]->setPatchHierarchy(hierarchy);
    }
    return;
} // initializeLevelData

void
IIMethod::resetHierarchyConfiguration(Pointer<BasePatchHierarchy<NDIM>> hierarchy,
                                      int /*coarsest_level*/,
                                      int /*finest_level*/)
{
    // const int finest_hier_level = hierarchy->getFinestLevelNumber();
    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        d_fe_data_managers[part]->setPatchHierarchy(hierarchy);
    }
    return;
} // resetHierarchyConfiguration

void
IIMethod::applyGradientDetector(Pointer<BasePatchHierarchy<NDIM>> base_hierarchy,
                                int level_number,
                                double error_data_time,
                                int tag_index,
                                bool initial_time,
                                bool uses_richardson_extrapolation_too)
{
    IBAMR_TIMER_START(t_apply_gradient_detector);
    Pointer<PatchHierarchy<NDIM>> hierarchy = base_hierarchy;
    TBOX_ASSERT(hierarchy);
    TBOX_ASSERT((level_number >= 0) && (level_number <= hierarchy->getFinestLevelNumber()));
    TBOX_ASSERT(hierarchy->getPatchLevel(level_number));
    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        d_fe_data_managers[part]->applyGradientDetector(
            hierarchy, level_number, error_data_time, tag_index, initial_time, uses_richardson_extrapolation_too);
    }
    IBAMR_TIMER_STOP(t_apply_gradient_detector);
    return;
} // applyGradientDetector

void
IIMethod::putToDatabase(Pointer<Database> db)
{
    db->putInteger("IIM_VERSION", IIM_VERSION);
    const int dt_old_arr_size = static_cast<int>(d_dt_old.size());
    db->putInteger("dt_old_arr_size", dt_old_arr_size);
    if (!d_dt_old.empty())
    {
        Array<double> dt_old_arr(dt_old_arr_size);
        std::copy(d_dt_old.begin(), d_dt_old.end(), dt_old_arr.getPointer());
        db->putDoubleArray("dt_old_arr", dt_old_arr);
    }
    return;
} // putToDatabase

void
IIMethod::writeFEDataToRestartFile(const std::string& restart_dump_dirname, unsigned int time_step_number)
{
    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        const std::string& file_name = libmesh_restart_file_name(
            d_object_name, restart_dump_dirname, time_step_number, part, d_libmesh_restart_file_extension);
        const XdrMODE xdr_mode = (d_libmesh_restart_file_extension == "xdr" ? ENCODE : WRITE);
        const int write_mode = EquationSystems::WRITE_DATA | EquationSystems::WRITE_ADDITIONAL_DATA;
        d_equation_systems[part]->write(file_name, xdr_mode, write_mode, /*partition_agnostic*/ true);
    }
    return;
} // writeFEDataToRestartFile

/////////////////////////////// PROTECTED ////////////////////////////////////

namespace
{
struct IndexOrder
{
    inline bool operator()(const SAMRAI::hier::Index<NDIM>& lhs, const SAMRAI::hier::Index<NDIM>& rhs) const
    {
        return (lhs(0) < rhs(0)
#if (NDIM > 1)
                || (lhs(0) == rhs(0) && lhs(1) < rhs(1))
#if (NDIM > 2)
                || (lhs(0) == rhs(0) && lhs(1) == rhs(1) && lhs(2) < rhs(2))
#endif
#endif
        );
    }
};
} // namespace

void
IIMethod::imposeJumpConditions(const int f_data_idx,
                               PetscVector<double>& P_jump_ghost_vec,
                               std::array<PetscVector<double>*, NDIM>& DU_jump_ghost_vec,
                               PetscVector<double>& X_ghost_vec,
                               const double /*data_time*/,
                               const unsigned int part)
{
    // Extract the mesh.
    EquationSystems* equation_systems = d_fe_data_managers[part]->getEquationSystems();
    const MeshBase& mesh = equation_systems->get_mesh();
    const unsigned int dim = mesh.mesh_dimension();

    // Extract the FE systems and DOF maps, and setup the FE object
    System& X_system = equation_systems->get_system(COORDS_SYSTEM_NAME);
    const DofMap& X_dof_map = X_system.get_dof_map();
    FEDataManager::SystemDofMapCache& X_dof_map_cache = *d_fe_data_managers[part]->getDofMapCache(COORDS_SYSTEM_NAME);
    FEType X_fe_type = X_dof_map.variable_type(0);
    for (unsigned int d = 0; d < NDIM; ++d) TBOX_ASSERT(X_dof_map.variable_type(d) == X_fe_type);

    System* P_jump_system;
    const DofMap* P_jump_dof_map;
    FEDataManager::SystemDofMapCache* P_jump_dof_map_cache = nullptr;
    FEType P_jump_fe_type;
    if (d_use_pressure_jump_conditions)
    {
        P_jump_system = &equation_systems->get_system(PRESSURE_JUMP_SYSTEM_NAME);
        P_jump_dof_map = &P_jump_system->get_dof_map();
        P_jump_dof_map_cache = d_fe_data_managers[part]->getDofMapCache(PRESSURE_JUMP_SYSTEM_NAME);
        P_jump_fe_type = P_jump_dof_map->variable_type(0);
    }

    std::array<DofMap*, NDIM> DU_jump_dof_map;
    std::array<FEDataManager::SystemDofMapCache*, NDIM> DU_jump_dof_map_cache;
    std::array<System*, NDIM> DU_jump_system;
    FEType DU_jump_fe_type;
    if (d_use_velocity_jump_conditions)
    {
        for (unsigned int i = 0; i < NDIM; ++i)
        {
            DU_jump_system[i] = &equation_systems->get_system(VELOCITY_JUMP_SYSTEM_NAME[i]);
            DU_jump_dof_map_cache[i] = d_fe_data_managers[part]->getDofMapCache(VELOCITY_JUMP_SYSTEM_NAME[i]);
            DU_jump_dof_map[i] = &DU_jump_system[i]->get_dof_map();
            DU_jump_fe_type = DU_jump_dof_map[i]->variable_type(0);
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                TBOX_ASSERT(DU_jump_dof_map[i]->variable_type(d) == DU_jump_fe_type);
            }
        }
    }

    FEType fe_type = X_fe_type;
    std::unique_ptr<FEBase> fe_X = FEBase::build(dim, fe_type);
    std::array<const std::vector<std::vector<double>>*, NDIM - 1> dphi_dxi;
    dphi_dxi[0] = &fe_X->get_dphidxi();
    if (NDIM > 2) dphi_dxi[1] = &fe_X->get_dphideta();

    std::unique_ptr<FEBase> fe_P_jump = FEBase::build(dim, P_jump_fe_type);
    const std::vector<std::vector<double>>& phi_P_jump = fe_P_jump->get_phi();

    FEType fe_DU_jump_type = DU_jump_fe_type;
    std::unique_ptr<FEBase> fe_DU_jump = FEBase::build(dim, fe_DU_jump_type);
    const std::vector<std::vector<double>>& phi_DU_jump = fe_DU_jump->get_phi();

    // Loop over the patches to impose jump conditions on the Eulerian grid.
    const std::vector<std::vector<Elem*>>& active_patch_element_map =
        d_fe_data_managers[part]->getActivePatchElementMap();
    const int level_num = d_fe_data_managers[part]->getFinestPatchLevelNumber();
    boost::multi_array<double, 1> P_jump_node;
    boost::multi_array<double, 2> x_node;
    std::array<boost::multi_array<double, 2>, NDIM> DU_jump_node;
    std::array<VectorValue<double>, 2> dx_dxi;
    VectorValue<double> n, jn;
    std::vector<libMesh::Point> X_node_cache, x_node_cache;
    IBTK::Point x_min, x_max;
    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(level_num);
    const IntVector<NDIM>& ratio = level->getRatio();
    const Pointer<CartesianGridGeometry<NDIM>> grid_geom = level->getGridGeometry();
    int local_patch_num = 0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++, ++local_patch_num)
    {
        // The relevant collection of elements.
        const std::vector<Elem*>& patch_elems = active_patch_element_map[local_patch_num];
        const size_t num_active_patch_elems = patch_elems.size();
        if (num_active_patch_elems == 0) continue;

        const Pointer<Patch<NDIM>> patch = level->getPatch(p());
        Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_data_idx);
        const Box<NDIM>& patch_box = patch->getBox();
        const CellIndex<NDIM>& patch_lower = patch_box.lower();
        std::array<Box<NDIM>, NDIM> side_ghost_boxes;
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            side_ghost_boxes[d] = SideGeometry<NDIM>::toSideBox(f_data->getGhostBox(), d);
        }

        Box<NDIM> side_boxes[NDIM];
        for (int d = 0; d < NDIM; ++d)
        {
            side_boxes[d] = SideGeometry<NDIM>::toSideBox(patch_box, d);
        }

        const Pointer<CartesianPatchGeometry<NDIM>> patch_geom = patch->getPatchGeometry();
        const double* const x_lower = patch_geom->getXLower();
        const double* const dx = patch_geom->getDx();

        std::array<std::map<hier::Index<NDIM>, std::vector<libMesh::Point>, IndexOrder>, NDIM> intersection_points,
            intersection_ref_coords;
        std::array<std::map<hier::Index<NDIM>, std::vector<VectorValue<double>>, IndexOrder>, NDIM>
            intersection_normals;

        std::array<std::map<hier::Index<NDIM>, std::vector<libMesh::Point>, IndexOrder>, NDIM> intersection_u_points,
            intersection_u_ref_coords;
        std::array<std::map<hier::Index<NDIM>, std::vector<VectorValue<double>>, IndexOrder>, NDIM>
            intersection_u_normals;

        std::array<std::array<std::map<hier::Index<NDIM>, std::vector<libMesh::Point>, IndexOrder>, NDIM>, NDIM>
            intersectionSide_u_points, intersectionSide_u_ref_coords;
        std::array<std::array<std::map<hier::Index<NDIM>, std::vector<VectorValue<double>>, IndexOrder>, NDIM>, NDIM>
            intersectionSide_u_normals;

        // Loop over the elements.
        std::vector<libMesh::dof_id_type> dof_id_scratch;
        for (size_t e_idx = 0; e_idx < num_active_patch_elems; ++e_idx)
        {
            Elem* const elem = patch_elems[e_idx];
            const auto& X_dof_indices = X_dof_map_cache.dof_indices(elem);
            get_values_for_interpolation(x_node, X_ghost_vec, X_dof_indices);
            if (d_use_pressure_jump_conditions)
            {
                const auto& P_jump_dof_indices = P_jump_dof_map_cache->dof_indices(elem);
                copy_dof_ids_to_vector(0, P_jump_dof_indices, dof_id_scratch);
                get_values_for_interpolation(P_jump_node, P_jump_ghost_vec, dof_id_scratch);
            }
            if (d_use_velocity_jump_conditions)
            {
                for (unsigned int axis = 0; axis < NDIM; ++axis)
                {
                    const auto& DU_jump_dof_indices = DU_jump_dof_map_cache[axis]->dof_indices(elem);
                    get_values_for_interpolation(DU_jump_node[axis], *DU_jump_ghost_vec[axis], DU_jump_dof_indices);
                }
            }

            // Cache the nodal and physical coordinates of the side element,
            // determine the bounding box of the current configuration of the
            // element, and set the nodal coordinates to correspond to the
            // physical coordinates.
            const unsigned int n_nodes = elem->n_nodes();
            X_node_cache.resize(n_nodes);
            x_node_cache.resize(n_nodes);
            x_min = IBTK::Point::Constant(std::numeric_limits<double>::max());
            x_max = IBTK::Point::Constant(-std::numeric_limits<double>::max());
            for (unsigned int k = 0; k < n_nodes; ++k)
            {
                X_node_cache[k] = elem->point(k);
                libMesh::Point& x = x_node_cache[k];
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    x(d) = x_node[k][d];
                }
                if (d_perturb_fe_mesh_nodes)
                {
                    // Perturb the mesh configuration to keep the FE mesh nodes
                    // away from cell edges, nodes, and centers.
                    //
                    // This implies that we only have to deal with multiple
                    // intersections along element edges, and not at element
                    // nodes.
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        const int i_s =
                            static_cast<int>(std::round(((x(d) - x_lower[d]) / dx[d]) - 0.5)) + patch_lower[d];
                        for (int shift = 0; shift <= 2; ++shift)
                        {
                            const double x_s =
                                x_lower[d] + dx[d] * (static_cast<double>(i_s - patch_lower[d]) + 0.5 * shift);
                            const double tol = d_mesh_perturb_tol * dx[d];
                            if (x(d) <= x_s) x(d) = std::min(x_s - tol, x(d));
                            if (x(d) >= x_s) x(d) = std::max(x_s + tol, x(d));
                        }
                    }
                }
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    x_min[d] = std::min(x_min[d], x(d));
                    x_max[d] = std::max(x_max[d], x(d));
                }
                elem->point(k) = x;
            }
            Box<NDIM> box(IndexUtilities::getCellIndex(&x_min[0], grid_geom, ratio),
                          IndexUtilities::getCellIndex(&x_max[0], grid_geom, ratio));
            box.grow(IntVector<NDIM>(1));
            box = box * patch_box;

            // Loop over coordinate directions and look for intersections with
            // the background fluid grid.
            for (unsigned int axis = 0; axis < NDIM; ++axis)
            {
                Box<NDIM> extended_box = patch_box;
                extended_box.grow(IntVector<NDIM>(1));
                Box<NDIM> extended_side_box = patch_box;
                extended_side_box.grow(IntVector<NDIM>(2));
                if (patch_geom->getTouchesRegularBoundary(axis, 1)) extended_box.upper(axis) += 1;

                Box<NDIM> side_u_boxes[NDIM];
                for (int d = 0; d < NDIM; ++d)
                {
                    side_u_boxes[d] = SideGeometry<NDIM>::toSideBox(extended_side_box, d);
                }

                // Setup a unit vector pointing in the coordinate direction of
                // interest.
                VectorValue<double> q;
                q(axis) = 1.0;

                // Loop over the relevant range of indices.
                Box<NDIM> axis_box = box;
                axis_box.lower(axis) = 0;
                axis_box.upper(axis) = 0;

                unsigned int SideDim[NDIM][NDIM - 1];
                for (unsigned int d = 0; d < NDIM; ++d)
                    for (unsigned int l = 0; l < NDIM - 1; ++l) SideDim[d][l] = (d + l + 1) % NDIM;

                for (BoxIterator<NDIM> b(axis_box); b; b++)
                {
                    const hier::Index<NDIM>& i_c = b();
                    libMesh::Point r;
                    std::array<libMesh::Point, NDIM - 1> rs;

                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        r(d) = (d == axis ? 0.0 :
                                            x_lower[d] + dx[d] * (static_cast<double>(i_c(d) - patch_lower[d]) + 0.5));

                        for (unsigned int l = 0; l < NDIM - 1; ++l)
                        {
                            rs[l](d) =
                                (d == axis ? 0.0 :
                                 d == SideDim[axis][l] ?
                                             x_lower[d] + dx[d] * (static_cast<double>(i_c(d) - patch_lower[d])) :
                                             x_lower[d] + dx[d] * (static_cast<double>(i_c(d) - patch_lower[d]) + 0.5));
                        }
                    }

                    std::vector<std::pair<double, libMesh::Point>> intersections;
                    std::array<std::vector<std::pair<double, libMesh::Point>>, NDIM - 1> intersectionsSide;

                    static const double tolerance = sqrt(std::numeric_limits<double>::epsilon());

#if (NDIM == 2)
                    intersect_line_with_edge(intersections, static_cast<Edge*>(elem), r, q, tolerance);
#endif
#if (NDIM == 3)
                    intersect_line_with_face(intersections, static_cast<Face*>(elem), r, q, tolerance);
#endif
                    for (unsigned int l = 0; l < NDIM - 1; ++l)
                    {
#if (NDIM == 2)
                        intersect_line_with_edge(intersectionsSide[l], static_cast<Edge*>(elem), rs[l], q, tolerance);
#endif
#if (NDIM == 3)
                        intersect_line_with_face(intersectionsSide[l], static_cast<Face*>(elem), rs[l], q, tolerance);
#endif
                    }

                    if (d_use_pressure_jump_conditions)
                    {
                        for (unsigned int k = 0; k < intersections.size(); ++k)
                        {
                            const libMesh::Point x = r + intersections[k].first * q;
                            const libMesh::Point& xi = intersections[k].second;
                            SideIndex<NDIM> i_s(i_c, axis, 0);
                            i_s(axis) =
                                static_cast<int>(std::round((x(axis) - x_lower[axis]) / dx[axis])) + patch_lower[axis];
                            if (extended_box.contains(i_s))
                            {
                                std::vector<libMesh::Point> ref_coords(1, xi);
                                fe_X->reinit(elem, &ref_coords);
                                fe_P_jump->reinit(elem, &ref_coords);
                                for (unsigned int l = 0; l < NDIM - 1; ++l)
                                {
                                    interpolate(dx_dxi[l], 0, x_node, *dphi_dxi[l]);
                                }
                                if (NDIM == 2)
                                {
                                    dx_dxi[1] = VectorValue<double>(0.0, 0.0, 1.0);
                                }
                                n = (dx_dxi[0].cross(dx_dxi[1])).unit();

                                // Make sure we haven't already found this
                                // intersection.
                                //
                                // (Because we are doing this in floating point
                                // arithmetic, we can't even count on the
                                // intersection being assigned to the same index!)
                                bool found_same_intersection_point = false;
                                for (int shift = -1; shift <= 1; ++shift)
                                {
                                    SideIndex<NDIM> i_s_prime = i_s;
                                    i_s_prime(axis) += shift;
                                    const std::vector<libMesh::Point>& candidate_coords =
                                        intersection_points[axis][i_s_prime];
                                    const std::vector<libMesh::Point>& candidate_ref_coords =
                                        intersection_ref_coords[axis][i_s_prime];
                                    const std::vector<VectorValue<double>>& candidate_normals =
                                        intersection_normals[axis][i_s_prime];

                                    found_same_intersection_point =
                                        checkDoubleCountingIntersection(axis,
                                                                        dx,
                                                                        n,
                                                                        x,
                                                                        xi,
                                                                        i_s,
                                                                        i_s_prime,
                                                                        candidate_coords,
                                                                        candidate_ref_coords,
                                                                        candidate_normals);
                                    if (found_same_intersection_point) break;
                                }

                                if (!found_same_intersection_point)
                                {
                                    // Evaluate the jump conditions and apply them
                                    // to the Eulerian grid.
                                    if (side_ghost_boxes[axis].contains(i_s))
                                    {
                                        const double C_p = interpolate(0, P_jump_node, phi_P_jump);
                                        const double sgn = n(axis) > 0.0 ? 1.0 : n(axis) < 0.0 ? -1.0 : 0.0;
                                        (*f_data)(i_s) += sgn * (C_p / dx[axis]);
                                    }

                                    // Keep track of the positions where we have
                                    // imposed jump conditions.
                                    intersection_points[axis][i_s].push_back(x);
                                    intersection_ref_coords[axis][i_s].push_back(xi);
                                    intersection_normals[axis][i_s].push_back(n);
                                }
                            }
                        }
                    }

                    if (d_use_velocity_jump_conditions)
                    {
                        for (unsigned int k = 0; k < intersections.size(); ++k)
                        {
                            libMesh::Point xu = r + intersections[k].first * q;
                            const libMesh::Point& xui = intersections[k].second;
                            SideIndex<NDIM> i_s_um(i_c, axis, 0);
                            hier::Index<NDIM> i_c_neighbor = i_c;
                            i_c_neighbor(axis) += 1;

                            SideIndex<NDIM> i_s_up(i_c_neighbor, axis, 0);
                            i_s_up(axis) = static_cast<int>(std::round((xu(axis) - x_lower[axis]) / dx[axis] + 0.5)) +
                                           patch_lower[axis];
                            i_s_um(axis) = static_cast<int>(std::round((xu(axis) - x_lower[axis]) / dx[axis] - 0.5)) +
                                           patch_lower[axis];

                            if (extended_box.contains(i_s_up) && extended_box.contains(i_s_um))
                            {
                                std::vector<libMesh::Point> ref_coords(1, xui);
                                fe_X->reinit(elem, &ref_coords);
                                fe_DU_jump->reinit(elem, &ref_coords);
                                for (unsigned int l = 0; l < NDIM - 1; ++l)
                                {
                                    interpolate(dx_dxi[l], 0, x_node, *dphi_dxi[l]);
                                }
                                if (NDIM == 2)
                                {
                                    dx_dxi[1] = VectorValue<double>(0.0, 0.0, 1.0);
                                }
                                n = (dx_dxi[0].cross(dx_dxi[1])).unit();

                                bool found_same_intersection_point = false;

                                for (int shift = -1; shift <= 1; ++shift)
                                {
                                    SideIndex<NDIM> i_s_prime = i_s_um;
                                    i_s_prime(axis) += shift;
                                    const std::vector<libMesh::Point>& candidate_coords =
                                        intersection_u_points[axis][i_s_prime];
                                    const std::vector<libMesh::Point>& candidate_ref_coords =
                                        intersection_u_ref_coords[axis][i_s_prime];
                                    const std::vector<VectorValue<double>>& candidate_normals =
                                        intersection_u_normals[axis][i_s_prime];

                                    found_same_intersection_point =
                                        checkDoubleCountingIntersection(axis,
                                                                        dx,
                                                                        n,
                                                                        xu,
                                                                        xui,
                                                                        i_s_um,
                                                                        i_s_prime,
                                                                        candidate_coords,
                                                                        candidate_ref_coords,
                                                                        candidate_normals);
                                    if (found_same_intersection_point) break;
                                }

                                if (!found_same_intersection_point)
                                {
                                    // imposed jump conditions.

                                    TBOX_ASSERT(i_s_um.getAxis() == i_s_up.getAxis());
                                    TBOX_ASSERT(i_s_up(axis) - i_s_um(axis) == 1);
                                    const double x_cell_bdry_um =
                                        x_lower[axis] +
                                        static_cast<double>(i_s_um(axis) - patch_lower[axis]) * dx[axis];

                                    const double x_cell_bdry_up =
                                        x_lower[axis] +
                                        static_cast<double>(i_s_up(axis) - patch_lower[axis]) * dx[axis];
                                    const double sdh_um = ((xu(axis) - x_cell_bdry_um)); // Signed Distance h

                                    const double sdh_up = ((xu(axis) - x_cell_bdry_up)); // Signed Distance h
                                    TBOX_ASSERT((sdh_um) < dx[axis] && sdh_um > 0);
                                    TBOX_ASSERT(fabs(sdh_up) < dx[axis] && sdh_up < 0);
                                    if (side_ghost_boxes[axis].contains(i_s_up) &&
                                        side_ghost_boxes[axis].contains(i_s_um))
                                    {
                                        double C_u_um = 0;
                                        double C_u_up = 0;

                                        interpolate(&jn(0), 0, DU_jump_node[axis], phi_DU_jump);
                                        C_u_up = sdh_up * jn(axis);
                                        C_u_um = sdh_um * jn(axis);

                                        const double sgn = n(axis) > 0.0 ? 1.0 : n(axis) < 0.0 ? -1.0 : 0.0;
                                        // Note that the corrections are applied to opposite sides
                                        (*f_data)(i_s_up) -= sgn * (C_u_um / (dx[axis] * dx[axis]));
                                        (*f_data)(i_s_um) += sgn * (C_u_up / (dx[axis] * dx[axis]));
                                    }

                                    // Keep track of the positions where we have
                                    // imposed jump conditions.
                                    intersection_u_points[axis][i_s_um].push_back(xu);
                                    intersection_u_ref_coords[axis][i_s_um].push_back(xui);
                                    intersection_u_normals[axis][i_s_um].push_back(n);
                                }
                            }
                        }

                        for (unsigned int j = 0; j < NDIM - 1; ++j)
                        {
                            for (unsigned int k = 0; k < intersectionsSide[j].size(); ++k)
                            {
                                libMesh::Point xu = rs[j] + intersectionsSide[j][k].first * q;
                                const libMesh::Point& xui = intersectionsSide[j][k].second;
                                SideIndex<NDIM> i_s_up;
                                SideIndex<NDIM> i_s_um;

                                if (xu(axis) - x_lower[axis] > 0.0)
                                {
                                    if (fmod(xu(axis) - x_lower[axis], dx[axis]) >= 0.5 * dx[axis])
                                    {
                                        SideIndex<NDIM> i_side_um(i_c, SideDim[axis][j], 0);
                                        hier::Index<NDIM> i_c_neighbor = i_c;
                                        i_c_neighbor(axis) += 1;

                                        SideIndex<NDIM> i_side_up(i_c_neighbor, SideDim[axis][j], 0);

                                        i_side_up(axis) =
                                            static_cast<int>(std::round((xu(axis) - x_lower[axis]) / dx[axis])) +
                                            patch_lower[axis];
                                        i_side_um(axis) =
                                            static_cast<int>(std::round((xu(axis) - x_lower[axis]) / dx[axis] - 0.5)) +
                                            patch_lower[axis];
                                        i_s_up = i_side_up;
                                        i_s_um = i_side_um;
                                    }
                                    else if (fmod((xu(axis) - x_lower[axis]), dx[axis]) < 0.5 * dx[axis])
                                    {
                                        SideIndex<NDIM> i_side_up(i_c, SideDim[axis][j], 0);
                                        hier::Index<NDIM> i_c_neighbor = i_c;
                                        i_c_neighbor(axis) -= 1;
                                        SideIndex<NDIM> i_side_um(i_c_neighbor, SideDim[axis][j], 0);
                                        i_side_up(axis) =
                                            static_cast<int>(std::round((xu(axis) - x_lower[axis]) / dx[axis] - 0.5)) +
                                            patch_lower[axis];
                                        i_side_um(axis) =
                                            static_cast<int>(std::round((xu(axis) - x_lower[axis]) / dx[axis] - 1.0)) +
                                            patch_lower[axis];
                                        i_s_up = i_side_up;
                                        i_s_um = i_side_um;
                                    }
                                    else
                                    {
                                        continue;
                                    }
                                }
                                else if (xu(axis) - x_lower[axis] < 0.0)
                                {
                                    if (fmod(fabs(xu(axis) - x_lower[axis]), dx[axis]) < 0.5 * dx[axis])
                                    {
                                        SideIndex<NDIM> i_side_um(i_c, SideDim[axis][j], 0);
                                        hier::Index<NDIM> i_c_neighbor = i_c;
                                        i_c_neighbor(axis) += 1;

                                        SideIndex<NDIM> i_side_up(i_c_neighbor, SideDim[axis][j], 0);

                                        i_side_up(axis) =
                                            static_cast<int>(std::round((xu(axis) - x_lower[axis]) / dx[axis])) +
                                            patch_lower[axis];
                                        i_side_um(axis) =
                                            static_cast<int>(std::round((xu(axis) - x_lower[axis]) / dx[axis] - 0.5)) +
                                            patch_lower[axis];
                                        i_s_up = i_side_up;
                                        i_s_um = i_side_um;
                                    }
                                    else
                                    {
                                        SideIndex<NDIM> i_side_up(i_c, SideDim[axis][j], 0);
                                        hier::Index<NDIM> i_c_neighbor = i_c;
                                        i_c_neighbor(axis) -= 1;
                                        SideIndex<NDIM> i_side_um(i_c_neighbor, SideDim[axis][j], 0);
                                        i_side_up(axis) =
                                            static_cast<int>(std::round((xu(axis) - x_lower[axis]) / dx[axis] - 0.5)) +
                                            patch_lower[axis];
                                        i_side_um(axis) =
                                            static_cast<int>(std::round((xu(axis) - x_lower[axis]) / dx[axis] - 1.0)) +
                                            patch_lower[axis];
                                        i_s_up = i_side_up;
                                        i_s_um = i_side_um;
                                    }
                                }
                                else
                                {
                                    TBOX_ERROR(d_object_name << ":  Restart file version different than class version."
                                                             << std::endl);
                                }

                                if (extended_side_box.contains(i_s_up) && extended_side_box.contains(i_s_um))
                                {
                                    TBOX_ASSERT(i_s_up(axis) - i_s_um(axis) == 1);
                                    std::vector<libMesh::Point> ref_coords(1, xui);
                                    fe_X->reinit(elem, &ref_coords);
                                    fe_DU_jump->reinit(elem, &ref_coords);
                                    for (unsigned int l = 0; l < NDIM - 1; ++l)
                                    {
                                        interpolate(dx_dxi[l], 0, x_node, *dphi_dxi[l]);
                                    }
                                    if (NDIM == 2)
                                    {
                                        dx_dxi[1] = VectorValue<double>(0.0, 0.0, 1.0);
                                    }
                                    n = (dx_dxi[0].cross(dx_dxi[1])).unit();

                                    bool found_same_intersection_point = false;

                                    for (int shift = -1; shift <= 1; ++shift)
                                    {
                                        SideIndex<NDIM> i_s_prime = i_s_um;
                                        i_s_prime(SideDim[axis][j]) += shift;
                                        const std::vector<libMesh::Point>& candidate_coords =
                                            intersectionSide_u_points[j][axis][i_s_prime];
                                        const std::vector<libMesh::Point>& candidate_ref_coords =
                                            intersectionSide_u_ref_coords[j][axis][i_s_prime];
                                        const std::vector<VectorValue<double>>& candidate_normals =
                                            intersectionSide_u_normals[j][axis][i_s_prime];

                                        found_same_intersection_point =
                                            checkDoubleCountingIntersection(axis,
                                                                            dx,
                                                                            n,
                                                                            xu,
                                                                            xui,
                                                                            i_s_um,
                                                                            i_s_prime,
                                                                            candidate_coords,
                                                                            candidate_ref_coords,
                                                                            candidate_normals);
                                        if (found_same_intersection_point) break;
                                    }

                                    if (!found_same_intersection_point)
                                    {
                                        // Evaluate the jump conditions and apply them
                                        // to the Eulerian grid.

                                        const double x_mid_side_up =
                                            x_lower[axis] +
                                            static_cast<double>(i_s_up(axis) - patch_lower[axis] + 0.5) * dx[axis];

                                        const double x_mid_side_um =
                                            x_lower[axis] +
                                            static_cast<double>(i_s_um(axis) - patch_lower[axis] + 0.5) * dx[axis];

                                        TBOX_ASSERT(xu(axis) <= x_mid_side_up);
                                        TBOX_ASSERT(xu(axis) > x_mid_side_um);

                                        const double sdh_up = xu(axis) - x_mid_side_up; // Signed Distance h
                                        const double sdh_um = xu(axis) - x_mid_side_um;
                                        if (side_ghost_boxes[SideDim[axis][j]].contains(i_s_up) &&
                                            side_ghost_boxes[SideDim[axis][j]].contains(i_s_um))
                                        {
                                            double C_u_um = 0;
                                            double C_u_up = 0;

                                            interpolate(&jn(0), 0, DU_jump_node[SideDim[axis][j]], phi_DU_jump);
                                            C_u_um = sdh_um * jn(axis);
                                            C_u_up = sdh_up * jn(axis);

                                            const double sgn = n(axis) > 0.0 ? 1.0 : n(axis) < 0.0 ? -1.0 : 0.0;

                                            (*f_data)(i_s_um) += sgn * (C_u_up / (dx[axis] * dx[axis]));
                                            (*f_data)(i_s_up) -= sgn * (C_u_um / (dx[axis] * dx[axis]));
                                        }
                                        intersectionSide_u_points[j][axis][i_s_um].push_back(xu);
                                        intersectionSide_u_ref_coords[j][axis][i_s_um].push_back(xui);
                                        intersectionSide_u_normals[j][axis][i_s_um].push_back(n);
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // Restore the element coordinates.
            for (unsigned int k = 0; k < n_nodes; ++k)
            {
                elem->point(k) = X_node_cache[k];
            }
        }
    }

    return;
} // imposeJumpConditions

bool
IIMethod::checkDoubleCountingIntersection(const int axis,
                                          const double* const dx,
                                          const libMesh::VectorValue<double>& n,
                                          const libMesh::Point& x,
                                          const libMesh::Point& xi,
                                          const SideIndex<NDIM>& i_s,
                                          const SideIndex<NDIM>& i_s_prime,
                                          const std::vector<libMesh::Point>& candidate_coords,
                                          const std::vector<libMesh::Point>& candidate_ref_coords,
                                          const std::vector<libMesh::VectorValue<double>>& candidate_normals)
{
    bool found_same_intersection_point = false;
    std::vector<libMesh::Point>::const_iterator x_prime_it = candidate_coords.begin();
    std::vector<libMesh::Point>::const_iterator xi_prime_it = candidate_ref_coords.begin();
    std::vector<VectorValue<double>>::const_iterator n_prime_it = candidate_normals.begin();
    for (; x_prime_it != candidate_coords.end(); ++x_prime_it, ++xi_prime_it, ++n_prime_it)
    {
        const libMesh::Point& x_prime = *x_prime_it;
        const libMesh::Point& xi_prime = *xi_prime_it;
        const libMesh::Point& n_prime = *n_prime_it;
        // TODO: Do not use a hard-coded magic number?
        if (x.absolute_fuzzy_equals(x_prime, d_fuzzy_tol * dx[axis]))
        {
            // WARNING: This check is ONLY
            // guaranteed to work at edges (where
            // only two elements meet).  To avoid FE
            // mesh nodes, set
            // d_perturb_fe_mesh_nodes to true.
            found_same_intersection_point = n(axis) * n_prime(axis) > 0.0;
            if (d_do_log)
            {
                plog << "==========\n";
                plog << "multiple intersections detected:\n";
                plog << "  x    = " << x << "\n";
                plog << "  x'   = " << x_prime << "\n";
                plog << "  xi   = " << xi << "\n";
                plog << "  xi'  = " << xi_prime << "\n";
                plog << "  n    = " << n << "\n";
                plog << "  n'   = " << n_prime << "\n";
                plog << "  i_s  = " << i_s << "\n";
                plog << "  i_s' = " << i_s_prime << "\n";
                plog << "  axis = " << axis << "\n";
            }
        }
        if (found_same_intersection_point) break;
    }
    return found_same_intersection_point;
} // checkDoubleCountingIntersection

void
IIMethod::initializeCoordinates(const unsigned int part)
{
    EquationSystems* equation_systems = d_fe_data_managers[part]->getEquationSystems();
    MeshBase& mesh = equation_systems->get_mesh();
    System& X_system = equation_systems->get_system(COORDS_SYSTEM_NAME);
    const unsigned int X_sys_num = X_system.number();
    NumericVector<double>& X_coords = *X_system.solution;
    const bool identity_mapping = !d_coordinate_mapping_fcn_data[part].fcn;
    auto it = mesh.local_nodes_begin();
    const auto end_it = mesh.local_nodes_end();
    for (; it != end_it; ++it)
    {
        Node* n = *it;
        if (n->n_vars(X_sys_num))
        {
            TBOX_ASSERT(n->n_vars(X_sys_num) == NDIM);
            const libMesh::Point& X = *n;
            libMesh::Point x = X;
            if (!identity_mapping)
            {
                d_coordinate_mapping_fcn_data[part].fcn(x, X, d_coordinate_mapping_fcn_data[part].ctx);
            }
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                const int dof_index = n->dof_number(X_sys_num, d, 0);
                X_coords.set(dof_index, x(d));
            }
        }
    }
    X_coords.close();
    X_system.get_dof_map().enforce_constraints_exactly(X_system, &X_coords);
    copy_and_synch(X_coords, *X_system.current_local_solution);
    copy_and_synch(X_coords, X_system.get_vector("INITIAL_COORDINATES"));
    return;
} // initializeCoordinates

void
IIMethod::updateCoordinateMapping(const unsigned int part)
{
    EquationSystems* equation_systems = d_fe_data_managers[part]->getEquationSystems();
    MeshBase& mesh = equation_systems->get_mesh();
    System& X_system = equation_systems->get_system(COORDS_SYSTEM_NAME);
    const unsigned int X_sys_num = X_system.number();
    NumericVector<double>& X_coords = *X_system.solution;
    System& dX_system = equation_systems->get_system(COORD_MAPPING_SYSTEM_NAME);
    const unsigned int dX_sys_num = dX_system.number();
    NumericVector<double>& dX_coords = *dX_system.solution;
    auto it = mesh.local_nodes_begin();
    const auto end_it = mesh.local_nodes_end();
    for (; it != end_it; ++it)
    {
        Node* n = *it;
        if (n->n_vars(X_sys_num))
        {
            TBOX_ASSERT(n->n_vars(X_sys_num) == NDIM);
            TBOX_ASSERT(n->n_vars(dX_sys_num) == NDIM);
            const libMesh::Point& X = *n;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                const int X_dof_index = n->dof_number(X_sys_num, d, 0);
                const int dX_dof_index = n->dof_number(dX_sys_num, d, 0);
                dX_coords.set(dX_dof_index, X_coords(X_dof_index) - X(d));
            }
        }
    }
    copy_and_synch(dX_coords, *dX_system.current_local_solution);
    return;
} // updateCoordinateMapping

void
IIMethod::initializeVelocity(const unsigned int part)
{
    EquationSystems* equation_systems = d_fe_data_managers[part]->getEquationSystems();
    MeshBase& mesh = equation_systems->get_mesh();
    System& U_system = equation_systems->get_system(VELOCITY_SYSTEM_NAME);
    const unsigned int U_sys_num = U_system.number();
    NumericVector<double>& U_vec = *U_system.solution;
    VectorValue<double> U;
    if (!d_initial_velocity_fcn_data[part].fcn)
    {
        U.zero();
    }
    else
    {
        auto it = mesh.local_nodes_begin();
        const auto end_it = mesh.local_nodes_end();
        for (; it != end_it; ++it)
        {
            Node* n = *it;
            if (n->n_vars(U_sys_num))
            {
                TBOX_ASSERT(n->n_vars(U_sys_num) == NDIM);
                const libMesh::Point& X = *n;
                d_initial_velocity_fcn_data[part].fcn(U, X, d_initial_velocity_fcn_data[part].ctx);
            }
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                const int dof_index = n->dof_number(U_sys_num, d, 0);
                U_vec.set(dof_index, U(d));
            }
        }
    }
    U_vec.close();
    U_system.get_dof_map().enforce_constraints_exactly(U_system, &U_vec);
    copy_and_synch(U_vec, *U_system.current_local_solution);
    return;
} // initializeVelocity

/////////////////////////////// PRIVATE //////////////////////////////////////

void
IIMethod::commonConstructor(const std::string& object_name,
                            Pointer<Database> input_db,
                            const std::vector<libMesh::MeshBase*>& meshes,
                            int max_level_number,
                            bool register_for_restart,
                            const std::string& restart_read_dirname,
                            unsigned int restart_restore_number)
{
    // Set the object name and register it with the restart manager.
    d_object_name = object_name;
    d_registered_for_restart = false;
    if (register_for_restart)
    {
        RestartManager::getManager()->registerRestartItem(d_object_name, this);
        d_registered_for_restart = true;
    }
    d_libmesh_restart_read_dir = restart_read_dirname;
    d_libmesh_restart_restore_number = restart_restore_number;

    // Store the mesh pointers.
    d_meshes = meshes;
    d_max_level_number = max_level_number - 1;

    // Set some default values.
    const bool use_adaptive_quadrature = true;
    const int point_density = 2.0;
    const bool use_nodal_quadrature = false;
    const bool interp_use_consistent_mass_matrix = true;
    d_default_interp_spec = FEDataManager::InterpSpec("IB_4",
                                                      QGAUSS,
                                                      INVALID_ORDER,
                                                      use_adaptive_quadrature,
                                                      point_density,
                                                      interp_use_consistent_mass_matrix,
                                                      use_nodal_quadrature);
    d_default_spread_spec = FEDataManager::SpreadSpec(
        "IB_4", QGAUSS, INVALID_ORDER, use_adaptive_quadrature, point_density, use_nodal_quadrature);

    d_fe_family.resize(d_num_parts, INVALID_FE);
    d_fe_order.resize(d_num_parts, INVALID_ORDER);
    d_pressure_jump_fe_family.resize(d_num_parts, INVALID_FE);
    d_pressure_jump_fe_order.resize(d_num_parts, INVALID_ORDER);
    d_viscous_jump_fe_family.resize(d_num_parts, INVALID_FE);
    d_viscous_jump_fe_order.resize(d_num_parts, INVALID_ORDER);
    d_traction_fe_family.resize(d_num_parts, INVALID_FE);
    d_traction_fe_order.resize(d_num_parts, INVALID_ORDER);
    d_default_quad_type.resize(d_num_parts, INVALID_Q_RULE);
    d_default_quad_order.resize(d_num_parts, INVALID_ORDER);

    // Initialize function data to nullptr.
    d_coordinate_mapping_fcn_data.resize(d_num_parts);
    d_initial_velocity_fcn_data.resize(d_num_parts);
    d_lag_surface_pressure_fcn_data.resize(d_num_parts);
    d_lag_surface_force_fcn_data.resize(d_num_parts);
    d_lag_surface_force_integral.resize(d_num_parts);

    d_use_tangential_velocity.resize(d_num_parts);
    d_normalize_pressure_jump.resize(d_num_parts);

    // Determine whether we should use first-order or second-order shape
    // functions for each part of the structure.
    for (unsigned int part = 0; part < d_num_parts; ++part)
    {
        const MeshBase& mesh = *meshes[part];
        bool mesh_has_first_order_elems = false;
        bool mesh_has_second_order_elems = false;
        auto el_it = mesh.elements_begin();
        const auto el_end = mesh.elements_end();
        for (; el_it != el_end; ++el_it)
        {
            auto elem = *el_it;
            mesh_has_first_order_elems = mesh_has_first_order_elems || elem->default_order() == FIRST;
            mesh_has_second_order_elems = mesh_has_second_order_elems || elem->default_order() == SECOND;
        }
        int mesh_has_elems[2] = { mesh_has_first_order_elems ? 1 : 0, mesh_has_second_order_elems ? 1 : 0 };
        IBTK_MPI::maxReduction(mesh_has_elems, 2);
        mesh_has_first_order_elems = mesh_has_elems[0] != 0;
        mesh_has_second_order_elems = mesh_has_elems[1] != 0;
        if ((mesh_has_first_order_elems && mesh_has_second_order_elems) ||
            (!mesh_has_first_order_elems && !mesh_has_second_order_elems))
        {
            TBOX_ERROR(d_object_name
                       << "::IIMethod():\n"
                       << "  each FE mesh part must contain only FIRST order elements or only SECOND order elements"
                       << std::endl);
        }
        d_fe_family[part] = LAGRANGE;
        d_default_quad_type[part] = QGAUSS;
        if (mesh_has_first_order_elems)
        {
            d_fe_order[part] = FIRST;
            d_default_quad_order[part] = THIRD;
        }
        if (mesh_has_second_order_elems)
        {
            d_fe_order[part] = SECOND;
            d_default_quad_order[part] = FIFTH;
        }
        d_pressure_jump_fe_family[part] = d_fe_family[part];
        d_pressure_jump_fe_order[part] = d_fe_order[part];
        d_viscous_jump_fe_family[part] = d_fe_family[part];
        d_viscous_jump_fe_order[part] = d_fe_order[part];
        d_traction_fe_family[part] = d_fe_family[part];
        d_traction_fe_order[part] = d_fe_order[part];

        // Report configuration.
        pout << "\n";
        pout << d_object_name << ": mesh part " << part << " is using "
             << Utility::enum_to_string<Order>(d_fe_order[part]) << " order "
             << Utility::enum_to_string<FEFamily>(d_fe_family[part]) << " finite elements.\n";
        pout << "\n";
    }

    // Initialize object with data read from the input and restart databases.
    bool from_restart = RestartManager::getManager()->isFromRestart();
    if (from_restart) getFromRestart();
    if (input_db) getFromInput(input_db, from_restart);

    // Set up the interaction spec objects.
    d_interp_spec.resize(d_num_parts, d_default_interp_spec);
    d_spread_spec.resize(d_num_parts, d_default_spread_spec);

    // Setup timers.
    auto set_timer = [&](const char* name) { return TimerManager::getManager()->getTimer(name); };
    IBAMR_DO_ONCE(t_preprocess_integrate_data = set_timer("IBAMR::IIMMethod::preprocessIntegrateData()");
                  t_postprocess_integrate_data = set_timer("IBAMR::IIMMethod::postprocessIntegrateData()");
                  t_interpolate_velocity = set_timer("IBAMR::IIMMethod::interpolateVelocity()");
                  t_compute_lagrangian_force = set_timer("IBAMR::IIMMethod::computeLagrangianForce()");
                  t_spread_force = set_timer("IBAMR::IIMMethod::spreadForce()");
                  t_add_workload_estimate = set_timer("IBAMR::IIMMethod::addWorkloadEstimate()");
                  t_begin_data_redistribution = set_timer("IBAMR::IIMMethod::beginDataRedistribution()");
                  t_end_data_redistribution = set_timer("IBAMR::IIMMethod::endDataRedistribution()");
                  t_apply_gradient_detector = set_timer("IBAMR::IIMMethod::applyGradientDetector()"););

    return;
} // commonConstructor

void
IIMethod::getFromInput(Pointer<Database> db, bool /*is_from_restart*/)
{
    // Interpolation settings.
    if (db->isString("interp_delta_fcn"))
        d_default_interp_spec.kernel_fcn = db->getString("interp_delta_fcn");
    else if (db->isString("IB_delta_fcn"))
        d_default_interp_spec.kernel_fcn = db->getString("IB_delta_fcn");
    else if (db->isString("interp_kernel_fcn"))
        d_default_interp_spec.kernel_fcn = db->getString("interp_kernel_fcn");
    else if (db->isString("IB_kernel_fcn"))
        d_default_interp_spec.kernel_fcn = db->getString("IB_kernel_fcn");

    if (db->isString("interp_quad_type"))
        d_default_interp_spec.quad_type = Utility::string_to_enum<QuadratureType>(db->getString("interp_quad_type"));
    else if (db->isString("IB_quad_type"))
        d_default_interp_spec.quad_type = Utility::string_to_enum<QuadratureType>(db->getString("IB_quad_type"));

    if (db->isString("interp_quad_order"))
        d_default_interp_spec.quad_order = Utility::string_to_enum<Order>(db->getString("interp_quad_order"));
    else if (db->isString("IB_quad_order"))
        d_default_interp_spec.quad_order = Utility::string_to_enum<Order>(db->getString("IB_quad_order"));

    if (db->isBool("interp_use_adaptive_quadrature"))
        d_default_interp_spec.use_adaptive_quadrature = db->getBool("interp_use_adaptive_quadrature");
    else if (db->isBool("IB_use_adaptive_quadrature"))
        d_default_interp_spec.use_adaptive_quadrature = db->getBool("IB_use_adaptive_quadrature");

    if (db->isDouble("interp_point_density"))
        d_default_interp_spec.point_density = db->getDouble("interp_point_density");
    else if (db->isDouble("IB_point_density"))
        d_default_interp_spec.point_density = db->getDouble("IB_point_density");

    if (db->isBool("interp_use_consistent_mass_matrix"))
        d_default_interp_spec.use_consistent_mass_matrix = db->getBool("interp_use_consistent_mass_matrix");
    else if (db->isBool("IB_use_consistent_mass_matrix"))
        d_default_interp_spec.use_consistent_mass_matrix = db->getBool("IB_use_consistent_mass_matrix");

    if (db->isBool("interp_use_nodal_quadrature"))
        d_default_interp_spec.use_nodal_quadrature = db->getBool("interp_use_nodal_quadrature");
    else if (db->isBool("IB_use_nodal_quadrature"))
        d_default_interp_spec.use_nodal_quadrature = db->getBool("IB_use_nodal_quadrature");

    // Spreading settings.
    if (db->isString("spread_delta_fcn"))
        d_default_spread_spec.kernel_fcn = db->getString("spread_delta_fcn");
    else if (db->isString("IB_delta_fcn"))
        d_default_spread_spec.kernel_fcn = db->getString("IB_delta_fcn");
    else if (db->isString("spread_kernel_fcn"))
        d_default_spread_spec.kernel_fcn = db->getString("spread_kernel_fcn");
    else if (db->isString("IB_kernel_fcn"))
        d_default_spread_spec.kernel_fcn = db->getString("IB_kernel_fcn");

    if (db->isString("spread_quad_type"))
        d_default_spread_spec.quad_type = Utility::string_to_enum<QuadratureType>(db->getString("spread_quad_type"));
    else if (db->isString("IB_quad_type"))
        d_default_spread_spec.quad_type = Utility::string_to_enum<QuadratureType>(db->getString("IB_quad_type"));

    if (db->isString("spread_quad_order"))
        d_default_spread_spec.quad_order = Utility::string_to_enum<Order>(db->getString("spread_quad_order"));
    else if (db->isString("IB_quad_order"))
        d_default_spread_spec.quad_order = Utility::string_to_enum<Order>(db->getString("IB_quad_order"));

    if (db->isBool("spread_use_adaptive_quadrature"))
        d_default_spread_spec.use_adaptive_quadrature = db->getBool("spread_use_adaptive_quadrature");
    else if (db->isBool("IB_use_adaptive_quadrature"))
        d_default_spread_spec.use_adaptive_quadrature = db->getBool("IB_use_adaptive_quadrature");

    if (db->isDouble("spread_point_density"))
        d_default_spread_spec.point_density = db->getDouble("spread_point_density");
    else if (db->isDouble("IB_point_density"))
        d_default_spread_spec.point_density = db->getDouble("IB_point_density");

    if (db->isBool("spread_use_nodal_quadrature"))
        d_default_spread_spec.use_nodal_quadrature = db->getBool("spread_use_nodal_quadrature");
    else if (db->isBool("IB_use_nodal_quadrature"))
        d_default_spread_spec.use_nodal_quadrature = db->getBool("IB_use_nodal_quadrature");

    // Force computation settings.
    if (db->isBool("use_pressure_jump_conditions"))
        d_use_pressure_jump_conditions = db->getBool("use_pressure_jump_conditions");

    if (db->isBool("use_velocity_jump_conditions"))
    {
        d_use_velocity_jump_conditions = db->getBool("use_velocity_jump_conditions");
        d_use_u_interp_correction = true;
    }
    if (db->isBool("use_u_interp_correction")) d_use_u_interp_correction = db->getBool("use_u_interp_correction");
    if (db->isBool("use_near_contact_u_interp_correction"))
        d_use_near_contact_u_interp_correction = db->getBool("use_near_contact_u_interp_correction");
    if (d_use_near_contact_u_interp_correction && (!d_use_velocity_jump_conditions || !d_use_u_interp_correction))
    {
        TBOX_ERROR(d_object_name << "::getFromInput():\n"
                                 << "  use_near_contact_u_interp_correction requires both\n"
                                 << "  use_velocity_jump_conditions = TRUE and use_u_interp_correction = TRUE\n");
    }
#if (NDIM != 2 && NDIM != 3)
    if (d_use_near_contact_u_interp_correction)
    {
        TBOX_ERROR(d_object_name << "::getFromInput():\n"
                                 << "  use_near_contact_u_interp_correction is supported only in 2D and 3D\n");
    }
#endif
    if (d_use_velocity_jump_conditions && d_use_u_interp_correction)
    {
        if (db->isDouble("wss_calc_width")) d_wss_calc_width = db->getDouble("wss_calc_width");
    }
    if (d_use_pressure_jump_conditions && d_use_velocity_jump_conditions && d_use_u_interp_correction)
    {
        if (db->isDouble("wss_calc_width")) d_wss_calc_width = db->getDouble("wss_calc_width");
    }
    if (d_use_pressure_jump_conditions || d_use_velocity_jump_conditions)
    {
        if (db->isBool("perturb_fe_mesh_nodes")) d_perturb_fe_mesh_nodes = db->getBool("perturb_fe_mesh_nodes");
        if (db->isDouble("mesh_perturb_tol")) d_mesh_perturb_tol = db->getDouble("mesh_perturb_tol");
        if (db->isDouble("fuzzy_tol")) d_fuzzy_tol = db->getDouble("fuzzy_tol");
    }

    if (db->isBool("compute_fluid_traction")) d_compute_fluid_traction = db->getBool("compute_fluid_traction");
    if (d_compute_fluid_traction)
    {
        if (db->isDouble("p_calc_width")) d_p_calc_width = db->getDouble("p_calc_width");
        if (db->isDouble("exterior_calc_coef")) d_exterior_calc_coef = db->getDouble("exterior_calc_coef");
    }
    if (db->isBool("use_consistent_mass_matrix"))
        d_use_consistent_mass_matrix = db->getBool("use_consistent_mass_matrix");
    if (db->isBool("use_direct_forcing")) d_use_direct_forcing = db->getBool("use_direct_forcing");

    // Restart settings.
    if (db->isString("libmesh_restart_file_extension"))
        d_libmesh_restart_file_extension = db->getString("libmesh_restart_file_extension");

    // Other settings.
    if (db->isInteger("min_ghost_cell_width"))
    {
        d_ghosts = db->getInteger("min_ghost_cell_width");
    }
    else if (db->isDouble("min_ghost_cell_width"))
    {
        d_ghosts = static_cast<int>(std::ceil(db->getDouble("min_ghost_cell_width")));
    }
    if (db->keyExists("do_log"))
        d_do_log = db->getBool("do_log");
    else if (db->keyExists("enable_logging"))
        d_do_log = db->getBool("enable_logging");
    return;
} // getFromInput

void
IIMethod::getFromRestart()
{
    Pointer<Database> restart_db = RestartManager::getManager()->getRootDatabase();
    Pointer<Database> db;
    if (restart_db->isDatabase(d_object_name))
    {
        db = restart_db->getDatabase(d_object_name);
    }
    else
    {
        TBOX_ERROR(d_object_name << ":  Restart database corresponding to " << d_object_name
                                 << " not found in restart file." << std::endl);
    }
    int ver = db->getInteger("IIM_VERSION");
    if (ver != IIM_VERSION)
    {
        TBOX_ERROR(d_object_name << ":  Restart file version different than class version." << std::endl);
    }
    const int dt_old_arr_size = db->getInteger("dt_old_arr_size");
    d_dt_old.resize(dt_old_arr_size);
    if (!d_dt_old.empty())
    {
        const Array<double> dt_old_arr = db->getDoubleArray("dt_old_arr");
        TBOX_ASSERT(dt_old_arr.getSize() == dt_old_arr_size);
        std::copy(dt_old_arr.getPointer(), dt_old_arr.getPointer() + dt_old_arr_size, d_dt_old.begin());
    }
    return;
} // getFromRestart

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
