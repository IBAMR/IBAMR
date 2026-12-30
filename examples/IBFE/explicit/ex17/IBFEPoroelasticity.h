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

#ifndef included_IBAMR_IBFEPoroelasticity
#define included_IBAMR_IBFEPoroelasticity

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

#ifdef IBAMR_HAVE_LIBMESH

#include <ibamr/IBFEMethod.h>

#include <ibtk/FEDataInterpolation.h>
#include <ibtk/FEDataManager.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/libmesh_utilities.h>

#include <tbox/Utilities.h>

#include <libmesh/boundary_info.h>
#include <libmesh/dense_vector.h>
#include <libmesh/dof_map.h>
#include <libmesh/elem.h>
#include <libmesh/enum_order.h>
#include <libmesh/enum_quadrature_type.h>
#include <libmesh/equation_systems.h>
#include <libmesh/explicit_system.h>
#include <libmesh/fe_base.h>
#include <libmesh/mesh_base.h>
#include <libmesh/numeric_vector.h>
#include <libmesh/petsc_vector.h>
#include <libmesh/point.h>
#include <libmesh/quadrature.h>
#include <libmesh/system.h>
#include <libmesh/tensor_value.h>
#include <libmesh/vector_value.h>

#include <petscvec.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iomanip>
#include <limits>
#include <memory>
#include <ostream>
#include <sstream>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace IBAMR
{
namespace FEPoroelasticity
{
/*!
 * \brief Parameters configuring drained poroelastic Darcy slip in IBFEMethod.
 *
 * Units: xi_drag in force * time / length^(NDIM+1), moduli in stress.
 */
struct PoroelasticParameters
{
    bool enabled = false;
    double xi_drag = 0.0;
    double G_shear = 0.0;
    double K_d = 0.0;
    double M_oed = 0.0;
    double nu_d = 0.30;
    double M_oed_inst = 0.0;
    bool remove_normal_slip_on_contact = false;

    bool isActive() const
    {
        return enabled && (xi_drag > 0.0);
    }

    double effectiveStabilityModulus() const
    {
        return (M_oed_inst > 0.0) ? M_oed_inst : M_oed;
    }

    void validate() const
    {
        if (!std::isfinite(xi_drag) || xi_drag < 0.0)
        {
            TBOX_ERROR("IBAMR::FEPoroelasticity::PoroelasticParameters::validate():\n"
                       << "  invalid xi_drag=" << xi_drag << "; must be finite and non-negative\n");
        }
        if (enabled && !(xi_drag > 0.0))
        {
            TBOX_ERROR("IBAMR::FEPoroelasticity::PoroelasticParameters::validate():\n"
                       << "  enabled=true requires finite xi_drag > 0\n");
        }
        if (!std::isfinite(G_shear) || G_shear < 0.0 || !std::isfinite(K_d) || K_d < 0.0 || !std::isfinite(M_oed) ||
            M_oed < 0.0 || !std::isfinite(M_oed_inst) || M_oed_inst < 0.0)
        {
            TBOX_ERROR("IBAMR::FEPoroelasticity::PoroelasticParameters::validate():\n"
                       << "  moduli G_shear, K_d, M_oed, and M_oed_inst must be finite and non-negative\n");
        }
        if (!std::isfinite(nu_d) || nu_d <= -1.0 || nu_d >= 0.5)
        {
            TBOX_ERROR("IBAMR::FEPoroelasticity::PoroelasticParameters::validate():\n"
                       << "  invalid nu_d=" << nu_d << "; must satisfy -1 < nu_d < 0.5\n");
        }
        if (M_oed_inst > 0.0 && M_oed > 0.0 && M_oed_inst + 1.0e-12 * M_oed < M_oed)
        {
            TBOX_ERROR("IBAMR::FEPoroelasticity::PoroelasticParameters::validate():\n"
                       << "  M_oed_inst=" << M_oed_inst << " cannot be less than drained M_oed=" << M_oed << "\n");
        }
    }
};

/*!
 * \brief Cached bulk elastic reference force density and porous slip solution.
 */
struct PoroelasticForceCache
{
    bool valid = false;
    std::string data_time_str;
    double data_time = std::numeric_limits<double>::quiet_NaN();
    std::unique_ptr<libMesh::PetscVector<double>> X_snap;
    std::unique_ptr<libMesh::PetscVector<double>> F_ref_bulk;
    std::unique_ptr<libMesh::PetscVector<double>> V_slip_sol;
};

/*!
 * \brief Quadrature-integrated reference volume, current volume, and Jacobian bounds.
 */
struct SolidVolumeMetrics
{
    double V_ref = 0.0;
    double V_cur = 0.0;
    double J_min = 0.0;
    double J_max = 0.0;
    double J_mean = 1.0;
    long long n_qp_nonpos = 0;
};

inline double
compute_first_lame_parameter(const double G_shear, const double nu_d)
{
    TBOX_ASSERT(std::isfinite(G_shear) && G_shear >= 0.0);
    TBOX_ASSERT(std::isfinite(nu_d) && nu_d > -1.0 && nu_d < 0.5);
    return (2.0 * G_shear * nu_d) / (1.0 - 2.0 * nu_d);
}

inline double
compute_drained_bulk_modulus(const double G_shear, const double nu_d, const unsigned int space_dim = NDIM)
{
    TBOX_ASSERT(space_dim == 2 || space_dim == 3);
    const double lambda = compute_first_lame_parameter(G_shear, nu_d);
    return lambda + (2.0 / static_cast<double>(space_dim)) * G_shear;
}

inline double
compute_oedometric_modulus(const double G_shear, const double K_d, const unsigned int space_dim = NDIM)
{
    TBOX_ASSERT(space_dim == 2 || space_dim == 3);
    TBOX_ASSERT(std::isfinite(G_shear) && G_shear >= 0.0);
    TBOX_ASSERT(std::isfinite(K_d) && K_d >= 0.0);
    return K_d + (2.0 * static_cast<double>(space_dim - 1) / static_cast<double>(space_dim)) * G_shear;
}

inline double
compute_poroelastic_diffusivity(const double M_oed, const double xi_drag)
{
    TBOX_ASSERT(std::isfinite(M_oed) && M_oed >= 0.0);
    TBOX_ASSERT(std::isfinite(xi_drag) && xi_drag > 0.0);
    return M_oed / xi_drag;
}

inline PoroelasticParameters
make_poroelastic_parameters(const double G_shear,
                            const double nu_d,
                            const double D_p,
                            const unsigned int space_dim = NDIM,
                            const bool enabled = true,
                            const bool remove_normal_slip_on_contact = false)
{
    TBOX_ASSERT(std::isfinite(D_p) && D_p > 0.0);
    const double K_d = compute_drained_bulk_modulus(G_shear, nu_d, space_dim);
    const double M_oed = compute_oedometric_modulus(G_shear, K_d, space_dim);
    PoroelasticParameters p;
    p.enabled = enabled;
    p.G_shear = G_shear;
    p.nu_d = nu_d;
    p.K_d = K_d;
    p.M_oed = M_oed;
    p.xi_drag = M_oed / D_p;
    p.remove_normal_slip_on_contact = remove_normal_slip_on_contact;
    p.validate();
    return p;
}

inline double
compute_explicit_slip_dt_bound(const double lc,
                               const double M_oed,
                               const double xi_drag,
                               const unsigned int space_dim = NDIM)
{
    TBOX_ASSERT(std::isfinite(lc) && lc > 0.0);
    TBOX_ASSERT(std::isfinite(M_oed) && M_oed > 0.0);
    TBOX_ASSERT(std::isfinite(xi_drag) && xi_drag > 0.0);
    TBOX_ASSERT(space_dim > 0);
    const double D_p = compute_poroelastic_diffusivity(M_oed, xi_drag);
    return (lc * lc) / (2.0 * static_cast<double>(space_dim) * D_p);
}

// Parabolic stability bound for quadratic P2 elements under consistent mass projection.
inline double
compute_explicit_slip_dt_bound_p2(const double lc,
                                  const double M_oed,
                                  const double xi_drag,
                                  const unsigned int space_dim = NDIM)
{
    TBOX_ASSERT(std::isfinite(lc) && lc > 0.0);
    TBOX_ASSERT(std::isfinite(M_oed) && M_oed > 0.0);
    TBOX_ASSERT(std::isfinite(xi_drag) && xi_drag > 0.0);
    TBOX_ASSERT(space_dim > 0);
    const double D_p = compute_poroelastic_diffusivity(M_oed, xi_drag);
    return (lc * lc) / (45.0 * static_cast<double>(space_dim) * D_p);
}

inline libMesh::TensorValue<double>
eval_regularized_ff_inv_transpose(const libMesh::TensorValue<double>& FF, const double J_raw, const double J_cap)
{
    const double J_safe = std::max(J_raw, J_cap);
    libMesh::TensorValue<double> FF_inv_T;
    FF_inv_T.zero();
#if (NDIM == 2)
    FF_inv_T(0, 0) = +FF(1, 1) / J_safe;
    FF_inv_T(0, 1) = -FF(1, 0) / J_safe;
    FF_inv_T(1, 0) = -FF(0, 1) / J_safe;
    FF_inv_T(1, 1) = +FF(0, 0) / J_safe;
#else
    FF_inv_T(0, 0) = +(FF(1, 1) * FF(2, 2) - FF(1, 2) * FF(2, 1)) / J_safe;
    FF_inv_T(0, 1) = -(FF(1, 0) * FF(2, 2) - FF(1, 2) * FF(2, 0)) / J_safe;
    FF_inv_T(0, 2) = +(FF(1, 0) * FF(2, 1) - FF(1, 1) * FF(2, 0)) / J_safe;
    FF_inv_T(1, 0) = -(FF(0, 1) * FF(2, 2) - FF(0, 2) * FF(2, 1)) / J_safe;
    FF_inv_T(1, 1) = +(FF(0, 0) * FF(2, 2) - FF(0, 2) * FF(2, 0)) / J_safe;
    FF_inv_T(1, 2) = -(FF(0, 0) * FF(2, 1) - FF(0, 1) * FF(2, 0)) / J_safe;
    FF_inv_T(2, 0) = +(FF(0, 1) * FF(1, 2) - FF(0, 2) * FF(1, 1)) / J_safe;
    FF_inv_T(2, 1) = -(FF(0, 0) * FF(1, 2) - FF(0, 2) * FF(1, 0)) / J_safe;
    FF_inv_T(2, 2) = +(FF(0, 0) * FF(1, 1) - FF(0, 1) * FF(1, 0)) / J_safe;
#endif
    return FF_inv_T;
}

inline void
compute_isochoric_neohookean_pk1(libMesh::TensorValue<double>& PP,
                                 const libMesh::TensorValue<double>& FF,
                                 const double G_shear,
                                 const double J_cap = 0.20)
{
    PP.zero();
    const double J_raw = FF.det();
    const double J_safe = std::max(J_raw, J_cap);
    const libMesh::TensorValue<double> FF_inv_T = eval_regularized_ff_inv_transpose(FF, J_raw, J_cap);

    double I1_d = 0.0;
    for (unsigned int i = 0; i < NDIM; ++i)
    {
        for (unsigned int A = 0; A < NDIM; ++A)
        {
            I1_d += FF(i, A) * FF(i, A);
        }
    }

    const double inv_d = 1.0 / static_cast<double>(NDIM);
    const double coeff = G_shear * std::pow(J_safe, -2.0 * inv_d);
    const double mean_I1 = I1_d * inv_d;
    for (unsigned int i = 0; i < NDIM; ++i)
    {
        for (unsigned int A = 0; A < NDIM; ++A)
        {
            PP(i, A) = coeff * (FF(i, A) - mean_I1 * FF_inv_T(i, A));
        }
    }
}

inline void
compute_logarithmic_dilatational_pk1(libMesh::TensorValue<double>& PP,
                                     const libMesh::TensorValue<double>& FF,
                                     const double kappa_bulk,
                                     const double J_cap = 0.20)
{
    PP.zero();
    const double J_raw = FF.det();
    const libMesh::TensorValue<double> FF_inv_T = eval_regularized_ff_inv_transpose(FF, J_raw, J_cap);
    const double log_J = (J_raw >= J_cap) ? std::log(J_raw) : (std::log(J_cap) + (J_raw - J_cap) / J_cap);
    const double p_dil = kappa_bulk * log_J;
    for (unsigned int i = 0; i < NDIM; ++i)
    {
        for (unsigned int A = 0; A < NDIM; ++A)
        {
            PP(i, A) = p_dil * FF_inv_T(i, A);
        }
    }
}

inline SolidVolumeMetrics
evaluate_mesh_solid_volume_and_jacobian(const libMesh::MeshBase& mesh,
                                        libMesh::EquationSystems& equation_systems,
                                        const std::string& coords_sys_name)
{
    const unsigned int dim = mesh.mesh_dimension();
    auto& X_system = equation_systems.get_system<libMesh::ExplicitSystem>(coords_sys_name);
    const unsigned int X_snum = X_system.number();
    const libMesh::DofMap& X_dof_map = X_system.get_dof_map();
    const libMesh::FEType fe_type = X_dof_map.variable_type(0);

    std::unique_ptr<libMesh::QBase> qrule = libMesh::QBase::build(libMesh::QGAUSS, dim, libMesh::FIFTH);
    std::unique_ptr<libMesh::FEBase> fe = libMesh::FEBase::build(dim, fe_type);
    fe->attach_quadrature_rule(qrule.get());
    const std::vector<double>& JxW = fe->get_JxW();
    const std::vector<std::vector<libMesh::VectorValue<double>>>& dphi = fe->get_dphi();

    double local_V_ref = 0.0;
    double local_V_cur = 0.0;
    double local_J_min = std::numeric_limits<double>::infinity();
    double local_J_max = -std::numeric_limits<double>::infinity();
    double local_nonpos = 0.0;

    libMesh::TensorValue<double> FF;
    for (auto el_it = mesh.active_local_elements_begin(); el_it != mesh.active_local_elements_end(); ++el_it)
    {
        const libMesh::Elem* const elem = *el_it;
        fe->reinit(elem);
        const unsigned int n_qp = qrule->n_points();
        const auto n_nodes = static_cast<unsigned int>(dphi.size());
        for (unsigned int qp = 0; qp < n_qp; ++qp)
        {
            FF.zero();
            for (unsigned int d = dim; d < LIBMESH_DIM; ++d)
            {
                FF(d, d) = 1.0;
            }
            for (unsigned int a = 0; a < n_nodes; ++a)
            {
                const libMesh::Node* const nd = elem->node_ptr(a);
                for (unsigned int i = 0; i < dim; ++i)
                {
                    const double xi_val = (*X_system.current_local_solution)(nd->dof_number(X_snum, i, 0));
                    for (unsigned int A = 0; A < dim; ++A)
                    {
                        FF(i, A) += xi_val * dphi[a][qp](A);
                    }
                }
            }
            const double J = FF.det();
            local_V_ref += JxW[qp];
            local_V_cur += J * JxW[qp];
            local_J_min = std::min(local_J_min, J);
            local_J_max = std::max(local_J_max, J);
            if (!std::isfinite(J) || J <= 0.0)
            {
                local_nonpos += 1.0;
            }
        }
    }

    SolidVolumeMetrics metrics;
    metrics.V_ref = IBTK::IBTK_MPI::sumReduction(local_V_ref);
    metrics.V_cur = IBTK::IBTK_MPI::sumReduction(local_V_cur);
    metrics.J_min = IBTK::IBTK_MPI::minReduction(local_J_min);
    metrics.J_max = IBTK::IBTK_MPI::maxReduction(local_J_max);
    metrics.J_mean = (metrics.V_ref > 0.0) ? (metrics.V_cur / metrics.V_ref) : 1.0;
    metrics.n_qp_nonpos = static_cast<long long>(std::llround(IBTK::IBTK_MPI::sumReduction(local_nonpos)));
    return metrics;
}

// Compute positive roots alpha_n of alpha * J0(alpha) - beta * J1(alpha) = 0 for beta in (0, 2).
inline std::vector<double>
compute_robin_bessel_roots(const int n_roots, const double beta)
{
    TBOX_ASSERT(n_roots > 0);
    auto residual = [beta](const double alpha)
    { return alpha * std::cyl_bessel_j(0.0, alpha) - beta * std::cyl_bessel_j(1.0, alpha); };

    std::vector<double> roots;
    roots.reserve(static_cast<std::size_t>(n_roots));
    double prev_x = 1.0e-5;
    double prev_f = residual(prev_x);
    double x = 0.05;
    while (static_cast<int>(roots.size()) < n_roots)
    {
        const double f = residual(x);
        if (prev_f * f <= 0.0)
        {
            double a = prev_x;
            double b = x;
            double fa = prev_f;
            for (int it = 0; it < 90; ++it)
            {
                const double mid = 0.5 * (a + b);
                const double fmid = residual(mid);
                if (fa * fmid <= 0.0)
                {
                    b = mid;
                }
                else
                {
                    a = mid;
                    fa = fmid;
                }
            }
            roots.push_back(0.5 * (a + b));
        }
        prev_x = x;
        prev_f = f;
        x += 0.05;
    }
    return roots;
}

inline double
evaluate_uniform_disk_drainage(const double tau_nd, const std::vector<double>& roots, const double beta)
{
    if (tau_nd <= 0.0)
    {
        return 1.0;
    }
    double sum = 0.0;
    for (const double alpha : roots)
    {
        const double weight = 2.0 * (2.0 - beta) / (alpha * alpha + beta * (beta - 2.0));
        sum += weight * std::exp(-alpha * alpha * tau_nd);
    }
    return sum;
}

inline double
evaluate_terzaghi_1d_drainage(const double tau_nd, const int n_modes = 5000)
{
    if (tau_nd <= 0.0)
    {
        return 1.0;
    }
    const double pi = std::acos(-1.0);
    double sum = 0.0;
    for (int m = 0; m < n_modes; ++m)
    {
        const double odd_pi = (2.0 * static_cast<double>(m) + 1.0) * pi;
        const double weight = 8.0 / (odd_pi * odd_pi);
        const double eig = 0.25 * odd_pi * odd_pi;
        sum += weight * std::exp(-eig * tau_nd);
    }
    return sum;
}

namespace detail
{
inline libMesh::boundary_id_type
get_dirichlet_bdry_ids(const std::vector<libMesh::boundary_id_type>& bdry_ids)
{
    libMesh::boundary_id_type dirichlet_bdry_ids = 0;
    for (const auto& bdry_id : bdry_ids)
    {
        if (bdry_id == IBTK::FEDataManager::ZERO_DISPLACEMENT_X_BDRY_ID ||
            bdry_id == IBTK::FEDataManager::ZERO_DISPLACEMENT_Y_BDRY_ID ||
            bdry_id == IBTK::FEDataManager::ZERO_DISPLACEMENT_Z_BDRY_ID ||
            bdry_id == IBTK::FEDataManager::ZERO_DISPLACEMENT_XY_BDRY_ID ||
            bdry_id == IBTK::FEDataManager::ZERO_DISPLACEMENT_XZ_BDRY_ID ||
            bdry_id == IBTK::FEDataManager::ZERO_DISPLACEMENT_YZ_BDRY_ID ||
            bdry_id == IBTK::FEDataManager::ZERO_DISPLACEMENT_XYZ_BDRY_ID)
        {
            dirichlet_bdry_ids |= bdry_id;
        }
    }
    return dirichlet_bdry_ids;
}

inline bool
is_physical_bdry(const libMesh::Elem* const elem,
                 const unsigned short int side,
                 const libMesh::BoundaryInfo& boundary_info,
                 const libMesh::DofMap& dof_map)
{
    std::vector<libMesh::boundary_id_type> bdry_ids;
    boundary_info.boundary_ids(elem, side, bdry_ids);
    bool at_physical_bdry = (elem->neighbor_ptr(side) == nullptr);
    for (const auto& bdry_id : bdry_ids)
    {
        if (dof_map.is_periodic_boundary(bdry_id))
        {
            at_physical_bdry = false;
        }
    }
    return at_physical_bdry;
}

inline bool
is_dirichlet_bdry(const libMesh::Elem* const elem,
                  const unsigned short int side,
                  const libMesh::BoundaryInfo& boundary_info,
                  const libMesh::DofMap& dof_map)
{
    if (!is_physical_bdry(elem, side, boundary_info, dof_map))
    {
        return false;
    }
    std::vector<libMesh::boundary_id_type> bdry_ids;
    boundary_info.boundary_ids(elem, side, bdry_ids);
    return get_dirichlet_bdry_ids(bdry_ids) != 0;
}

inline void
get_x_and_ff(libMesh::VectorValue<double>& x,
             libMesh::TensorValue<double>& FF,
             const std::vector<double>& x_data,
             const std::vector<libMesh::VectorValue<double>>& grad_x_data,
             const unsigned int dim)
{
    x.zero();
    FF.zero();
    for (unsigned int i = 0; i < dim; ++i)
    {
        x(i) = x_data[i];
        for (unsigned int j = 0; j < dim; ++j)
        {
            FF(i, j) = grad_x_data[i](j);
        }
    }
    for (unsigned int i = dim; i < LIBMESH_DIM; ++i)
    {
        FF(i, i) = 1.0;
    }
}

inline void
zero_ghosted_petsc_vec(libMesh::PetscVector<double>& vec)
{
    vec.zero();
    Vec local_form = nullptr;
    PetscErrorCode ierr = VecGhostGetLocalForm(vec.vec(), &local_form);
    IBTK_CHKERRQ(ierr);
    if (local_form != nullptr)
    {
        ierr = VecSet(local_form, 0.0);
        IBTK_CHKERRQ(ierr);
        ierr = VecGhostRestoreLocalForm(vec.vec(), &local_form);
        IBTK_CHKERRQ(ierr);
    }
}

inline std::unique_ptr<libMesh::PetscVector<double>>
clone_as_petsc_vec(const libMesh::PetscVector<double>& tmpl)
{
    auto base = tmpl.clone();
    auto* raw = dynamic_cast<libMesh::PetscVector<double>*>(base.get());
    TBOX_ASSERT(raw != nullptr);
    base.release();
    std::unique_ptr<libMesh::PetscVector<double>> out(raw);
    zero_ghosted_petsc_vec(*out);
    return out;
}
} // namespace detail

/*!
 * \brief IBFEMethod subclass adding drained poroelastic Darcy skeleton slip.
 *
 * Adds V_slip = F_ref_bulk / (J * xi) inside interpolateVelocity() using a
 * fresh L2 projection of bulk PK1 elastic forces without altering force spread.
 */
class PoroelasticIBFEMethod : public IBAMR::IBFEMethod
{
public:
    using IBAMR::IBFEMethod::IBFEMethod;

    using ContactNormalCallback =
        std::function<bool(const libMesh::Point& x_cur, double data_time, libMesh::VectorValue<double>& n_hat_out)>;

    void setPoroelasticParameters(const PoroelasticParameters& params, const unsigned int part = 0)
    {
        params.validate();
        if (d_poro_params.size() <= part)
        {
            d_poro_params.resize(part + 1);
        }
        if (d_poro_force_cache.size() <= part)
        {
            d_poro_force_cache.resize(part + 1);
        }
        d_poro_params[part] = params;
        d_poro_force_cache[part].valid = false;
    }

    void setContactNormalCallback(ContactNormalCallback cb, const unsigned int part = 0)
    {
        if (d_contact_normal_cbs.size() <= part)
        {
            d_contact_normal_cbs.resize(part + 1);
        }
        d_contact_normal_cbs[part] = std::move(cb);
    }

    bool hasPoroelasticity(const unsigned int part = 0) const
    {
        return (part < d_poro_params.size()) && d_poro_params[part].isActive();
    }

    bool hasAnyPoroelasticity() const
    {
        for (const auto& params : d_poro_params)
        {
            if (params.isActive())
            {
                return true;
            }
        }
        return false;
    }

    const PoroelasticParameters& getPoroelasticParameters(const unsigned int part = 0) const
    {
        static const PoroelasticParameters empty_params{};
        return (part < d_poro_params.size()) ? d_poro_params[part] : empty_params;
    }

    const PoroelasticForceCache& getPoroelasticForceCache(const unsigned int part = 0) const
    {
        static const PoroelasticForceCache empty_cache{};
        return (part < d_poro_force_cache.size()) ? d_poro_force_cache[part] : empty_cache;
    }

    void invalidatePoroelasticSlipCache()
    {
        for (auto& cache : d_poro_force_cache)
        {
            cache.valid = false;
        }
    }

    // Assemble bulk PK1 elastic force density F_ref = J * f_el for Darcy slip.
    void computeBulkElasticForceForSlip(const double data_time, const unsigned int part = 0)
    {
        if (!hasPoroelasticity(part))
        {
            return;
        }
        TBOX_ASSERT(part < d_meshes.size());
        if (!d_part_is_active[part])
        {
            return;
        }
        validateNoPressureOrStressNormalization("computeBulkElasticForceForSlip", part);

        const std::string data_time_str = IBTK::get_data_time_str(data_time, d_current_time, d_new_time);
        if (data_time_str == "unknown")
        {
            TBOX_ERROR(d_object_name << "::computeBulkElasticForceForSlip():\n"
                                     << "  unsupported data_time=" << data_time << " outside [" << d_current_time
                                     << ", " << d_new_time << "]\n");
        }

        libMesh::PetscVector<double>& X_vec = d_X_vecs->get(data_time_str, part);
        IBTK::batch_vec_ghost_update({ &X_vec }, INSERT_VALUES, SCATTER_FORWARD);

        if (d_poro_force_cache.size() <= part)
        {
            d_poro_force_cache.resize(part + 1);
        }
        PoroelasticForceCache& cache = d_poro_force_cache[part];
        cache.valid = false;

        libMesh::EquationSystems& equation_systems = *d_fe_data[part]->getEquationSystems();
        const libMesh::MeshBase& mesh = equation_systems.get_mesh();
        const libMesh::BoundaryInfo& boundary_info = mesh.get_boundary_info();
        const unsigned int dim = mesh.mesh_dimension();

        auto& F_system = equation_systems.get_system<libMesh::System>(getForceSystemName());
        const libMesh::DofMap& F_dof_map = F_system.get_dof_map();
        IBTK::FEDataManager::SystemDofMapCache& F_dof_map_cache =
            *d_fe_data[part]->getDofMapCache(getForceSystemName());
        const libMesh::FEType F_fe_type = F_dof_map.variable_type(0);
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            TBOX_ASSERT(F_dof_map.variable_type(d) == F_fe_type);
        }

        auto& X_system = equation_systems.get_system<libMesh::ExplicitSystem>(getCurrentCoordinatesSystemName());
        std::vector<int> vars(NDIM);
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            vars[d] = static_cast<int>(d);
        }

        std::unique_ptr<libMesh::PetscVector<double>> F_rhs_bulk =
            detail::clone_as_petsc_vec(d_F_vecs->get("current", part));
        detail::zero_ghosted_petsc_vec(*F_rhs_bulk);
        if (!cache.F_ref_bulk)
        {
            cache.F_ref_bulk = detail::clone_as_petsc_vec(d_F_vecs->get("current", part));
        }
        else
        {
            detail::zero_ghosted_petsc_vec(*cache.F_ref_bulk);
        }
        if (!cache.X_snap)
        {
            cache.X_snap = detail::clone_as_petsc_vec(X_vec);
        }

        const std::vector<PK1StressFcnData> all_pk1 = getPK1StressFunction(part);
        std::vector<PK1StressFcnData> remaining_pk1;
        std::copy_if(all_pk1.begin(),
                     all_pk1.end(),
                     std::back_inserter(remaining_pk1),
                     [](const PK1StressFcnData& data) { return data.fcn != nullptr; });

        if (!remaining_pk1.empty())
        {
            Vec F_rhs_local = nullptr;
            PetscErrorCode ierr = VecGhostGetLocalForm(F_rhs_bulk->vec(), &F_rhs_local);
            IBTK_CHKERRQ(ierr);
            PetscScalar* F_rhs_local_soln = nullptr;
            ierr = VecGetArray(F_rhs_local, &F_rhs_local_soln);
            IBTK_CHKERRQ(ierr);

            std::array<libMesh::DenseVector<double>, NDIM> F_rhs_e;
            std::vector<libMesh::dof_id_type> dof_id_scratch;

            while (!remaining_pk1.empty())
            {
                const PK1StressFcnData exemplar_pk1 = remaining_pk1.front();
                const auto next_group_start = std::partition(remaining_pk1.begin(),
                                                             remaining_pk1.end(),
                                                             [&](const PK1StressFcnData& pk1)
                                                             {
                                                                 return pk1.system_data == exemplar_pk1.system_data &&
                                                                        pk1.quad_type == exemplar_pk1.quad_type &&
                                                                        pk1.quad_order == exemplar_pk1.quad_order;
                                                             });
                std::vector<PK1StressFcnData> current_pk1(remaining_pk1.begin(), next_group_start);
                remaining_pk1.erase(remaining_pk1.begin(), next_group_start);

                IBTK::FEDataInterpolation fe(dim, d_fe_data[part]);
                std::unique_ptr<libMesh::QBase> qrule =
                    libMesh::QBase::build(exemplar_pk1.quad_type, dim, exemplar_pk1.quad_order);
                qrule->allow_rules_with_negative_weights = d_allow_rules_with_negative_weights;
                std::unique_ptr<libMesh::QBase> qrule_face =
                    libMesh::QBase::build(exemplar_pk1.quad_type, dim - 1, exemplar_pk1.quad_order);
                qrule_face->allow_rules_with_negative_weights = d_allow_rules_with_negative_weights;
                fe.attachQuadratureRule(qrule.get());
                fe.attachQuadratureRuleFace(qrule_face.get());
                fe.evalNormalsFace();
                fe.evalQuadraturePoints();
                fe.evalQuadraturePointsFace();
                fe.evalQuadratureWeights();
                fe.evalQuadratureWeightsFace();
                fe.registerSystem(F_system, std::vector<int>(), vars);
                const std::size_t X_sys_idx = fe.registerInterpolatedSystem(X_system, vars, vars, &X_vec);
                std::vector<std::size_t> PK1_fcn_system_idxs;
                fe.setupInterpolatedSystemDataIndexes(PK1_fcn_system_idxs, exemplar_pk1.system_data, &equation_systems);
                fe.init();

                const std::vector<libMesh::Point>& q_point = fe.getQuadraturePoints();
                const std::vector<double>& JxW = fe.getQuadratureWeights();
                const std::vector<std::vector<libMesh::VectorValue<double>>>& dphi = fe.getDphi(F_fe_type);

                const std::vector<libMesh::Point>& q_point_face = fe.getQuadraturePointsFace();
                const std::vector<double>& JxW_face = fe.getQuadratureWeightsFace();
                const std::vector<libMesh::Point>& normal_face = fe.getNormalsFace();
                const std::vector<std::vector<double>>& phi_face = fe.getPhiFace(F_fe_type);

                const auto& fe_interp_var_data = fe.getVarInterpolation();
                const auto& fe_interp_grad_var_data = fe.getGradVarInterpolation();

                std::vector<const std::vector<double>*> PK1_var_data;
                std::vector<const std::vector<libMesh::VectorValue<double>>*> PK1_grad_var_data;
                libMesh::TensorValue<double> PP, FF, FF_inv_trans;
                libMesh::VectorValue<double> F_bd, F_qp, n_vec, x_vec;

                for (auto el_it = mesh.active_local_elements_begin(); el_it != mesh.active_local_elements_end();
                     ++el_it)
                {
                    libMesh::Elem* const elem = *el_it;
                    const auto& F_dof_indices = F_dof_map_cache.dof_indices(elem);
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        F_rhs_e[d].resize(static_cast<unsigned int>(F_dof_indices[d].size()));
                        F_rhs_e[d].zero();
                    }
                    fe.reinit(elem);
                    fe.collectDataForInterpolation(elem);
                    fe.interpolate(elem);
                    const unsigned int n_qp = qrule->n_points();
                    const auto n_basis = static_cast<unsigned int>(dphi.size());
                    for (unsigned int qp = 0; qp < n_qp; ++qp)
                    {
                        const libMesh::Point& X = q_point[qp];
                        const auto& x_data = fe_interp_var_data[qp][X_sys_idx];
                        const auto& grad_x_data = fe_interp_grad_var_data[qp][X_sys_idx];
                        detail::get_x_and_ff(x_vec, FF, x_data, grad_x_data, dim);
                        fe.setInterpolatedDataPointers(PK1_var_data, PK1_grad_var_data, PK1_fcn_system_idxs, elem, qp);
                        for (const PK1StressFcnData& pk1 : current_pk1)
                        {
                            pk1.fcn(PP, FF, x_vec, X, elem, PK1_var_data, PK1_grad_var_data, data_time, pk1.ctx);
                            for (unsigned int basis_n = 0; basis_n < n_basis; ++basis_n)
                            {
                                F_qp = -PP * dphi[basis_n][qp] * JxW[qp];
                                for (unsigned int i = 0; i < NDIM; ++i)
                                {
                                    F_rhs_e[i](basis_n) += F_qp(i);
                                }
                            }
                        }
                    }

                    for (unsigned int side = 0; side < elem->n_sides(); ++side)
                    {
                        const auto side_id = static_cast<unsigned short int>(side);
                        if (!detail::is_physical_bdry(elem, side_id, boundary_info, F_dof_map))
                        {
                            continue;
                        }
                        const bool at_dirichlet_bdry =
                            detail::is_dirichlet_bdry(elem, side_id, boundary_info, F_dof_map);
                        const bool integrate_normal_stress =
                            (d_include_normal_stress_in_weak_form && !at_dirichlet_bdry) ||
                            (!d_include_normal_stress_in_weak_form && at_dirichlet_bdry);
                        const bool integrate_tangential_stress =
                            (d_include_tangential_stress_in_weak_form && !at_dirichlet_bdry) ||
                            (!d_include_tangential_stress_in_weak_form && at_dirichlet_bdry);
                        if (!integrate_normal_stress && !integrate_tangential_stress)
                        {
                            continue;
                        }

                        fe.reinit(elem, side_id);
                        fe.interpolate(elem, side_id);
                        const unsigned int n_qp_face = qrule_face->n_points();
                        const auto n_basis_face = static_cast<unsigned int>(phi_face.size());
                        for (unsigned int qp = 0; qp < n_qp_face; ++qp)
                        {
                            const libMesh::Point& X = q_point_face[qp];
                            const auto& x_data = fe_interp_var_data[qp][X_sys_idx];
                            const auto& grad_x_data = fe_interp_grad_var_data[qp][X_sys_idx];
                            detail::get_x_and_ff(x_vec, FF, x_data, grad_x_data, dim);
                            IBTK::tensor_inverse_transpose(FF_inv_trans, FF, NDIM);
                            F_bd.zero();
                            fe.setInterpolatedDataPointers(
                                PK1_var_data, PK1_grad_var_data, PK1_fcn_system_idxs, elem, qp);
                            for (const PK1StressFcnData& pk1 : current_pk1)
                            {
                                pk1.fcn(PP, FF, x_vec, X, elem, PK1_var_data, PK1_grad_var_data, data_time, pk1.ctx);
                                F_bd += PP * normal_face[qp];
                            }
                            n_vec = (FF_inv_trans * normal_face[qp]).unit();
                            if (!integrate_normal_stress)
                            {
                                F_bd -= (F_bd * n_vec) * n_vec;
                            }
                            if (!integrate_tangential_stress)
                            {
                                F_bd -= (F_bd - (F_bd * n_vec) * n_vec);
                            }
                            for (unsigned int basis_face_n = 0; basis_face_n < n_basis_face; ++basis_face_n)
                            {
                                F_qp = F_bd * phi_face[basis_face_n][qp] * JxW_face[qp];
                                for (unsigned int i = 0; i < NDIM; ++i)
                                {
                                    F_rhs_e[i](basis_face_n) += F_qp(i);
                                }
                            }
                        }
                    }

                    for (unsigned int var_n = 0; var_n < NDIM; ++var_n)
                    {
                        IBTK::copy_dof_ids_to_vector(var_n, F_dof_indices, dof_id_scratch);
                        F_dof_map.constrain_element_vector(F_rhs_e[var_n], dof_id_scratch);
                        for (std::size_t j = 0; j < dof_id_scratch.size(); ++j)
                        {
                            F_rhs_local_soln[F_rhs_bulk->map_global_to_local_index(dof_id_scratch[j])] +=
                                F_rhs_e[var_n](static_cast<unsigned int>(j));
                        }
                    }
                }
            }

            ierr = VecRestoreArray(F_rhs_local, &F_rhs_local_soln);
            IBTK_CHKERRQ(ierr);
            ierr = VecGhostRestoreLocalForm(F_rhs_bulk->vec(), &F_rhs_local);
            IBTK_CHKERRQ(ierr);
        }

        IBTK::batch_vec_ghost_update({ F_rhs_bulk.get() }, ADD_VALUES, SCATTER_REVERSE);
        d_active_fe_data_managers[part]->computeL2Projection(*cache.F_ref_bulk,
                                                             *F_rhs_bulk,
                                                             getForceSystemName(),
                                                             d_use_consistent_mass_matrix,
                                                             /*close_U*/ true,
                                                             /*close_F*/ false,
                                                             /*tol*/ 1.0e-13,
                                                             /*max_its*/ 500);
        IBTK::batch_vec_ghost_update({ cache.F_ref_bulk.get() }, INSERT_VALUES, SCATTER_FORWARD);

        *cache.X_snap = X_vec;
        IBTK::batch_vec_ghost_update({ cache.X_snap.get() }, INSERT_VALUES, SCATTER_FORWARD);
        cache.data_time_str = data_time_str;
        cache.data_time = data_time;
        cache.valid = true;
    }

    // Add V_slip = F_ref_bulk / (J * xi_drag) onto the interpolated velocity vector.
    void applyDarcySlipToVelocity(const double data_time, const unsigned int part = 0)
    {
        if (!hasPoroelasticity(part))
        {
            return;
        }
        TBOX_ASSERT(part < d_meshes.size());
        if (!d_part_is_active[part])
        {
            return;
        }
        validateNoPressureOrStressNormalization("applyDarcySlipToVelocity", part);

        const PoroelasticParameters& params = d_poro_params[part];
        params.validate();
        if (params.remove_normal_slip_on_contact &&
            (part >= d_contact_normal_cbs.size() || !d_contact_normal_cbs[part]))
        {
            TBOX_ERROR(d_object_name << "::applyDarcySlipToVelocity():\n"
                                     << "  remove_normal_slip_on_contact=true requires a registered "
                                     << "ContactNormalCallback for part=" << part << "\n");
        }

        const std::string data_time_str = IBTK::get_data_time_str(data_time, d_current_time, d_new_time);
        if (data_time_str == "unknown")
        {
            TBOX_ERROR(d_object_name << "::applyDarcySlipToVelocity():\n"
                                     << "  unsupported data_time=" << data_time << " outside [" << d_current_time
                                     << ", " << d_new_time << "]\n");
        }

        libMesh::PetscVector<double>& X_vec = d_X_vecs->get(data_time_str, part);
        IBTK::batch_vec_ghost_update({ &X_vec }, INSERT_VALUES, SCATTER_FORWARD);

        if (part >= d_poro_force_cache.size())
        {
            TBOX_ERROR(d_object_name << "::applyDarcySlipToVelocity():\n"
                                     << "  missing bulk elastic force cache for part=" << part << "\n");
        }
        PoroelasticForceCache& cache = d_poro_force_cache[part];
        if (!cache.valid || !cache.F_ref_bulk || !cache.X_snap)
        {
            TBOX_ERROR(d_object_name << "::applyDarcySlipToVelocity():\n"
                                     << "  missing or invalidated bulk elastic force cache at data_time=" << data_time
                                     << " (" << data_time_str << ")\n");
        }
        const double time_tol = 1.0e-12 * (1.0 + std::abs(data_time));
        if (cache.data_time_str != data_time_str || std::abs(cache.data_time - data_time) > time_tol)
        {
            TBOX_ERROR(d_object_name << "::applyDarcySlipToVelocity():\n"
                                     << "  stale bulk elastic force time level (" << cache.data_time_str << "@"
                                     << cache.data_time << " vs " << data_time_str << "@" << data_time << ")\n");
        }
        PetscBool x_equal = PETSC_FALSE;
        PetscErrorCode ierr = VecEqual(X_vec.vec(), cache.X_snap->vec(), &x_equal);
        IBTK_CHKERRQ(ierr);
        if (x_equal != PETSC_TRUE)
        {
            TBOX_ERROR(d_object_name << "::applyDarcySlipToVelocity():\n"
                                     << "  stale bulk elastic force configuration for X_vec at " << data_time_str
                                     << "\n");
        }

        libMesh::EquationSystems& equation_systems = *d_fe_data[part]->getEquationSystems();
        const libMesh::MeshBase& mesh = equation_systems.get_mesh();
        const unsigned int dim = mesh.mesh_dimension();

        auto& U_system = equation_systems.get_system<libMesh::System>(getVelocitySystemName());
        const libMesh::DofMap& U_dof_map = U_system.get_dof_map();
        IBTK::FEDataManager::SystemDofMapCache& U_dof_map_cache =
            *d_fe_data[part]->getDofMapCache(getVelocitySystemName());
        const libMesh::FEType U_fe_type = U_dof_map.variable_type(0);
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            TBOX_ASSERT(U_dof_map.variable_type(d) == U_fe_type);
        }

        auto& F_system = equation_systems.get_system<libMesh::System>(getForceSystemName());
        auto& X_system = equation_systems.get_system<libMesh::ExplicitSystem>(getCurrentCoordinatesSystemName());
        std::vector<int> vars(NDIM);
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            vars[d] = static_cast<int>(d);
        }
        std::vector<int> no_vars;

        std::unique_ptr<libMesh::PetscVector<double>> V_slip_rhs =
            detail::clone_as_petsc_vec(d_U_vecs->get("current", part));
        detail::zero_ghosted_petsc_vec(*V_slip_rhs);
        if (!cache.V_slip_sol)
        {
            cache.V_slip_sol = detail::clone_as_petsc_vec(d_U_vecs->get("current", part));
        }
        else
        {
            detail::zero_ghosted_petsc_vec(*cache.V_slip_sol);
        }

        IBTK::batch_vec_ghost_update({ cache.F_ref_bulk.get() }, INSERT_VALUES, SCATTER_FORWARD);

        IBTK::FEDataInterpolation fe(dim, d_fe_data[part]);
        std::unique_ptr<libMesh::QBase> qrule =
            libMesh::QBase::build(d_default_quad_type_force[part], dim, d_default_quad_order_force[part]);
        qrule->allow_rules_with_negative_weights = d_allow_rules_with_negative_weights;
        fe.attachQuadratureRule(qrule.get());
        fe.evalQuadratureWeights();
        fe.registerSystem(U_system, vars, no_vars);
        const std::size_t X_sys_idx = fe.registerInterpolatedSystem(X_system, vars, vars, &X_vec);
        const std::size_t F_sys_idx = fe.registerInterpolatedSystem(F_system, vars, no_vars, cache.F_ref_bulk.get());
        fe.init();

        const std::vector<double>& JxW = fe.getQuadratureWeights();
        const std::vector<std::vector<double>>& phi = fe.getPhi(U_fe_type);
        const auto& fe_interp_var_data = fe.getVarInterpolation();
        const auto& fe_interp_grad_var_data = fe.getGradVarInterpolation();

        Vec V_rhs_local = nullptr;
        ierr = VecGhostGetLocalForm(V_slip_rhs->vec(), &V_rhs_local);
        IBTK_CHKERRQ(ierr);
        PetscScalar* V_rhs_local_soln = nullptr;
        ierr = VecGetArray(V_rhs_local, &V_rhs_local_soln);
        IBTK_CHKERRQ(ierr);

        std::array<libMesh::DenseVector<double>, NDIM> V_rhs_e;
        std::vector<libMesh::dof_id_type> dof_id_scratch;
        libMesh::TensorValue<double> FF;
        libMesh::VectorValue<double> x_vec, v_slip_qp;

        for (auto el_it = mesh.active_local_elements_begin(); el_it != mesh.active_local_elements_end(); ++el_it)
        {
            libMesh::Elem* const elem = *el_it;
            const auto& U_dof_indices = U_dof_map_cache.dof_indices(elem);
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                V_rhs_e[d].resize(static_cast<unsigned int>(U_dof_indices[d].size()));
                V_rhs_e[d].zero();
            }
            fe.reinit(elem);
            fe.collectDataForInterpolation(elem);
            fe.interpolate(elem);
            const unsigned int n_qp = qrule->n_points();
            const auto n_basis = static_cast<unsigned int>(phi.size());
            for (unsigned int qp = 0; qp < n_qp; ++qp)
            {
                const auto& x_data = fe_interp_var_data[qp][X_sys_idx];
                const auto& grad_x_data = fe_interp_grad_var_data[qp][X_sys_idx];
                detail::get_x_and_ff(x_vec, FF, x_data, grad_x_data, dim);
                const double J = FF.det();
                if (!std::isfinite(J) || !(J > 1.0e-14))
                {
                    TBOX_ERROR(d_object_name << "::applyDarcySlipToVelocity():\n"
                                             << "  non-positive Jacobian J=" << J << " on elem " << elem->id()
                                             << " qp=" << qp << " at data_time=" << data_time << "\n");
                }
                const auto& f_data = fe_interp_var_data[qp][F_sys_idx];
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    v_slip_qp(d) = f_data[d] / (J * params.xi_drag);
                }
                for (unsigned int k = 0; k < n_basis; ++k)
                {
                    const double w = phi[k][qp] * JxW[qp];
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        V_rhs_e[d](k) += v_slip_qp(d) * w;
                    }
                }
            }
            for (unsigned int var_n = 0; var_n < NDIM; ++var_n)
            {
                IBTK::copy_dof_ids_to_vector(var_n, U_dof_indices, dof_id_scratch);
                U_dof_map.constrain_element_vector(V_rhs_e[var_n], dof_id_scratch);
                for (std::size_t j = 0; j < dof_id_scratch.size(); ++j)
                {
                    V_rhs_local_soln[V_slip_rhs->map_global_to_local_index(dof_id_scratch[j])] +=
                        V_rhs_e[var_n](static_cast<unsigned int>(j));
                }
            }
        }

        ierr = VecRestoreArray(V_rhs_local, &V_rhs_local_soln);
        IBTK_CHKERRQ(ierr);
        ierr = VecGhostRestoreLocalForm(V_slip_rhs->vec(), &V_rhs_local);
        IBTK_CHKERRQ(ierr);

        IBTK::batch_vec_ghost_update({ V_slip_rhs.get() }, ADD_VALUES, SCATTER_REVERSE);
        TBOX_ASSERT(part < d_interp_spec.size());
        d_active_fe_data_managers[part]->computeL2Projection(*cache.V_slip_sol,
                                                             *V_slip_rhs,
                                                             getVelocitySystemName(),
                                                             d_interp_spec[part].use_consistent_mass_matrix,
                                                             /*close_U*/ true,
                                                             /*close_F*/ false,
                                                             /*tol*/ 1.0e-13,
                                                             /*max_its*/ 500);
        IBTK::batch_vec_ghost_update({ cache.V_slip_sol.get() }, INSERT_VALUES, SCATTER_FORWARD);

        if (params.remove_normal_slip_on_contact)
        {
            const ContactNormalCallback& cb = d_contact_normal_cbs[part];
            const auto& ext_nodes = getExteriorBoundaryNodeIds(mesh, part);
            const unsigned int X_snum = X_system.number();
            const unsigned int U_snum = U_system.number();
            std::array<libMesh::dof_id_type, NDIM> u_dofs{};
            libMesh::Point x_cur;
            libMesh::VectorValue<double> n_hat, v_node;
            for (const libMesh::dof_id_type nid : ext_nodes)
            {
                const libMesh::Node* const nd = mesh.query_node_ptr(nid);
                if (!nd || nd->processor_id() != mesh.processor_id())
                {
                    continue;
                }
                bool any_free = false;
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    u_dofs[d] = nd->dof_number(U_snum, d, 0);
                    if (!U_dof_map.is_constrained_dof(u_dofs[d]))
                    {
                        any_free = true;
                    }
                }
                if (!any_free)
                {
                    continue;
                }

                x_cur.zero();
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    x_cur(d) = X_vec(nd->dof_number(X_snum, d, 0));
                }
                if (!cb(x_cur, data_time, n_hat))
                {
                    continue;
                }
                const double n_norm = n_hat.norm();
                if (!std::isfinite(n_norm) || n_norm <= 1.0e-12)
                {
                    continue;
                }
                const libMesh::VectorValue<double> n_unit = n_hat / n_norm;

                v_node.zero();
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    v_node(d) = (*cache.V_slip_sol)(u_dofs[d]);
                }
                double vn = 0.0;
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    vn += v_node(d) * n_unit(d);
                }
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    if (!U_dof_map.is_constrained_dof(u_dofs[d]))
                    {
                        cache.V_slip_sol->set(u_dofs[d], v_node(d) - vn * n_unit(d));
                    }
                }
            }
            cache.V_slip_sol->close();
            IBTK::batch_vec_ghost_update({ cache.V_slip_sol.get() }, INSERT_VALUES, SCATTER_FORWARD);
        }

        libMesh::PetscVector<double>& U_vec = d_U_vecs->get(data_time_str, part);
        ierr = VecAXPY(U_vec.vec(), 1.0, cache.V_slip_sol->vec());
        IBTK_CHKERRQ(ierr);
        IBTK::batch_vec_ghost_update({ &U_vec }, INSERT_VALUES, SCATTER_FORWARD);
        if (data_time_str == "current")
        {
            d_U_vecs->get("solution", part) = U_vec;
        }
    }

    void preprocessIntegrateData(const double current_time, const double new_time, const int num_cycles) override
    {
        if (hasAnyPoroelasticity())
        {
            invalidatePoroelasticSlipCache();
        }
        IBAMR::IBFEMethod::preprocessIntegrateData(current_time, new_time, num_cycles);
    }

    void interpolateVelocity(
        const int u_data_idx,
        const std::vector<SAMRAI::tbox::Pointer<SAMRAI::xfer::CoarsenSchedule<NDIM>>>& u_synch_scheds,
        const std::vector<SAMRAI::tbox::Pointer<SAMRAI::xfer::RefineSchedule<NDIM>>>& u_ghost_fill_scheds,
        const double data_time) override
    {
        IBAMR::IBFEMethod::interpolateVelocity(u_data_idx, u_synch_scheds, u_ghost_fill_scheds, data_time);
        if (hasAnyPoroelasticity())
        {
            for (unsigned int part = 0; part < d_meshes.size(); ++part)
            {
                if (!d_part_is_active[part] || !hasPoroelasticity(part))
                {
                    continue;
                }
                computeBulkElasticForceForSlip(data_time, part);
                applyDarcySlipToVelocity(data_time, part);
            }
        }
    }

protected:
    void doInitializeFEData(const bool use_present_data) override
    {
        IBAMR::IBFEMethod::doInitializeFEData(use_present_data);
        d_ext_bdry_nodes_cache.clear();
        d_ext_bdry_nodes_cached.clear();
        invalidatePoroelasticSlipCache();
        for (unsigned int part = 0; part < d_meshes.size(); ++part)
        {
            if (hasPoroelasticity(part))
            {
                validateNoPressureOrStressNormalization("doInitializeFEData", part);
            }
            if (hasPoroelasticity(part) && d_poro_params[part].remove_normal_slip_on_contact &&
                (part >= d_contact_normal_cbs.size() || !d_contact_normal_cbs[part]))
            {
                TBOX_ERROR(d_object_name << "::doInitializeFEData():\n"
                                         << "  remove_normal_slip_on_contact=true requires a registered "
                                         << "ContactNormalCallback before initializeFEData for part=" << part << "\n");
            }
        }
    }

private:
    void validateNoPressureOrStressNormalization(const char* const method_name, const unsigned int part)
    {
        if (partHasPressure(part) || (part < d_stress_normalization_part.size() && d_stress_normalization_part[part]))
        {
            TBOX_ERROR(d_object_name << "::" << method_name << "():\n"
                                     << "  poroelastic Darcy slip does not support static pressure or stress "
                                     << "normalization on part=" << part << "\n");
        }
    }

    const std::vector<libMesh::dof_id_type>& getExteriorBoundaryNodeIds(const libMesh::MeshBase& mesh,
                                                                        const unsigned int part) const
    {
        if (d_ext_bdry_nodes_cache.size() <= part)
        {
            d_ext_bdry_nodes_cache.resize(part + 1);
        }
        if (d_ext_bdry_nodes_cached.size() <= part)
        {
            d_ext_bdry_nodes_cached.resize(part + 1, false);
        }
        if (!d_ext_bdry_nodes_cached[part])
        {
            std::unordered_set<libMesh::dof_id_type> seen;
            std::vector<libMesh::dof_id_type> ids;
            for (auto el_it = mesh.active_elements_begin(); el_it != mesh.active_elements_end(); ++el_it)
            {
                const libMesh::Elem* const elem = *el_it;
                for (unsigned int side = 0; side < elem->n_sides(); ++side)
                {
                    if (elem->neighbor_ptr(side) != nullptr)
                    {
                        continue;
                    }
                    for (unsigned int n = 0; n < elem->n_nodes(); ++n)
                    {
                        if (!elem->is_node_on_side(n, side))
                        {
                            continue;
                        }
                        const libMesh::Node* const nd = elem->node_ptr(n);
                        if (nd->processor_id() != mesh.processor_id())
                        {
                            continue;
                        }
                        if (seen.insert(nd->id()).second)
                        {
                            ids.push_back(nd->id());
                        }
                    }
                }
            }
            d_ext_bdry_nodes_cache[part] = std::move(ids);
            d_ext_bdry_nodes_cached[part] = true;
        }
        return d_ext_bdry_nodes_cache[part];
    }

    std::vector<PoroelasticParameters> d_poro_params;
    std::vector<PoroelasticForceCache> d_poro_force_cache;
    std::vector<ContactNormalCallback> d_contact_normal_cbs;
    mutable std::vector<std::vector<libMesh::dof_id_type>> d_ext_bdry_nodes_cache;
    mutable std::vector<bool> d_ext_bdry_nodes_cached;
};
} // namespace FEPoroelasticity
} // namespace IBAMR

#endif // IBAMR_HAVE_LIBMESH
#endif // included_IBAMR_IBFEPoroelasticity
