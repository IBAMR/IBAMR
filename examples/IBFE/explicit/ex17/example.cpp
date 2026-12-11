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

// Fluid-coupled poroelastic radial drainage (Strychalski et al. 2015, Sec. 3)
// and double-drained one-dimensional Terzaghi consolidation example using
// PoroelasticIBFEMethod on a quadratic TRI6 Lagrangian mesh.

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <tbox/MemoryDatabase.h>

#include <libmesh/boundary_info.h>
#include <libmesh/dof_map.h>
#include <libmesh/elem.h>
#include <libmesh/equation_systems.h>
#include <libmesh/explicit_system.h>
#include <libmesh/face_tri6.h>
#include <libmesh/mesh.h>
#include <libmesh/mesh_generation.h>
#include <libmesh/node.h>
#include <libmesh/replicated_mesh.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <HierarchySideDataOpsReal.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <SAMRAI_config.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "IBFEPoroelasticity.h"

#include <ibamr/app_namespaces.h>

namespace ModelData
{
using namespace IBAMR::FEPoroelasticity;

struct ElasticCtx
{
    double G_shear = 0.25;
    double kappa_bulk = 0.625;
};

struct InitialCoordCtx
{
    std::string benchmark = "RADIAL_DRAINAGE_MODE1";
    double center_x = 4.0;
    double center_y = 4.0;
    double R0 = 2.0;
    double x_center = 4.0;
    double eps0 = 0.004;
    double alpha1 = 2.125748927;
};

void
pk1_dev_stress_fcn(TensorValue<double>& PP,
                   const TensorValue<double>& FF,
                   const libMesh::Point& /*x*/,
                   const libMesh::Point& /*X*/,
                   Elem* const /*elem*/,
                   const std::vector<const std::vector<double>*>& /*var_data*/,
                   const std::vector<const std::vector<VectorValue<double>>*>& /*grad_var_data*/,
                   double /*time*/,
                   void* ctx)
{
    const auto* c = static_cast<const ElasticCtx*>(ctx);
    compute_isochoric_neohookean_pk1(PP, FF, c->G_shear);
}

void
pk1_dil_stress_fcn(TensorValue<double>& PP,
                   const TensorValue<double>& FF,
                   const libMesh::Point& /*x*/,
                   const libMesh::Point& /*X*/,
                   Elem* const /*elem*/,
                   const std::vector<const std::vector<double>*>& /*var_data*/,
                   const std::vector<const std::vector<VectorValue<double>>*>& /*grad_var_data*/,
                   double /*time*/,
                   void* ctx)
{
    const auto* c = static_cast<const ElasticCtx*>(ctx);
    compute_logarithmic_dilatational_pk1(PP, FF, c->kappa_bulk);
}

void
initial_coordinate_mapping(libMesh::Point& x_out, const libMesh::Point& X_ref, void* const ctx)
{
    const auto* c = static_cast<const InitialCoordCtx*>(ctx);
    if (c->benchmark == "RADIAL_DRAINAGE_MODE1")
    {
        const double rx = X_ref(0) - c->center_x;
        const double ry = X_ref(1) - c->center_y;
        const double r = std::hypot(rx, ry);
        const double rho = r / c->R0;
        const double j1_a1 = std::cyl_bessel_j(1.0, c->alpha1);
        const double ratio_r =
            (rho > 1.0e-9) ? (std::cyl_bessel_j(1.0, c->alpha1 * rho) / (j1_a1 * rho)) : (0.5 * c->alpha1 / j1_a1);
        const double scale = 1.0 - c->eps0 * ratio_r;
        x_out(0) = c->center_x + rx * scale;
        x_out(1) = c->center_y + ry * scale;
    }
    else if (c->benchmark == "RADIAL_DRAINAGE_UNIFORM")
    {
        const double rx = X_ref(0) - c->center_x;
        const double ry = X_ref(1) - c->center_y;
        const double scale = 1.0 - c->eps0;
        x_out(0) = c->center_x + scale * rx;
        x_out(1) = c->center_y + scale * ry;
    }
    else
    {
        x_out(0) = c->x_center + (1.0 - c->eps0) * (X_ref(0) - c->x_center);
        x_out(1) = X_ref(1);
    }
}

std::unique_ptr<libMesh::ReplicatedMesh>
build_disk_tri6_mesh(const libMesh::LibMeshInit& init,
                     const int mesh_n,
                     const double cx,
                     const double cy,
                     const double R0)
{
    TBOX_ASSERT(mesh_n >= 1);
    const double pi = std::acos(-1.0);
    auto mesh = std::make_unique<libMesh::ReplicatedMesh>(init.comm(), 2);
    mesh->set_mesh_dimension(2);
    mesh->set_spatial_dimension(2);

    std::vector<std::vector<libMesh::dof_id_type>> ring_v(static_cast<std::size_t>(mesh_n + 1));
    std::vector<bool> is_outer_vertex;
    auto add_vertex = [&](const double x, const double y, const bool outer) -> libMesh::dof_id_type
    {
        const libMesh::Node* nd = mesh->add_point(libMesh::Point(x, y, 0.0));
        const libMesh::dof_id_type nid = nd->id();
        if (nid >= is_outer_vertex.size())
        {
            is_outer_vertex.resize(nid + 1, false);
        }
        is_outer_vertex[nid] = outer;
        return nid;
    };

    ring_v[0].push_back(add_vertex(cx, cy, false));
    for (int k = 1; k <= mesh_n; ++k)
    {
        const int n_ring = 6 * k;
        const double rk = R0 * static_cast<double>(k) / static_cast<double>(mesh_n);
        const bool outer = (k == mesh_n);
        ring_v[static_cast<std::size_t>(k)].reserve(static_cast<std::size_t>(n_ring));
        for (int j = 0; j < n_ring; ++j)
        {
            const double th = (2.0 * pi * static_cast<double>(j)) / static_cast<double>(n_ring);
            ring_v[static_cast<std::size_t>(k)].push_back(
                add_vertex(cx + rk * std::cos(th), cy + rk * std::sin(th), outer));
        }
    }

    std::map<std::pair<libMesh::dof_id_type, libMesh::dof_id_type>, libMesh::Node*> edge_mid;
    auto get_mid = [&](const libMesh::dof_id_type a, const libMesh::dof_id_type b) -> libMesh::Node*
    {
        const auto key = (a < b) ? std::make_pair(a, b) : std::make_pair(b, a);
        const auto it = edge_mid.find(key);
        if (it != edge_mid.end())
        {
            return it->second;
        }
        const libMesh::Point& pa = mesh->point(a);
        const libMesh::Point& pb = mesh->point(b);
        libMesh::Point pm;
        if (is_outer_vertex[a] && is_outer_vertex[b])
        {
            const double dxa = pa(0) - cx;
            const double dya = pa(1) - cy;
            const double dxb = pb(0) - cx;
            const double dyb = pb(1) - cy;
            const double la = std::hypot(dxa, dya);
            const double lb = std::hypot(dxb, dyb);
            const double sx = (dxa / la) + (dxb / lb);
            const double sy = (dya / la) + (dyb / lb);
            const double ls = std::hypot(sx, sy);
            pm = libMesh::Point(cx + R0 * (sx / ls), cy + R0 * (sy / ls), 0.0);
        }
        else
        {
            pm = 0.5 * (pa + pb);
        }
        libMesh::Node* mnd = mesh->add_point(pm);
        edge_mid.emplace(key, mnd);
        return mnd;
    };

    auto add_tri6 = [&](const libMesh::dof_id_type n0, const libMesh::dof_id_type n1, const libMesh::dof_id_type n2)
    {
        auto* elem = new libMesh::Tri6;
        elem->set_node(0) = mesh->node_ptr(n0);
        elem->set_node(1) = mesh->node_ptr(n1);
        elem->set_node(2) = mesh->node_ptr(n2);
        elem->set_node(3) = get_mid(n0, n1);
        elem->set_node(4) = get_mid(n1, n2);
        elem->set_node(5) = get_mid(n2, n0);
        mesh->add_elem(elem);
    };

    for (int j = 0; j < 6; ++j)
    {
        add_tri6(ring_v[0][0], ring_v[1][j], ring_v[1][(j + 1) % 6]);
    }
    for (int k = 2; k <= mesh_n; ++k)
    {
        const auto& inner = ring_v[static_cast<std::size_t>(k - 1)];
        const auto& outer = ring_v[static_cast<std::size_t>(k)];
        const int n_in = static_cast<int>(inner.size());
        const int n_out = static_cast<int>(outer.size());
        for (int s = 0; s < 6; ++s)
        {
            const int a0 = s * (k - 1);
            const int b0 = s * k;
            for (int i = 0; i < k; ++i)
            {
                const libMesh::dof_id_type ai = inner[static_cast<std::size_t>((a0 + i) % n_in)];
                const libMesh::dof_id_type bi = outer[static_cast<std::size_t>((b0 + i) % n_out)];
                const libMesh::dof_id_type bnext = outer[static_cast<std::size_t>((b0 + i + 1) % n_out)];
                add_tri6(ai, bi, bnext);
                if (i < k - 1)
                {
                    const libMesh::dof_id_type anext = inner[static_cast<std::size_t>((a0 + i + 1) % n_in)];
                    add_tri6(ai, bnext, anext);
                }
            }
        }
    }

    mesh->get_boundary_info().clear();
    mesh->prepare_for_use();
    return mesh;
}

std::unique_ptr<libMesh::ReplicatedMesh>
build_terzaghi_slab_tri6_mesh(const libMesh::LibMeshInit& init,
                              const int nx,
                              const int ny,
                              const double x0,
                              const double x1,
                              const double y0,
                              const double y1)
{
    auto mesh = std::make_unique<libMesh::ReplicatedMesh>(init.comm(), 2);
    libMesh::MeshTools::Generation::build_square(*mesh, nx, ny, x0, x1, y0, y1, libMesh::TRI6);
    const double tol = 1.0e-10;
    auto& bi = mesh->get_boundary_info();
    for (const auto* elem : mesh->element_ptr_range())
    {
        for (unsigned int side = 0; side < elem->n_sides(); ++side)
        {
            const auto side_id = static_cast<unsigned short int>(side);
            if (elem->neighbor_ptr(side_id) != nullptr)
            {
                continue;
            }
            const auto side_elem = elem->build_side_ptr(side_id);
            const libMesh::Point c = side_elem->vertex_average();
            if (std::abs(c(1) - y0) < tol || std::abs(c(1) - y1) < tol)
            {
                bi.add_side(
                    const_cast<libMesh::Elem*>(elem), side_id, IBTK::FEDataManager::ZERO_DISPLACEMENT_Y_BDRY_ID);
            }
        }
    }
    mesh->prepare_for_use();
    return mesh;
}

double
measure_max_nodal_vector_norm(const libMesh::MeshBase& mesh,
                              const libMesh::EquationSystems& es,
                              const std::string& sys_name)
{
    const auto& sys = es.get_system<libMesh::ExplicitSystem>(sys_name);
    const unsigned int snum = sys.number();
    const libMesh::processor_id_type my_pid = mesh.processor_id();
    double local_max = 0.0;
    for (const auto* nd : mesh.node_ptr_range())
    {
        if (nd->processor_id() != my_pid)
        {
            continue;
        }
        const double vx = (*sys.current_local_solution)(nd->dof_number(snum, 0, 0));
        const double vy = (*sys.current_local_solution)(nd->dof_number(snum, 1, 0));
        local_max = std::max(local_max, std::hypot(vx, vy));
    }
    return IBTK::IBTK_MPI::maxReduction(local_max);
}
} // namespace ModelData

using namespace ModelData;

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    const LibMeshInit& init = ibtk_init.getLibMeshInit();

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "IB.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        const std::string benchmark = input_db->getStringWithDefault("BENCHMARK", "RADIAL_DRAINAGE_MODE1");
        const double G_shear = input_db->getDoubleWithDefault("G_SHEAR", 0.25);
        const double nu_d = input_db->getDoubleWithDefault("NU_D", 0.30);
        const double D_p = input_db->getDoubleWithDefault("D_P", 0.02);
        const double eps0 = input_db->getDoubleWithDefault("EPS0", 0.004);
        const double L_box = input_db->getDoubleWithDefault("L", 8.0);
        const double R0 = input_db->getDoubleWithDefault("R0", 2.0);
        const int mesh_n = input_db->getIntegerWithDefault("MESH_N", 6);
        const int sample_interval = input_db->getIntegerWithDefault("SAMPLE_INTERVAL", 20);
        const bool poro_enabled = input_db->getBoolWithDefault("POROELASTIC_ENABLED", true);

        const bool is_disk = (benchmark == "RADIAL_DRAINAGE_MODE1" || benchmark == "RADIAL_DRAINAGE_UNIFORM");
        const bool is_terz = (benchmark == "TERZAGHI_1D");
        if (!is_disk && !is_terz)
        {
            TBOX_ERROR("Unsupported BENCHMARK=" << benchmark << "\n");
        }

        const PoroelasticParameters poro_params =
            make_poroelastic_parameters(G_shear, nu_d, D_p, NDIM, poro_enabled, false);
        const double beta_robin = 2.0 * G_shear / poro_params.M_oed;
        const std::vector<double> bessel_roots = compute_robin_bessel_roots(60, beta_robin);

        const double H_col = R0;
        const double x_col_min = 0.5 * L_box - H_col;
        const double x_col_max = 0.5 * L_box + H_col;
        const double y_col_max = input_db->getDoubleWithDefault("SLAB_HEIGHT", 2.0);

        std::unique_ptr<libMesh::ReplicatedMesh> mesh =
            is_disk ? build_disk_tri6_mesh(init, mesh_n, 0.5 * L_box, 0.5 * L_box, R0) :
                      build_terzaghi_slab_tri6_mesh(
                          init, 2 * mesh_n, std::max(2, mesh_n / 2), x_col_min, x_col_max, 0.0, y_col_max);

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<INSHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<PoroelasticIBFEMethod> ib_method_ops = new PoroelasticIBFEMethod(
            "IBFEMethod",
            app_initializer->getComponentDatabase("IBFEMethod"),
            mesh.get(),
            app_initializer->getComponentDatabase("GriddingAlgorithm")->getInteger("max_levels"),
            /*register_for_restart*/ false);
        ib_method_ops->setPoroelasticParameters(poro_params, 0);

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

        InitialCoordCtx coord_ctx;
        coord_ctx.benchmark = benchmark;
        coord_ctx.center_x = 0.5 * L_box;
        coord_ctx.center_y = 0.5 * L_box;
        coord_ctx.R0 = R0;
        coord_ctx.x_center = 0.5 * L_box;
        coord_ctx.eps0 = eps0;
        coord_ctx.alpha1 = bessel_roots[0];

        ElasticCtx elastic_ctx;
        elastic_ctx.G_shear = G_shear;
        elastic_ctx.kappa_bulk = poro_params.K_d;

        ib_method_ops->registerInitialCoordinateMappingFunction(
            IBFEMethod::CoordinateMappingFcnData(initial_coordinate_mapping, &coord_ctx));
        ib_method_ops->registerPK1StressFunction(
            IBFEMethod::PK1StressFcnData(pk1_dev_stress_fcn, {}, &elastic_ctx, QGAUSS, FIFTH));
        ib_method_ops->registerPK1StressFunction(
            IBFEMethod::PK1StressFcnData(pk1_dil_stress_fcn, {}, &elastic_ctx, QGAUSS, SECOND));

        ib_method_ops->initializeFEEquationSystems();
        ib_method_ops->initializeFEData();
        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);

        const double dt_max = time_integrator->getMaximumTimeStepSize();
        const double lc = R0 / static_cast<double>(mesh_n);
        const double dt_bound_p2 = compute_explicit_slip_dt_bound_p2(lc, poro_params.M_oed, poro_params.xi_drag, NDIM);
        pout << std::setprecision(6) << "EX17 Poroelasticity: benchmark=" << benchmark << " K_d=" << poro_params.K_d
             << " M_oed=" << poro_params.M_oed << " xi_drag=" << poro_params.xi_drag << " D_p=" << D_p
             << " dt=" << dt_max << " dt_slip_p2_bound=" << dt_bound_p2 << "\n";

        EquationSystems* equation_systems = ib_method_ops->getFEDataManager()->getEquationSystems();
        const std::string& X_name = ib_method_ops->getCurrentCoordinatesSystemName();
        const std::string& U_name = ib_method_ops->getVelocitySystemName();
        auto* var_db = VariableDatabase<NDIM>::getDatabase();
        const int u_cur_idx = var_db->mapVariableAndContextToIndex(navier_stokes_integrator->getVelocityVariable(),
                                                                   navier_stokes_integrator->getCurrentContext());
        HierarchySideDataOpsReal<NDIM, double> hier_u_ops(patch_hierarchy, 0, 0);

        double dV0 = 0.0;
        double max_abs_err = 0.0;
        double max_u_f = 0.0;
        double max_V_s = 0.0;
        long long total_nonpos = 0;
        double dV_norm_end = 1.0;
        double dV_exact_end = 1.0;

        auto sample_state = [&](const int step, const double t)
        {
            const SolidVolumeMetrics m = evaluate_mesh_solid_volume_and_jacobian(*mesh, *equation_systems, X_name);
            total_nonpos += m.n_qp_nonpos;
            if (step == 0)
            {
                dV0 = m.V_cur - m.V_ref;
            }
            const double tau_nd = D_p * t / (R0 * R0);
            const double dV_norm = (std::abs(dV0) > 1.0e-15) ? ((m.V_cur - m.V_ref) / dV0) : 1.0;
            double dV_exact = 1.0;
            if (poro_enabled)
            {
                if (benchmark == "RADIAL_DRAINAGE_MODE1")
                {
                    dV_exact = std::exp(-bessel_roots[0] * bessel_roots[0] * tau_nd);
                }
                else if (benchmark == "RADIAL_DRAINAGE_UNIFORM")
                {
                    dV_exact = evaluate_uniform_disk_drainage(tau_nd, bessel_roots, beta_robin);
                }
                else
                {
                    dV_exact = evaluate_terzaghi_1d_drainage(tau_nd);
                }
            }
            const double abs_err = std::abs(dV_norm - dV_exact);
            if (step > 0 && ((benchmark != "RADIAL_DRAINAGE_UNIFORM" || tau_nd >= 0.03) &&
                             (benchmark != "TERZAGHI_1D" || tau_nd >= 0.01)))
            {
                max_abs_err = std::max(max_abs_err, abs_err);
            }
            dV_norm_end = dV_norm;
            dV_exact_end = dV_exact;
            max_u_f = std::max(max_u_f, hier_u_ops.maxNorm(u_cur_idx));
            max_V_s = std::max(max_V_s, measure_max_nodal_vector_norm(*mesh, *equation_systems, U_name));
        };

        double loop_time = time_integrator->getIntegratorTime();
        const double loop_time_end = time_integrator->getEndTime();
        int step = time_integrator->getIntegratorStep();
        sample_state(step, loop_time);

        while (!IBTK::rel_equal_eps(loop_time, loop_time_end) && time_integrator->stepsRemaining())
        {
            const double dt = std::min(time_integrator->getMaximumTimeStepSize(), loop_time_end - loop_time);
            time_integrator->advanceHierarchy(dt);
            loop_time = time_integrator->getIntegratorTime();
            step = time_integrator->getIntegratorStep();
            if (step % sample_interval == 0 || IBTK::rel_equal_eps(loop_time, loop_time_end))
            {
                sample_state(step, loop_time);
            }
        }

        TBOX_ASSERT(total_nonpos == 0);
        pout << std::fixed << std::setprecision(6) << "EX17_COMPLETE t=" << loop_time << " dV_norm=" << dV_norm_end
             << " dV_exact=" << dV_exact_end << " max_dV_err=" << std::scientific << std::setprecision(3) << max_abs_err
             << " max_u_f=" << max_u_f << " max_V_s=" << max_V_s << "\n";
    }
    return 0;
}
