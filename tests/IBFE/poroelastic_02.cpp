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

// Verification of Darcy slip scaling F_ref/(J*xi), discrete solid-fluid
// momentum and virial balance, bulk-only force isolation, single Eulerian
// force spreading, and contact-normal filtering in 2D and 3D.

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>

#include <tbox/MemoryDatabase.h>

#include <libmesh/boundary_info.h>
#include <libmesh/dof_map.h>
#include <libmesh/elem.h>
#include <libmesh/equation_systems.h>
#include <libmesh/explicit_system.h>
#include <libmesh/fe_base.h>
#include <libmesh/mesh.h>
#include <libmesh/mesh_generation.h>
#include <libmesh/node.h>
#include <libmesh/numeric_vector.h>
#include <libmesh/quadrature.h>
#include <libmesh/replicated_mesh.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <HierarchySideDataOpsReal.h>
#include <IBFEPoroelasticity.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <SAMRAI_config.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideIndex.h>
#include <SideVariable.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <ibamr/app_namespaces.h>

namespace
{
using namespace IBAMR::FEPoroelasticity;

struct LoadCtx
{
    double lambda_stretch = 0.85;
    double p0 = 2.5;
    double p_const = 1.2;
    double body_force_y = 0.0;
    double surface_pressure = 0.0;
};

void
coord_mapping(libMesh::Point& x_out, const libMesh::Point& X_ref, void* const ctx)
{
    const auto* c = static_cast<const LoadCtx*>(ctx);
    const std::array<double, 3> center = { 6.0, 5.0, 6.0 };
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        x_out(d) = center[d] + c->lambda_stretch * (X_ref(d) - center[d]);
    }
}

void
test_pk1_stress_fcn(TensorValue<double>& PP,
                    const TensorValue<double>& /*FF*/,
                    const libMesh::Point& /*x*/,
                    const libMesh::Point& X,
                    Elem* const /*elem*/,
                    const std::vector<const std::vector<double>*>& /*var_data*/,
                    const std::vector<const std::vector<VectorValue<double>>*>& /*grad_var_data*/,
                    double /*time*/,
                    void* const ctx)
{
    const auto* c = static_cast<const LoadCtx*>(ctx);
    PP.zero();
    PP(0, 0) = -c->p0 * (X(0) - 6.0) + c->p_const;
    for (unsigned int d = 1; d < NDIM; ++d)
    {
        PP(d, d) = c->p_const;
    }
}

void
test_body_force_fcn(VectorValue<double>& F,
                    const TensorValue<double>& /*FF*/,
                    const libMesh::Point& /*x*/,
                    const libMesh::Point& /*X*/,
                    Elem* const /*elem*/,
                    const std::vector<const std::vector<double>*>& /*var_data*/,
                    const std::vector<const std::vector<VectorValue<double>>*>& /*grad_var_data*/,
                    double /*time*/,
                    void* const ctx)
{
    const auto* c = static_cast<const LoadCtx*>(ctx);
    F.zero();
    F(1) = c->body_force_y;
}

void
test_surface_force_fcn(VectorValue<double>& F_s,
                       const VectorValue<double>& n,
                       const VectorValue<double>& /*N*/,
                       const TensorValue<double>& /*FF*/,
                       const libMesh::Point& /*x*/,
                       const libMesh::Point& /*X*/,
                       Elem* const /*elem*/,
                       const unsigned short int /*side*/,
                       const std::vector<const std::vector<double>*>& /*var_data*/,
                       const std::vector<const std::vector<VectorValue<double>>*>& /*grad_var_data*/,
                       double /*time*/,
                       void* const ctx)
{
    const auto* c = static_cast<const LoadCtx*>(ctx);
    F_s = c->surface_pressure * n;
}

std::vector<std::array<double, 3>>
extract_global_nodal_vector(const libMesh::MeshBase& mesh,
                            const libMesh::System& sys,
                            const libMesh::NumericVector<double>& vec)
{
    const unsigned int snum = sys.number();
    const libMesh::processor_id_type my_pid = mesh.processor_id();
    const std::size_t n_nodes = mesh.n_nodes();
    std::vector<double> flat(3 * n_nodes, 0.0);
    for (const auto* nd : mesh.node_ptr_range())
    {
        if (nd->processor_id() != my_pid)
        {
            continue;
        }
        const std::size_t nid = nd->id();
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            if (nd->n_comp(snum, d) > 0)
            {
                flat[3 * nid + d] = vec(nd->dof_number(snum, d, 0));
            }
        }
    }
    IBTK::IBTK_MPI::sumReduction(flat.data(), static_cast<int>(flat.size()));
    std::vector<std::array<double, 3>> out(n_nodes);
    for (std::size_t i = 0; i < n_nodes; ++i)
    {
        out[i] = { flat[3 * i + 0], flat[3 * i + 1], flat[3 * i + 2] };
    }
    return out;
}

std::pair<std::array<double, 3>, double>
integrate_reference_moments(const libMesh::MeshBase& mesh,
                            const libMesh::System& F_sys,
                            const libMesh::NumericVector<double>& F_vec,
                            const libMesh::System& X_sys,
                            const libMesh::NumericVector<double>& X_vec)
{
    const libMesh::DofMap& dof_map = F_sys.get_dof_map();
    const libMesh::FEType fe_type = dof_map.variable_type(0);
    const unsigned int f_snum = F_sys.number();
    const unsigned int x_snum = X_sys.number();
    std::unique_ptr<libMesh::QBase> qrule = libMesh::QBase::build(libMesh::QGAUSS, NDIM, libMesh::FIFTH);
    std::unique_ptr<libMesh::FEBase> fe = libMesh::FEBase::build(NDIM, fe_type);
    fe->attach_quadrature_rule(qrule.get());
    const std::vector<double>& JxW = fe->get_JxW();
    const std::vector<std::vector<double>>& phi = fe->get_phi();

    std::array<double, 3> int_f = { 0.0, 0.0, 0.0 };
    double virial = 0.0;
    for (auto it = mesh.active_local_elements_begin(); it != mesh.active_local_elements_end(); ++it)
    {
        const libMesh::Elem* const elem = *it;
        fe->reinit(elem);
        for (unsigned int qp = 0; qp < qrule->n_points(); ++qp)
        {
            std::array<double, 3> f_qp = { 0.0, 0.0, 0.0 };
            std::array<double, 3> x_qp = { 0.0, 0.0, 0.0 };
            for (std::size_t k = 0; k < phi.size(); ++k)
            {
                const libMesh::Node* const nd = elem->node_ptr(static_cast<unsigned int>(k));
                const double phik = phi[k][qp];
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    f_qp[d] += F_vec(nd->dof_number(f_snum, d, 0)) * phik;
                    x_qp[d] += X_vec(nd->dof_number(x_snum, d, 0)) * phik;
                }
            }
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                int_f[d] += f_qp[d] * JxW[qp];
                virial += x_qp[d] * f_qp[d] * JxW[qp];
            }
        }
    }
    IBTK::IBTK_MPI::sumReduction(int_f.data(), 3);
    virial = IBTK::IBTK_MPI::sumReduction(virial);
    return { int_f, virial };
}

std::pair<std::array<double, 3>, double>
integrate_eulerian_side_moments(const Pointer<PatchHierarchy<NDIM>>& hierarchy, const int f_idx)
{
    std::array<double, 3> sum_f = { 0.0, 0.0, 0.0 };
    double virial = 0.0;
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            const double* dx = pgeom->getDx();
            const double* x_lo = pgeom->getXLower();
            const Box<NDIM>& pbox = patch->getBox();
            double dV = 1.0;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                dV *= dx[d];
            }
            Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_idx);
            for (int axis = 0; axis < NDIM; ++axis)
            {
                const Box<NDIM> sbox = SideGeometry<NDIM>::toSideBox(pbox, axis);
                for (Box<NDIM>::Iterator si(sbox); si; si++)
                {
                    const SideIndex<NDIM> idx(si(), axis, 0);
                    double weight = 1.0;
                    if (si()(axis) == pbox.upper(axis) + 1 || si()(axis) == pbox.lower(axis))
                    {
                        weight = 0.5;
                    }
                    const double fv = (*f_data)(idx)*dV * weight;
                    const double coord = x_lo[axis] + (static_cast<double>(si()(axis) - pbox.lower(axis))) * dx[axis];
                    sum_f[axis] += fv;
                    virial += coord * fv;
                }
            }
        }
    }
    IBTK::IBTK_MPI::sumReduction(sum_f.data(), 3);
    virial = IBTK::IBTK_MPI::sumReduction(virial);
    return { sum_f, virial };
}
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    const LibMeshInit& init = ibtk_init.getLibMeshInit();

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "poroelastic_02.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        const bool poro_enabled = input_db->getBool("POROELASTIC_ENABLED");
        const double xi_drag = input_db->getDouble("XI_DRAG");
        const bool remove_normal_slip = input_db->getBool("REMOVE_NORMAL_SLIP_ON_CONTACT");
        const bool clamp_bottom = input_db->getBool("CLAMP_BOTTOM");
        const double lambda_stretch = input_db->getDouble("LAMBDA_STRETCH");
        const double body_force_y = input_db->getDouble("BODY_FORCE_Y");
        const double surface_pressure = input_db->getDouble("SURFACE_PRESSURE");
        const double u_eul_0 = input_db->getDouble("U_EUL_0");
        const double u_eul_1 = input_db->getDouble("U_EUL_1");
#if (NDIM == 3)
        const double u_eul_2 = input_db->getDouble("U_EUL_2");
#endif

        Mesh mesh(init.comm(), NDIM);
#if (NDIM == 2)
        MeshTools::Generation::build_square(mesh, 2, 2, 5.0, 7.0, 5.0, 7.0, TRI6);
#else
        MeshTools::Generation::build_cube(mesh, 2, 2, 2, 5.0, 7.0, 5.0, 7.0, 5.0, 7.0, TET10);
#endif
        if (clamp_bottom)
        {
            const double tol = 1.0e-9;
            auto& bi = mesh.get_boundary_info();
            for (auto* elem : mesh.element_ptr_range())
            {
                for (unsigned int side = 0; side < elem->n_sides(); ++side)
                {
                    const auto side_id = static_cast<unsigned short int>(side);
                    if (elem->neighbor_ptr(side_id) != nullptr)
                    {
                        continue;
                    }
                    const auto side_elem = elem->build_side_ptr(side_id);
                    if (std::abs(side_elem->vertex_average()(1) - 5.0) < tol)
                    {
                        bi.add_side(elem, side_id, IBTK::FEDataManager::ZERO_DISPLACEMENT_XYZ_BDRY_ID);
                    }
                }
            }
        }
        mesh.prepare_for_use();

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<INSHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<PoroelasticIBFEMethod> ib_method_ops = new PoroelasticIBFEMethod(
            "IBFEMethod",
            app_initializer->getComponentDatabase("IBFEMethod"),
            &mesh,
            app_initializer->getComponentDatabase("GriddingAlgorithm")->getInteger("max_levels"),
            /*register_for_restart*/ false);

        PoroelasticParameters poro;
        poro.enabled = poro_enabled;
        poro.xi_drag = xi_drag;
        poro.G_shear = 0.25;
        poro.nu_d = 0.30;
        poro.K_d = compute_drained_bulk_modulus(poro.G_shear, poro.nu_d, NDIM);
        poro.M_oed = compute_oedometric_modulus(poro.G_shear, poro.K_d, NDIM);
        poro.remove_normal_slip_on_contact = remove_normal_slip;
        ib_method_ops->setPoroelasticParameters(poro, 0);

        const double y_top_contact = 5.0 + lambda_stretch * 2.0;
        if (remove_normal_slip)
        {
            PoroelasticIBFEMethod::ContactNormalCallback cb =
                [y_top_contact](
                    const libMesh::Point& x_cur, double /*data_time*/, libMesh::VectorValue<double>& n_hat_out) -> bool
            {
                if (x_cur(1) >= y_top_contact - 0.15)
                {
                    n_hat_out = libMesh::VectorValue<double>(0.0, -1.0, 0.0);
                    return true;
                }
                return false;
            };
            ib_method_ops->setContactNormalCallback(cb, 0);
        }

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

        LoadCtx load_ctx{ lambda_stretch, 2.5, 1.2, body_force_y, surface_pressure };
        ib_method_ops->registerInitialCoordinateMappingFunction(
            IBFEMethod::CoordinateMappingFcnData(coord_mapping, &load_ctx));
        ib_method_ops->registerPK1StressFunction(
            IBFEMethod::PK1StressFcnData(test_pk1_stress_fcn, {}, &load_ctx, QGAUSS, SECOND));
        ib_method_ops->registerLagBodyForceFunction(
            IBFEMethod::LagBodyForceFcnData(test_body_force_fcn, {}, &load_ctx));
        ib_method_ops->registerLagSurfaceForceFunction(
            IBFEMethod::LagSurfaceForceFcnData(test_surface_force_fcn, {}, &load_ctx));

        ib_method_ops->initializeFEEquationSystems();
        ib_method_ops->initializeFEData();
        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);

        ib_method_ops->preprocessIntegrateData(0.0, 0.01, 1);
        ib_method_ops->computeLagrangianForce(0.0);

        auto* var_db = VariableDatabase<NDIM>::getDatabase();
        const int u_eul_idx = var_db->registerVariableAndContext(
            navier_stokes_integrator->getVelocityVariable(), var_db->getContext("PORO_U_TEST"), IntVector<NDIM>(3));
        Pointer<SideVariable<NDIM, double>> f_var = new SideVariable<NDIM, double>("f_poro_test", 1);
        const int f_eul_idx =
            var_db->registerVariableAndContext(f_var, var_db->getContext("PORO_F_TEST"), IntVector<NDIM>(3));

        patch_hierarchy->getPatchLevel(0)->allocatePatchData(u_eul_idx, 0.0);
        patch_hierarchy->getPatchLevel(0)->allocatePatchData(f_eul_idx, 0.0);
        HierarchySideDataOpsReal<NDIM, double> hier_ops(patch_hierarchy, 0, 0);
        hier_ops.setToScalar(f_eul_idx, 0.0, /*interior_only*/ false);

        std::array<double, 3> u_vals = { u_eul_0, u_eul_1, 0.0 };
#if (NDIM == 3)
        u_vals[2] = u_eul_2;
#endif
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(0);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_eul_idx);
                const Box<NDIM>& gbox = u_data->getGhostBox();
                for (int axis = 0; axis < NDIM; ++axis)
                {
                    const Box<NDIM> sbox = SideGeometry<NDIM>::toSideBox(gbox, axis);
                    for (Box<NDIM>::Iterator si(sbox); si; si++)
                    {
                        (*u_data)(SideIndex<NDIM>(si(), axis, 0)) = u_vals[axis];
                    }
                }
            }
        }

        EquationSystems* es = ib_method_ops->getFEDataManager()->getEquationSystems();
        const auto& U_sys = es->get_system<ExplicitSystem>(ib_method_ops->getVelocitySystemName());
        const auto& F_sys = es->get_system<ExplicitSystem>(ib_method_ops->getForceSystemName());
        const auto& X_sys = es->get_system<ExplicitSystem>(ib_method_ops->getCurrentCoordinatesSystemName());

        ib_method_ops->IBFEMethod::interpolateVelocity(u_eul_idx, {}, {}, 0.0);
        const auto u_interp = extract_global_nodal_vector(mesh, U_sys, *U_sys.current_local_solution);

        ib_method_ops->interpolateVelocity(u_eul_idx, {}, {}, 0.0);
        const auto U_total = extract_global_nodal_vector(mesh, U_sys, *U_sys.current_local_solution);
        const auto F_total = extract_global_nodal_vector(mesh, F_sys, *F_sys.current_local_solution);
        const auto X_cur_g = extract_global_nodal_vector(mesh, X_sys, *X_sys.current_local_solution);

        ib_method_ops->spreadForce(f_eul_idx, nullptr, {}, 0.0);
        const auto [int_f_tot, vir_tot] = integrate_reference_moments(
            mesh, F_sys, *F_sys.current_local_solution, X_sys, *X_sys.current_local_solution);
        const auto [int_f_eul, vir_eul] = integrate_eulerian_side_moments(patch_hierarchy, f_eul_idx);

        double max_eul_force_diff = 0.0;
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            max_eul_force_diff = std::max(max_eul_force_diff, std::abs(int_f_eul[d] - int_f_tot[d]));
        }
        const double rel_eul_force_diff = max_eul_force_diff / std::max(1.0, std::abs(vir_tot));
        const double rel_eul_virial_diff = std::abs(vir_eul - vir_tot) / std::max(1.0, std::abs(vir_tot));
        if (!(rel_eul_force_diff <= 1.0e-11))
        {
            TBOX_ERROR("Eulerian force spread integral mismatch rel=" << rel_eul_force_diff << "\n");
        }
        if (!(rel_eul_virial_diff <= 1.0e-3))
        {
            TBOX_ERROR("Eulerian force spread virial mismatch rel=" << rel_eul_virial_diff << "\n");
        }

        const double J_exact = std::pow(lambda_stretch, static_cast<int>(NDIM));
        double max_slip_norm = 0.0;
        double max_slip_formula_err = 0.0;
        double max_bulk_vs_total_diff = 0.0;
        double max_top_normal_slip = 0.0;
        double max_top_tangential_slip = 0.0;
        double max_bottom_u = 0.0;
        double rel_drag_balance = 0.0;
        double rel_virial_balance = 0.0;

        for (const auto* nd : mesh.node_ptr_range())
        {
            const std::size_t nid = nd->id();
            double slip2 = 0.0;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                const double dv = U_total[nid][d] - u_interp[nid][d];
                slip2 += dv * dv;
            }
            max_slip_norm = std::max(max_slip_norm, std::sqrt(slip2));
            if (std::abs((*nd)(1) - 7.0) <= 1.0e-9)
            {
                max_top_normal_slip = std::max(max_top_normal_slip, std::abs(U_total[nid][1] - u_interp[nid][1]));
                max_top_tangential_slip =
                    std::max(max_top_tangential_slip, std::abs(U_total[nid][0] - u_interp[nid][0]));
            }
            if (std::abs((*nd)(1) - 5.0) <= 1.0e-9)
            {
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    max_bottom_u = std::max(max_bottom_u, std::abs(U_total[nid][d]));
                }
            }
        }

        if (poro_enabled)
        {
            const auto& cache = ib_method_ops->getPoroelasticForceCache(0);
            TBOX_ASSERT(cache.valid && cache.F_ref_bulk && cache.V_slip_sol);
            const auto F_bulk = extract_global_nodal_vector(mesh, F_sys, *cache.F_ref_bulk);
            const auto V_slip = extract_global_nodal_vector(mesh, U_sys, *cache.V_slip_sol);

            for (const auto* nd : mesh.node_ptr_range())
            {
                const std::size_t nid = nd->id();
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    max_bulk_vs_total_diff =
                        std::max(max_bulk_vs_total_diff, std::abs(F_total[nid][d] - F_bulk[nid][d]));
                }
                const bool on_clamped = clamp_bottom && (std::abs((*nd)(1) - 5.0) <= 1.0e-9);
                const bool on_contact = remove_normal_slip && (X_cur_g[nid][1] >= y_top_contact - 0.15);
                if (!on_clamped && !on_contact)
                {
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        max_slip_formula_err = std::max(
                            max_slip_formula_err, std::abs(V_slip[nid][d] - F_bulk[nid][d] / (J_exact * xi_drag)));
                    }
                }
            }

            if (!remove_normal_slip && !clamp_bottom)
            {
                const auto [int_f_bulk, vir_bulk] =
                    integrate_reference_moments(mesh, F_sys, *cache.F_ref_bulk, X_sys, *X_sys.current_local_solution);
                const auto [int_v, vir_v] =
                    integrate_reference_moments(mesh, U_sys, *cache.V_slip_sol, X_sys, *X_sys.current_local_solution);
                const double drag_scale = J_exact * xi_drag;
                double max_bal = 0.0;
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    max_bal = std::max(max_bal, std::abs(int_f_bulk[d] - drag_scale * int_v[d]));
                }
                rel_drag_balance = max_bal / std::max(1.0, std::abs(vir_bulk));
                rel_virial_balance = std::abs(vir_bulk - drag_scale * vir_v) / std::max(1.0, std::abs(vir_bulk));
                if (!(rel_drag_balance <= 1.0e-11) || !(rel_virial_balance <= 1.0e-11))
                {
                    TBOX_ERROR("Momentum/virial balance failed: drag=" << rel_drag_balance
                                                                       << " virial=" << rel_virial_balance << "\n");
                }
            }

            if (!(max_slip_formula_err <= 1.0e-11))
            {
                TBOX_ERROR("Slip formula error=" << max_slip_formula_err << "\n");
            }
            if (remove_normal_slip && !(max_top_normal_slip <= 1.0e-12))
            {
                TBOX_ERROR("Normal contact slip not removed: " << max_top_normal_slip << "\n");
            }
            if (remove_normal_slip && !(max_top_tangential_slip > 1.0e-4))
            {
                TBOX_ERROR("Tangential contact slip unexpectedly vanished\n");
            }
            if (clamp_bottom && !(max_bottom_u <= 1.0e-14))
            {
                TBOX_ERROR("Clamped base velocity non-zero: " << max_bottom_u << "\n");
            }
        }
        else if (!(max_slip_norm <= 1.0e-14))
        {
            TBOX_ERROR("Disabled poroelasticity produced non-zero slip=" << max_slip_norm << "\n");
        }

        if (IBTK_MPI::getRank() == 0)
        {
            const auto clamp_zero = [](const double val) { return (val < 1.0e-11) ? 0.0 : val; };
            std::ostringstream oss;
            oss << "ndim = " << NDIM << "\n"
                << "poroelastic_enabled = " << (poro_enabled ? 1 : 0) << "\n"
                << "remove_normal_slip = " << (remove_normal_slip ? 1 : 0) << "\n"
                << "clamp_bottom = " << (clamp_bottom ? 1 : 0) << "\n"
                << std::fixed << std::setprecision(6) << "J_exact = " << J_exact << "\n"
                << std::scientific << std::setprecision(5) << "max_slip_norm = " << clamp_zero(max_slip_norm) << "\n"
                << "max_bulk_vs_total_diff = " << clamp_zero(max_bulk_vs_total_diff) << "\n"
                << "max_slip_formula_err = " << clamp_zero(max_slip_formula_err) << "\n"
                << "rel_drag_balance = " << clamp_zero(rel_drag_balance) << "\n"
                << "rel_virial_balance = " << clamp_zero(rel_virial_balance) << "\n"
                << "max_top_normal_slip = " << clamp_zero(max_top_normal_slip) << "\n"
                << "max_top_tangential_slip = " << clamp_zero(max_top_tangential_slip) << "\n"
                << "max_bottom_u = " << clamp_zero(max_bottom_u) << "\n";
            plog << oss.str();
        }
    }
    return 0;
}
