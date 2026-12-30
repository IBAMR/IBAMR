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

// Test 3D two-correction near-contact velocity interpolation in IIMethod
// (Facci, Sun, and Griffith, J. Comput. Phys. 567 (2026) 115303).

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IIMethod.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/muParserCartGridFunction.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <libmesh/dof_map.h>
#include <libmesh/equation_systems.h>
#include <libmesh/face_quad4.h>
#include <libmesh/face_tri3.h>
#include <libmesh/libmesh_version.h>
#include <libmesh/mesh.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <LoadBalancer.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <memory>
#include <string>
#include <vector>

#include "../tests.h"

#include <ibamr/app_namespaces.h>

namespace
{
struct PenaltyData
{
    double kappa = 0.0;
    double eta = 0.0;
    double v_x = 0.0;
    double v_y = 0.0;
    double v_z = 0.0;
    double omega = 0.0;
    double dt = 0.0;
    bool use_direct_forcing = false;
};

inline void
set_elem_node(Elem* const elem, const unsigned int k, Node* const node)
{
#if LIBMESH_VERSION_LESS_THAN(1, 9, 0)
    elem->set_node(k) = node;
#else
    elem->set_node(k, node);
#endif
}

void
plate_force_fcn(VectorValue<double>& F,
                const VectorValue<double>& /*n*/,
                const VectorValue<double>& /*N*/,
                const TensorValue<double>& /*FF*/,
                const libMesh::Point& x,
                const libMesh::Point& X,
                Elem* const /*elem*/,
                const unsigned short /*side*/,
                const std::vector<const std::vector<double>*>& var_data,
                const std::vector<const std::vector<VectorValue<double>>*>& /*grad_var_data*/,
                const double time,
                void* ctx)
{
    const auto* const data = static_cast<const PenaltyData*>(ctx);
    const std::vector<double>& U = *var_data[0];
    const libMesh::Point xi(X(0) + data->v_x * time, X(1) + data->v_y * time, X(2) + data->v_z * time);
    std::array<double, 3> chi_curr = { { x(0), x(1), x(2) } };
    if (data->use_direct_forcing && var_data.size() > 1)
    {
        const std::vector<double>& chi = *var_data[1];
        for (unsigned int d = 0; d < 3; ++d)
        {
            chi_curr[d] = chi[d] + 0.5 * data->dt * U[d];
        }
    }
    const std::array<double, 3> v_target = { { data->v_x, data->v_y, data->v_z } };
    for (unsigned int d = 0; d < 3; ++d)
    {
        F(d) = data->kappa * (xi(d) - chi_curr[d]) + data->eta * (v_target[d] - U[d]);
    }
}

void
rotating_cylinder_force_fcn(VectorValue<double>& F,
                            const VectorValue<double>& /*n*/,
                            const VectorValue<double>& /*N*/,
                            const TensorValue<double>& /*FF*/,
                            const libMesh::Point& x,
                            const libMesh::Point& X,
                            Elem* const /*elem*/,
                            const unsigned short /*side*/,
                            const std::vector<const std::vector<double>*>& var_data,
                            const std::vector<const std::vector<VectorValue<double>>*>& /*grad_var_data*/,
                            const double time,
                            void* ctx)
{
    const auto* const data = static_cast<const PenaltyData*>(ctx);
    const std::vector<double>& U = *var_data[0];
    const double th = data->omega * time;
    const double c = std::cos(th);
    const double s = std::sin(th);
    const double xi_x = X(0) * c - X(1) * s;
    const double xi_y = X(0) * s + X(1) * c;
    const double xi_z = X(2);
    const double v_x = -data->omega * xi_y;
    const double v_y = data->omega * xi_x;
    F(0) = data->kappa * (xi_x - x(0)) + data->eta * (v_x - U[0]);
    F(1) = data->kappa * (xi_y - x(1)) + data->eta * (v_y - U[1]);
    F(2) = data->kappa * (xi_z - x(2)) - data->eta * U[2];
}

double
shearing_plates_exact_u(const double z, const double L, const double gap, const double u_lo, const double u_hi)
{
    const double half_gap = 0.5 * gap;
    const double half_L = 0.5 * L;
    if (std::abs(z) <= half_gap)
    {
        return u_lo + ((z + half_gap) / gap) * (u_hi - u_lo);
    }
    if (z < -half_gap)
    {
        return u_lo * (z + half_L) / (half_L - half_gap);
    }
    return u_hi * (half_L - z) / (half_L - half_gap);
}

void
concentric_exact_vel(const double x,
                     const double y,
                     const double r1,
                     const double r2,
                     const double omega,
                     double& u,
                     double& v)
{
    const double r = std::hypot(x, y);
    if (r <= r1)
    {
        u = -omega * y;
        v = omega * x;
        return;
    }
    if (r >= r2)
    {
        u = 0.0;
        v = 0.0;
        return;
    }
    const double denom = r2 * r2 - r1 * r1;
    const double A = -omega * r1 * r1 / denom;
    const double B = omega * r1 * r1 * r2 * r2 / denom;
    const double factor = A + B / (r * r);
    u = -y * factor;
    v = x * factor;
}

void
build_plate_mesh_3d(Mesh& mesh,
                    const double lo,
                    const double up,
                    const double z_pos,
                    const int n_elems,
                    const bool flip_normal)
{
    const double ds = (up - lo) / static_cast<double>(n_elems);
    const int n_nodes_1d = n_elems + 1;
    mesh.reserve_nodes(n_nodes_1d * n_nodes_1d);
    mesh.reserve_elem(2 * n_elems * n_elems);
    for (int j = 0; j < n_nodes_1d; ++j)
    {
        const double y = lo + static_cast<double>(j) * ds;
        for (int i = 0; i < n_nodes_1d; ++i)
        {
            const double x = lo + static_cast<double>(i) * ds;
            mesh.add_point(libMesh::Point(x, y, z_pos), static_cast<dof_id_type>(j * n_nodes_1d + i));
        }
    }
    for (int j = 0; j < n_elems; ++j)
    {
        for (int i = 0; i < n_elems; ++i)
        {
            const auto n00 = static_cast<dof_id_type>(j * n_nodes_1d + i);
            const auto n10 = static_cast<dof_id_type>(j * n_nodes_1d + (i + 1));
            const auto n01 = static_cast<dof_id_type>((j + 1) * n_nodes_1d + i);
            const auto n11 = static_cast<dof_id_type>((j + 1) * n_nodes_1d + (i + 1));
            Elem* e0 = mesh.add_elem(new Tri3);
            Elem* e1 = mesh.add_elem(new Tri3);
            const std::array<dof_id_type, 3> ids0 = flip_normal ? std::array<dof_id_type, 3>{ { n00, n11, n10 } } :
                                                                  std::array<dof_id_type, 3>{ { n00, n10, n11 } };
            const std::array<dof_id_type, 3> ids1 = flip_normal ? std::array<dof_id_type, 3>{ { n00, n01, n11 } } :
                                                                  std::array<dof_id_type, 3>{ { n00, n11, n01 } };
            for (unsigned int k = 0; k < 3; ++k)
            {
                set_elem_node(e0, k, mesh.node_ptr(ids0[k]));
                set_elem_node(e1, k, mesh.node_ptr(ids1[k]));
            }
        }
    }
    mesh.prepare_for_use();
}

void
build_cylinder_mesh_3d(Mesh& mesh,
                       const double cx,
                       const double cy,
                       const double z_lo,
                       const double z_up,
                       const double radius,
                       const int n_theta,
                       const int n_z,
                       const bool flip_normal)
{
    const double dz = (z_up - z_lo) / static_cast<double>(n_z);
    mesh.reserve_nodes((n_z + 1) * n_theta);
    mesh.reserve_elem(n_z * n_theta);
    for (int j = 0; j <= n_z; ++j)
    {
        const double z = z_lo + static_cast<double>(j) * dz;
        for (int i = 0; i < n_theta; ++i)
        {
            const double th = 2.0 * M_PI * static_cast<double>(i) / static_cast<double>(n_theta);
            mesh.add_point(libMesh::Point(cx + radius * std::cos(th), cy + radius * std::sin(th), z),
                           static_cast<dof_id_type>(j * n_theta + i));
        }
    }
    for (int j = 0; j < n_z; ++j)
    {
        for (int i = 0; i < n_theta; ++i)
        {
            const int i_next = (i + 1) % n_theta;
            const auto n00 = static_cast<dof_id_type>(j * n_theta + i);
            const auto n10 = static_cast<dof_id_type>(j * n_theta + i_next);
            const auto n01 = static_cast<dof_id_type>((j + 1) * n_theta + i);
            const auto n11 = static_cast<dof_id_type>((j + 1) * n_theta + i_next);
            Elem* elem = mesh.add_elem(new Quad4);
            const std::array<dof_id_type, 4> ids = flip_normal ? std::array<dof_id_type, 4>{ { n00, n01, n11, n10 } } :
                                                                 std::array<dof_id_type, 4>{ { n00, n10, n11, n01 } };
            for (unsigned int k = 0; k < 4; ++k)
            {
                set_elem_node(elem, k, mesh.node_ptr(ids[k]));
            }
        }
    }
    mesh.prepare_for_use();
}
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit init(argc, argv);
    Logger::getInstance()->setAbortAppender(new TestAppender());
    PetscOptionsSetValue(nullptr, "-ksp_rtol", "1e-16");
    PetscOptionsSetValue(nullptr, "-stokes_ksp_rtol", "1e-10");
    PetscOptionsSetValue(nullptr, "-stokes_ksp_atol", "1e-12");

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "IB.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        const std::string test_mode = input_db->getString("TEST_MODE");

        const double L = input_db->getDouble("L");
        const double dx = input_db->getDouble("DX");
        const double mfac = input_db->getDouble("MFAC");
        const double ds = mfac * dx;
        const double dt_init = input_db->getDouble("DT");
        const bool use_direct_forcing =
            app_initializer->getComponentDatabase("IIMethod")->getBoolWithDefault("use_direct_forcing", false);

        std::vector<std::unique_ptr<Mesh>> owned_meshes;
        std::vector<MeshBase*> meshes;
        std::vector<PenaltyData> penalty_data;

        if (test_mode == "SHEARING_PLATES")
        {
            const double gap = input_db->getDouble("GAP");
            const double u_lo = input_db->getDouble("U_LOWER");
            const double u_hi = input_db->getDouble("U_UPPER");
            const double kappa = input_db->getDouble("KAPPA_S");
            const double eta = input_db->getDouble("ETA_S");
            const int n_elems = static_cast<int>(std::ceil(L / ds));
            owned_meshes.push_back(std::make_unique<Mesh>(init.getLibMeshInit().comm(), 2));
            owned_meshes.push_back(std::make_unique<Mesh>(init.getLibMeshInit().comm(), 2));
            build_plate_mesh_3d(*owned_meshes[0], -0.5 * L, 0.5 * L, -0.5 * gap, n_elems, true);
            build_plate_mesh_3d(*owned_meshes[1], -0.5 * L, 0.5 * L, 0.5 * gap, n_elems, false);
            meshes = { owned_meshes[0].get(), owned_meshes[1].get() };
            penalty_data = { PenaltyData{ kappa, eta, u_lo, 0.0, 0.0, 0.0, dt_init, use_direct_forcing },
                             PenaltyData{ kappa, eta, u_hi, 0.0, 0.0, 0.0, dt_init, use_direct_forcing } };
        }
        else if (test_mode == "CONCENTRIC_CYLINDERS")
        {
            const double r1 = input_db->getDouble("R1");
            const double r2 = input_db->getDouble("R2");
            const double omega1 = input_db->getDouble("OMEGA1");
            const double kappa = input_db->getDouble("KAPPA_S");
            const double eta = input_db->getDouble("ETA_S");
            const int n_theta1 = static_cast<int>(std::ceil(2.0 * M_PI * r1 / ds));
            const int n_theta2 = static_cast<int>(std::ceil(2.0 * M_PI * r2 / ds));
            const int n_z = static_cast<int>(std::ceil(L / ds));
            owned_meshes.push_back(std::make_unique<Mesh>(init.getLibMeshInit().comm(), 2));
            owned_meshes.push_back(std::make_unique<Mesh>(init.getLibMeshInit().comm(), 2));
            build_cylinder_mesh_3d(*owned_meshes[0], 0.0, 0.0, -0.5 * L, 0.5 * L, r1, n_theta1, n_z, false);
            build_cylinder_mesh_3d(*owned_meshes[1], 0.0, 0.0, -0.5 * L, 0.5 * L, r2, n_theta2, n_z, true);
            meshes = { owned_meshes[0].get(), owned_meshes[1].get() };
            penalty_data = { PenaltyData{ kappa, eta, 0.0, 0.0, 0.0, omega1, dt_init, false },
                             PenaltyData{ kappa, eta, 0.0, 0.0, 0.0, 0.0, dt_init, false } };
        }
        else
        {
            TBOX_ERROR("Unknown TEST_MODE: " << test_mode << "\n");
        }

        Pointer<INSHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<IIMethod> iim_method =
            new IIMethod("IIMethod",
                         app_initializer->getComponentDatabase("IIMethod"),
                         meshes,
                         app_initializer->getComponentDatabase("GriddingAlgorithm")->getInteger("max_levels"));
        Pointer<IBHierarchyIntegrator> time_integrator =
            new IBExplicitHierarchyIntegrator("IBHierarchyIntegrator",
                                              app_initializer->getComponentDatabase("IBHierarchyIntegrator"),
                                              iim_method,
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

        iim_method->initializeFEEquationSystems();
        const bool track_chi = (test_mode == "SHEARING_PLATES") && use_direct_forcing;
        if (track_chi)
        {
            for (unsigned int part = 0; part < meshes.size(); ++part)
            {
                EquationSystems* es = iim_method->getFEDataManager(part)->getEquationSystems();
                System& chi_sys = es->add_system<System>("CHI_TRACKED");
                chi_sys.add_variable("chi_0", FIRST, LAGRANGE);
                chi_sys.add_variable("chi_1", FIRST, LAGRANGE);
                chi_sys.add_variable("chi_2", FIRST, LAGRANGE);
            }
        }

        std::vector<int> vars(NDIM);
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            vars[d] = static_cast<int>(d);
        }
        std::vector<SystemData> sys_data = { SystemData(IIMethod::VELOCITY_SYSTEM_NAME, vars) };
        if (track_chi)
        {
            sys_data.emplace_back("CHI_TRACKED", vars);
        }

        for (unsigned int part = 0; part < meshes.size(); ++part)
        {
            IIMethod::LagSurfaceForceFcnData fcn_data(
                (test_mode == "CONCENTRIC_CYLINDERS" ? rotating_cylinder_force_fcn : plate_force_fcn),
                sys_data,
                &penalty_data[part]);
            iim_method->registerLagSurfaceForceFunction(fcn_data, part);
        }

        if (input_db->keyExists("VelocityInitialConditions"))
        {
            Pointer<CartGridFunction> u_init = new muParserCartGridFunction(
                "u_init", app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry);
            navier_stokes_integrator->registerVelocityInitialConditions(u_init);
        }

        const IntVector<NDIM>& periodic_shift = grid_geometry->getPeriodicShift();
        std::vector<RobinBcCoefStrategy<NDIM>*> u_bc_coefs(NDIM, nullptr);
        if (periodic_shift.min() == 0)
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                const std::string bc_name = "u_bc_coefs_" + std::to_string(d);
                const std::string bc_db = "VelocityBcCoefs_" + std::to_string(d);
                if (input_db->keyExists(bc_db))
                {
                    u_bc_coefs[d] =
                        new muParserRobinBcCoefs(bc_name, app_initializer->getComponentDatabase(bc_db), grid_geometry);
                }
            }
            navier_stokes_integrator->registerPhysicalBoundaryConditions(u_bc_coefs);
        }

        iim_method->initializeFEData();
        if (track_chi)
        {
            for (unsigned int part = 0; part < meshes.size(); ++part)
            {
                EquationSystems* es = iim_method->getFEDataManager(part)->getEquationSystems();
                System& X_sys = es->get_system(IIMethod::COORDS_SYSTEM_NAME);
                System& chi_sys = es->get_system("CHI_TRACKED");
                *chi_sys.solution = *X_sys.solution;
                chi_sys.solution->close();
                chi_sys.update();
            }
        }
        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);

        const double loop_time_end = time_integrator->getEndTime();
        double loop_time = time_integrator->getIntegratorTime();
        while (!MathUtilities<double>::equalEps(loop_time, loop_time_end) && time_integrator->stepsRemaining())
        {
            const double dt = time_integrator->getMaximumTimeStepSize();
            for (auto& pd : penalty_data)
            {
                pd.dt = dt;
            }
            time_integrator->advanceHierarchy(dt);
            if (track_chi)
            {
                for (unsigned int part = 0; part < meshes.size(); ++part)
                {
                    EquationSystems* es = iim_method->getFEDataManager(part)->getEquationSystems();
                    System& U_sys = es->get_system(IIMethod::VELOCITY_SYSTEM_NAME);
                    System& chi_sys = es->get_system("CHI_TRACKED");
                    chi_sys.solution->add(dt, *U_sys.solution);
                    chi_sys.solution->close();
                    chi_sys.update();
                }
            }
            loop_time += dt;
        }

        const int finest_ln = patch_hierarchy->getFinestLevelNumber();
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(finest_ln);
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        const int u_idx = var_db->mapVariableAndContextToIndex(navier_stokes_integrator->getVelocityVariable(),
                                                               navier_stokes_integrator->getCurrentContext());

        double sum_sq = 0.0;
        double vol = 0.0;
        double max_norm = 0.0;
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            const CellIndex<NDIM>& patch_lower = patch_box.lower();
            const Pointer<CartesianPatchGeometry<NDIM>> patch_geom = patch->getPatchGeometry();
            const double* const x_lo = patch_geom->getXLower();
            const double* const patch_dx = patch_geom->getDx();
            const double dVol = patch_dx[0] * patch_dx[1] * patch_dx[2];
            Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_idx);

            for (int axis = 0; axis < NDIM; ++axis)
            {
                if (test_mode == "SHEARING_PLATES" && axis != 0)
                {
                    continue;
                }
                const Box<NDIM> side_box = SideGeometry<NDIM>::toSideBox(patch_box, axis);
                for (Box<NDIM>::Iterator b(side_box); b; b++)
                {
                    const SideIndex<NDIM> i_s(b(), axis, SideIndex<NDIM>::Lower);
                    if (i_s(axis) == patch_box.upper()(axis) + 1)
                    {
                        continue;
                    }
                    const double px = x_lo[0] + patch_dx[0] * (static_cast<double>(i_s(0) - patch_lower(0)) +
                                                               (axis == 0 ? 0.0 : 0.5));
                    const double py = x_lo[1] + patch_dx[1] * (static_cast<double>(i_s(1) - patch_lower(1)) +
                                                               (axis == 1 ? 0.0 : 0.5));
                    const double pz = x_lo[2] + patch_dx[2] * (static_cast<double>(i_s(2) - patch_lower(2)) +
                                                               (axis == 2 ? 0.0 : 0.5));
                    double ref_val = 0.0;
                    if (test_mode == "SHEARING_PLATES")
                    {
                        ref_val = shearing_plates_exact_u(pz,
                                                          L,
                                                          input_db->getDouble("GAP"),
                                                          input_db->getDouble("U_LOWER"),
                                                          input_db->getDouble("U_UPPER"));
                    }
                    else if (test_mode == "CONCENTRIC_CYLINDERS")
                    {
                        if (axis < 2)
                        {
                            double ux = 0.0;
                            double uy = 0.0;
                            concentric_exact_vel(px,
                                                 py,
                                                 input_db->getDouble("R1"),
                                                 input_db->getDouble("R2"),
                                                 input_db->getDouble("OMEGA1"),
                                                 ux,
                                                 uy);
                            ref_val = (axis == 0) ? ux : uy;
                        }
                    }
                    const double val = std::abs((*u_data)(i_s)-ref_val);
                    sum_sq += val * val * dVol;
                    vol += dVol;
                    max_norm = std::max(max_norm, val);
                }
            }
        }
        IBTK_MPI::sumReduction(sum_sq);
        IBTK_MPI::sumReduction(vol);
        max_norm = IBTK_MPI::maxReduction(max_norm);
        const double l2_norm = (vol > 0.0) ? std::sqrt(sum_sq / vol) : 0.0;

        double eps_x = 0.0;
        for (unsigned int part = 0; part < meshes.size(); ++part)
        {
            EquationSystems* es = iim_method->getFEDataManager(part)->getEquationSystems();
            const MeshBase& mesh = es->get_mesh();
            System& X_sys = es->get_system(IIMethod::COORDS_SYSTEM_NAME);
            const auto& X0_vec = X_sys.get_vector("INITIAL_COORDINATES");
            const auto& x_vec =
                track_chi ? *es->get_system("CHI_TRACKED").current_local_solution : *X_sys.current_local_solution;
            const DofMap& dof_map = X_sys.get_dof_map();
            for (auto it = mesh.local_nodes_begin(); it != mesh.local_nodes_end(); ++it)
            {
                const Node* const node = *it;
                std::vector<dof_id_type> dofs_x, dofs_y, dofs_z;
                dof_map.dof_indices(node, dofs_x, 0);
                dof_map.dof_indices(node, dofs_y, 1);
                dof_map.dof_indices(node, dofs_z, 2);
                const double X0 = X0_vec(dofs_x[0]);
                const double Y0 = X0_vec(dofs_y[0]);
                const double Z0 = X0_vec(dofs_z[0]);
                double xi_x = X0 + penalty_data[part].v_x * loop_time;
                double xi_y = Y0 + penalty_data[part].v_y * loop_time;
                const double xi_z = Z0 + penalty_data[part].v_z * loop_time;
                if (test_mode == "CONCENTRIC_CYLINDERS")
                {
                    const double th = penalty_data[part].omega * loop_time;
                    xi_x = X0 * std::cos(th) - Y0 * std::sin(th);
                    xi_y = X0 * std::sin(th) + Y0 * std::cos(th);
                }
                const double dx_n = xi_x - x_vec(dofs_x[0]);
                const double dy_n = xi_y - x_vec(dofs_y[0]);
                const double dz_n = xi_z - x_vec(dofs_z[0]);
                eps_x = std::max(eps_x, std::sqrt(dx_n * dx_n + dy_n * dy_n + dz_n * dz_n));
            }
        }
        eps_x = IBTK_MPI::maxReduction(eps_x);

        plog << std::setprecision(10) << std::scientific << "t = " << loop_time << " u_L2 = " << l2_norm
             << " u_Linf = " << max_norm << " eps_X = " << eps_x << "\n";

        for (auto* ptr : u_bc_coefs)
        {
            delete ptr;
        }
    }
    return 0;
} // main
