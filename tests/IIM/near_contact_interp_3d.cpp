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
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/StableCentroidPartitioner.h>

#include <libmesh/dof_map.h>
#include <libmesh/equation_systems.h>
#include <libmesh/face_quad4.h>
#include <libmesh/face_quad9.h>
#include <libmesh/face_tri3.h>
#include <libmesh/face_tri6.h>
#include <libmesh/fe_base.h>
#include <libmesh/libmesh_version.h>
#include <libmesh/mesh.h>
#include <libmesh/quadrature_gauss.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <LoadBalancer.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideIndex.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iomanip>
#include <memory>
#include <string>
#include <vector>

#include "../tests.h"

#include <ibamr/app_namespaces.h>

namespace
{
struct ConstantTangentialForceData
{
    libMesh::VectorValue<double> force;
};

void
constant_force_fcn(libMesh::VectorValue<double>& F,
                   const libMesh::VectorValue<double>& /*n*/,
                   const libMesh::VectorValue<double>& /*N*/,
                   const libMesh::TensorValue<double>& /*FF*/,
                   const libMesh::Point& /*x*/,
                   const libMesh::Point& /*X*/,
                   libMesh::Elem* const /*elem*/,
                   const unsigned short int /*side*/,
                   const std::vector<const std::vector<double>*>& /*system_var_data*/,
                   const std::vector<const std::vector<libMesh::VectorValue<double>>*>& /*system_grad_var_data*/,
                   const double /*data_time*/,
                   void* const ctx)
{
    const auto* const data = static_cast<const ConstantTangentialForceData*>(ctx);
    F = data->force;
}

inline void
set_elem_node(Elem* const elem, const unsigned int k, Node* const node)
{
#if LIBMESH_VERSION_LESS_THAN(1, 9, 0)
    elem->set_node(k) = node;
#else
    elem->set_node(k, node);
#endif
}

libMesh::VectorValue<double>
rotate_vec_yx(const libMesh::VectorValue<double>& v, const double ay_rad, const double ax_rad)
{
    const double cy = std::cos(ay_rad);
    const double sy = std::sin(ay_rad);
    const double cx = std::cos(ax_rad);
    const double sx = std::sin(ax_rad);
    const double x1 = cy * v(0) + sy * v(2);
    const double y1 = v(1);
    const double z1 = -sy * v(0) + cy * v(2);
    return libMesh::VectorValue<double>(x1, cx * y1 - sx * z1, sx * y1 + cx * z1);
}

void
build_planar_patch_mesh(Mesh& mesh,
                        const libMesh::Point& center,
                        const libMesh::VectorValue<double>& e_u,
                        const libMesh::VectorValue<double>& e_v,
                        const double half_u,
                        const double half_v,
                        const int nu,
                        const int nv,
                        const std::string& elem_type,
                        const bool flip_normal)
{
    mesh.clear();
    mesh.set_spatial_dimension(NDIM);
    mesh.set_mesh_dimension(2);

    const bool is_quad_elem = (elem_type == "TRI6" || elem_type == "QUAD9");
    const int n_lat_u = is_quad_elem ? (2 * nu + 1) : (nu + 1);
    const int n_lat_v = is_quad_elem ? (2 * nv + 1) : (nv + 1);
    const double du = (2.0 * half_u) / static_cast<double>(n_lat_u - 1);
    const double dv = (2.0 * half_v) / static_cast<double>(n_lat_v - 1);

    std::vector<dof_id_type> lattice_ids(static_cast<std::size_t>(n_lat_u) * static_cast<std::size_t>(n_lat_v),
                                         libMesh::DofObject::invalid_id);
    dof_id_type next_id = 0;
    for (int j = 0; j < n_lat_v; ++j)
    {
        const double v = -half_v + static_cast<double>(j) * dv;
        for (int i = 0; i < n_lat_u; ++i)
        {
            const double u = -half_u + static_cast<double>(i) * du;
            const libMesh::Point p = center + u * e_u + v * e_v;
            lattice_ids[static_cast<std::size_t>(j) * static_cast<std::size_t>(n_lat_u) + static_cast<std::size_t>(i)] =
                next_id;
            mesh.add_point(p, next_id);
            ++next_id;
        }
    }

    const auto node_at = [&](const int i, const int j) -> Node*
    {
        const dof_id_type nid =
            lattice_ids[static_cast<std::size_t>(j) * static_cast<std::size_t>(n_lat_u) + static_cast<std::size_t>(i)];
        return mesh.node_ptr(nid);
    };

    for (int j = 0; j < nv; ++j)
    {
        for (int i = 0; i < nu; ++i)
        {
            if (elem_type == "TRI3")
            {
                const std::array<Node*, 4> c = {
                    { node_at(i, j), node_at(i + 1, j), node_at(i + 1, j + 1), node_at(i, j + 1) }
                };
                Elem* e0 = mesh.add_elem(new Tri3());
                Elem* e1 = mesh.add_elem(new Tri3());
                const std::array<unsigned int, 3> id0 = flip_normal ? std::array<unsigned int, 3>{ { 0, 2, 1 } } :
                                                                      std::array<unsigned int, 3>{ { 0, 1, 2 } };
                const std::array<unsigned int, 3> id1 = flip_normal ? std::array<unsigned int, 3>{ { 0, 3, 2 } } :
                                                                      std::array<unsigned int, 3>{ { 0, 2, 3 } };
                for (unsigned int k = 0; k < 3; ++k)
                {
                    set_elem_node(e0, k, c[id0[k]]);
                    set_elem_node(e1, k, c[id1[k]]);
                }
            }
            else if (elem_type == "QUAD4")
            {
                const std::array<Node*, 4> c = {
                    { node_at(i, j), node_at(i + 1, j), node_at(i + 1, j + 1), node_at(i, j + 1) }
                };
                Elem* e = mesh.add_elem(new Quad4());
                const std::array<unsigned int, 4> ids = flip_normal ? std::array<unsigned int, 4>{ { 0, 3, 2, 1 } } :
                                                                      std::array<unsigned int, 4>{ { 0, 1, 2, 3 } };
                for (unsigned int k = 0; k < 4; ++k)
                {
                    set_elem_node(e, k, c[ids[k]]);
                }
            }
            else if (elem_type == "TRI6")
            {
                const int iu = 2 * i;
                const int jv = 2 * j;
                Elem* e0 = mesh.add_elem(new Tri6());
                Elem* e1 = mesh.add_elem(new Tri6());
                if (!flip_normal)
                {
                    const std::array<Node*, 6> n0 = { { node_at(iu, jv),
                                                        node_at(iu + 2, jv),
                                                        node_at(iu + 2, jv + 2),
                                                        node_at(iu + 1, jv),
                                                        node_at(iu + 2, jv + 1),
                                                        node_at(iu + 1, jv + 1) } };
                    const std::array<Node*, 6> n1 = { { node_at(iu, jv),
                                                        node_at(iu + 2, jv + 2),
                                                        node_at(iu, jv + 2),
                                                        node_at(iu + 1, jv + 1),
                                                        node_at(iu + 1, jv + 2),
                                                        node_at(iu, jv + 1) } };
                    for (unsigned int k = 0; k < 6; ++k)
                    {
                        set_elem_node(e0, k, n0[k]);
                        set_elem_node(e1, k, n1[k]);
                    }
                }
                else
                {
                    const std::array<Node*, 6> n0 = { { node_at(iu, jv),
                                                        node_at(iu + 2, jv + 2),
                                                        node_at(iu + 2, jv),
                                                        node_at(iu + 1, jv + 1),
                                                        node_at(iu + 2, jv + 1),
                                                        node_at(iu + 1, jv) } };
                    const std::array<Node*, 6> n1 = { { node_at(iu, jv),
                                                        node_at(iu, jv + 2),
                                                        node_at(iu + 2, jv + 2),
                                                        node_at(iu, jv + 1),
                                                        node_at(iu + 1, jv + 2),
                                                        node_at(iu + 1, jv + 1) } };
                    for (unsigned int k = 0; k < 6; ++k)
                    {
                        set_elem_node(e0, k, n0[k]);
                        set_elem_node(e1, k, n1[k]);
                    }
                }
            }
            else if (elem_type == "QUAD9")
            {
                const int iu = 2 * i;
                const int jv = 2 * j;
                Elem* e = mesh.add_elem(new Quad9());
                if (!flip_normal)
                {
                    const std::array<Node*, 8> n = { { node_at(iu, jv),
                                                       node_at(iu + 2, jv),
                                                       node_at(iu + 2, jv + 2),
                                                       node_at(iu, jv + 2),
                                                       node_at(iu + 1, jv),
                                                       node_at(iu + 2, jv + 1),
                                                       node_at(iu + 1, jv + 2),
                                                       node_at(iu, jv + 1) } };
                    for (unsigned int k = 0; k < 8; ++k)
                    {
                        set_elem_node(e, k, n[k]);
                    }
                }
                else
                {
                    const std::array<Node*, 8> n = { { node_at(iu, jv),
                                                       node_at(iu, jv + 2),
                                                       node_at(iu + 2, jv + 2),
                                                       node_at(iu + 2, jv),
                                                       node_at(iu, jv + 1),
                                                       node_at(iu + 1, jv + 2),
                                                       node_at(iu + 2, jv + 1),
                                                       node_at(iu + 1, jv) } };
                    for (unsigned int k = 0; k < 8; ++k)
                    {
                        set_elem_node(e, k, n[k]);
                    }
                }
                set_elem_node(e, 8, node_at(iu + 1, jv + 1));
            }
            else
            {
                TBOX_ERROR("Unsupported ELEM_TYPE: " << elem_type << "\n");
            }
        }
    }

    mesh.prepare_for_use();
    IBTK::StableCentroidPartitioner partitioner;
    partitioner.partition(mesh);
}
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit init(argc, argv);
    Logger::getInstance()->setAbortAppender(new TestAppender());
    PetscOptionsSetValue(nullptr, "-ksp_rtol", "1e-16");

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "IB.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        Pointer<Database> ins_db = app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator");
        const double mu = ins_db->getDouble("mu");

        const std::string test_case = input_db->getString("CASE");
        const std::string elem_type_0 = input_db->getStringWithDefault("ELEM_TYPE_0", "TRI3");
        const std::string elem_type_1 = input_db->getStringWithDefault("ELEM_TYPE_1", elem_type_0);
        const int n_cells = input_db->getInteger("N");
        const int n_elems_0 = input_db->getInteger("N_ELEMS_0");
        const int n_elems_1 = input_db->getInteger("N_ELEMS_1");
        const double alpha_x = input_db->getDouble("ALPHA_X");
        const double alpha_y = input_db->getDouble("ALPHA_Y");
        const double alpha_z = input_db->getDouble("ALPHA_Z");
        const bool expect_exact = input_db->getBool("EXPECT_EXACT");
        const double min_expected_linf = input_db->getDoubleWithDefault("MIN_EXPECTED_LINF", 0.0);

        const libMesh::Point alpha(alpha_x, alpha_y, alpha_z);
        std::array<libMesh::Point, 2> part_centers;
        std::array<libMesh::VectorValue<double>, 2> part_eu, part_ev;
        std::array<double, 2> part_half = { { 0.20, 0.45 } };
        std::array<bool, 2> part_flip = { { false, false } };
        std::vector<ConstantTangentialForceData> part_forces(2);
        std::function<libMesh::VectorValue<double>(const libMesh::Point&)> u_exact;

        if (test_case == "PARALLEL_LINEAR" || test_case == "PARALLEL_QUAD" || test_case == "TRI6_QUAD9_MIXED")
        {
            const double gap = input_db->getDouble("GAP");
            const double ay = input_db->getDoubleWithDefault("ANGLE_Y_DEG", 0.0) * M_PI / 180.0;
            const double ax = input_db->getDoubleWithDefault("ANGLE_X_DEG", 0.0) * M_PI / 180.0;
            const int n2_sign = input_db->getInteger("N2_SIGN");

            const libMesh::VectorValue<double> e_u = rotate_vec_yx(libMesh::VectorValue<double>(1.0, 0.0, 0.0), ay, ax);
            const libMesh::VectorValue<double> e_v = rotate_vec_yx(libMesh::VectorValue<double>(0.0, 1.0, 0.0), ay, ax);
            const libMesh::VectorValue<double> e_n = rotate_vec_yx(libMesh::VectorValue<double>(0.0, 0.0, 1.0), ay, ax);

            part_centers[0] = alpha;
            part_centers[1] = alpha - gap * e_n;
            part_eu[0] = e_u;
            part_ev[0] = e_v;
            part_eu[1] = e_u;
            part_ev[1] = e_v;
            part_flip[0] = false;
            part_flip[1] = (n2_sign < 0);
            part_forces[0] = { 2.0 * mu * e_u };
            part_forces[1] = { -2.0 * mu * e_u };

            if (test_case == "PARALLEL_QUAD")
            {
                u_exact = [=](const libMesh::Point& x) -> libMesh::VectorValue<double>
                {
                    const double beta = (x - alpha) * e_n;
                    double f = 0.0;
                    if (beta > 0.0)
                    {
                        f = 1.0 - beta + 0.5 * beta * beta;
                    }
                    else if (beta >= -gap)
                    {
                        f = 1.0 + beta + 0.5 * beta * beta;
                    }
                    else
                    {
                        f = 1.0 - beta - 2.0 * gap + 0.5 * beta * beta;
                    }
                    return f * e_u;
                };
            }
            else
            {
                u_exact = [=](const libMesh::Point& x) -> libMesh::VectorValue<double>
                {
                    const double beta = (x - alpha) * e_n;
                    double f = 0.0;
                    if (beta > 0.0)
                    {
                        f = -beta;
                    }
                    else if (beta >= -gap)
                    {
                        f = beta;
                    }
                    else
                    {
                        f = -beta - 2.0 * gap;
                    }
                    return (0.25 + f) * e_u;
                };
            }
        }
        else if (test_case == "CROSS_PLANES")
        {
            part_centers[0] = alpha;
            part_centers[1] = alpha;
            part_eu[0] = libMesh::VectorValue<double>(1.0, 0.0, 0.0);
            part_ev[0] = libMesh::VectorValue<double>(0.0, 1.0, 0.0);
            part_eu[1] = libMesh::VectorValue<double>(0.0, 0.0, 1.0);
            part_ev[1] = libMesh::VectorValue<double>(1.0, 0.0, 0.0);
            part_forces[0] = { libMesh::VectorValue<double>(-5.0 * mu, 0.0, 0.0) };
            part_forces[1] = { libMesh::VectorValue<double>(0.0, 0.0, -3.0 * mu) };
            u_exact = [=](const libMesh::Point& x) -> libMesh::VectorValue<double>
            {
                const double yt = x(1) - alpha_y;
                const double zt = x(2) - alpha_z;
                return libMesh::VectorValue<double>(
                    0.2 - 2.0 * zt + 5.0 * std::max(zt, 0.0), 0.0, -0.1 + yt + 3.0 * std::max(yt, 0.0));
            };
        }
        else
        {
            TBOX_ERROR("Unsupported CASE: " << test_case << "\n");
        }

        std::vector<std::unique_ptr<Mesh>> owned_meshes;
        std::vector<MeshBase*> meshes;
        const std::array<int, 2> part_n_elems = { { n_elems_0, n_elems_1 } };
        const std::array<std::string, 2> part_elem_types = { { elem_type_0, elem_type_1 } };
        for (std::size_t p = 0; p < 2; ++p)
        {
            owned_meshes.push_back(std::make_unique<Mesh>(init.getLibMeshInit().comm(), 2));
            build_planar_patch_mesh(*owned_meshes.back(),
                                    part_centers[p],
                                    part_eu[p],
                                    part_ev[p],
                                    part_half[p],
                                    part_half[p],
                                    part_n_elems[p],
                                    part_n_elems[p],
                                    part_elem_types[p],
                                    part_flip[p]);
            meshes.push_back(owned_meshes.back().get());
        }

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"), false);
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy =
            new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry, false);
        Pointer<LoadBalancer<NDIM>> load_balancer =
            new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
        Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();

        Pointer<INSHierarchyIntegrator> navier_stokes_integrator =
            new INSStaggeredHierarchyIntegrator("INSStaggeredHierarchyIntegrator", ins_db, false);
        Pointer<IIMethod> iim_method =
            new IIMethod("IIMethod",
                         app_initializer->getComponentDatabase("IIMethod"),
                         meshes,
                         app_initializer->getComponentDatabase("GriddingAlgorithm")->getInteger("max_levels"),
                         false);
        Pointer<IBHierarchyIntegrator> time_integrator =
            new IBExplicitHierarchyIntegrator("IBHierarchyIntegrator",
                                              app_initializer->getComponentDatabase("IBHierarchyIntegrator"),
                                              iim_method,
                                              navier_stokes_integrator,
                                              false);
        Pointer<StandardTagAndInitialize<NDIM>> error_detector =
            new StandardTagAndInitialize<NDIM>("StandardTagAndInitialize",
                                               time_integrator,
                                               app_initializer->getComponentDatabase("StandardTagAndInitialize"));
        Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
            new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                        app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                        error_detector,
                                        box_generator,
                                        load_balancer,
                                        false);

        iim_method->initializeFEEquationSystems();
        for (unsigned int p = 0; p < 2; ++p)
        {
            IIMethod::LagSurfaceForceFcnData fcn_data(constant_force_fcn, {}, &part_forces[p]);
            iim_method->registerLagSurfaceForceFunction(fcn_data, p);
        }
        iim_method->initializeFEData();
        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);

        VariableDatabase<NDIM>* const var_db = VariableDatabase<NDIM>::getDatabase();
        const Pointer<SAMRAI::hier::Variable<NDIM>> u_var = time_integrator->getVelocityVariable();
        const Pointer<VariableContext> u_ghost_ctx = var_db->getContext("u_ghost");
        const int u_ghost_idx =
            var_db->registerVariableAndContext(u_var, u_ghost_ctx, iim_method->getMinimumGhostCellWidth());

        for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            level->allocatePatchData(u_ghost_idx);
            for (PatchLevel<NDIM>::Iterator p_it(level); p_it; p_it++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p_it());
                Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
                const double* const dx = pgeom->getDx();
                const double* const x_lo = pgeom->getXLower();
                const Box<NDIM>& patch_box = patch->getBox();
                const hier::Index<NDIM>& ilo = patch_box.lower();
                Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_ghost_idx);
                for (unsigned int axis = 0; axis < NDIM; ++axis)
                {
                    const Box<NDIM> side_box = SideGeometry<NDIM>::toSideBox(patch_box, axis);
                    for (Box<NDIM>::Iterator b(side_box); b; b++)
                    {
                        const SideIndex<NDIM> i_s(b(), axis, SideIndex<NDIM>::Lower);
                        const libMesh::Point p_face(
                            x_lo[0] + dx[0] * (static_cast<double>(i_s(0) - ilo(0)) + (axis == 0 ? 0.0 : 0.5)),
                            x_lo[1] + dx[1] * (static_cast<double>(i_s(1) - ilo(1)) + (axis == 1 ? 0.0 : 0.5)),
                            x_lo[2] + dx[2] * (static_cast<double>(i_s(2) - ilo(2)) + (axis == 2 ? 0.0 : 0.5)));
                        (*u_data)(i_s) = u_exact(p_face)(axis);
                    }
                }
            }
        }

        using ITC = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
        std::vector<ITC> ghost_comps(1);
        ghost_comps[0] =
            ITC(u_ghost_idx, "CONSERVATIVE_LINEAR_REFINE", true, "CONSERVATIVE_COARSEN", "LINEAR", false, {}, nullptr);
        HierarchyGhostCellInterpolation ghost_fill_op;
        ghost_fill_op.initializeOperatorState(ghost_comps, patch_hierarchy);
        ghost_fill_op.fillData(0.0);

        const double dt = 1.0;
        time_integrator->preprocessIntegrateHierarchy(0.0, dt, 1);
        iim_method->computeLagrangianForce(0.0);
        iim_method->interpolateVelocity(u_ghost_idx, {}, {}, 0.0);

        double sum_err_sq = 0.0;
        double err_linf = 0.0;
        double sum_u_sq = 0.0;
        double sum_ux = 0.0;
        double sum_uy = 0.0;
        double sum_uz = 0.0;
        double total_area = 0.0;
        {
            EquationSystems* const es = iim_method->getFEDataManager(0)->getEquationSystems();
            const MeshBase& mesh = es->get_mesh();
            const System& X_sys = es->get_system(IIMethod::COORDS_SYSTEM_NAME);
            const System& U_sys = es->get_system(IIMethod::VELOCITY_SYSTEM_NAME);
            const auto& X_vec = *X_sys.current_local_solution;
            const auto& U_vec = *U_sys.current_local_solution;
            FEDataManager::SystemDofMapCache& X_cache =
                *iim_method->getFEDataManager(0)->getDofMapCache(IIMethod::COORDS_SYSTEM_NAME);
            FEDataManager::SystemDofMapCache& U_cache =
                *iim_method->getFEDataManager(0)->getDofMapCache(IIMethod::VELOCITY_SYSTEM_NAME);

            std::unique_ptr<FEBase> fe(FEBase::build(2, U_sys.get_dof_map().variable_type(0)));
            QGauss qrule(2, FIFTH);
            fe->attach_quadrature_rule(&qrule);
            const auto& phi = fe->get_phi();
            const auto& JxW = fe->get_JxW();

            for (auto el_it = mesh.active_local_elements_begin(); el_it != mesh.active_local_elements_end(); ++el_it)
            {
                Elem* const elem = *el_it;
                fe->reinit(elem);
                const auto& X_dofs = X_cache.dof_indices(elem);
                const auto& U_dofs = U_cache.dof_indices(elem);
                const std::size_t n_qp = qrule.n_points();
                const std::size_t n_basis = U_dofs[0].size();
                for (std::size_t qp = 0; qp < n_qp; ++qp)
                {
                    libMesh::Point x_qp;
                    libMesh::VectorValue<double> u_qp;
                    for (std::size_t d = 0; d < NDIM; ++d)
                    {
                        for (std::size_t k = 0; k < n_basis; ++k)
                        {
                            x_qp(d) += X_vec(X_dofs[d][k]) * phi[k][qp];
                            u_qp(d) += U_vec(U_dofs[d][k]) * phi[k][qp];
                        }
                    }
                    const double err = (u_qp - u_exact(x_qp)).norm();
                    sum_err_sq += err * err * JxW[qp];
                    err_linf = std::max(err_linf, err);
                    sum_u_sq += u_qp.norm_sq() * JxW[qp];
                    sum_ux += u_qp(0) * JxW[qp];
                    sum_uy += u_qp(1) * JxW[qp];
                    sum_uz += u_qp(2) * JxW[qp];
                    total_area += JxW[qp];
                }
            }
        }

        sum_err_sq = IBTK_MPI::sumReduction(sum_err_sq);
        err_linf = IBTK_MPI::maxReduction(err_linf);
        sum_u_sq = IBTK_MPI::sumReduction(sum_u_sq);
        sum_ux = IBTK_MPI::sumReduction(sum_ux);
        sum_uy = IBTK_MPI::sumReduction(sum_uy);
        sum_uz = IBTK_MPI::sumReduction(sum_uz);
        total_area = IBTK_MPI::sumReduction(total_area);

        const double err_l2 = (total_area > 0.0) ? std::sqrt(sum_err_sq / total_area) : 0.0;
        const double u_interp_l2 = (total_area > 0.0) ? std::sqrt(sum_u_sq / total_area) : 0.0;
        const double u_mean_x = (total_area > 0.0) ? (sum_ux / total_area) : 0.0;
        const double u_mean_y = (total_area > 0.0) ? (sum_uy / total_area) : 0.0;
        const double u_mean_z = (total_area > 0.0) ? (sum_uz / total_area) : 0.0;

        iim_method->postprocessIntegrateData(0.0, dt, 1);
        for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
        {
            patch_hierarchy->getPatchLevel(ln)->deallocatePatchData(u_ghost_idx);
        }
        var_db->removePatchDataIndex(u_ghost_idx);

        if (expect_exact)
        {
            if (err_linf >= 1.0e-12)
            {
                TBOX_ERROR("Expected machine-precision interpolation on " << test_case << ", got u_Linf = " << err_linf
                                                                          << "\n");
            }
            plog << std::scientific << std::setprecision(8) << "case = " << test_case << " N = " << n_cells
                 << " U_interp_L2 = " << u_interp_l2 << " U_mean_x = " << u_mean_x;
            if (std::abs(u_mean_y) > 1.0e-6)
            {
                plog << " U_mean_y = " << u_mean_y;
            }
            if (std::abs(u_mean_z) > 1.0e-6)
            {
                plog << " U_mean_z = " << u_mean_z;
            }
            plog << "\n";
        }
        else
        {
            if (min_expected_linf > 0.0 && err_linf <= min_expected_linf)
            {
                TBOX_ERROR("Expected error > " << min_expected_linf << " on " << test_case
                                               << ", got u_Linf = " << err_linf << "\n");
            }
            plog << std::scientific << std::setprecision(8) << "case = " << test_case << " N = " << n_cells
                 << " u_L2 = " << err_l2 << " u_Linf = " << err_linf << "\n";
        }
    }
    return 0;
} // main
