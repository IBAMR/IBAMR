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

// Test two-correction near-contact velocity interpolation in IIMethod
// (Facci, Sun, and Griffith, J. Comput. Phys. 567 (2026) 115303).

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IIMethod.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/StableCentroidPartitioner.h>

#include <libmesh/dof_map.h>
#include <libmesh/edge_edge2.h>
#include <libmesh/equation_systems.h>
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

void
build_segment_mesh(Mesh& mesh, const libMesh::Point& p_start, const libMesh::Point& p_end, const int n_elems)
{
    mesh.clear();
    mesh.set_spatial_dimension(NDIM);
    mesh.set_mesh_dimension(1);
    for (int i = 0; i <= n_elems; ++i)
    {
        const double s = static_cast<double>(i) / static_cast<double>(n_elems);
        mesh.add_point(p_start + s * (p_end - p_start), i);
    }
    for (int i = 0; i < n_elems; ++i)
    {
        Elem* const elem = mesh.add_elem(new Edge2());
#if LIBMESH_VERSION_LESS_THAN(1, 9, 0)
        elem->set_node(0) = mesh.node_ptr(i);
        elem->set_node(1) = mesh.node_ptr(i + 1);
#else
        elem->set_node(0, mesh.node_ptr(i));
        elem->set_node(1, mesh.node_ptr(i + 1));
#endif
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
        const int n_cells = input_db->getInteger("N");
        const int n_elems_0 = input_db->getInteger("N_ELEMS_0");
        const int n_elems_1 = input_db->getInteger("N_ELEMS_1");
        const double alpha_x = input_db->getDouble("ALPHA_X");
        const double alpha_y = input_db->getDouble("ALPHA_Y");
        const bool expect_exact = input_db->getBool("EXPECT_EXACT");
        const double min_expected_linf = input_db->getDoubleWithDefault("MIN_EXPECTED_LINF", 0.0);

        const libMesh::Point alpha(alpha_x, alpha_y, 0.0);
        std::vector<std::array<libMesh::Point, 2>> part_endpoints(2);
        std::vector<ConstantTangentialForceData> part_forces(2);
        std::function<libMesh::VectorValue<double>(const libMesh::Point&)> u_exact;

        if (test_case == "PARALLEL_LINEAR" || test_case == "PARALLEL_QUAD")
        {
            const double gap = input_db->getDouble("GAP");
            const double angle_deg = input_db->getDouble("ANGLE_DEG");
            const int n2_sign = input_db->getInteger("N2_SIGN");
            const double th = angle_deg * M_PI / 180.0;
            const libMesh::VectorValue<double> e_tau(std::cos(th), std::sin(th), 0.0);
            const libMesh::VectorValue<double> e_beta(-std::sin(th), std::cos(th), 0.0);

            part_endpoints[0] = { { alpha + 0.20 * e_tau, alpha - 0.20 * e_tau } };
            const libMesh::Point p1_center = alpha - gap * e_beta;
            if (n2_sign >= 0)
            {
                part_endpoints[1] = { { p1_center + 0.45 * e_tau, p1_center - 0.45 * e_tau } };
            }
            else
            {
                part_endpoints[1] = { { p1_center - 0.45 * e_tau, p1_center + 0.45 * e_tau } };
            }
            part_forces[0] = { 2.0 * mu * e_tau };
            part_forces[1] = { -2.0 * mu * e_tau };

            if (test_case == "PARALLEL_LINEAR")
            {
                u_exact = [=](const libMesh::Point& x) -> libMesh::VectorValue<double>
                {
                    const double beta = (x - alpha) * e_beta;
                    double f = 0.0;
                    if (beta > 0.0)
                        f = -beta;
                    else if (beta >= -gap)
                        f = beta;
                    else
                        f = -beta - 2.0 * gap;
                    return (0.25 + f) * e_tau;
                };
            }
            else
            {
                u_exact = [=](const libMesh::Point& x) -> libMesh::VectorValue<double>
                {
                    const double beta = (x - alpha) * e_beta;
                    double f = 0.0;
                    if (beta > 0.0)
                        f = 1.0 - beta + 0.5 * beta * beta;
                    else if (beta >= -gap)
                        f = 1.0 + beta + 0.5 * beta * beta;
                    else
                        f = 1.0 - beta - 2.0 * gap + 0.5 * beta * beta;
                    return f * e_tau;
                };
            }
        }
        else if (test_case == "CROSS")
        {
            part_endpoints[0] = { { libMesh::Point(alpha_x + 0.20, alpha_y, 0.0),
                                    libMesh::Point(alpha_x - 0.20, alpha_y, 0.0) } };
            part_endpoints[1] = { { libMesh::Point(alpha_x, alpha_y - 0.45, 0.0),
                                    libMesh::Point(alpha_x, alpha_y + 0.45, 0.0) } };
            part_forces[0] = { libMesh::VectorValue<double>(-5.0 * mu, 0.0, 0.0) };
            part_forces[1] = { libMesh::VectorValue<double>(0.0, -3.0 * mu, 0.0) };
            u_exact = [=](const libMesh::Point& x) -> libMesh::VectorValue<double>
            {
                const double xt = x(0) - alpha_x;
                const double yt = x(1) - alpha_y;
                return libMesh::VectorValue<double>(
                    0.2 - 2.0 * yt + 5.0 * std::max(yt, 0.0), -0.1 + xt + 3.0 * std::max(xt, 0.0), 0.0);
            };
        }
        else
        {
            TBOX_ERROR("Unsupported CASE: " << test_case << "\n");
        }

        std::vector<std::unique_ptr<Mesh>> owned_meshes;
        std::vector<MeshBase*> meshes;
        const std::vector<int> part_n_elems = { n_elems_0, n_elems_1 };
        for (std::size_t p = 0; p < 2; ++p)
        {
            owned_meshes.push_back(std::make_unique<Mesh>(init.getLibMeshInit().comm(), 1));
            build_segment_mesh(*owned_meshes.back(), part_endpoints[p][0], part_endpoints[p][1], part_n_elems[p]);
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
                            0.0);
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
        double total_len = 0.0;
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

            std::unique_ptr<FEBase> fe(FEBase::build(1, U_sys.get_dof_map().variable_type(0)));
            QGauss qrule(1, FIFTH);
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
                    total_len += JxW[qp];
                }
            }
        }

        sum_err_sq = IBTK_MPI::sumReduction(sum_err_sq);
        err_linf = IBTK_MPI::maxReduction(err_linf);
        sum_u_sq = IBTK_MPI::sumReduction(sum_u_sq);
        sum_ux = IBTK_MPI::sumReduction(sum_ux);
        sum_uy = IBTK_MPI::sumReduction(sum_uy);
        total_len = IBTK_MPI::sumReduction(total_len);

        const double err_l2 = (total_len > 0.0) ? std::sqrt(sum_err_sq / total_len) : 0.0;
        const double u_interp_l2 = (total_len > 0.0) ? std::sqrt(sum_u_sq / total_len) : 0.0;
        const double u_mean_x = (total_len > 0.0) ? (sum_ux / total_len) : 0.0;
        const double u_mean_y = (total_len > 0.0) ? (sum_uy / total_len) : 0.0;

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
