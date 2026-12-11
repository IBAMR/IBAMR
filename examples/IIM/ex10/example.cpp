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

// 2D and 3D shearing parallel plates near-contact benchmark
// See Sec. 4.1 of M. J. Facci, Q. Sun, and B. E. Griffith,
// "An immersed interface method for incompressible flows and near contact,"
// J. Comput. Phys. 567 (2026) 115303 (DOI: 10.1016/j.jcp.2026.115303).

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IIMethod.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/IndexUtilities.h>
#include <ibtk/libmesh_utilities.h>
#include <ibtk/muParserCartGridFunction.h>

#include <libmesh/edge_edge2.h>
#include <libmesh/equation_systems.h>
#include <libmesh/exodusII_io.h>
#include <libmesh/face_tri3.h>
#include <libmesh/mesh.h>
#include <libmesh/numeric_vector.h>

#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <HierarchyDataOpsManager.h>
#include <HierarchySideDataOpsReal.h>
#include <LoadBalancer.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <memory>
#include <string>
#include <vector>

#include <ibamr/app_namespaces.h>

namespace
{
struct PlateForceData
{
    double kappa = 0.0;
    double eta = 0.0;
    double v_x = 0.0;
    double dt = 0.0;
    bool use_direct_forcing = false;
};

void
plate_penalty_force(VectorValue<double>& F,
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
    const auto* const data = static_cast<const PlateForceData*>(ctx);
    const std::vector<double>& U = *var_data[0];
    const libMesh::Point xi(X(0) + data->v_x * time, X(1), (NDIM == 3) ? X(2) : 0.0);
    std::vector<double> chi_curr(NDIM, 0.0);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        chi_curr[d] = x(d);
    }
    if (data->use_direct_forcing && var_data.size() > 1)
    {
        const std::vector<double>& chi = *var_data[1];
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            chi_curr[d] = chi[d] + 0.5 * data->dt * U[d];
        }
    }
    F(0) = data->kappa * (xi(0) - chi_curr[0]) + data->eta * (data->v_x - U[0]);
    for (unsigned int d = 1; d < NDIM; ++d)
    {
        F(d) = data->kappa * (xi(d) - chi_curr[d]) - data->eta * U[d];
    }
}

double
shearing_plates_exact_u(const double y, const double L, const double gap, const double u_lower, const double u_upper)
{
    const double half_gap = 0.5 * gap;
    const double half_L = 0.5 * L;
    if (std::abs(y) <= half_gap)
    {
        return u_lower + ((y + half_gap) / gap) * (u_upper - u_lower);
    }
    if (y < -half_gap)
    {
        return u_lower * (y + half_L) / (half_L - half_gap);
    }
    return u_upper * (half_L - y) / (half_L - half_gap);
}

void
build_horizontal_plate_mesh(Mesh& mesh,
                            const double lo,
                            const double up,
                            const double coord_pos,
                            const int num_elems,
                            const bool flip_orientation)
{
    const double ds = (up - lo) / static_cast<double>(num_elems);
#if (NDIM == 2)
    mesh.reserve_nodes(num_elems + 1);
    mesh.reserve_elem(num_elems);
    for (int i = 0; i <= num_elems; ++i)
    {
        const double x = flip_orientation ? (up - static_cast<double>(i) * ds) : (lo + static_cast<double>(i) * ds);
        mesh.add_point(libMesh::Point(x, coord_pos, 0.0), static_cast<dof_id_type>(i));
    }
    for (int i = 0; i < num_elems; ++i)
    {
        Elem* elem = mesh.add_elem(new Edge2);
#if LIBMESH_VERSION_LESS_THAN(1, 9, 0)
        elem->set_node(0) = mesh.node_ptr(static_cast<dof_id_type>(i));
        elem->set_node(1) = mesh.node_ptr(static_cast<dof_id_type>(i + 1));
#else
        elem->set_node(0, mesh.node_ptr(static_cast<dof_id_type>(i)));
        elem->set_node(1, mesh.node_ptr(static_cast<dof_id_type>(i + 1)));
#endif
    }
#elif (NDIM == 3)
    const int n_nodes_1d = num_elems + 1;
    mesh.reserve_nodes(n_nodes_1d * n_nodes_1d);
    mesh.reserve_elem(2 * num_elems * num_elems);
    for (int j = 0; j < n_nodes_1d; ++j)
    {
        const double y = lo + static_cast<double>(j) * ds;
        for (int i = 0; i < n_nodes_1d; ++i)
        {
            const double x = lo + static_cast<double>(i) * ds;
            const auto node_id = static_cast<dof_id_type>(j * n_nodes_1d + i);
            mesh.add_point(libMesh::Point(x, y, coord_pos), node_id);
        }
    }
    for (int j = 0; j < num_elems; ++j)
    {
        for (int i = 0; i < num_elems; ++i)
        {
            const auto n00 = static_cast<dof_id_type>(j * n_nodes_1d + i);
            const auto n10 = static_cast<dof_id_type>(j * n_nodes_1d + (i + 1));
            const auto n01 = static_cast<dof_id_type>((j + 1) * n_nodes_1d + i);
            const auto n11 = static_cast<dof_id_type>((j + 1) * n_nodes_1d + (i + 1));
            Elem* e0 = mesh.add_elem(new Tri3);
            Elem* e1 = mesh.add_elem(new Tri3);
            const std::array<dof_id_type, 3> ids0 = flip_orientation ? std::array<dof_id_type, 3>{ { n00, n11, n10 } } :
                                                                       std::array<dof_id_type, 3>{ { n00, n10, n11 } };
            const std::array<dof_id_type, 3> ids1 = flip_orientation ? std::array<dof_id_type, 3>{ { n00, n01, n11 } } :
                                                                       std::array<dof_id_type, 3>{ { n00, n11, n01 } };
            for (unsigned int k = 0; k < 3; ++k)
            {
#if LIBMESH_VERSION_LESS_THAN(1, 9, 0)
                e0->set_node(k) = mesh.node_ptr(ids0[k]);
                e1->set_node(k) = mesh.node_ptr(ids1[k]);
#else
                e0->set_node(k, mesh.node_ptr(ids0[k]));
                e1->set_node(k, mesh.node_ptr(ids1[k]));
#endif
            }
        }
    }
#endif
    mesh.prepare_for_use();
}

void
compute_errors(Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
               Pointer<INSHierarchyIntegrator> navier_stokes_integrator,
               IIMethod* iim_method,
               const double L,
               const double gap,
               const double u_lower,
               const double u_upper,
               const double v_x_lower,
               const double v_x_upper,
               const double eval_time,
               const bool use_direct_forcing,
               double& l2_err,
               double& linf_err,
               double& eps_x)
{
    const int finest_ln = patch_hierarchy->getFinestLevelNumber();
    Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(finest_ln);
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const int u_idx = var_db->mapVariableAndContextToIndex(navier_stokes_integrator->getVelocityVariable(),
                                                           navier_stokes_integrator->getCurrentContext());

    double sum_sq = 0.0;
    double measure = 0.0;
    linf_err = 0.0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const Box<NDIM>& patch_box = patch->getBox();
        const CellIndex<NDIM>& patch_lower = patch_box.lower();
        const Pointer<CartesianPatchGeometry<NDIM>> patch_geom = patch->getPatchGeometry();
        const double* const x_lo = patch_geom->getXLower();
        const double* const dx = patch_geom->getDx();
        double dVol = 1.0;
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            dVol *= dx[d];
        }

        Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_idx);
        const Box<NDIM> x_side_box = SideGeometry<NDIM>::toSideBox(patch_box, 0);
        const int shear_axis = NDIM - 1;
        for (Box<NDIM>::Iterator b(x_side_box); b; b++)
        {
            const SideIndex<NDIM> i_s(b(), 0, SideIndex<NDIM>::Lower);
            if (i_s(0) == patch_box.upper()(0) + 1)
            {
                continue;
            }
            const double s_coord =
                x_lo[shear_axis] +
                dx[shear_axis] * (static_cast<double>(i_s(shear_axis) - patch_lower(shear_axis)) + 0.5);
            const double err = std::abs((*u_data)(i_s)-shearing_plates_exact_u(s_coord, L, gap, u_lower, u_upper));
            sum_sq += err * err * dVol;
            measure += dVol;
            linf_err = std::max(linf_err, err);
        }
    }
    IBTK_MPI::sumReduction(sum_sq);
    IBTK_MPI::sumReduction(measure);
    linf_err = IBTK_MPI::maxReduction(linf_err);
    l2_err = (measure > 0.0) ? std::sqrt(sum_sq / measure) : 0.0;

    eps_x = 0.0;
    const std::array<double, 2> v_x_vals = { { v_x_lower, v_x_upper } };
    for (unsigned int part = 0; part < 2; ++part)
    {
        EquationSystems* es = iim_method->getFEDataManager(part)->getEquationSystems();
        const MeshBase& mesh = es->get_mesh();
        System& X_sys = es->get_system(IIMethod::COORDS_SYSTEM_NAME);
        const auto& X0_vec = X_sys.get_vector("INITIAL_COORDINATES");
        const auto& x_vec =
            use_direct_forcing ? *es->get_system("CHI_TRACKED").current_local_solution : *X_sys.current_local_solution;
        const DofMap& dof_map = X_sys.get_dof_map();
        for (auto it = mesh.local_nodes_begin(); it != mesh.local_nodes_end(); ++it)
        {
            const Node* const node = *it;
            double dsq = 0.0;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                std::vector<dof_id_type> dofs;
                dof_map.dof_indices(node, dofs, d);
                const double xi_d = X0_vec(dofs[0]) + ((d == 0) ? (v_x_vals[part] * eval_time) : 0.0);
                const double diff = xi_d - x_vec(dofs[0]);
                dsq += diff * diff;
            }
            eps_x = std::max(eps_x, std::sqrt(dsq));
        }
    }
    eps_x = IBTK_MPI::maxReduction(eps_x);
}
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit init(argc, argv);
    PetscOptionsSetValue(nullptr, "-ksp_rtol", "1e-16");
    PetscOptionsSetValue(nullptr, "-stokes_ksp_rtol", "1e-10");
    PetscOptionsSetValue(nullptr, "-stokes_ksp_atol", "1e-12");

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "IB.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        const double L = input_db->getDouble("L");
        const double dx = input_db->getDouble("DX");
        const double mfac = input_db->getDouble("MFAC");
        const double ds = mfac * dx;
        const double gap = input_db->getDouble("GAP");
        const double u_lower = input_db->getDouble("U_LOWER");
        const double u_upper = input_db->getDouble("U_UPPER");
        const double kappa = input_db->getDouble("KAPPA_S");
        const double eta = input_db->getDouble("ETA_S");
        const double dt_init = input_db->getDouble("DT");
        const bool use_direct_forcing =
            app_initializer->getComponentDatabase("IIMethod")->getBoolWithDefault("use_direct_forcing", false);
        const int num_elems = static_cast<int>(std::ceil(L / ds));

        Mesh lower_mesh(init.getLibMeshInit().comm(), NDIM - 1);
        Mesh upper_mesh(init.getLibMeshInit().comm(), NDIM - 1);
        build_horizontal_plate_mesh(lower_mesh, -0.5 * L, 0.5 * L, -0.5 * gap, num_elems, NDIM == 3);
        build_horizontal_plate_mesh(upper_mesh, -0.5 * L, 0.5 * L, 0.5 * gap, num_elems, NDIM == 2);

        std::vector<MeshBase*> meshes = { &lower_mesh, &upper_mesh };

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
        if (use_direct_forcing)
        {
            for (unsigned int part = 0; part < 2; ++part)
            {
                EquationSystems* es = iim_method->getFEDataManager(part)->getEquationSystems();
                System& chi_sys = es->add_system<System>("CHI_TRACKED");
                chi_sys.add_variable("chi_0", FIRST, LAGRANGE);
                chi_sys.add_variable("chi_1", FIRST, LAGRANGE);
#if (NDIM == 3)
                chi_sys.add_variable("chi_2", FIRST, LAGRANGE);
#endif
            }
        }

        std::vector<int> vars(NDIM);
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            vars[d] = static_cast<int>(d);
        }
        std::vector<SystemData> sys_data = { SystemData(IIMethod::VELOCITY_SYSTEM_NAME, vars) };
        if (use_direct_forcing)
        {
            sys_data.emplace_back("CHI_TRACKED", vars);
        }

        PlateForceData lower_force_data{ kappa, eta, u_lower, dt_init, use_direct_forcing };
        PlateForceData upper_force_data{ kappa, eta, u_upper, dt_init, use_direct_forcing };
        IIMethod::LagSurfaceForceFcnData lower_fcn(plate_penalty_force, sys_data, &lower_force_data);
        IIMethod::LagSurfaceForceFcnData upper_fcn(plate_penalty_force, sys_data, &upper_force_data);
        iim_method->registerLagSurfaceForceFunction(lower_fcn, 0);
        iim_method->registerLagSurfaceForceFunction(upper_fcn, 1);

        if (input_db->keyExists("VelocityInitialConditions"))
        {
            Pointer<CartGridFunction> u_init = new muParserCartGridFunction(
                "u_init", app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry);
            navier_stokes_integrator->registerVelocityInitialConditions(u_init);
        }

        iim_method->initializeFEData();
        if (use_direct_forcing)
        {
            for (unsigned int part = 0; part < 2; ++part)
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

        Pointer<VisItDataWriter<NDIM>> visit_data_writer = app_initializer->getVisItDataWriter();
        if (app_initializer->dumpVizData() && visit_data_writer)
        {
            time_integrator->registerVisItDataWriter(visit_data_writer);
            time_integrator->setupPlotData();
            visit_data_writer->writePlotData(
                patch_hierarchy, time_integrator->getIntegratorStep(), time_integrator->getIntegratorTime());
        }

        const double loop_time_end = time_integrator->getEndTime();
        double loop_time = time_integrator->getIntegratorTime();
        double dt = 0.0;
        while (!MathUtilities<double>::equalEps(loop_time, loop_time_end) && time_integrator->stepsRemaining())
        {
            dt = time_integrator->getMaximumTimeStepSize();
            lower_force_data.dt = dt;
            upper_force_data.dt = dt;
            time_integrator->advanceHierarchy(dt);
            if (use_direct_forcing)
            {
                for (unsigned int part = 0; part < 2; ++part)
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
            if (app_initializer->dumpVizData() && visit_data_writer &&
                (time_integrator->getIntegratorStep() % app_initializer->getVizDumpInterval() == 0))
            {
                time_integrator->setupPlotData();
                visit_data_writer->writePlotData(patch_hierarchy, time_integrator->getIntegratorStep(), loop_time);
            }
        }

        double l2_err = 0.0;
        double linf_err = 0.0;
        double eps_x = 0.0;
        compute_errors(patch_hierarchy,
                       navier_stokes_integrator,
                       iim_method.getPointer(),
                       L,
                       gap,
                       u_lower,
                       u_upper,
                       u_lower,
                       u_upper,
                       loop_time,
                       use_direct_forcing,
                       l2_err,
                       linf_err,
                       eps_x);
        pout << std::setprecision(10) << std::scientific << "t = " << loop_time << " gap = " << gap
             << " u_L2_err = " << l2_err << " u_Linf_err = " << linf_err << " eps_X = " << eps_x << "\n";
    }
    return 0;
} // main
