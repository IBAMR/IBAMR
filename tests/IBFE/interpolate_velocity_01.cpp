// ---------------------------------------------------------------------
//
// Copyright (c) 2019 - 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

// Config files
#include <SAMRAI_config.h>

// Headers for basic PETSc functions
#include <petscsys.h>

// Headers for basic SAMRAI objects
#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <LoadBalancer.h>
#include <StandardTagAndInitialize.h>

// other samrai stuff
#include <HierarchyDataOpsManager.h>

// Headers for basic libMesh objects
#include <libmesh/boundary_info.h>
#include <libmesh/equation_systems.h>
#include <libmesh/mesh.h>
#include <libmesh/mesh_generation.h>
#include <libmesh/mesh_refinement.h>
#include <libmesh/mesh_triangle_interface.h>

// Headers for application-specific algorithm/data structure objects
#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IBFEMethod.h>
#include <ibamr/IBFESurfaceMethod.h>
#include <ibamr/IIMethod.h>
#include <ibamr/INSCollocatedHierarchyIntegrator.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/FEProjector.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/StableCentroidPartitioner.h>
#include <ibtk/libmesh_utilities.h>
#include <ibtk/muParserCartGridFunction.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <boost/multi_array.hpp>

#include <limits>

// Set up application namespace declarations
#include <ibamr/app_namespaces.h>

// This file is the main driver for velocity interpolation tests (i.e.,
// IBFEmethod::interpolateVelocity).
//
// Due to limitations in how we set up and initialize the Eulerian and
// Lagrangian discretizations, the tests that utilize this executable only
// solve a single interpolation problem. We check the convergence rate by
// running several tests with different grid resolutions (e.g.,
// interpolate_velocity_01.a, interpolate_velocity_01.b, etc.).

// A scalar function parser that behaves similarly to our own
// muParserCartGridFunction.
class ParsedFunction
{
public:
    ParsedFunction(std::vector<std::string> expressions, const unsigned int n_vars = 0)
        : string_functions(std::move(expressions)),
          vars(n_vars == 0 ? string_functions.size() : n_vars, 0.0),
          parsers(string_functions.size())
    {
        for (unsigned int var_n = 0; var_n < vars.size(); ++var_n)
            for (mu::Parser& parser : parsers) parser.DefineVar("X_" + std::to_string(var_n), &vars[var_n]);

        for (unsigned int p_n = 0; p_n < string_functions.size(); ++p_n) parsers[p_n].SetExpr(string_functions[p_n]);
    }

    // Evaluate a single component.
    double value(const libMesh::Point& p, const unsigned int component_n) const
    {
        TBOX_ASSERT(component_n < parsers.size());
        for (unsigned int var_n = 0; var_n < vars.size(); ++var_n) vars[var_n] = p(var_n);

        try
        {
            return parsers[component_n].Eval();
        }
        catch (mu::ParserError& e)
        {
            std::cerr << "Message:  <" << e.GetMsg() << ">\n";
            std::cerr << "Formula:  <" << e.GetExpr() << ">\n";
            std::cerr << "Token:    <" << e.GetToken() << ">\n";
            std::cerr << "Position: <" << e.GetPos() << ">\n";
            std::cerr << "Errc:     <" << e.GetCode() << ">" << std::endl;
            throw e;
        }
        return 1.0;
    }

    // Evaluate all components. Only makes sense if the number of variables is
    // equal to the number of functions.
    libMesh::Point value(const libMesh::Point& p) const
    {
        TBOX_ASSERT(vars.size() == parsers.size());
        for (unsigned int var_n = 0; var_n < vars.size(); ++var_n) vars[var_n] = p(var_n);

        libMesh::Point out;
        for (unsigned int component_n = 0; component_n < parsers.size(); ++component_n)
            out(component_n) = parsers[component_n].Eval();
        return out;
    }

private:
    const std::vector<std::string> string_functions;
    mutable std::vector<double> vars;

    std::vector<mu::Parser> parsers;
};

// Coordinate mapping function.
void
coordinate_mapping_function(libMesh::Point& X, const libMesh::Point& s, void* /*ctx*/)
{
    X(0) = s(0) + 0.6;
    X(1) = s(1) + 0.5;
#if (NDIM == 3)
    X(2) = s(2) + 0.5;
#endif
    return;
} // coordinate_mapping_function

// Print whether the finest level contains all cells next to the edges of the surface on the lower and upper boundaries.
// The surface spans the middle half of the domain in x.
void
print_boundary_coverage(const Pointer<PatchHierarchy<NDIM>>& patch_hierarchy)
{
    const int ln = patch_hierarchy->getFinestLevelNumber();
    Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
    const Box<NDIM>& domain_box = level->getPhysicalDomain()[0];
    Box<NDIM> lower_edge = domain_box;
    lower_edge.lower(0) += domain_box.numberCells(0) / 4;
    lower_edge.upper(0) -= domain_box.numberCells(0) / 4;
    Box<NDIM> upper_edge = lower_edge;
    lower_edge.upper(1) = domain_box.lower(1);
    upper_edge.lower(1) = domain_box.upper(1);
    BoxList<NDIM> lower_uncovered(lower_edge);
    BoxList<NDIM> upper_uncovered(upper_edge);
    lower_uncovered.removeIntersections(BoxList<NDIM>(level->getBoxes()));
    upper_uncovered.removeIntersections(BoxList<NDIM>(level->getBoxes()));
    plog << "level " << ln << " covers the lower edge: " << lower_uncovered.isEmpty()
         << ", upper edge: " << upper_uncovered.isEmpty() << std::endl;
}

int
main(int argc, char** argv)
{
    // Initialize IBAMR and libraries. Deinitialization is handled by this object as well.
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    const LibMeshInit& init = ibtk_init.getLibMeshInit();

    // set up options for the linear solver to not depend on the parallel partitioning
    PetscOptionsSetValue(nullptr, "-ksp_rtol", "1e-14");
    PetscOptionsSetValue(nullptr, "-ksp_atol", "1e-12");
    PetscOptionsSetValue(nullptr, "-ksp_type", "cg");
    PetscOptionsSetValue(nullptr, "-pc_type", "jacobi");
    PetscOptionsSetValue(nullptr, "-pc_jacobi_type", "diagonal");

    // prevent a warning about timer initializations
    TimerManager::createManager(nullptr);
    {
        // Parse command line options, set some standard options from the input
        // file, initialize the restart database (if this is a restarted run),
        // and enable file logging.
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "IB.log");

        Pointer<Database> input_db = app_initializer->getInputDatabase();

        // Optional: the method that interpolates. The surface methods use a
        // surface mesh, which may have edges on the lower and upper physical
        // boundaries.
        Pointer<Database> test_db = input_db->keyExists("test") ? input_db->getDatabase("test") : nullptr;
        const std::string method = test_db ? test_db->getStringWithDefault("method", "IBFEMethod") : "IBFEMethod";
        const bool surface_mesh = method != "IBFEMethod";
        const bool surface_on_boundary = test_db && test_db->getBoolWithDefault("surface_on_boundary", false);
        TBOX_ASSERT(!surface_on_boundary || surface_mesh);

        // Create a simple FE mesh.
        ReplicatedMesh mesh(init.comm(), surface_mesh ? NDIM - 1 : NDIM);
        const double dx = input_db->getDouble("DX");
        string elem_type = input_db->getString("ELEM_TYPE");
        const double R = 0.2;

        // we want R/2^n_refinements = dx so that we have roughly equal spacing for both elements and cells
        const int n_refinements = int(std::log2(R / dx));
        if (surface_mesh)
        {
            // The boundary of a rectangle in the middle of the domain, or one
            // that spans the domain in y.
            TBOX_ASSERT(NDIM == 2);
            Pointer<Database> geom_db = app_initializer->getComponentDatabase("CartesianGeometry");
            std::array<double, NDIM> x_lo, x_up;
            geom_db->getDoubleArray("x_lo", x_lo.data(), NDIM);
            geom_db->getDoubleArray("x_up", x_up.data(), NDIM);
            const double width = x_up[0] - x_lo[0];
            const double height = x_up[1] - x_lo[1];
            const double y_margin = surface_on_boundary ? 0.0 : 0.25 * height;
            ReplicatedMesh solid_mesh(init.comm(), NDIM);
            MeshTools::Generation::build_square(solid_mesh,
                                                4,
                                                surface_on_boundary ? 8 : 4,
                                                x_lo[0] + 0.25 * width,
                                                x_lo[0] + 0.75 * width,
                                                x_lo[1] + y_margin,
                                                x_up[1] - y_margin,
                                                Utility::string_to_enum<ElemType>(elem_type));
            solid_mesh.get_boundary_info().sync(mesh);
        }
        else if (elem_type == "TET4" || elem_type == "TET10")
        {
            const int n_cells = std::ceil(R / dx);
            MeshTools::Generation::build_cube(
                mesh, n_cells, n_cells, n_cells, -R, R, -R, R, -R, R, Utility::string_to_enum<ElemType>(elem_type));
        }
        else
        {
            MeshTools::Generation::build_sphere(
                mesh, R, n_refinements, Utility::string_to_enum<ElemType>(elem_type), 10);
        }
        mesh.prepare_for_use();

        // Set up subdomain ids (which are only used in the multilevel test versions):
        {
            for (auto elem_iter = mesh.active_elements_begin(); elem_iter != mesh.active_elements_end(); ++elem_iter)
            {
                Elem* elem = *elem_iter;
                const libMesh::Point centroid = elem->vertex_average();
#if NDIM == 2
                if (centroid(1) > 0.0)
                    elem->subdomain_id() = 1;
                else
                    elem->subdomain_id() = 2;
#else
                if (centroid(1) > 0.0 && centroid(2) > 0.0)
                    elem->subdomain_id() = 1;
                else
                    elem->subdomain_id() = 2;
#endif
            }
        }

        MeshRefinement mesh_refinement(mesh);
        if (input_db->getBoolWithDefault("use_amr", false))
        {
            std::size_t i = 0;
            for (auto elem_iter = mesh.active_elements_begin(); elem_iter != mesh.active_elements_end();
                 ++elem_iter, ++i)
            {
                if (i % 8 == 0) (*elem_iter)->set_refinement_flag(Elem::REFINE);
            }
            mesh_refinement.refine_and_coarsen_elements();
        }

        // metis does a good job partitioning, but the partitioning relies on
        // random numbers: the seed changed in libMesh commit
        // 98cede90ca8837688ee13aac5e299a3765f083da (between 1.3.1 and
        // 1.4.0). Hence, to achieve consistent partitioning, use a simpler partitioning scheme:
        IBTK::StableCentroidPartitioner partitioner;
        partitioner.partition(mesh);

        plog << "Number of elements: " << mesh.n_active_elem() << std::endl;

        // Create major algorithm and data objects that comprise the
        // application.  These objects are configured from the input database
        // and, if this is a restarted run, from the restart database.
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"), false);
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy =
            new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry, false);
        Pointer<LoadBalancer<NDIM>> load_balancer =
            new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
        Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();

        Pointer<INSHierarchyIntegrator> navier_stokes_integrator;
        const string solver_type = app_initializer->getComponentDatabase("Main")->getString("solver_type");
        if (solver_type == "STAGGERED")
        {
            navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
                "INSStaggeredHierarchyIntegrator",
                app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"),
                false);
        }
        else if (solver_type == "COLLOCATED")
        {
            navier_stokes_integrator = new INSCollocatedHierarchyIntegrator(
                "INSCollocatedHierarchyIntegrator",
                app_initializer->getComponentDatabase("INSCollocatedHierarchyIntegrator"),
                false);
        }
        else
        {
            TBOX_ERROR("Unsupported solver type: " << solver_type << "\n"
                                                   << "Valid options are: COLLOCATED, STAGGERED");
        }
        const int max_levels = app_initializer->getComponentDatabase("GriddingAlgorithm")->getInteger("max_levels");
        Pointer<Database> method_db = app_initializer->getComponentDatabase(method);
        Pointer<IBFEMethod> ibfe_ops;
        Pointer<IBFESurfaceMethod> surface_ops;
        Pointer<IIMethod> iim_ops;
        Pointer<IBStrategy> ib_method_ops;
        if (method == "IBFEMethod")
        {
            ibfe_ops = new IBFEMethod(method, method_db, &mesh, max_levels, false);
            ib_method_ops = ibfe_ops;
        }
        else if (method == "IBFESurfaceMethod")
        {
            surface_ops = new IBFESurfaceMethod(method, method_db, &mesh, max_levels, false);
            ib_method_ops = surface_ops;
        }
        else
        {
            TBOX_ASSERT(method == "IIMethod");
            iim_ops = new IIMethod(method, method_db, &mesh, max_levels, false);
            ib_method_ops = iim_ops;
        }
        Pointer<IBHierarchyIntegrator> time_integrator =
            new IBExplicitHierarchyIntegrator("IBHierarchyIntegrator",
                                              app_initializer->getComponentDatabase("IBHierarchyIntegrator"),
                                              ib_method_ops,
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

        // Configure the IBFE solver.
        if (ibfe_ops)
        {
            ibfe_ops->registerInitialCoordinateMappingFunction(coordinate_mapping_function);
            ibfe_ops->initializeFEEquationSystems();
            ibfe_ops->initializeFEData();
        }
        else if (surface_ops)
        {
            surface_ops->initializeFEEquationSystems();
            surface_ops->initializeFEData();
        }
        else
        {
            iim_ops->initializeFEEquationSystems();
            iim_ops->initializeFEData();
        }
        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);

        if (test_db && test_db->getBoolWithDefault("check_regrid", false))
        {
            // The cells tagged at a regrid come from the numbers of quadrature
            // points, so the fine level must still cover the whole surface.
            print_boundary_coverage(patch_hierarchy);
            time_integrator->regridHierarchy();
            print_boundary_coverage(patch_hierarchy);
            return 0;
        }

        Pointer<CartGridFunction> u_init = new muParserCartGridFunction(
            "u_init", app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry);

        // Now for the actual test. The stored velocity field does not contain
        // ghost data, so we set up a new context and velocity field that does:
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        const Pointer<SAMRAI::hier::Variable<NDIM>> u_var = time_integrator->getVelocityVariable();
        const Pointer<VariableContext> u_ghost_ctx = var_db->getContext("u_ghost");

        int n_ghosts = 3;
        if (method_db->keyExists("min_ghost_cell_width"))
        {
            n_ghosts = method_db->getInteger("min_ghost_cell_width");
        }
        const int u_ghost_idx = var_db->registerVariableAndContext(u_var, u_ghost_ctx, n_ghosts);

        for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            level->allocatePatchData(u_ghost_idx);
        }
        u_init->setDataOnPatchHierarchy(u_ghost_idx, u_var, patch_hierarchy, 0.0);

        // synch ghost data
        using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
        std::vector<InterpolationTransactionComponent> ghost_cell_components(1);
        ghost_cell_components[0] = InterpolationTransactionComponent(u_ghost_idx,
                                                                     "NONE",
                                                                     false,
                                                                     "CONSERVATIVE_COARSEN",
                                                                     "LINEAR",
                                                                     false,
                                                                     {}, // u_bc_coefs
                                                                     nullptr);
        HierarchyGhostCellInterpolation ghost_fill_op;
        ghost_fill_op.initializeOperatorState(ghost_cell_components, patch_hierarchy);
        ghost_fill_op.fillData(/*time*/ 0.0);

        // TODO what is the best way to set the linear solver tolerance in the
        // L2 projection, besides, e.g., setting -ksp_rtol 1e-12 at the
        // command line?
        const double dt = time_integrator->getMaximumTimeStepSize();
        time_integrator->preprocessIntegrateHierarchy(
            time_integrator->getIntegratorTime(), time_integrator->getIntegratorTime() + dt, 1 /*???*/);
        ib_method_ops->interpolateVelocity(u_ghost_idx, {}, {}, 0.0);

        {
            const std::string velocity_name = ibfe_ops    ? ibfe_ops->getVelocitySystemName() :
                                              surface_ops ? IBFESurfaceMethod::VELOCITY_SYSTEM_NAME :
                                                            IIMethod::VELOCITY_SYSTEM_NAME;
            const std::string displacement_name = ibfe_ops    ? ibfe_ops->getCurrentCoordinatesSystemName() :
                                                  surface_ops ? IBFESurfaceMethod::COORDS_SYSTEM_NAME :
                                                                IIMethod::COORDS_SYSTEM_NAME;
            FEDataManager* const fe_data_manager = ibfe_ops    ? ibfe_ops->getFEDataManager() :
                                                   surface_ops ? surface_ops->getFEDataManager() :
                                                                 iim_ops->getFEDataManager();
            EquationSystems* equation_systems = fe_data_manager->getEquationSystems();
            System& velocity_system = equation_systems->get_system(velocity_name);
            System& displacement_system = equation_systems->get_system(displacement_name);

            const unsigned int n_vars = velocity_system.n_vars();
            const DofMap& dof_map = velocity_system.get_dof_map();
            FEDataManager::SystemDofMapCache& X_dof_map_cache = *(fe_data_manager->getDofMapCache(displacement_name));
            FEDataManager::SystemDofMapCache& velocity_dof_map_cache =
                *(fe_data_manager->getDofMapCache(velocity_name));
            FEType fe_type = dof_map.variable_type(0);

            PetscVector<double>& current_velocity =
                *dynamic_cast<PetscVector<double>*>(velocity_system.current_local_solution.get());
            PetscVector<double>& current_X =
                *dynamic_cast<PetscVector<double>*>(displacement_system.current_local_solution.get());

            const unsigned int dim = mesh.mesh_dimension();
            std::unique_ptr<FEBase> v_fe(FEBase::build(dim, fe_type));
            std::unique_ptr<FEBase> X_fe(FEBase::build(dim, fe_type));
            QGauss v_qrule(dim, FIFTH);
            QGauss X_qrule(dim, FIFTH);
            v_fe->attach_quadrature_rule(&v_qrule);
            X_fe->attach_quadrature_rule(&X_qrule);
            const std::vector<std::vector<Real>>& v_phi = v_fe->get_phi();
            const std::vector<std::vector<Real>>& X_phi = X_fe->get_phi();
            std::vector<dof_id_type> v_dof_indices;
            std::array<double, NDIM> max_norm_errors;
            std::fill(max_norm_errors.begin(), max_norm_errors.end(), 0.0);
            TBOX_ASSERT(n_vars == NDIM);

            std::vector<std::string> fs;
            {
                Pointer<Database> v_db = input_db->getDatabase("VelocityInitialConditions");
                for (unsigned int var_n = 0; var_n < n_vars; ++var_n)
                    fs.push_back(v_db->getString("function_" + std::to_string(var_n)));
            }
            ParsedFunction exact_solution(fs);

            std::vector<libMesh::Point> mapped_q_points;
            double max_vertex_distance = 0.0;
            for (auto elem_iter = mesh.active_local_elements_begin(); elem_iter != mesh.active_local_elements_end();
                 ++elem_iter)
            {
                auto elem = *elem_iter;
                max_vertex_distance = std::max(max_vertex_distance, elem->hmax());
                v_fe->reinit(elem);
                X_fe->reinit(elem);
                const auto& v_dof_indices = velocity_dof_map_cache.dof_indices(elem);
                const auto& X_dof_indices = X_dof_map_cache.dof_indices(elem);
                const std::size_t v_n_qp = v_qrule.n_points();
                const std::size_t X_n_qp = X_qrule.n_points();
                TBOX_ASSERT(v_n_qp == X_n_qp);

                // 1. Figure out where the quadrature points really are:
                mapped_q_points.resize(v_n_qp);
                std::fill(mapped_q_points.begin(), mapped_q_points.end(), libMesh::Point());
                for (unsigned int var_n = 0; var_n < n_vars; ++var_n)
                {
                    const std::size_t n_basis = X_dof_indices[var_n].size();
                    for (unsigned int q_point_n = 0; q_point_n < X_n_qp; ++q_point_n)
                    {
                        for (unsigned int i = 0; i < n_basis; ++i)
                        {
                            mapped_q_points[q_point_n](var_n) +=
                                current_X(X_dof_indices[var_n][i]) * X_phi[i][q_point_n];
                        }
                    }
                }

                // 2. Compute the difference:
                for (unsigned int var_n = 0; var_n < n_vars; ++var_n)
                {
                    const std::size_t n_basis = v_dof_indices[var_n].size();
                    for (unsigned int q_point_n = 0; q_point_n < v_n_qp; ++q_point_n)
                    {
                        const double exact_point_value = exact_solution.value(mapped_q_points[q_point_n], var_n);
                        double fe_point_value = 0.0;
                        for (unsigned int i = 0; i < n_basis; ++i)
                        {
                            fe_point_value += current_velocity(v_dof_indices[var_n][i]) * v_phi[i][q_point_n];
                        }
                        max_norm_errors[var_n] =
                            std::max(max_norm_errors[var_n], std::abs(fe_point_value - exact_point_value));
                    }
                }
            }

            if (test_db && test_db->getBoolWithDefault("check_nodal_constant", false))
            {
                // A constant velocity must be interpolated to that constant at
                // every node, including the nodes on the upper physical boundary.
                std::vector<dof_id_type> v_node_dofs;
                for (unsigned int var_n = 0; var_n < n_vars; ++var_n)
                {
                    double min_value = std::numeric_limits<double>::max();
                    double max_value = std::numeric_limits<double>::lowest();
                    for (const Node* const node : mesh.local_node_ptr_range())
                    {
                        dof_map.dof_indices(node, v_node_dofs, var_n);
                        for (const dof_id_type i : v_node_dofs)
                        {
                            min_value = std::min(min_value, current_velocity(i));
                            max_value = std::max(max_value, current_velocity(i));
                        }
                    }
                    plog << "nodal velocity, component " << var_n << ": min " << IBTK_MPI::minReduction(min_value)
                         << ", max " << IBTK_MPI::maxReduction(max_value) << std::endl;
                }
            }
            else
            {
                plog << "max vertex distance: " << IBTK_MPI::maxReduction(max_vertex_distance) << std::endl;
                plog << "max norm errors: ";
                for (double& max_error : max_norm_errors) max_error = IBTK_MPI::maxReduction(max_error);
                plog << std::setprecision(20);
                for (unsigned int i = 0; i < n_vars - 1; ++i)
                {
                    plog << max_norm_errors[i] << "   ";
                }
                plog << max_norm_errors[n_vars - 1] << std::endl;
            }

            // For testing purposes its sometimes useful to look at the diagonal
            // mass matrix
            if (input_db->getBoolWithDefault("print_diagonal_mass_matrix", false))
            {
                Pointer<Database> db(new InputDatabase("database"));
                db->putBool("enable_logging", true);

                FEProjector fe_projector(equation_systems, db);
                PetscVector<double>& diagonal_mass = *fe_projector.buildDiagonalL2MassMatrix(velocity_system.name());
                diagonal_mass.print_global(plog);
            }
        }
    } // cleanup dynamically allocated objects prior to shutdown
} // main
