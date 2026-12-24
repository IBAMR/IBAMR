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

// Headers for application-specific algorithm/data structure objects
#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IBLagrangianSourceStrategy.h>
#include <ibamr/IBMethod.h>
#include <ibamr/IBRedundantInitializer.h>
#include <ibamr/IBStandardForceGen.h>
#include <ibamr/IBStandardInitializer.h>
#include <ibamr/IBStandardSourceGen.h>
#include <ibamr/INSCollocatedHierarchyIntegrator.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/LData.h>
#include <ibtk/LDataManager.h>
#include <ibtk/muParserCartGridFunction.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <CartesianPatchGeometry.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <VariableDatabase.h>

// Set up application namespace declarations
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <memory>
#include <vector>

#include <ibamr/app_namespaces.h>

int finest_ln;
void
generate_structure(const unsigned int& struct_num,
                   const int& ln,
                   int& num_vertices,
                   std::vector<IBTK::Point>& vertex_posn,
                   void* /*ctx*/)
{
    if (ln != finest_ln)
    {
        num_vertices = 0;
        vertex_posn.resize(num_vertices);
    }
    else
    {
        double shift = (struct_num == 0) ? -0.25 : +0.25;
        num_vertices = 1;
        vertex_posn.resize(num_vertices);
        vertex_posn[0] = Point(0.5 + shift, 0.5 + shift);
    }
    return;
}

// The channel check: a sheet of points across a channel that is periodic along y, at x = sheet_x, spaced half a cell
// apart. IBMethod holds points on a non-periodic physical boundary fixed and applies no force to them, so the sheet
// lies inside the domain.
double sheet_x = 0.0;
int num_sheet_points = 0;
double sheet_spacing = 0.0;

void
generate_sheet(const unsigned int& /*struct_num*/,
               const int& ln,
               int& num_vertices,
               std::vector<IBTK::Point>& vertex_posn,
               void* /*ctx*/)
{
    num_vertices = ln == finest_ln ? num_sheet_points : 0;
    vertex_posn.resize(num_vertices);
    for (int k = 0; k < num_vertices; ++k)
    {
        vertex_posn[k] = Point(sheet_x, (k + 0.5) * sheet_spacing);
    }
    return;
}

// A source and a sink of equal strength on either side of the centroid of the
// Lagrangian points.
class CentroidSource : public IBLagrangianSourceStrategy
{
public:
    unsigned int getNumSources(Pointer<PatchHierarchy<NDIM>> /*hierarchy*/,
                               const int ln,
                               double /*data_time*/,
                               LDataManager* /*l_data_manager*/) override
    {
        return ln == finest_ln ? 2 : 0;
    }

    void getSourceLocations(std::vector<Point>& X_src,
                            std::vector<double>& r_src,
                            Pointer<LData> X_data,
                            Pointer<PatchHierarchy<NDIM>> /*hierarchy*/,
                            int /*ln*/,
                            double /*data_time*/,
                            LDataManager* /*l_data_manager*/) override
    {
        if (X_src.empty())
        {
            return;
        }
        Point centroid = Point::Zero();
        const boost::multi_array_ref<double, 2>& X = *X_data->getLocalFormVecArray();
        for (unsigned int n = 0; n < X_data->getLocalNodeCount(); ++n)
        {
            for (int d = 0; d < NDIM; ++d)
            {
                centroid[d] += X[n][d];
            }
        }
        X_data->restoreArrays();
        IBTK_MPI::sumReduction(centroid.data(), NDIM);
        centroid /= X_data->getGlobalNodeCount();
        X_src[0] = centroid - Point::Constant(0.125);
        X_src[1] = centroid + Point::Constant(0.125);
        r_src[0] = r_src[1] = 0.125;
    }

    void setSourcePressures(const std::vector<double>& P_src,
                            Pointer<PatchHierarchy<NDIM>> /*hierarchy*/,
                            int /*ln*/,
                            const double data_time,
                            LDataManager* /*l_data_manager*/) override
    {
        plog << "source pressures at time " << data_time << ": " << P_src[0] << " " << P_src[1] << "\n";
    }

    void computeSourceStrengths(std::vector<double>& Q_src,
                                Pointer<PatchHierarchy<NDIM>> /*hierarchy*/,
                                int /*ln*/,
                                double /*data_time*/,
                                LDataManager* /*l_data_manager*/) override
    {
        Q_src[0] = +0.01;
        Q_src[1] = -0.01;
    }
};

int
main(int argc, char* argv[])
{
    // Initialize PETSc, MPI, and SAMRAI.
    PetscInitialize(&argc, &argv, nullptr, nullptr);
    SAMRAI_MPI::setCommunicator(PETSC_COMM_WORLD);
    SAMRAI_MPI::setCallAbortInSerialInsteadOfExit();
    SAMRAIManager::startup();

#ifndef IBTK_HAVE_SILO
    // Suppress warnings caused by running without silo
    SAMRAI::tbox::Logger::getInstance()->setWarning(false);
#endif

    { // cleanup dynamically allocated objects prior to shutdown

        // Parse command line options, set some standard options from the input
        // file, initialize the restart database (if this is a restarted run),
        // and enable file logging.
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "IB.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        // Create major algorithm and data objects that comprise the
        // application.  These objects are configured from the input database
        // and, if this is a restarted run, from the restart database.
        Pointer<INSHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));

        // The channel check: a channel open at both ends along x and periodic along y, with a sheet of points that
        // carries the total normal force F at x = sheet_x. Incompressibility makes the velocity uniform, so after the
        // first time step from rest, u = dt F / (rho L_x L_y) wherever the sheet lies.
        const bool channel_test = input_db->keyExists("test");
        double channel_force = 0.0;
        if (channel_test)
        {
            Pointer<Database> channel_db = input_db->getDatabase("test");
            sheet_x = channel_db->getDouble("sheet_x");
            channel_force = channel_db->getDouble("force");
        }
        Pointer<IBMethod> ib_method_ops = new IBMethod("IBMethod", app_initializer->getComponentDatabase("IBMethod"));
        if (input_db->getBoolWithDefault("use_fluid_sources", false))
        {
            ib_method_ops->registerIBLagrangianSourceFunction(new CentroidSource());
        }
        else if (input_db->getBoolWithDefault("use_standard_source_gen", false))
        {
            // The standard source generator, with no sources registered.
            ib_method_ops->registerIBLagrangianSourceFunction(new IBStandardSourceGen());
        }
        Pointer<IBHierarchyIntegrator> time_integrator =
            new IBExplicitHierarchyIntegrator("IBHierarchyIntegrator",
                                              app_initializer->getComponentDatabase("IBHierarchyIntegrator"),
                                              ib_method_ops,
                                              navier_stokes_integrator);
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        std::vector<std::unique_ptr<RobinBcCoefStrategy<NDIM>>> u_bc_coefs;
        if (channel_test)
        {
            std::vector<RobinBcCoefStrategy<NDIM>*> u_bc_coef_ptrs(NDIM);
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                const std::string bc_coefs_name = "VelocityBcCoefs_" + std::to_string(d);
                u_bc_coefs.emplace_back(std::make_unique<muParserRobinBcCoefs>(
                    bc_coefs_name, app_initializer->getComponentDatabase(bc_coefs_name), grid_geometry));
                u_bc_coef_ptrs[d] = u_bc_coefs.back().get();
            }
            navier_stokes_integrator->registerPhysicalBoundaryConditions(u_bc_coef_ptrs);
        }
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

        // Configure the IB solver.
        Pointer<IBRedundantInitializer> ib_initializer = new IBRedundantInitializer(
            "IBRedundantInitializer", app_initializer->getComponentDatabase("IBRedundantInitializer"));
        finest_ln = input_db->getInteger("MAX_LEVELS") - 1;
        Pointer<IBStandardForceGen> ib_force_fcn = new IBStandardForceGen();
        if (channel_test)
        {
            const double* const x_lo = grid_geometry->getXLower();
            const double* const x_up = grid_geometry->getXUpper();
            const double dy = grid_geometry->getDx()[1] / std::pow(input_db->getInteger("REF_RATIO"), finest_ln);
            sheet_spacing = 0.5 * dy;
            num_sheet_points = static_cast<int>(std::round((x_up[1] - x_lo[1]) / sheet_spacing));
            ib_initializer->setStructureNamesOnLevel(finest_ln, { "sheet" });
            ib_initializer->registerInitStructureFunction(generate_sheet);
            ib_force_fcn->setUniformBodyForce({ channel_force / num_sheet_points, 0.0 }, 0, finest_ln);
        }
        else
        {
            ib_initializer->setStructureNamesOnLevel(finest_ln, { "structure 0", "structure 1" });
            ib_initializer->registerInitStructureFunction(generate_structure);
            ib_force_fcn->setUniformBodyForce({ +1.0, -0.25 }, 0, finest_ln);
            ib_force_fcn->setUniformBodyForce({ -1.0, +0.25 }, 1, finest_ln);
        }
        ib_method_ops->registerLInitStrategy(ib_initializer);
        ib_method_ops->registerIBLagrangianForceFunction(ib_force_fcn);

        // Initialize hierarchy configuration and data on all patches.
        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);

        // Optionally print the force data returned by IBMethod::getForceData(TimePoint) and skip time stepping.
        const bool check_time_point_data = input_db->getBoolWithDefault("CHECK_TIME_POINT_DATA", false);
        if (check_time_point_data)
        {
            const double current_time = time_integrator->getIntegratorTime();
            const double new_time = current_time + time_integrator->getMaximumTimeStepSize();
            ib_method_ops->preprocessIntegrateData(current_time, new_time, 1);
            ib_method_ops->computeLagrangianForce(current_time);
            std::vector<Pointer<LData>>* F_data = nullptr;
            bool* F_needs_ghost_fill = nullptr;
            ib_method_ops->getForceData(&F_data, &F_needs_ghost_fill, TimePoint::CURRENT_TIME);
            auto* F_array = (*F_data)[finest_ln]->getVecArray();
            for (auto&& F : *F_array)
            {
                pout << F[0] << " " << F[1] << "\n";
            }
            (*F_data)[finest_ln]->restoreArrays();
            ib_method_ops->postprocessIntegrateData(current_time, new_time, 1);
        }

        // Main time step loop.
        int iteration_num = time_integrator->getIntegratorStep();
        double loop_time = time_integrator->getIntegratorTime();
        double loop_time_end = time_integrator->getEndTime();
        double dt = 0.0;
        while (!check_time_point_data && !IBTK::rel_equal_eps(loop_time, loop_time_end) &&
               time_integrator->stepsRemaining())
        {
            iteration_num = time_integrator->getIntegratorStep();
            loop_time = time_integrator->getIntegratorTime();

            pout << "At beginning of timestep # " << iteration_num << "\n";

            dt = time_integrator->getMaximumTimeStepSize();
            time_integrator->advanceHierarchy(dt);
            loop_time += dt;

            auto F_data = ib_method_ops->getLDataManager()->getLData("F", finest_ln);
            auto* F_array = F_data->getVecArray();
            for (auto&& F : *F_array)
            {
                pout << F[0] << " " << F[1] << "\n";
            }
            F_data->restoreArrays();

            iteration_num += 1;
            if (app_initializer->dumpRestartData() && iteration_num % app_initializer->getRestartDumpInterval() == 0)
            {
                RestartManager::getManager()->writeRestartFile(app_initializer->getRestartDumpDirectory(),
                                                               iteration_num);
            }
        }

        // Print the smallest and the largest x-velocity divided by dt F / (rho L_x L_y), which are both 1.
        if (channel_test)
        {
            const double* const x_lo = grid_geometry->getXLower();
            const double* const x_up = grid_geometry->getXUpper();
            const double rho = navier_stokes_integrator->getStokesSpecifications()->getRho();
            const double scale = rho * (x_up[0] - x_lo[0]) * (x_up[1] - x_lo[1]) / (dt * channel_force);
            const int u_idx = VariableDatabase<NDIM>::getDatabase()->mapVariableAndContextToIndex(
                navier_stokes_integrator->getVelocityVariable(), navier_stokes_integrator->getCurrentContext());
            double u_min = std::numeric_limits<double>::max();
            double u_max = std::numeric_limits<double>::lowest();
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(finest_ln);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_idx);
                for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch->getBox(), 0)); b; b++)
                {
                    const double u = u_data->getArrayData(0)(b(), 0);
                    u_min = std::min(u_min, u);
                    u_max = std::max(u_max, u);
                }
            }
            u_min = IBTK_MPI::minReduction(u_min);
            u_max = IBTK_MPI::maxReduction(u_max);
            pout << std::setprecision(10) << "smallest u_x rho L_x L_y / (dt F) = " << u_min * scale << "\n"
                 << "largest u_x rho L_x L_y / (dt F) = " << u_max * scale << "\n";
        }

    } // cleanup dynamically allocated objects prior to shutdown

    SAMRAIManager::shutdown();
    PetscFinalize();
} // main
