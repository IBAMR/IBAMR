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

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IBFESurfaceMethod.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/muParserCartGridFunction.h>

#include <tbox/Logger.h>
#include <tbox/RestartManager.h>

#include <libmesh/edge_edge2.h>
#include <libmesh/equation_systems.h>
#include <libmesh/explicit_system.h>
#include <libmesh/mesh.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <LoadBalancer.h>
#include <StandardTagAndInitialize.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <vector>

#include "../tests.h"

#include <ibamr/app_namespaces.h>

namespace
{
struct SurfaceQpContext
{
    double kappa_s = 10.0;
    double alpha_s = 4.0;
    double tau_s = 0.05;
    unsigned int init_calls = 0;
    unsigned int update_calls = 0;
};

void
init_surface_qp_state(double* const qp_data_init,
                      const VectorValue<double>& /*n*/,
                      const VectorValue<double>& /*N*/,
                      const TensorValue<double>& /*FF*/,
                      const libMesh::Point& /*x*/,
                      const libMesh::Point& /*X*/,
                      Elem* const /*elem*/,
                      const unsigned short int /*side*/,
                      const unsigned int /*qp*/,
                      const std::vector<const std::vector<double>*>& /*system_var_data*/,
                      const std::vector<const std::vector<VectorValue<double>>*>& /*system_grad_var_data*/,
                      const double /*data_time*/,
                      void* const ctx)
{
    auto* c = static_cast<SurfaceQpContext*>(ctx);
    ++c->init_calls;
    qp_data_init[0] = 0.05;
    qp_data_init[1] = 1.0;
}

void
eval_surface_qp_force(VectorValue<double>& F,
                      const VectorValue<double>& n,
                      const VectorValue<double>& /*N*/,
                      const TensorValue<double>& FF,
                      const TensorValue<double>& FF_start,
                      const libMesh::Point& x,
                      const libMesh::Point& X,
                      Elem* const /*elem*/,
                      const unsigned short int /*side*/,
                      const unsigned int /*qp*/,
                      const double* const qp_data,
                      const std::vector<const std::vector<double>*>& /*system_var_data*/,
                      const std::vector<const std::vector<VectorValue<double>>*>& /*system_grad_var_data*/,
                      const double /*data_time*/,
                      const double current_time,
                      const double new_time,
                      void* const ctx)
{
    const auto* c = static_cast<const SurfaceQpContext*>(ctx);
    const double dt = std::max(0.0, new_time - current_time);
    const double stretch = std::sqrt(std::max(1.0e-12, (FF.transpose() * FF).tr() - 1.0));
    const double stretch_start = std::sqrt(std::max(1.0e-12, (FF_start.transpose() * FF_start).tr() - 1.0));
    const double mem = qp_data[0] * std::exp(-dt / c->tau_s) + c->alpha_s * (stretch - stretch_start);
    F = c->kappa_s * (X - x) - mem * qp_data[1] * n;
}

void
update_surface_qp_state(double* const qp_data_new,
                        const double* const qp_data,
                        const VectorValue<double>& /*n*/,
                        const VectorValue<double>& /*N*/,
                        const TensorValue<double>& FF,
                        const TensorValue<double>& FF_start,
                        const libMesh::Point& /*x*/,
                        const libMesh::Point& /*X*/,
                        Elem* const /*elem*/,
                        const unsigned short int /*side*/,
                        const unsigned int /*qp*/,
                        const std::vector<const std::vector<double>*>& /*system_var_data*/,
                        const std::vector<const std::vector<VectorValue<double>>*>& /*system_grad_var_data*/,
                        const double current_time,
                        const double new_time,
                        void* const ctx)
{
    auto* c = static_cast<SurfaceQpContext*>(ctx);
    ++c->update_calls;
    const double dt = std::max(0.0, new_time - current_time);
    const double stretch = std::sqrt(std::max(1.0e-12, (FF.transpose() * FF).tr() - 1.0));
    const double stretch_start = std::sqrt(std::max(1.0e-12, (FF_start.transpose() * FF_start).tr() - 1.0));
    qp_data_new[0] = qp_data[0] * std::exp(-dt / c->tau_s) + c->alpha_s * (stretch - stretch_start);
    qp_data_new[1] = qp_data[1] * std::exp(-0.5 * dt / c->tau_s);
}

void
build_ring_mesh(ReplicatedMesh& mesh, const unsigned int n_seg, const double radius)
{
    mesh.set_mesh_dimension(NDIM - 1);
    for (unsigned int i = 0; i < n_seg; ++i)
    {
        const double theta = 2.0 * M_PI * static_cast<double>(i) / static_cast<double>(n_seg);
        mesh.add_point(libMesh::Point(0.5 + radius * std::cos(theta), 0.5 + radius * std::sin(theta)), i);
    }
    for (unsigned int i = 0; i < n_seg; ++i)
    {
        auto* elem = mesh.add_elem(new Edge2());
        elem->set_node(0) = mesh.node_ptr(i);
        elem->set_node(1) = mesh.node_ptr((i + 1) % n_seg);
    }
    mesh.prepare_for_use();
}
} // namespace

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    const LibMeshInit& init = ibtk_init.getLibMeshInit();

    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);

    {
        TimerManager::createManager(nullptr);
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "ibfe_qp_state_02.log");
        const bool from_restart = RestartManager::getManager()->isFromRestart();
        const bool dump_restart_data = app_initializer->dumpRestartData();
        const int restart_dump_interval = app_initializer->getRestartDumpInterval();
        const string restart_dump_dirname = app_initializer->getRestartDumpDirectory();

        ReplicatedMesh surface_mesh(init.comm(), NDIM - 1);
        build_ring_mesh(surface_mesh, 16U, 0.2);

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<INSStaggeredHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<IBFESurfaceMethod> ib_surface_ops =
            new IBFESurfaceMethod("IBFESurfaceMethod",
                                  app_initializer->getComponentDatabase("IBFESurfaceMethod"),
                                  { &surface_mesh },
                                  app_initializer->getComponentDatabase("GriddingAlgorithm")->getInteger("max_levels"),
                                  /*register_for_restart*/ true,
                                  app_initializer->getRestartReadDirectory(),
                                  app_initializer->getRestartRestoreNumber());
        Pointer<IBExplicitHierarchyIntegrator> time_integrator =
            new IBExplicitHierarchyIntegrator("IBHierarchyIntegrator",
                                              app_initializer->getComponentDatabase("IBHierarchyIntegrator"),
                                              ib_surface_ops,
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

        Pointer<CartGridFunction> u_init = new muParserCartGridFunction(
            "u_init", app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry);
        navier_stokes_integrator->registerVelocityInitialConditions(u_init);

        Pointer<CartGridFunction> f_fcn = new muParserCartGridFunction(
            "f_fcn", app_initializer->getComponentDatabase("ForcingFunction"), grid_geometry);
        time_integrator->registerBodyForceFunction(f_fcn);

        SurfaceQpContext surf_ctx;
        ib_surface_ops->registerLagSurfaceForceFunction(
            IBFESurfaceMethod::LagSurfaceForceFcnData(2,
                                                      eval_surface_qp_force,
                                                      update_surface_qp_state,
                                                      libMesh::QGAUSS,
                                                      libMesh::THIRD,
                                                      init_surface_qp_state,
                                                      {},
                                                      &surf_ctx));

        ib_surface_ops->initializeFEData();
        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);
        if (from_restart)
        {
            RestartManager::getManager()->closeRestartFile();
        }
        app_initializer.setNull();

        double loop_time = time_integrator->getIntegratorTime();
        const double loop_time_end = time_integrator->getEndTime();
        while (!IBTK::rel_equal_eps(loop_time, loop_time_end) && time_integrator->stepsRemaining())
        {
            const double dt = time_integrator->getMaximumTimeStepSize();
            time_integrator->advanceHierarchy(dt);
            loop_time = time_integrator->getIntegratorTime();
            const int iteration_num = time_integrator->getIntegratorStep();
            if (dump_restart_data && (iteration_num % restart_dump_interval == 0 || !time_integrator->stepsRemaining()))
            {
                RestartManager::getManager()->writeRestartFile(restart_dump_dirname, iteration_num);
                ib_surface_ops->writeFEDataToRestartFile(restart_dump_dirname, iteration_num);
            }
        }

        auto* eq_sys = ib_surface_ops->getFEDataManager(0)->getEquationSystems();
        const auto& X_sys = eq_sys->get_system<System>(IBFESurfaceMethod::COORDS_SYSTEM_NAME);
        const auto& qp_sys =
            eq_sys->get_system<ExplicitSystem>(IBFESurfaceMethod::getLagSurfaceForceQPStateSystemName());
        const double x_norm = X_sys.solution->l2_norm();
        const double qp_l2 = qp_sys.solution->l2_norm();
        const double qp_linf = qp_sys.solution->linfty_norm();
        const unsigned int total_init = IBTK_MPI::sumReduction(surf_ctx.init_calls);
        const unsigned int total_updates = IBTK_MPI::sumReduction(surf_ctx.update_calls);

        plog << std::setprecision(10) << "steps=" << time_integrator->getIntegratorStep() << " time=" << loop_time
             << "\n"
             << "X_l2=" << x_norm << " qp_l2=" << qp_l2 << " qp_linf=" << qp_linf << "\n"
             << "init_calls_positive=" << (from_restart ? (total_init == 0 ? 1 : 0) : (total_init > 0 ? 1 : 0))
             << " updates_positive=" << (total_updates > 0 ? 1 : 0) << "\n";
    }
    return 0;
}
