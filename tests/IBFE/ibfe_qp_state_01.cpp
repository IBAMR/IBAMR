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
#include <ibamr/IBFEMethod.h>
#include <ibamr/IBFEPostProcessor.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/FEDataManager.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/muParserCartGridFunction.h>

#include <tbox/Logger.h>
#include <tbox/RestartManager.h>

#include <libmesh/boundary_info.h>
#include <libmesh/elem.h>
#include <libmesh/equation_systems.h>
#include <libmesh/explicit_system.h>
#include <libmesh/mesh.h>
#include <libmesh/mesh_generation.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <LoadBalancer.h>
#include <StandardTagAndInitialize.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <string>
#include <vector>

#include "../tests.h"

#include <ibamr/app_namespaces.h>

namespace
{
struct StatefulSlsContext
{
    double mu_s = 12.0;
    double beta_s = 0.25;
    double tau_s = 0.05;
    unsigned int init_calls = 0;
    unsigned int eval_calls = 0;
    unsigned int update_calls = 0;
    double last_seen_current_time = -1.0;
    double max_substep_diff = 0.0;
};

void
init_sls_qp_state(double* qp_data_init,
                  const TensorValue<double>& /*FF*/,
                  const libMesh::Point& /*x*/,
                  const libMesh::Point& /*X*/,
                  Elem* const /*elem*/,
                  const unsigned int /*qp*/,
                  const std::vector<const std::vector<double>*>& /*system_var_data*/,
                  const std::vector<const std::vector<VectorValue<double>>*>& /*system_grad_var_data*/,
                  const double /*data_time*/,
                  void* const ctx)
{
    auto* c = static_cast<StatefulSlsContext*>(ctx);
    ++c->init_calls;
    qp_data_init[0] = 0.125;
    qp_data_init[1] = 0.0;
    qp_data_init[2] = -0.125;
}

void
eval_elastic_pk1(TensorValue<double>& PP,
                 const TensorValue<double>& FF,
                 const libMesh::Point& /*x*/,
                 const libMesh::Point& /*X*/,
                 Elem* const /*elem*/,
                 const std::vector<const std::vector<double>*>& /*system_var_data*/,
                 const std::vector<const std::vector<VectorValue<double>>*>& /*system_grad_var_data*/,
                 const double /*data_time*/,
                 void* const ctx)
{
    const auto* c = static_cast<const StatefulSlsContext*>(ctx);
    const TensorValue<double> FF_inv_trans = tensor_inverse_transpose(FF, NDIM);
    PP = c->mu_s * (FF - FF_inv_trans);
}

void
eval_sls_qp_pk1(TensorValue<double>& PP,
                const TensorValue<double>& FF,
                const TensorValue<double>& FF_start,
                const libMesh::Point& /*x*/,
                const libMesh::Point& /*X*/,
                Elem* const /*elem*/,
                const unsigned int /*qp*/,
                const double* const qp_data,
                const std::vector<const std::vector<double>*>& /*system_var_data*/,
                const std::vector<const std::vector<VectorValue<double>>*>& /*system_grad_var_data*/,
                const double /*data_time*/,
                const double current_time,
                const double new_time,
                void* const ctx)
{
    auto* c = static_cast<StatefulSlsContext*>(ctx);
    ++c->eval_calls;

    const double dt = std::max(0.0, new_time - current_time);
    const double decay = (dt > 0.0) ? std::exp(-dt / c->tau_s) : 1.0;
    const TensorValue<double> F_rel = FF * FF_start.inverse();
    const TensorValue<double> C_rel = F_rel.transpose() * F_rel;
    const double dev_xx = C_rel(0, 0) - 0.5 * (C_rel(0, 0) + C_rel(1, 1));
    const double dev_xy = C_rel(0, 1);
    const double dev_yy = C_rel(1, 1) - 0.5 * (C_rel(0, 0) + C_rel(1, 1));

    const double h_xx = decay * qp_data[0] + c->beta_s * c->mu_s * dev_xx;
    const double h_xy = decay * qp_data[1] + c->beta_s * c->mu_s * dev_xy;
    const double h_yy = decay * qp_data[2] + c->beta_s * c->mu_s * dev_yy;

    TensorValue<double> tau_vis;
    tau_vis(0, 0) = h_xx;
    tau_vis(0, 1) = h_xy;
    tau_vis(1, 0) = h_xy;
    tau_vis(1, 1) = h_yy;
    const TensorValue<double> FF_inv_trans = tensor_inverse_transpose(FF, NDIM);
    PP = tau_vis * FF_inv_trans;
}

void
update_sls_qp_state(double* const qp_data_new,
                    const double* const qp_data,
                    const TensorValue<double>& FF,
                    const TensorValue<double>& FF_start,
                    const libMesh::Point& /*x*/,
                    const libMesh::Point& /*X*/,
                    Elem* const /*elem*/,
                    const unsigned int /*qp*/,
                    const std::vector<const std::vector<double>*>& /*system_var_data*/,
                    const std::vector<const std::vector<VectorValue<double>>*>& /*system_grad_var_data*/,
                    const double current_time,
                    const double new_time,
                    void* const ctx)
{
    auto* c = static_cast<StatefulSlsContext*>(ctx);
    ++c->update_calls;

    const double dt = std::max(0.0, new_time - current_time);
    const double decay = std::exp(-dt / c->tau_s);
    const TensorValue<double> F_rel = FF * FF_start.inverse();
    const TensorValue<double> C_rel = F_rel.transpose() * F_rel;
    const double dev_xx = C_rel(0, 0) - 0.5 * (C_rel(0, 0) + C_rel(1, 1));
    const double dev_xy = C_rel(0, 1);
    const double dev_yy = C_rel(1, 1) - 0.5 * (C_rel(0, 0) + C_rel(1, 1));

    qp_data_new[0] = decay * qp_data[0] + c->beta_s * c->mu_s * dev_xx;
    qp_data_new[1] = decay * qp_data[1] + c->beta_s * c->mu_s * dev_xy;
    qp_data_new[2] = decay * qp_data[2] + c->beta_s * c->mu_s * dev_yy;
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
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "ibfe_qp_state_01.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        const bool from_restart = RestartManager::getManager()->isFromRestart();
        const bool dump_restart_data = app_initializer->dumpRestartData();
        const int restart_dump_interval = app_initializer->getRestartDumpInterval();
        const string restart_dump_dirname = app_initializer->getRestartDumpDirectory();
        const std::string test_error_mode = input_db->getStringWithDefault("test_error_mode", "none");

        ReplicatedMesh mesh(init.comm(), NDIM);
        MeshTools::Generation::build_square(mesh, 3, 3, 2.5, 4.5, 2.5, 4.5, libMesh::TRI6);
        if (test_error_mode == "face_stress")
        {
            for (auto* elem : mesh.element_ptr_range())
            {
                for (unsigned int side = 0; side < elem->n_sides(); ++side)
                {
                    if (!elem->neighbor_ptr(side))
                    {
                        mesh.get_boundary_info().add_side(elem, side, FEDataManager::ZERO_DISPLACEMENT_X_BDRY_ID);
                        break;
                    }
                }
            }
        }
        mesh.prepare_for_use();

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<INSStaggeredHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<IBFEMethod> ib_method_ops =
            new IBFEMethod("IBFEMethod",
                           app_initializer->getComponentDatabase("IBFEMethod"),
                           &mesh,
                           app_initializer->getComponentDatabase("GriddingAlgorithm")->getInteger("max_levels"),
                           /*register_for_restart*/ true,
                           app_initializer->getRestartReadDirectory(),
                           app_initializer->getRestartRestoreNumber());
        Pointer<IBExplicitHierarchyIntegrator> time_integrator =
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

        Pointer<CartGridFunction> u_init = new muParserCartGridFunction(
            "u_init", app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry);
        navier_stokes_integrator->registerVelocityInitialConditions(u_init);

        Pointer<CartGridFunction> f_fcn = new muParserCartGridFunction(
            "f_fcn", app_initializer->getComponentDatabase("ForcingFunction"), grid_geometry);
        time_integrator->registerBodyForceFunction(f_fcn);

        StatefulSlsContext sls_ctx;
        if (test_error_mode == "bad_qrule")
        {
            IBFEMethod::PK1StressFcnData bad_data(3,
                                                  eval_sls_qp_pk1,
                                                  update_sls_qp_state,
                                                  libMesh::INVALID_Q_RULE,
                                                  libMesh::THIRD,
                                                  init_sls_qp_state,
                                                  {},
                                                  &sls_ctx);
            ib_method_ops->registerPK1StressFunction(bad_data);
            return 1;
        }
        if (test_error_mode == "conflict_callbacks")
        {
            IBFEMethod::PK1StressFcnData bad_data(3,
                                                  eval_sls_qp_pk1,
                                                  update_sls_qp_state,
                                                  libMesh::QGAUSS,
                                                  libMesh::THIRD,
                                                  init_sls_qp_state,
                                                  {},
                                                  &sls_ctx);
            bad_data.fcn = eval_elastic_pk1;
            ib_method_ops->registerPK1StressFunction(bad_data);
            return 1;
        }

        IBFEMethod::PK1StressFcnData sls_data(
            3, eval_sls_qp_pk1, update_sls_qp_state, libMesh::QGAUSS, libMesh::THIRD, init_sls_qp_state, {}, &sls_ctx);
        if (test_error_mode == "postprocessor")
        {
            TensorValue<double> sigma, FF;
            FF(0, 0) = 1.0;
            FF(1, 1) = 1.0;
            FF(2, 2) = 1.0;
            std::vector<const std::vector<double>*> vars;
            std::vector<const std::vector<VectorValue<double>>*> grad_vars;
            IBFEPostProcessor::cauchy_stress_from_PK1_stress_fcn(
                sigma, FF, libMesh::Point(), libMesh::Point(), nullptr, vars, grad_vars, 0.0, &sls_data);
            return 1;
        }

        ib_method_ops->registerPK1StressFunction(
            IBFEMethod::PK1StressFcnData(eval_elastic_pk1, {}, &sls_ctx, libMesh::QGAUSS, libMesh::THIRD));
        ib_method_ops->registerPK1StressFunction(sls_data);

        ib_method_ops->initializeFEEquationSystems();
        ib_method_ops->initializeFEData();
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
                ib_method_ops->writeFEDataToRestartFile(restart_dump_dirname, iteration_num);
            }
        }

        auto* eq_sys = ib_method_ops->getEquationSystems(0);
        const auto& X_sys = eq_sys->get_system<ExplicitSystem>(ib_method_ops->getCurrentCoordinatesSystemName());
        const auto& qp_sys = eq_sys->get_system<ExplicitSystem>(FEMechanicsBase::getPK1QPStateSystemName(1));
        const double x_norm = X_sys.solution->l2_norm();
        const double qp_l2 = qp_sys.solution->l2_norm();
        const double qp_linf = qp_sys.solution->linfty_norm();
        const unsigned int total_init = IBTK_MPI::sumReduction(sls_ctx.init_calls);
        const unsigned int total_updates = IBTK_MPI::sumReduction(sls_ctx.update_calls);

        plog << std::setprecision(10) << "steps=" << time_integrator->getIntegratorStep() << " time=" << loop_time
             << "\n"
             << "X_l2=" << x_norm << " qp_l2=" << qp_l2 << " qp_linf=" << qp_linf << "\n"
             << "init_calls_positive=" << (from_restart ? (total_init == 0 ? 1 : 0) : (total_init > 0 ? 1 : 0))
             << " updates_positive=" << (total_updates > 0 ? 1 : 0) << "\n";
    }
    return 0;
}
