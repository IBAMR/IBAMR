// ---------------------------------------------------------------------
//
// Copyright (c) 2018 - 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/AdvDiffHierarchyIntegrator.h>
#include <ibamr/BrinkmanPenalizationStrategy.h>
#include <ibamr/ConvectiveOperator.h>
#include <ibamr/INSVCStaggeredConservativeHierarchyIntegrator.h>
#if (NDIM == 3)
#include "INSVCStaggeredConservativeGPUBridge.h"
#endif
#include <ibamr/INSVCStaggeredConservativeMassMomentumSSPRKIntegrator.h>
#include <ibamr/INSVCStaggeredHierarchyIntegrator.h>
#include <ibamr/StaggeredStokesBlockPreconditioner.h>
#include <ibamr/StaggeredStokesFACPreconditioner.h>
#include <ibamr/StaggeredStokesPhysicalBoundaryHelper.h>
#include <ibamr/StaggeredStokesSolver.h>
#include <ibamr/StokesSpecifications.h>
#include <ibamr/VCStaggeredStokesProjectionPreconditioner.h>
#include <ibamr/ibamr_enums.h>

#include <ibtk/CCPoissonSolverManager.h>
#include <ibtk/CartGridFunction.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/HierarchyMathOps.h>
#include <ibtk/KrylovLinearSolver.h>
#include <ibtk/LinearSolver.h>
#include <ibtk/NewtonKrylovSolver.h>
#include <ibtk/PoissonSolver.h>
#include <ibtk/PoissonUtilities.h>
#include <ibtk/SideDataSynchronization.h>
#include <ibtk/ibtk_enums.h>

#include <tbox/Array.h>
#include <tbox/Database.h>
#include <tbox/MathUtilities.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <BasePatchHierarchy.h>
#include <BasePatchLevel.h>
#include <CellVariable.h>
#include <ComponentSelector.h>
#include <EdgeVariable.h>
#include <GriddingAlgorithm.h>
#include <HierarchyCellDataOpsReal.h>
#include <HierarchyDataOpsReal.h>
#include <HierarchyEdgeDataOpsReal.h>
#include <HierarchyFaceDataOpsReal.h>
#include <HierarchyNodeDataOpsReal.h>
#include <HierarchySideDataOpsReal.h>
#include <IntVector.h>
#include <LocationIndexRobinBcCoefs.h>
#include <MultiblockDataTranslator.h>
#include <NodeVariable.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <PoissonSpecifications.h>
#include <SAMRAIVectorReal.h>
#include <SideVariable.h>
#include <Variable.h>
#include <VariableContext.h>
#include <VariableDatabase.h>
#include <VisItDataWriter.h>

#include <algorithm>
#include <deque>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include <ibamr/namespaces.h> // IWYU pragma: keep

namespace SAMRAI
{
namespace solv
{
template <int DIM>
class RobinBcCoefStrategy;
} // namespace solv
} // namespace SAMRAI

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Number of ghost cells used for each variable quantity.
static const int SIDEG = 1;

// Types of refining and coarsening to perform prior to setting coarse-fine
// boundary and physical boundary ghost cell values.
static const std::string DATA_REFINE_TYPE = "NONE";
static const bool USE_CF_INTERPOLATION = true;
static const std::string DATA_COARSEN_TYPE = "CUBIC_COARSEN";

// Whether to enforce consistent interpolated values at Type 2 coarse-fine
// interface ghost cells.
static const bool CONSISTENT_TYPE_2_BDRY = false;
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

INSVCStaggeredConservativeHierarchyIntegrator::INSVCStaggeredConservativeHierarchyIntegrator(std::string object_name,
                                                                                             Pointer<Database> input_db,
                                                                                             bool register_for_restart)
    : INSVCStaggeredHierarchyIntegrator(std::move(object_name), input_db, register_for_restart),
      d_rho_sc_bc_coefs(NDIM, nullptr)
{
    if (!(d_convective_difference_form == CONSERVATIVE))
    {
        TBOX_ERROR(d_object_name << "::INSVCStaggeredConservativeHierarchyIntegrator():\n"
                                 << " variable coefficient discretization\n"
                                 << " requires CONSERVATIVE convective difference form\n");
    }

    if (d_rho_is_const)
    {
        TBOX_ERROR(d_object_name << "::INSVCStaggeredConservativeHierarchyIntegrator():\n"
                                 << " conservative variable coefficient discretization\n"
                                 << " requires non-constant density\n");
    }

    // Initialize conservative mass and momentum integrator.
    Pointer<Database> mass_momentum_db = input_db->getDatabase("mass_momentum_integrator_db");
    if (mass_momentum_db->getString("density_time_stepping_type") == "SSPRK3" ||
        mass_momentum_db->getString("density_time_stepping_type") == "SSPRK2")
        d_rho_p_integrator = new INSVCStaggeredConservativeMassMomentumSSPRKIntegrator(
            "INSVCStaggeredConservativeHierarchyIntegrator::MassMomentumSSPRKIntegrator", mass_momentum_db);
    else
        d_rho_p_integrator = new INSVCStaggeredConservativeMassMomentumRKIntegrator(
            "INSVCStaggeredConservativeHierarchyIntegrator::MassMomentumRKIntegrator", mass_momentum_db);

#if (NDIM == 3)
    const std::string dens_ts = mass_momentum_db->getStringWithDefault("density_time_stepping_type", "SSPRK3");
    const std::string vel_lim = mass_momentum_db->getStringWithDefault("velocity_convective_limiter", "CUI");
    const std::string dens_lim = mass_momentum_db->getStringWithDefault("density_convective_limiter", "CUI");
    d_gpu_ssprk3_cui_ok = (dens_ts == "SSPRK3" && vel_lim == "CUI" && dens_lim == "CUI");
    if (input_db && input_db->getBoolWithDefault("use_gpu_fluid_backend", false))
    {
        d_gpu_bridge = std::make_unique<INSVCStaggeredConservativeGPUBridge>(input_db, d_object_name);
    }
#endif

    d_convective_op_type = "NONE";

    // Side centered state variable for density and interpolated density variable
    // for plotting.
    d_rho_sc_var = new SideVariable<NDIM, double>(d_object_name + "::rho_sc");
    d_rho_interp_cc_var = new CellVariable<NDIM, double>(d_object_name + "::rho_interp_cc", NDIM);

    return;
} // INSVCStaggeredConservativeHierarchyIntegrator

INSVCStaggeredConservativeHierarchyIntegrator::~INSVCStaggeredConservativeHierarchyIntegrator() = default;

void
INSVCStaggeredConservativeHierarchyIntegrator::initializeHierarchyIntegrator(
    Pointer<PatchHierarchy<NDIM>> hierarchy,
    Pointer<GriddingAlgorithm<NDIM>> gridding_alg)
{
    if (d_integrator_is_initialized) return;

    INSVCStaggeredHierarchyIntegrator::initializeHierarchyIntegrator(hierarchy, gridding_alg);

    // Get the density variable, which must be side-centered and maintained by the
    // INS integrator for
    // this conservative discretization form.
    const IntVector<NDIM> side_ghosts = SIDEG;
    const IntVector<NDIM> no_ghosts = 0;
    if (INSVCStaggeredHierarchyIntegrator::d_rho_var)
    {
        d_rho_sc_var = INSVCStaggeredHierarchyIntegrator::d_rho_var;
#if !defined(NDEBUG)
        TBOX_ASSERT(d_rho_sc_var);
        TBOX_ASSERT(d_rho_init_fcn || d_reset_rho_fcns.size() > 0);
#endif
        registerVariable(d_rho_sc_current_idx,
                         d_rho_sc_new_idx,
                         d_rho_sc_scratch_idx,
                         d_rho_sc_var,
                         side_ghosts,
                         d_rho_coarsen_type,
                         d_rho_refine_type,
                         d_rho_init_fcn);
    }
    else
    {
        TBOX_ERROR(
            "INSVCStaggeredConservativeHierarchyIntegrator::"
            "initializeHierarchyIntegrator():\n"
            << "  rho_is_const == false but no mass density variable has "
               "been registered.\n");
    }

    // Register variables for plotting.
    registerVariable(d_rho_interp_cc_idx, d_rho_interp_cc_var, no_ghosts, getCurrentContext());
    if (d_visit_writer)
    {
        if (d_output_rho)
        {
            d_visit_writer->registerPlotQuantity("rho_ins_cc", "VECTOR", d_rho_interp_cc_idx, 0, d_rho_scale);
        }
    }

    // Set various objects with conservative time integrator.
    Pointer<INSVCStaggeredConservativeMassMomentumRKIntegrator> rho_p_rk_integrator = d_rho_p_integrator;
    rho_p_rk_integrator->setSideCenteredVelocityBoundaryConditions(d_U_bc_coefs);
    d_rho_p_integrator->setDensityBoundaryConditions(d_rho_sc_bc_coefs);
    if (d_S_fcn) rho_p_rk_integrator->setMassDensitySourceTerm(d_S_fcn);

    return;
} // initializeHierarchyIntegrator

void
INSVCStaggeredConservativeHierarchyIntegrator::initializePatchHierarchy(Pointer<PatchHierarchy<NDIM>> hierarchy,
                                                                        Pointer<GriddingAlgorithm<NDIM>> gridding_alg)
{
    INSVCStaggeredHierarchyIntegrator::initializePatchHierarchy(hierarchy, gridding_alg);
    return;
} // initializePatchHierarhcy

void
INSVCStaggeredConservativeHierarchyIntegrator::preprocessIntegrateHierarchy(const double current_time,
                                                                            const double new_time,
                                                                            const int num_cycles)
{
    INSVCStaggeredHierarchyIntegrator::preprocessIntegrateHierarchy(current_time, new_time, num_cycles);

    // Get the current value of density and store it in scratch.  Note that
    // for conservative differencing, it is required that the side-centered
    // density is a state variable maintained by this integrator.
#if !defined(NDEBUG)
    TBOX_ASSERT(d_rho_sc_var);
    TBOX_ASSERT(d_rho_sc_current_idx >= 0);
    TBOX_ASSERT(d_rho_sc_scratch_idx >= 0);
#endif

    // Always allocate solver scratch vectors so postprocessIntegrateHierarchy
    // and any fallback replay operate on valid descriptors.
    d_U_rhs_vec->allocateVectorData(current_time);
    d_U_rhs_vec->setToScalar(0.0);
    d_P_rhs_vec->allocateVectorData(current_time);
    d_P_rhs_vec->setToScalar(0.0);
    if (!d_creeping_flow)
    {
        d_U_adv_vec->allocateVectorData(current_time);
        d_U_adv_vec->setToScalar(0.0);
        d_N_vec->allocateVectorData(current_time);
        d_N_vec->setToScalar(0.0);
    }

    bool executed_gpu_preprocess = false;
    bool rho_already_reset = false;
#if (NDIM == 3)
    if (d_gpu_bridge)
    {
        d_gpu_step_active = false;
        const double apply_time = current_time;
        for (unsigned k = 0; k < d_reset_rho_fcns.size(); ++k)
        {
            d_reset_rho_fcns[k](d_rho_sc_current_idx,
                                d_rho_sc_var,
                                d_hier_math_ops,
                                -1 /*cycle_num*/,
                                apply_time,
                                current_time,
                                new_time,
                                d_reset_rho_fcns_ctx[k]);
        }
        d_hier_sc_data_ops->copyData(d_rho_sc_scratch_idx,
                                     d_rho_sc_current_idx,
                                     /*interior_only*/ true);
        rho_already_reset = true;

        std::string gpu_reason;
        if (canUseGpuCandidate2(current_time, new_time, num_cycles, gpu_reason))
        {
            double rel_tol = 1.0e-5, abs_tol = 1.0e-50;
            int max_iters = 100;
            std::string ksp_type_unused;
            INSVCStaggeredConservativeGPUBridge::extractEffectiveSolverSettings(
                d_stokes_solver, d_stokes_solver_db, rel_tol, abs_tol, max_iters, ksp_type_unused);
            const double dt = new_time - current_time;
            const bool is_first_step = IBTK::rel_equal_eps(d_integrator_time, d_start_time) || d_dt_previous.empty();
            const double dt_prev = is_first_step ? dt : d_dt_previous[0];
            const int u_old_idx = is_first_step ? -1 : d_U_old_current_idx;
            const double mu0 = d_problem_coefs.getMu();
            const double fallback_rho0 = d_problem_coefs.getRho();
            if (d_gpu_bridge->runPreprocess(d_hierarchy,
                                            d_U_current_idx,
                                            u_old_idx,
                                            d_P_current_idx,
                                            d_rho_sc_current_idx,
                                            mu0,
                                            fallback_rho0,
                                            dt,
                                            dt_prev,
                                            d_integrator_step,
                                            is_first_step,
                                            d_gpu_hierarchy_dirty,
                                            rel_tol,
                                            abs_tol,
                                            max_iters,
                                            d_gpu_uniform_rho,
                                            d_gpu_uniform_rho_val,
                                            gpu_reason))
            {
                d_gpu_step_active = true;
                d_gpu_hierarchy_dirty = false;
                executed_gpu_preprocess = true;
            }
        }
        if (!executed_gpu_preprocess)
        {
            if (!d_gpu_bridge->fallbackToCpu())
            {
                TBOX_ERROR(d_object_name
                           << "::preprocessIntegrateHierarchy(): GPU backend unavailable or failed with fallback_to_cpu=FALSE: "
                           << gpu_reason << "\n");
            }
            if (IBTK::IBTK_MPI::getRank() == 0)
            {
                plog << "[C2_GPU_FALLBACK_CPU] phase=preprocess step=" << d_integrator_step
                     << " reason=" << gpu_reason << "\n" << std::flush;
            }
            d_gpu_step_active = false;
            d_gpu_hierarchy_dirty = true;
            d_gpu_brinkman_dirty = true;
        }
    }
#endif

    if (!executed_gpu_preprocess)
    {
        runCpuPreprocessFluidPrep(current_time, new_time, rho_already_reset);
    }

    // Execute any registered callbacks.
    executePreprocessIntegrateHierarchyCallbackFcns(current_time, new_time, num_cycles);
    return;
} // preprocessIntegrateHierarchy

void
INSVCStaggeredConservativeHierarchyIntegrator::runCpuPreprocessFluidPrep(const double current_time,
                                                                          const double new_time,
                                                                          const bool rho_already_reset)
{
    const double dt = new_time - current_time;
    const double apply_time = current_time;
    if (!rho_already_reset)
    {
        for (unsigned k = 0; k < d_reset_rho_fcns.size(); ++k)
        {
            d_reset_rho_fcns[k](d_rho_sc_current_idx,
                                d_rho_sc_var,
                                d_hier_math_ops,
                                -1 /*cycle_num*/,
                                apply_time,
                                current_time,
                                new_time,
                                d_reset_rho_fcns_ctx[k]);
        }
        d_hier_sc_data_ops->copyData(d_rho_sc_scratch_idx,
                                     d_rho_sc_current_idx,
                                     /*interior_only*/ true);
    }

    if (!d_mu_is_const && d_mu_var)
    {
        for (unsigned k = 0; k < d_reset_mu_fcns.size(); ++k)
        {
            d_reset_mu_fcns[k](d_mu_current_idx,
                               d_mu_var,
                               d_hier_math_ops,
                               -1 /*cycle_num*/,
                               apply_time,
                               current_time,
                               new_time,
                               d_reset_mu_fcns_ctx[k]);
        }
    }

    // Get the current value of viscosity
    if (!d_mu_is_const)
    {
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        int mu_current_idx;
        if (d_adv_diff_hier_integrators.size() > 0 && d_mu_adv_diff_var)
        {
            mu_current_idx = var_db->mapVariableAndContextToIndex(
                d_mu_adv_diff_var, d_adv_diff_hier_integrators[d_mu_adv_diff_idx]->getCurrentContext());
        }
        else
        {
            mu_current_idx = d_mu_current_idx;
        }

        d_hier_cc_data_ops->copyData(d_mu_scratch_idx,
                                     mu_current_idx,
                                     /*interior_only*/ true);
        d_mu_bdry_bc_fill_op->fillData(current_time);

        // Interpolate onto node or edge centers
        if (d_mu_vc_interp_type == VC_AVERAGE_INTERP)
        {
            d_hier_math_ops->interp_ghosted(
                d_mu_interp_idx, d_mu_interp_var, d_mu_scratch_idx, d_mu_var, d_no_fill_op, current_time);
        }
        else if (d_mu_vc_interp_type == VC_HARMONIC_INTERP)
        {
            d_hier_math_ops->harmonic_interp_ghosted(
                d_mu_interp_idx, d_mu_interp_var, d_mu_scratch_idx, d_mu_var, d_no_fill_op, current_time);
        }
        else
        {
            TBOX_ERROR("this statement should not be reached");
        }

        // Store the viscosities for later use
        d_hier_cc_data_ops->copyData(d_mu_linear_op_idx,
                                     d_mu_scratch_idx,
                                     /*interior_only*/ false);
#if (NDIM == 2)
        d_hier_nc_data_ops->copyData(d_mu_interp_linear_op_idx,
                                     d_mu_interp_idx,
                                     /*interior_only*/ false);
#elif (NDIM == 3)
        d_hier_ec_data_ops->copyData(d_mu_interp_linear_op_idx,
                                     d_mu_interp_idx,
                                     /*interior_only*/ false);
#endif
    }

    // Zero pre-allocated solver scratch vectors cleanly for CPU prep or fallback replay.
    d_U_rhs_vec->setToScalar(0.0);
    d_P_rhs_vec->setToScalar(0.0);
    if (!d_creeping_flow)
    {
        d_U_adv_vec->setToScalar(0.0);
        d_N_vec->setToScalar(0.0);
    }

    // Cache BC data.
    d_bc_helper->cacheBcCoefData(d_bc_coefs, new_time, d_hierarchy);

    // Compute viscous right-hand side terms
    const double mu = d_mu_is_const ? d_problem_coefs.getMu() : -1.0;
    const double lambda = d_problem_coefs.getLambda();
    double K_rhs = 0.0;
    switch (d_viscous_time_stepping_type)
    {
    case BACKWARD_EULER:
        K_rhs = 0.0;
        break;
    case FORWARD_EULER:
        K_rhs = 1.0;
        break;
    case TRAPEZOIDAL_RULE:
        K_rhs = 0.5;
        break;
    default:
        TBOX_ERROR("this statement should not be reached");
    }

    PoissonSpecifications U_rhs_problem_coefs(d_object_name + "::U_rhs_problem_coefs");
    U_rhs_problem_coefs.setCConstant(-K_rhs * lambda);

    // rhs_D_{ec,nc} = K * mu
    if (d_mu_is_const)
    {
#if (NDIM == 2)
        d_hier_nc_data_ops->setToScalar(d_velocity_rhs_D_idx,
                                        +K_rhs * mu,
                                        /*interior_only*/ false);
#elif (NDIM == 3)
        d_hier_ec_data_ops->setToScalar(d_velocity_rhs_D_idx,
                                        +K_rhs * mu,
                                        /*interior_only*/ false);
#endif
    }
    else
    {
#if (NDIM == 2)
        d_hier_nc_data_ops->scale(d_velocity_rhs_D_idx,
                                  +K_rhs,
                                  d_mu_interp_idx,
                                  /*interior_only*/ false);
#elif (NDIM == 3)
        d_hier_ec_data_ops->scale(d_velocity_rhs_D_idx,
                                  +K_rhs,
                                  d_mu_interp_idx,
                                  /*interior_only*/ false);
#endif
    }
    U_rhs_problem_coefs.setDPatchDataId(d_velocity_rhs_D_idx);

    const int U_rhs_idx = d_U_rhs_vec->getComponentDescriptorIndex(0);
    const Pointer<SideVariable<NDIM, double>> U_rhs_var = d_U_rhs_vec->getComponentVariable(0);
    d_hier_sc_data_ops->copyData(d_U_scratch_idx, d_U_current_idx);
    StaggeredStokesPhysicalBoundaryHelper::setupBcCoefObjects(d_U_bc_coefs,
                                                              /*P_bc_coef*/ nullptr,
                                                              d_U_scratch_idx,
                                                              /*P_data_idx*/ -1,
                                                              /*homogeneous_bc*/ false);
    d_U_bdry_bc_fill_op->fillData(current_time);
    StaggeredStokesPhysicalBoundaryHelper::resetBcCoefObjects(d_U_bc_coefs,
                                                              /*P_bc_coef*/ nullptr);
    d_bc_helper->enforceDivergenceFreeConditionAtBoundary(d_U_scratch_idx);
    // RHS^n = (C_rhs*I + L(D_rhs))*U^n
    d_hier_math_ops->vc_laplace(U_rhs_idx,
                                U_rhs_var,
                                1.0,
                                U_rhs_problem_coefs.getCConstant(),
                                U_rhs_problem_coefs.getDPatchDataId(),
#if (NDIM == 2)
                                Pointer<NodeVariable<NDIM, double>>(nullptr),
#elif (NDIM == 3)
                                Pointer<EdgeVariable<NDIM, double>>(nullptr),
#endif
                                d_U_scratch_idx,
                                d_U_var,
                                d_no_fill_op,
                                current_time,
                                d_mu_vc_interp_type);

    // Add the momentum portion of the RHS in the case of conservative
    // discretization form
    // RHS^n = RHS^n + 1/dt*(rho*U)^n
    d_hier_sc_data_ops->multiply(d_temp_sc_idx, d_rho_sc_scratch_idx, d_U_scratch_idx, /*interior_only*/ true);
    d_hier_sc_data_ops->axpy(U_rhs_idx,
                             1.0 / dt,
                             d_temp_sc_idx,
                             U_rhs_idx,
                             /*interior_only*/ true);
    d_hier_sc_data_ops->copyData(d_U_src_idx,
                                 d_U_scratch_idx,
                                 /*interior_only*/ false);

    // Set the initial guess.
    d_hier_sc_data_ops->copyData(d_U_new_idx, d_U_current_idx);
    d_hier_cc_data_ops->copyData(d_P_new_idx, d_P_current_idx);

    // Set up inhomogeneous BCs.
    d_stokes_solver->setHomogeneousBc(false);

    // Initialize any registered advection-diffusion solver.
    for (const auto& adv_diff_hier_integrator : d_adv_diff_hier_integrators)
    {
        const int adv_diff_num_cycles = adv_diff_hier_integrator->getNumberOfCycles();
        if (adv_diff_num_cycles != d_current_num_cycles && d_current_num_cycles != 1)
        {
            TBOX_ERROR(d_object_name << "::preprocessIntegrateHierarchy():\n"
                                     << "  attempting to perform " << d_current_num_cycles
                                     << " cycles of fixed point iteration.\n"
                                     << "  number of cycles required by coupled advection-diffusion "
                                        "solver = "
                                     << adv_diff_num_cycles << ".\n"
                                     << "  current implementation requires either that both solvers use "
                                        "the same "
                                        "number of cycles,\n"
                                     << "  or that the Navier-Stokes solver use only a single cycle.\n");
        }
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        const int U_adv_diff_current_idx =
            var_db->mapVariableAndContextToIndex(d_U_adv_diff_var, adv_diff_hier_integrator->getCurrentContext());
        if (isAllocatedPatchData(U_adv_diff_current_idx))
        {
            INSVCStaggeredHierarchyIntegrator::copySideToFace(U_adv_diff_current_idx, d_U_current_idx, d_hierarchy);
        }
        adv_diff_hier_integrator->preprocessIntegrateHierarchy(current_time, new_time, adv_diff_num_cycles);
        const int U_adv_diff_scratch_idx =
            var_db->mapVariableAndContextToIndex(d_U_adv_diff_var, adv_diff_hier_integrator->getScratchContext());
        if (isAllocatedPatchData(U_adv_diff_scratch_idx))
        {
            d_hier_fc_data_ops->copyData(U_adv_diff_scratch_idx, U_adv_diff_current_idx);
        }
        const int U_adv_diff_new_idx =
            var_db->mapVariableAndContextToIndex(d_U_adv_diff_var, adv_diff_hier_integrator->getNewContext());
        if (isAllocatedPatchData(U_adv_diff_new_idx))
        {
            d_hier_fc_data_ops->copyData(U_adv_diff_new_idx, U_adv_diff_current_idx);
        }
    }

    // Account for the convective acceleration term.
    if (!d_creeping_flow)
    {
        d_rho_p_integrator->setSolutionTime(current_time);
        d_rho_p_integrator->setTimeInterval(current_time, new_time);

        // For conservative momentum discretization, an approximation to rho^{n+1}
        // will be computed from rho^{n}, which requires additional options to be
        // set.

        // Set the rho^{n} density
        d_rho_p_integrator->setDensityPatchDataIndex(d_rho_sc_current_idx);

        // Set the convective derivative patch data index.
        const int N_idx = d_N_vec->getComponentDescriptorIndex(0);
        d_rho_p_integrator->setConvectiveDerivativePatchDataIndex(N_idx);

        // Data for the conservative time integrator is for cycle 0
        const int ins_cycle_num = 0;
        d_rho_p_integrator->setCycleNumber(ins_cycle_num);

        // Set the velocities used to update the density and the previous time step
        // size
        if (d_integrator_step == 0)
        {
            d_rho_p_integrator->setFluidVelocityPatchDataIndices(
                /*old*/ -1, /*current*/ d_U_current_idx, /*new*/ -1);
        }
        else
        {
            d_rho_p_integrator->setFluidVelocityPatchDataIndices(
                /*old*/ d_U_old_current_idx, /*current*/ d_U_current_idx, /*new*/ -1);
            d_rho_p_integrator->setPreviousTimeStepSize(d_dt_previous[0]);
        }

        // Integrate density and convective momentum.
        d_rho_p_integrator->integrate(dt);
    }

    return;
} // runCpuPreprocessFluidPrep

void
INSVCStaggeredConservativeHierarchyIntegrator::integrateHierarchySpecialized(const double current_time,
                                                                             const double new_time,
                                                                             const int cycle_num)
{
    INSVCStaggeredHierarchyIntegrator::integrateHierarchySpecialized(current_time, new_time, cycle_num);

#if (NDIM == 3)
    if (d_gpu_step_active && d_gpu_bridge)
    {
        const double dt = new_time - current_time;
        const double half_time = current_time + 0.5 * dt;
        std::string gpu_reason;
        double p_in_new = 0.0;
        bool gpu_ok = true;

        if (cycle_num != 0)
        {
            gpu_ok = false;
            gpu_reason = "cycle_num_gt_0";
        }
        else if (d_gpu_bridge->forceCpuFallbackStep() >= 0 &&
                 d_integrator_step == d_gpu_bridge->forceCpuFallbackStep())
        {
            gpu_ok = false;
            gpu_reason = "forced_cpu_fallback_step";
        }
        else if (!INSVCStaggeredConservativeGPUBridge::inspectPressureDrivenHalfZBcs(
                     d_hierarchy, d_U_var, d_U_scratch_idx, d_bc_coefs, half_time, p_in_new, gpu_reason))
        {
            gpu_ok = false;
        }

        if (gpu_ok)
        {
            using SynchronizationTransactionComponent = SideDataSynchronization::SynchronizationTransactionComponent;
            SynchronizationTransactionComponent default_synch_transaction =
                SynchronizationTransactionComponent(d_U_scratch_idx, d_U_coarsen_type);

            // Evaluate and synchronize Brinkman penalization mask L_b on CPU
            d_hier_sc_data_ops->setToScalar(d_velocity_L_idx, 0.0);
            for (auto& brinkman_force : d_brinkman_force)
            {
                brinkman_force->demarcateBrinkmanZone(d_velocity_L_idx, new_time, cycle_num);
            }
            SynchronizationTransactionComponent L_synch_transaction =
                SynchronizationTransactionComponent(d_velocity_L_idx, "CONSERVATIVE_COARSEN");
            d_side_synch_op->resetTransactionComponent(L_synch_transaction);
            d_side_synch_op->synchronizeData(d_integrator_time);
            d_side_synch_op->resetTransactionComponent(default_synch_transaction);

            // Check optional Brinkman target velocity and external body force
            int f_idx = -1;
            bool has_f = false;
            if (!d_brinkman_force.empty())
            {
                d_hier_sc_data_ops->setToScalar(d_temp_sc_idx, 0.0);
                for (auto& brinkman_force : d_brinkman_force)
                {
                    brinkman_force->computeBrinkmanVelocity(d_temp_sc_idx, new_time, cycle_num);
                }
                int local_has_bvel = 0;
                const int finest_ln_check = d_hierarchy->getFinestLevelNumber();
                for (int ln = 0; ln <= finest_ln_check && !local_has_bvel; ++ln)
                {
                    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
                    for (PatchLevel<NDIM>::Iterator p(level); p && !local_has_bvel; p++)
                    {
                        Pointer<Patch<NDIM>> patch = level->getPatch(p());
                        Pointer<SideData<NDIM, double>> tmp_data = patch->getPatchData(d_temp_sc_idx);
                        for (int a = 0; a < NDIM && !local_has_bvel; ++a)
                        {
                            const Box<NDIM> sbox = SideGeometry<NDIM>::toSideBox(patch->getBox(), a);
                            const ArrayData<NDIM, double>& arr = tmp_data->getArrayData(a);
                            const Box<NDIM>& abox = arr.getBox();
                            const double* ptr = arr.getPointer(0);
                            const int gnx = abox.numberCells(0);
                            const int gny = abox.numberCells(1);
                            const int ox = sbox.lower(0) - abox.lower(0);
                            const int oy = sbox.lower(1) - abox.lower(1);
                            const int oz = sbox.lower(2) - abox.lower(2);
                            const int sx = sbox.numberCells(0);
                            const int sy = sbox.numberCells(1);
                            const int sz = sbox.numberCells(2);
                            for (int k = 0; k < sz && !local_has_bvel; ++k)
                            {
                                for (int j = 0; j < sy && !local_has_bvel; ++j)
                                {
                                    const size_t base =
                                        static_cast<size_t>(ox) +
                                        static_cast<size_t>(gnx) *
                                            (static_cast<size_t>(oy + j) +
                                             static_cast<size_t>(gny) * static_cast<size_t>(oz + k));
                                    for (int i = 0; i < sx; ++i)
                                    {
                                        if (ptr[base + static_cast<size_t>(i)] != 0.0)
                                        {
                                            local_has_bvel = 1;
                                            break;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                if (IBTK_MPI::maxReduction(local_has_bvel) != 0)
                {
                    d_hier_sc_data_ops->copyData(d_U_scratch_idx, d_temp_sc_idx, /*interior_only*/ true);
                    SynchronizationTransactionComponent bvel_synch(d_U_scratch_idx, "CONSERVATIVE_COARSEN");
                    d_side_synch_op->resetTransactionComponent(bvel_synch);
                    d_side_synch_op->synchronizeData(d_integrator_time);
                    d_side_synch_op->resetTransactionComponent(default_synch_transaction);
                    d_hier_sc_data_ops->copyData(d_temp_sc_idx, d_U_scratch_idx, /*interior_only*/ true);
                    f_idx = d_temp_sc_idx;
                    has_f = true;
                }
            }
            if (d_F_fcn)
            {
                const double half_time = current_time + 0.5 * dt;
                d_F_fcn->setDataOnPatchHierarchy(d_F_scratch_idx, d_F_var, d_hierarchy, half_time);
                if (has_f)
                {
                    d_hier_sc_data_ops->add(d_temp_sc_idx, d_temp_sc_idx, d_F_scratch_idx);
                }
                else
                {
                    f_idx = d_F_scratch_idx;
                    has_f = true;
                }
            }

            const bool download_rho = (!d_gpu_uniform_rho || d_output_rho);
            gpu_ok = d_gpu_bridge->runIntegrateSolve(d_hierarchy,
                                                     d_integrator_step,
                                                     d_velocity_L_idx,
                                                     f_idx,
                                                     has_f,
                                                     dt,
                                                     p_in_new,
                                                     d_gpu_brinkman_dirty,
                                                     download_rho,
                                                     d_U_new_idx,
                                                     d_P_new_idx,
                                                     d_rho_sc_new_idx,
                                                     d_enable_logging && d_enable_logging_solver_iterations,
                                                     d_enable_logging,
                                                     gpu_reason);
            if (gpu_ok)
            {
                d_gpu_brinkman_dirty = false;
                d_hier_sc_data_ops->copyData(d_U_scratch_idx, d_U_new_idx, /*interior_only*/ true);
                d_side_synch_op->resetTransactionComponent(default_synch_transaction);
                d_side_synch_op->synchronizeData(current_time);
                d_hier_sc_data_ops->copyData(d_U_new_idx, d_U_scratch_idx, /*interior_only*/ true);
                if (!download_rho)
                {
                    d_hier_sc_data_ops->setToScalar(d_rho_sc_new_idx, d_gpu_uniform_rho_val);
                    d_hier_sc_data_ops->copyData(d_rho_sc_scratch_idx, d_rho_sc_new_idx);
                }
                else
                {
                    d_hier_sc_data_ops->copyData(d_rho_sc_scratch_idx, d_rho_sc_new_idx);
                    SynchronizationTransactionComponent rho_new_synch(d_rho_sc_scratch_idx, d_rho_coarsen_type);
                    d_side_synch_op->resetTransactionComponent(rho_new_synch);
                    d_side_synch_op->synchronizeData(d_integrator_time);
                }
                d_side_synch_op->resetTransactionComponent(default_synch_transaction);
                d_hier_sc_data_ops->copyData(d_rho_linear_op_idx,
                                             d_rho_sc_scratch_idx,
                                             /*interior_only*/ true);
                if (d_F_fcn)
                {
                    d_hier_sc_data_ops->copyData(d_F_new_idx, d_F_scratch_idx);
                }
                return;
            }
        }

        if (!d_gpu_bridge->fallbackToCpu())
        {
            TBOX_ERROR(d_object_name
                       << "::integrateHierarchySpecialized(): GPU solve failed with fallback_to_cpu=FALSE: "
                       << gpu_reason << "\n");
        }
        if (IBTK_MPI::getRank() == 0)
        {
            plog << "[C2_GPU_FALLBACK_CPU] phase=integrate step=" << d_integrator_step
                 << " reason=" << gpu_reason << "\n" << std::flush;
        }
        d_gpu_step_active = false;
        d_gpu_hierarchy_dirty = true;
        d_gpu_brinkman_dirty = true;
        d_velocity_solver_needs_init = true;
        d_pressure_solver_needs_init = true;
        d_stokes_solver_needs_init = true;
        runCpuPreprocessFluidPrep(current_time, new_time, /*rho_already_reset=*/true);
    }
#endif
    // Get the coarsest and finest level numbers.
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();

    // Update the state variables of any linked advection-diffusion solver.
    // NOTE: This also updates rho and mu if they are maintained by adv-diff
    // integrator.
    for (const auto& adv_diff_hier_integrator : d_adv_diff_hier_integrators)
    {
        adv_diff_hier_integrator->integrateHierarchy(current_time, new_time, cycle_num);
    }

    // Update viscosity if it is maintained by the fluid integrator.
    const double apply_time = new_time;
    if (!d_mu_is_const && d_mu_var)
    {
        for (unsigned k = 0; k < d_reset_mu_fcns.size(); ++k)
        {
            d_reset_mu_fcns[k](d_mu_new_idx,
                               d_mu_var,
                               d_hier_math_ops,
                               cycle_num,
                               apply_time,
                               current_time,
                               new_time,
                               d_reset_mu_fcns_ctx[k]);
        }
    }

    if (!d_mu_is_const)
    {
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        int mu_new_idx;
        if (d_adv_diff_hier_integrators.size() > 0 && d_mu_adv_diff_var)
        {
            mu_new_idx = var_db->mapVariableAndContextToIndex(
                d_mu_adv_diff_var, d_adv_diff_hier_integrators[d_mu_adv_diff_idx]->getNewContext());
        }
        else
        {
            mu_new_idx = d_mu_new_idx;
        }
        d_hier_cc_data_ops->copyData(d_mu_scratch_idx,
                                     mu_new_idx,
                                     /*interior_only*/ true);
        d_mu_bdry_bc_fill_op->fillData(new_time);

        // Interpolate onto node or edge centers
        if (d_mu_vc_interp_type == VC_AVERAGE_INTERP)
        {
            d_hier_math_ops->interp_ghosted(
                d_mu_interp_idx, d_mu_interp_var, d_mu_scratch_idx, d_mu_var, d_no_fill_op, new_time);
        }
        else if (d_mu_vc_interp_type == VC_HARMONIC_INTERP)
        {
            d_hier_math_ops->harmonic_interp_ghosted(
                d_mu_interp_idx, d_mu_interp_var, d_mu_scratch_idx, d_mu_var, d_no_fill_op, new_time);
        }
        else
        {
            TBOX_ERROR("this statement should not be reached");
        }

        // Store the viscosities for later use
        d_hier_cc_data_ops->copyData(d_mu_linear_op_idx,
                                     d_mu_scratch_idx,
                                     /*interior_only*/ false);
#if (NDIM == 2)
        d_hier_nc_data_ops->copyData(d_mu_interp_linear_op_idx,
                                     d_mu_interp_idx,
                                     /*interior_only*/ false);
#elif (NDIM == 3)
        d_hier_ec_data_ops->copyData(d_mu_interp_linear_op_idx,
                                     d_mu_interp_idx,
                                     /*interior_only*/ false);
#endif
    }

    // In the special case of a conservative discretization form, the updated
    // density is calculated by application of the mass and convective
    // momentum integrator.
    if (!d_creeping_flow)
    {
        const int N_idx = d_N_vec->getComponentDescriptorIndex(0);
        // Update N_idx if necessary
        if (cycle_num > 0)
        {
            const double dt = new_time - current_time;
            const double half_time = current_time + 0.5 * dt;
            d_rho_p_integrator->setSolutionTime(half_time);

            // Set the cycle number
            d_rho_p_integrator->setCycleNumber(cycle_num);

            // Set the patch data index for convective derivative.
            d_rho_p_integrator->setConvectiveDerivativePatchDataIndex(N_idx);

            // Always set to current because we want to update rho^{n} to rho^{n+1}
            d_rho_p_integrator->setDensityPatchDataIndex(d_rho_sc_current_idx);

            // Set the velocities used to update the density
            if (d_integrator_step == 0)
            {
                d_rho_p_integrator->setFluidVelocityPatchDataIndices(
                    /*old*/ -1, /*current*/ d_U_current_idx, /*new*/ d_U_new_idx);
            }
            else
            {
                d_rho_p_integrator->setFluidVelocityPatchDataIndices(
                    /*old*/ d_U_old_current_idx,
                    /*current*/ d_U_current_idx,
                    /*new*/ d_U_new_idx);
                d_rho_p_integrator->setPreviousTimeStepSize(d_dt_previous[0]);
            }

            d_rho_p_integrator->integrate(dt);
        }

        // Set the full convective term depending on the time stepping type
        d_hier_sc_data_ops->copyData(d_N_full_idx, N_idx, /*interior_only*/ true);
    }
    const int rho_sc_new_idx = d_rho_p_integrator->getUpdatedDensityPatchDataIndex();
    d_hier_sc_data_ops->copyData(d_rho_sc_new_idx,
                                 rho_sc_new_idx,
                                 /*interior_only*/ true);

    // Copy new into scratch
    d_hier_sc_data_ops->copyData(d_rho_sc_scratch_idx, d_rho_sc_new_idx);

    // Synchronize newest density
    using SynchronizationTransactionComponent = SideDataSynchronization::SynchronizationTransactionComponent;
    SynchronizationTransactionComponent rho_scratch_synch_transaction =
        SynchronizationTransactionComponent(d_rho_sc_scratch_idx, d_rho_coarsen_type);
    d_side_synch_op->resetTransactionComponent(rho_scratch_synch_transaction);
    d_side_synch_op->synchronizeData(d_integrator_time);
    SynchronizationTransactionComponent default_synch_transaction =
        SynchronizationTransactionComponent(d_U_scratch_idx, d_U_coarsen_type);
    d_side_synch_op->resetTransactionComponent(default_synch_transaction);

    // Store the density for later use
    d_hier_sc_data_ops->copyData(d_rho_linear_op_idx,
                                 d_rho_sc_scratch_idx,
                                 /*interior_only*/ true);

    // Compute the Brinkman contribution to the velocity operator.
    d_hier_sc_data_ops->setToScalar(d_velocity_L_idx, 0.0);
    for (auto& brinkman_force : d_brinkman_force)
    {
        brinkman_force->demarcateBrinkmanZone(d_velocity_L_idx, new_time, cycle_num);
    }

    // Synchronize Brinkman coefficients.
    SynchronizationTransactionComponent L_synch_transaction =
        SynchronizationTransactionComponent(d_velocity_L_idx, "CONSERVATIVE_COARSEN");
    d_side_synch_op->resetTransactionComponent(L_synch_transaction);
    d_side_synch_op->synchronizeData(d_integrator_time);
    d_side_synch_op->resetTransactionComponent(default_synch_transaction);

    // Update the solvers and operators to take into account new state variables
    updateOperatorsAndSolvers(current_time, new_time);

    // Compute the Brinkman velocity for the RHS vector.
    d_hier_sc_data_ops->setToScalar(d_velocity_L_idx, 0.0);
    for (auto& brinkman_force : d_brinkman_force)
    {
        brinkman_force->computeBrinkmanVelocity(d_velocity_L_idx, new_time, cycle_num);
    }
    d_side_synch_op->resetTransactionComponent(L_synch_transaction);
    d_side_synch_op->synchronizeData(d_integrator_time);
    d_side_synch_op->resetTransactionComponent(default_synch_transaction);

    // Setup the solution and right-hand-side vectors.
    setupSolverVectors(d_sol_vec, d_rhs_vec, current_time, new_time, cycle_num);

    // Scale rhs if necessary
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        d_hier_sc_data_ops->resetLevels(ln, ln);
        const double A_scale = d_operator_scale_factor;
        if (A_scale != 1.0)
        {
            d_hier_sc_data_ops->scale(d_rhs_vec->getComponentDescriptorIndex(0),
                                      A_scale,
                                      d_rhs_vec->getComponentDescriptorIndex(0),
                                      /*interior_only*/ true);
        }
        d_hier_sc_data_ops->resetLevels(coarsest_ln, finest_ln);
    }

    // Solve for u(n+1), p(n+1/2).
    d_stokes_solver->solveSystem(*d_sol_vec, *d_rhs_vec);

    // Unscale rhs if necessary
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        d_hier_sc_data_ops->resetLevels(ln, ln);
        const double A_scale = d_operator_scale_factor;
        if (A_scale != 1.0)
        {
            d_hier_sc_data_ops->scale(d_rhs_vec->getComponentDescriptorIndex(0),
                                      1.0 / A_scale,
                                      d_rhs_vec->getComponentDescriptorIndex(0),
                                      /*interior_only*/ true);
        }
        d_hier_sc_data_ops->resetLevels(coarsest_ln, finest_ln);
    }

    if (d_enable_logging && d_enable_logging_solver_iterations)
        plog << d_object_name
             << "::integrateHierarchy(): stokes solve number of iterations = " << d_stokes_solver->getNumIterations()
             << "\n";
    if (d_enable_logging)
        plog << d_object_name
             << "::integrateHierarchy(): stokes solve residual norm        = " << d_stokes_solver->getResidualNorm()
             << "\n";
    if (d_explicitly_remove_nullspace) removeNullSpace(d_sol_vec);

    // Reset the solution and right-hand-side vectors.
    resetSolverVectors(d_sol_vec, d_rhs_vec, current_time, new_time, cycle_num);

    // Update the state variables of any linked advection-diffusion solver.
    for (const auto& adv_diff_hier_integrator : d_adv_diff_hier_integrators)
    {
        // Update the advection velocities used by the advection-diffusion
        // solver.
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        const int U_adv_diff_new_idx =
            var_db->mapVariableAndContextToIndex(d_U_adv_diff_var, adv_diff_hier_integrator->getNewContext());
        if (isAllocatedPatchData(U_adv_diff_new_idx))
        {
            INSVCStaggeredHierarchyIntegrator::copySideToFace(U_adv_diff_new_idx, d_U_new_idx, d_hierarchy);
        }
        const int U_adv_diff_current_idx =
            var_db->mapVariableAndContextToIndex(d_U_adv_diff_var, adv_diff_hier_integrator->getCurrentContext());
        const int U_adv_diff_scratch_idx =
            var_db->mapVariableAndContextToIndex(d_U_adv_diff_var, adv_diff_hier_integrator->getScratchContext());
        if (isAllocatedPatchData(U_adv_diff_scratch_idx))
        {
            d_hier_fc_data_ops->linearSum(U_adv_diff_scratch_idx, 0.5, U_adv_diff_current_idx, 0.5, U_adv_diff_new_idx);
        }

        // Update the state variables maintained by the advection-diffusion
        // solver.
        //
        // NOTE: We already performed cycle 0 above.
        const int adv_diff_num_cycles = adv_diff_hier_integrator->getNumberOfCycles();
        if (d_current_num_cycles != adv_diff_num_cycles)
        {
#if !defined(NDEBUG)
            TBOX_ASSERT(d_current_num_cycles == 1);
#endif
            for (int adv_diff_cycle_num = 1; adv_diff_cycle_num < adv_diff_num_cycles; ++adv_diff_cycle_num)
            {
                adv_diff_hier_integrator->integrateHierarchy(current_time, new_time, adv_diff_cycle_num);
            }
        }
    }

    // Re-update viscosity if it is maintained by the integrator
    // using the newest available data from INS and advection-diffusion solvers
    if (d_current_num_cycles == cycle_num + 1)
    {
        if (!d_mu_is_const && d_mu_var)
        {
            for (unsigned k = 0; k < d_reset_mu_fcns.size(); ++k)
            {
                d_reset_mu_fcns[k](d_mu_new_idx,
                                   d_mu_var,
                                   d_hier_math_ops,
                                   cycle_num,
                                   apply_time,
                                   current_time,
                                   new_time,
                                   d_reset_mu_fcns_ctx[k]);
            }
        }
    }

    return;
} // integrateHierarchy

void
INSVCStaggeredConservativeHierarchyIntegrator::postprocessIntegrateHierarchy(const double current_time,
                                                                             const double new_time,
                                                                             const bool skip_synchronize_new_state_data,
                                                                             const int num_cycles)
{
    INSVCStaggeredHierarchyIntegrator::postprocessIntegrateHierarchy(
        current_time, new_time, skip_synchronize_new_state_data, num_cycles);

    return;
} // postprocessIntegrateHierarchy

void
INSVCStaggeredConservativeHierarchyIntegrator::removeNullSpace(const Pointer<SAMRAIVectorReal<NDIM, double>>& sol_vec)
{
    INSVCStaggeredHierarchyIntegrator::removeNullSpace(sol_vec);
    return;
} // removeNullSpace

void
INSVCStaggeredConservativeHierarchyIntegrator::registerMassDensityBoundaryConditions(
    RobinBcCoefStrategy<NDIM>* rho_bc_coef)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
#endif
    std::vector<RobinBcCoefStrategy<NDIM>*> rho_sc_bc_coefs(NDIM);
    for (unsigned int d = 0; d < NDIM; ++d) rho_sc_bc_coefs[d] = rho_bc_coef;
    d_rho_sc_bc_coefs = rho_sc_bc_coefs;
    return;
} // registerMassDensityBoundaryConditions

void
INSVCStaggeredConservativeHierarchyIntegrator::registerMassDensityBoundaryConditions(
    const std::vector<RobinBcCoefStrategy<NDIM>*>& rho_sc_bc_coefs)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
    TBOX_ASSERT(rho_sc_bc_coefs.size() == NDIM);
#endif
    d_rho_sc_bc_coefs = rho_sc_bc_coefs;
    return;
} // registerMassDensityBoundaryConditions

void
INSVCStaggeredConservativeHierarchyIntegrator::registerMassDensitySourceTerm(Pointer<CartGridFunction> S_fcn)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
#endif
    if (!d_S_fcn)
    {
        d_S_fcn = S_fcn;
    }
    else
    {
        TBOX_ERROR(d_object_name << "::INSVCStaggeredConservativeHierarchyIntegrator():\n"
                                 << " present implementation allows for only one mass density source\n"
                                 << " term to be set. Consider combining source terms into single "
                                    "CartGridFunction.\n");
    }
    return;
} // registerMassDensitySourceTerm

int
INSVCStaggeredConservativeHierarchyIntegrator::getNumberOfCycles() const
{
    return d_num_cycles;
} // getNumberOfCycles

Pointer<ConvectiveOperator>
INSVCStaggeredConservativeHierarchyIntegrator::getConvectiveOperator()
{
    d_convective_op.setNull();
    d_convective_op_needs_init = false;
    return d_convective_op;
} // getConvectiveOperator

/////////////////////////////// PROTECTED ////////////////////////////////////

void
INSVCStaggeredConservativeHierarchyIntegrator::initializeLevelDataSpecialized(
    const Pointer<BasePatchHierarchy<NDIM>> base_hierarchy,
    const int level_number,
    const double init_data_time,
    const bool can_be_refined,
    const bool initial_time,
    const Pointer<BasePatchLevel<NDIM>> base_old_level,
    const bool allocate_data)
{
    INSVCStaggeredHierarchyIntegrator::initializeLevelDataSpecialized(
        base_hierarchy, level_number, init_data_time, can_be_refined, initial_time, base_old_level, allocate_data);
    return;
} // initializeLevelDataSpecialized

void
INSVCStaggeredConservativeHierarchyIntegrator::resetHierarchyConfigurationSpecialized(
    const Pointer<BasePatchHierarchy<NDIM>> base_hierarchy,
    const int coarsest_level,
    const int finest_level)
{
    INSVCStaggeredHierarchyIntegrator::resetHierarchyConfigurationSpecialized(
        base_hierarchy, coarsest_level, finest_level);
    d_rho_p_integrator->setHierarchyMathOps(d_hier_math_ops);
    d_rho_p_integrator->initializeSTSIntegrator(base_hierarchy);
#if (NDIM == 3)
    d_gpu_hierarchy_dirty = true;
    d_gpu_brinkman_dirty = true;
    if (d_gpu_bridge)
    {
        d_gpu_bridge->invalidateBrinkmanCache();
    }
#endif
    return;
} // resetHierarchyConfigurationSpecialized

#if (NDIM == 3)
bool
INSVCStaggeredConservativeHierarchyIntegrator::canUseGpuCandidate2(const double /*current_time*/,
                                                                    const double /*new_time*/,
                                                                    const int num_cycles,
                                                                    std::string& reason) const
{
    if (!d_gpu_bridge || !d_gpu_bridge->config().enabled)
    {
        reason = "gpu_disabled";
        return false;
    }
    if (d_gpu_bridge->config().backend != "candidate2")
    {
        reason = "unsupported_backend_name";
        return false;
    }
    if (!d_hierarchy)
    {
        reason = "null_hierarchy";
        return false;
    }
    if (num_cycles != 1)
    {
        reason = "num_cycles_not_1";
        return false;
    }
    if (!d_gpu_ssprk3_cui_ok)
    {
        reason = "requires_ssprk3_and_cui";
        return false;
    }
    if (d_convective_difference_form != CONSERVATIVE)
    {
        reason = "convective_form_not_conservative";
        return false;
    }
    if (d_viscous_time_stepping_type != TRAPEZOIDAL_RULE)
    {
        reason = "viscous_ts_not_trapezoidal";
        return false;
    }
    if (d_creeping_flow || d_Q_fcn || d_S_fcn || !d_adv_diff_hier_integrators.empty())
    {
        reason = "unsupported_physics_term";
        return false;
    }
    if (!d_mu_is_const || d_problem_coefs.getMu() <= 0.0 || !IBTK::rel_equal_eps(d_problem_coefs.getLambda(), 0.0))
    {
        reason = "requires_constant_positive_mu_zero_lambda";
        return false;
    }
    if (d_normalize_pressure || d_explicitly_remove_nullspace)
    {
        reason = "pressure_normalization_not_supported";
        return false;
    }

    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    if (finest_ln < 0 || finest_ln > 1)
    {
        reason = "hierarchy_levels_gt_2";
        return false;
    }
    for (int ln = 0; ln <= finest_ln; ++ln)
    {
        if (ln < d_A_scale.size() && !IBTK::rel_equal_eps(d_A_scale[ln], 1.0))
        {
            reason = "operator_scale_factor_not_1";
            return false;
        }
    }

    Pointer<CartesianGridGeometry<NDIM>> grid_geom = d_hierarchy->getGridGeometry();
    if (!grid_geom || !grid_geom->getDomainIsSingleBox())
    {
        reason = "domain_not_single_box";
        return false;
    }
    const Box<NDIM>& domain_box = grid_geom->getPhysicalDomain()[0];
    if (domain_box.lower() != IntVector<NDIM>(0))
    {
        reason = "domain_lower_not_zero";
        return false;
    }
    const double* const dx = grid_geom->getDx();
    const double dx0 = dx[0];
    if (dx0 <= 0.0 || std::abs(dx[1] - dx0) > 1.0e-12 * dx0 || std::abs(dx[2] - dx0) > 1.0e-12 * dx0)
    {
        reason = "anisotropic_l0_grid";
        return false;
    }
    if (grid_geom->getPeriodicShift() != IntVector<NDIM>(0))
    {
        reason = "periodic_domain_not_supported";
        return false;
    }
    if (finest_ln == 1)
    {
        Pointer<PatchLevel<NDIM>> level1 = d_hierarchy->getPatchLevel(1);
        if (!level1 || level1->getRatioToCoarserLevel() != IntVector<NDIM>(2))
        {
            reason = "ref_ratio_not_2";
            return false;
        }
    }

    if (d_stokes_solver &&
        dynamic_cast<const IBTK::PETScKrylovLinearSolver*>(d_stokes_solver.getPointer()) == nullptr)
    {
        reason = "stokes_solver_not_petsc_krylov";
        return false;
    }
    double rel_tol = 0.0, abs_tol = 0.0;
    int max_iters = 0;
    std::string ksp_type;
    if (!INSVCStaggeredConservativeGPUBridge::extractEffectiveSolverSettings(
            d_stokes_solver, d_stokes_solver_db, rel_tol, abs_tol, max_iters, ksp_type))
    {
        reason = "unsupported_ksp_type:" + ksp_type;
        return false;
    }
    return true;
}
#endif

void
INSVCStaggeredConservativeHierarchyIntegrator::applyGradientDetectorSpecialized(
    const Pointer<BasePatchHierarchy<NDIM>> hierarchy,
    const int level_number,
    const double error_data_time,
    const int tag_index,
    const bool initial_time,
    const bool uses_richardson_extrapolation_too)
{
    INSVCStaggeredHierarchyIntegrator::applyGradientDetectorSpecialized(
        hierarchy, level_number, error_data_time, tag_index, initial_time, uses_richardson_extrapolation_too);
    return;
} // applyGradientDetectorSpecialized

void
INSVCStaggeredConservativeHierarchyIntegrator::setupPlotDataSpecialized()
{
    INSVCStaggeredHierarchyIntegrator::setupPlotDataSpecialized();

    Pointer<VariableContext> ctx = getCurrentContext();

    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    static const bool synch_cf_interface = true;

    // Put interpolated rho onto cell centers for plotting purposes.
    if (d_output_rho)
    {
        const int rho_sc_idx = var_db->mapVariableAndContextToIndex(d_rho_sc_var, ctx);
        const int rho_cc_idx = var_db->mapVariableAndContextToIndex(d_rho_interp_cc_var, ctx);
        d_hier_math_ops->interp(rho_cc_idx,
                                d_rho_interp_cc_var,
                                rho_sc_idx,
                                d_rho_sc_var,
                                d_no_fill_op,
                                d_integrator_time,
                                synch_cf_interface);
    }

    return;
} // setupPlotDataSpecialized

void
INSVCStaggeredConservativeHierarchyIntegrator::regridProjection(const bool initial_time)
{
    // Here we want to impose the condition
    // U := U* - 1/rho * Grad Phi
    //
    // Taking the divergence on both sides of the above equation, we get
    // Div U = Div U* - Div (1/rho * Grad Phi)
    //
    //  ===>   - Div (1/rho * Grad Phi) =  Div U - Div U* = Q - Div U*
    //
    // Here, Q = Div U is the externally supplied velocity divergence source
    // and U* is velocity after the regridding operation.

    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    const int wgt_cc_idx = d_hier_math_ops->getCellWeightPatchDescriptorIndex();
    const double volume = d_hier_math_ops->getVolumeOfPhysicalDomain();

    // Setup the solver vectors.
    SAMRAIVectorReal<NDIM, double> sol_vec(d_object_name + "::sol_vec", d_hierarchy, coarsest_ln, finest_ln);
    sol_vec.addComponent(d_P_var, d_P_scratch_idx, wgt_cc_idx, d_hier_cc_data_ops);

    SAMRAIVectorReal<NDIM, double> rhs_vec(d_object_name + "::rhs_vec", d_hierarchy, coarsest_ln, finest_ln);
    rhs_vec.addComponent(d_Div_U_var, d_Div_U_idx, wgt_cc_idx, d_hier_cc_data_ops);

    // Allocate temporary data.
    ComponentSelector scratch_idxs;
    scratch_idxs.setFlag(d_U_scratch_idx);
    scratch_idxs.setFlag(d_P_scratch_idx);
    scratch_idxs.setFlag(d_pressure_D_idx);
    if (d_Q_fcn)
    {
        scratch_idxs.setFlag(d_Q_scratch_idx);
    }
    bool deallocate_divergence = false;
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        level->allocatePatchData(scratch_idxs, d_integrator_time);

        if (!level->checkAllocated(d_Div_U_idx))
        {
            level->allocatePatchData(d_Div_U_idx, d_integrator_time);
            deallocate_divergence = true;
        }
    }

    // Setup the regrid Poisson solver.
    Pointer<PoissonSolver> regrid_projection_solver =
        CCPoissonSolverManager::getManager()->allocateSolver(d_regrid_projection_solver_type,
                                                             d_object_name + "::regrid_projection_solver",
                                                             d_regrid_projection_solver_db,
                                                             "regrid_projection_",
                                                             d_regrid_projection_precond_type,
                                                             d_object_name + "::regrid_projection_precond",
                                                             d_regrid_projection_precond_db,
                                                             "regrid_projection_pc_");
    PoissonSpecifications regrid_projection_spec(d_object_name + "::regrid_projection_spec");
    regrid_projection_spec.setCZero();

    // Get the current value of density
    for (unsigned k = 0; k < d_reset_rho_fcns.size(); ++k)
    {
        const double apply_time = d_integrator_time;
        d_reset_rho_fcns[k](d_rho_sc_current_idx,
                            d_rho_sc_var,
                            d_hier_math_ops,
                            -1 /*cycle_num*/,
                            apply_time,
                            d_integrator_time,
                            d_integrator_time,
                            d_reset_rho_fcns_ctx[k]);
    }
    d_hier_sc_data_ops->reciprocal(d_pressure_D_idx, d_rho_sc_current_idx);
    d_hier_sc_data_ops->scale(d_pressure_D_idx, -1.0, d_pressure_D_idx);

    using SynchronizationTransactionComponent = SideDataSynchronization::SynchronizationTransactionComponent;
    SynchronizationTransactionComponent p_coef_synch_transaction =
        SynchronizationTransactionComponent(d_pressure_D_idx, "CONSERVATIVE_COARSEN");
    d_side_synch_op->resetTransactionComponent(p_coef_synch_transaction);
    d_side_synch_op->synchronizeData(d_integrator_time);
    SynchronizationTransactionComponent default_synch_transaction =
        SynchronizationTransactionComponent(d_U_scratch_idx, d_U_coarsen_type);
    d_side_synch_op->resetTransactionComponent(default_synch_transaction);

    regrid_projection_spec.setDPatchDataId(d_pressure_D_idx);

    LocationIndexRobinBcCoefs<NDIM> Phi_bc_coef;
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        Phi_bc_coef.setBoundarySlope(2 * d, 0.0);
        Phi_bc_coef.setBoundarySlope(2 * d + 1, 0.0);
    }
    regrid_projection_solver->setPoissonSpecifications(regrid_projection_spec);
    regrid_projection_solver->setPhysicalBcCoef(&Phi_bc_coef);
    regrid_projection_solver->setHomogeneousBc(true);
    regrid_projection_solver->setSolutionTime(d_integrator_time);
    regrid_projection_solver->setTimeInterval(d_integrator_time, d_integrator_time);
    auto p_regrid_projection_solver = dynamic_cast<LinearSolver*>(regrid_projection_solver.getPointer());
    if (p_regrid_projection_solver)
    {
        p_regrid_projection_solver->setInitialGuessNonzero(false);
        p_regrid_projection_solver->setNullSpace(true);
    }

    if (d_Q_fcn)
    {
        d_Q_fcn->setDataOnPatchHierarchy(d_Q_scratch_idx, d_Q_var, d_hierarchy, d_integrator_time, initial_time);
    }

    d_hier_math_ops->div(d_Div_U_idx,
                         d_Div_U_var,
                         -1.0,
                         d_U_current_idx,
                         d_U_var,
                         d_no_fill_op,
                         d_integrator_time,
                         /*synch_cf_bdry*/ false,
                         +1.0,
                         d_Q_scratch_idx,
                         d_Q_var);
    const double Div_U_mean = (1.0 / volume) * d_hier_cc_data_ops->integral(d_Div_U_idx, wgt_cc_idx);
    d_hier_cc_data_ops->addScalar(d_Div_U_idx, d_Div_U_idx, -Div_U_mean);

    // Solve the projection pressure-Poisson problem.
    regrid_projection_solver->solveSystem(sol_vec, rhs_vec);
    if (d_enable_logging && d_enable_logging_solver_iterations)
        plog << d_object_name
             << "::regridProjection(): regrid projection solve "
                "number of iterations = "
             << regrid_projection_solver->getNumIterations() << "\n";
    if (d_enable_logging)
        plog << d_object_name
             << "::regridProjection(): regrid projection solve "
                "residual norm        = "
             << regrid_projection_solver->getResidualNorm() << "\n";

    // Fill ghost cells for Phi, compute Grad Phi, and set U = U* - 1/rho * Grad
    // Phi
    using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
    InterpolationTransactionComponent Phi_bc_component(d_P_scratch_idx,
                                                       DATA_REFINE_TYPE,
                                                       USE_CF_INTERPOLATION,
                                                       DATA_COARSEN_TYPE,
                                                       d_bdry_extrap_type, // TODO: update variable name
                                                       CONSISTENT_TYPE_2_BDRY,
                                                       &Phi_bc_coef);
    Pointer<HierarchyGhostCellInterpolation> Phi_bdry_bc_fill_op = new HierarchyGhostCellInterpolation();
    Phi_bdry_bc_fill_op->initializeOperatorState(Phi_bc_component, d_hierarchy);
    Phi_bdry_bc_fill_op->setHomogeneousBc(true);
    Phi_bdry_bc_fill_op->fillData(d_integrator_time);
    d_hier_math_ops->grad(d_U_current_idx,
                          d_U_var,
                          /*synch_cf_bdry*/ true,
                          d_pressure_D_idx,
                          d_pressure_D_var,
                          d_P_scratch_idx,
                          d_P_var,
                          d_no_fill_op,
                          d_integrator_time,
                          +1.0,
                          d_U_current_idx,
                          d_U_var);

    // Deallocate scratch data.
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        level->deallocatePatchData(scratch_idxs);

        if (deallocate_divergence)
        {
            level->deallocatePatchData(d_Div_U_idx);
        }
    }

    // Synchronize data on the patch hierarchy.
    synchronizeHierarchyData(CURRENT_DATA);
    return;
} // regridProjection

/////////////////////////////// PRIVATE //////////////////////////////////////
void
INSVCStaggeredConservativeHierarchyIntegrator::updateOperatorsAndSolvers(const double current_time,
                                                                         const double new_time)
{
    const bool initial_time = d_integrator_step == 0;
    const double dt = new_time - current_time;
    const double half_time = current_time + 0.5 * dt;
    const double mu = d_mu_is_const ? d_problem_coefs.getMu() : -1.0;
    const double lambda = d_problem_coefs.getLambda();
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();

    double K = 0.0;
    switch (d_viscous_time_stepping_type)
    {
    case BACKWARD_EULER:
        K = 1.0;
        break;
    case FORWARD_EULER:
        K = 0.0;
        break;
    case TRAPEZOIDAL_RULE:
        K = 0.5;
        break;
    default:
        TBOX_ERROR("this statement should not be reached");
    }
    PoissonSpecifications U_problem_coefs(d_object_name + "::U_problem_coefs");
    PoissonSpecifications P_problem_coefs(d_object_name + "::P_problem_coefs");

    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        // Operate on a single level at a time
        d_hier_cc_data_ops->resetLevels(ln, ln);
        d_hier_sc_data_ops->resetLevels(ln, ln);
#if (NDIM == 2)
        d_hier_nc_data_ops->resetLevels(ln, ln);
#elif (NDIM == 3)
        d_hier_ec_data_ops->resetLevels(ln, ln);
#endif
        // Get the condition number scaling on this level
        const double A_scale = d_operator_scale_factor;

        // C_sc = (rho / dt) + K * lambda + L(x,t^n+1)
        d_hier_sc_data_ops->scale(d_velocity_C_idx, A_scale / dt, d_rho_sc_scratch_idx, /*interior_only*/ true);
        if (lambda != 0.0)
        {
            d_hier_sc_data_ops->addScalar(d_velocity_C_idx,
                                          d_velocity_C_idx,
                                          A_scale * K * lambda,
                                          /*interior_only*/ true);
        }
        d_hier_sc_data_ops->axpy(d_velocity_C_idx, A_scale, d_velocity_L_idx, d_velocity_C_idx);

        // D_{ec,nc} = -K * mu
        if (d_mu_is_const)
        {
#if (NDIM == 2)
            d_hier_nc_data_ops->setToScalar(d_velocity_D_idx,
                                            A_scale * (-K * mu),
                                            /*interior_only*/ false);
#elif (NDIM == 3)
            d_hier_ec_data_ops->setToScalar(d_velocity_D_idx,
                                            A_scale * (-K * mu),
                                            /*interior_only*/ false);
#endif
            d_hier_cc_data_ops->setToScalar(d_velocity_D_cc_idx,
                                            A_scale * (-K * mu),
                                            /*interior_only*/ false);
        }
        else
        {
#if (NDIM == 2)
            d_hier_nc_data_ops->scale(d_velocity_D_idx, A_scale * (-K), d_mu_interp_idx, /*interior_only*/ false);
#elif (NDIM == 3)
            d_hier_ec_data_ops->scale(d_velocity_D_idx, A_scale * (-K), d_mu_interp_idx, /*interior_only*/ false);
#endif
            d_hier_cc_data_ops->scale(d_velocity_D_cc_idx, A_scale * (-K), d_mu_scratch_idx, /*interior_only*/ false);
        }
    }
    U_problem_coefs.setCPatchDataId(d_velocity_C_idx);
    U_problem_coefs.setDPatchDataId(d_velocity_D_idx);

    // Ensure that hierarchy operators operate on all levels in the future
    d_hier_cc_data_ops->resetLevels(coarsest_ln, finest_ln);
    d_hier_sc_data_ops->resetLevels(coarsest_ln, finest_ln);
#if (NDIM == 2)
    d_hier_nc_data_ops->resetLevels(coarsest_ln, finest_ln);
#elif (NDIM == 3)
    d_hier_ec_data_ops->resetLevels(coarsest_ln, finest_ln);
#endif

    // D_sc = -1/(rho + dt*chi/kappa)
    P_problem_coefs.setCZero();
    d_hier_sc_data_ops->axpy(d_pressure_D_idx, dt, d_velocity_L_idx, d_rho_sc_scratch_idx, /*interior_only*/ false);
    d_hier_sc_data_ops->reciprocal(d_pressure_D_idx,
                                   d_pressure_D_idx,
                                   /*interior_only*/ false);
    d_hier_sc_data_ops->scale(d_pressure_D_idx,
                              -1.0,
                              d_pressure_D_idx,
                              /*interior_only*/ false);

    // Synchronize pressure patch data coefficient
    using SynchronizationTransactionComponent = SideDataSynchronization::SynchronizationTransactionComponent;
    SynchronizationTransactionComponent p_coef_synch_transaction =
        SynchronizationTransactionComponent(d_pressure_D_idx, "CONSERVATIVE_COARSEN");
    d_side_synch_op->resetTransactionComponent(p_coef_synch_transaction);
    d_side_synch_op->synchronizeData(d_integrator_time);
    SynchronizationTransactionComponent default_synch_transaction =
        SynchronizationTransactionComponent(d_U_scratch_idx, d_U_coarsen_type);
    d_side_synch_op->resetTransactionComponent(default_synch_transaction);
    P_problem_coefs.setDPatchDataId(d_pressure_D_idx);

    // Ensure that solver components are appropriately reinitialized at the
    // correct intervals or
    // when the time step size changes.
    const bool dt_change = initial_time || !IBTK::rel_equal_eps(dt, d_dt_previous[0]);
    const bool precond_reinit = d_integrator_step % d_precond_reinit_interval == 0;
    if (precond_reinit)
    {
        d_velocity_solver_needs_init = true;
        d_pressure_solver_needs_init = true;
        d_stokes_solver_needs_init = true;
    }
    else if (dt_change)
    {
        d_velocity_solver_needs_init = true;
        d_stokes_solver_needs_init = true;
    }

    // Setup subdomain solvers.
    const bool has_velocity_nullspace = d_normalize_velocity && !PoissonUtilities::isDamped(U_problem_coefs);
    const bool has_pressure_nullspace = d_normalize_pressure;
    updateNullSpaceVectors(current_time, has_velocity_nullspace, has_pressure_nullspace, d_U_scratch_vec, d_sol_vec);

    if (d_velocity_solver)
    {
        d_velocity_solver->setPoissonSpecifications(U_problem_coefs);
        d_velocity_solver->setPhysicalBcCoefs(d_U_star_bc_coefs);
        d_velocity_solver->setSolutionTime(new_time);
        d_velocity_solver->setTimeInterval(current_time, new_time);
        if (d_velocity_solver_needs_init)
        {
            if (d_enable_logging)
                plog << d_object_name
                     << "::updateOperatorsAndSolvers`(): initializing "
                        "velocity subdomain solver"
                     << std::endl;
            auto p_velocity_solver = dynamic_cast<LinearSolver*>(d_velocity_solver.getPointer());
            if (p_velocity_solver)
            {
                p_velocity_solver->setInitialGuessNonzero(false);
                if (has_velocity_nullspace)
                {
#if !defined(NDEBUG)
                    TBOX_ASSERT(!d_nul_vecs_need_init);
#endif
                    p_velocity_solver->setNullSpace(false, d_U_nul_vecs);
                }
            }
            d_velocity_solver->initializeSolverState(*d_U_scratch_vec, *d_U_rhs_vec);
            d_velocity_solver_needs_init = false;
        }
    }

    if (d_pressure_solver)
    {
        d_pressure_solver->setPoissonSpecifications(P_problem_coefs);
        d_pressure_solver->setPhysicalBcCoef(d_Phi_bc_coef.get());
        d_pressure_solver->setSolutionTime(half_time);
        d_pressure_solver->setTimeInterval(current_time, new_time);
        if (d_pressure_solver_needs_init)
        {
            if (d_enable_logging)
                plog << d_object_name
                     << "::updateOperatorsAndSolvers(): initializing "
                        "pressure subdomain solver"
                     << std::endl;
            auto p_pressure_solver = dynamic_cast<LinearSolver*>(d_pressure_solver.getPointer());
            if (p_pressure_solver)
            {
                p_pressure_solver->setInitialGuessNonzero(false);
                if (has_pressure_nullspace) p_pressure_solver->setNullSpace(true);
            }
            d_pressure_solver->initializeSolverState(*d_P_scratch_vec, *d_P_rhs_vec);
            d_pressure_solver_needs_init = false;
        }
    }

    // Setup Stokes solver.
    d_stokes_solver->setVelocityPoissonSpecifications(U_problem_coefs);
    d_stokes_solver->setPhysicalBcCoefs(d_U_bc_coefs, d_P_bc_coef);
    d_stokes_solver->setPhysicalBoundaryHelper(d_bc_helper);
    d_stokes_solver->setSolutionTime(new_time);
    d_stokes_solver->setTimeInterval(current_time, new_time);
    d_stokes_solver->setComponentsHaveNullSpace(has_velocity_nullspace, has_pressure_nullspace);

    auto p_stokes_linear_solver = dynamic_cast<LinearSolver*>(d_stokes_solver.getPointer());
    if (!p_stokes_linear_solver)
    {
        auto p_stokes_newton_solver = dynamic_cast<NewtonKrylovSolver*>(d_stokes_solver.getPointer());
        if (p_stokes_newton_solver) p_stokes_linear_solver = p_stokes_newton_solver->getLinearSolver().getPointer();
    }
    if (p_stokes_linear_solver)
    {
        auto p_stokes_block_pc = dynamic_cast<StaggeredStokesBlockPreconditioner*>(p_stokes_linear_solver);
        auto p_stokes_fac_pc = dynamic_cast<StaggeredStokesFACPreconditioner*>(p_stokes_linear_solver);
        bool has_krylov_preconditioner = false;
        auto p_vc_stokes_proj_pc = dynamic_cast<VCStaggeredStokesProjectionPreconditioner*>(p_stokes_linear_solver);
        if (!(p_stokes_block_pc || p_stokes_fac_pc))
        {
            auto p_stokes_krylov_solver = dynamic_cast<KrylovLinearSolver*>(p_stokes_linear_solver);
            if (p_stokes_krylov_solver)
            {
                has_krylov_preconditioner = !p_stokes_krylov_solver->getPreconditioner().isNull();
                p_stokes_block_pc = dynamic_cast<StaggeredStokesBlockPreconditioner*>(
                    p_stokes_krylov_solver->getPreconditioner().getPointer());

                p_stokes_fac_pc = dynamic_cast<StaggeredStokesFACPreconditioner*>(
                    p_stokes_krylov_solver->getPreconditioner().getPointer());

                p_vc_stokes_proj_pc = dynamic_cast<VCStaggeredStokesProjectionPreconditioner*>(
                    p_stokes_krylov_solver->getPreconditioner().getPointer());
            }
        }
        if (p_stokes_block_pc)
        {
            p_stokes_block_pc->setPressurePoissonSpecifications(P_problem_coefs);
            p_stokes_block_pc->setPhysicalBcCoefs(d_U_star_bc_coefs, d_Phi_bc_coef.get());
            p_stokes_block_pc->setComponentsHaveNullSpace(has_velocity_nullspace, has_pressure_nullspace);
        }
        else if (p_stokes_fac_pc)
        {
            p_stokes_fac_pc->setPhysicalBcCoefs(d_U_star_bc_coefs, d_Phi_bc_coef.get());
            p_stokes_fac_pc->setComponentsHaveNullSpace(has_velocity_nullspace, has_pressure_nullspace);
        }
        else if (has_krylov_preconditioner)
        {
            TBOX_WARNING("No special BCs set for the preconditioner \n");
        }

        if (p_vc_stokes_proj_pc)
        {
            p_vc_stokes_proj_pc->setVelocityCellCenteredDCoefficient(d_velocity_D_cc_idx);
        }
    }
    if (d_stokes_solver_needs_init)
    {
        if (d_enable_logging)
            plog << d_object_name
                 << "::updateOperatorsAndSolvers(): initializing "
                    "incompressible Stokes solver"
                 << std::endl;
        if (p_stokes_linear_solver)
        {
            p_stokes_linear_solver->setInitialGuessNonzero(true);
            if (has_velocity_nullspace || has_pressure_nullspace)
            {
#if !defined(NDEBUG)
                TBOX_ASSERT(!d_nul_vecs_need_init);
#endif
                p_stokes_linear_solver->setNullSpace(false, d_nul_vecs);
            }
        }
        d_stokes_solver->initializeSolverState(*d_sol_vec, *d_rhs_vec);
        d_stokes_solver_needs_init = false;
    }

} // updateOperatorsAndSolvers

void
INSVCStaggeredConservativeHierarchyIntegrator::setupSolverVectors(
    const Pointer<SAMRAIVectorReal<NDIM, double>>& sol_vec,
    const Pointer<SAMRAIVectorReal<NDIM, double>>& rhs_vec,
    const double current_time,
    const double new_time,
    const int /*cycle_num*/)
{
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    const double dt = new_time - current_time;
    const double half_time = current_time + 0.5 * dt;

    if (rhs_vec->getComponentDescriptorIndex(0) != d_U_rhs_vec->getComponentDescriptorIndex(0))
    {
        d_hier_sc_data_ops->copyData(rhs_vec->getComponentDescriptorIndex(0),
                                     d_U_rhs_vec->getComponentDescriptorIndex(0));
    }
    if (rhs_vec->getComponentDescriptorIndex(1) != d_P_rhs_vec->getComponentDescriptorIndex(0))
    {
        d_hier_cc_data_ops->copyData(rhs_vec->getComponentDescriptorIndex(1),
                                     d_P_rhs_vec->getComponentDescriptorIndex(0));
    }

    // Account for the convective acceleration term N_full, which will contain the
    // rho scaling factor.
    if (!d_creeping_flow)
    {
        d_hier_sc_data_ops->axpy(
            rhs_vec->getComponentDescriptorIndex(0), -1.0, d_N_full_idx, rhs_vec->getComponentDescriptorIndex(0));
    }

    // Account for body forcing terms.
    if (d_F_fcn)
    {
        d_F_fcn->setDataOnPatchHierarchy(d_F_scratch_idx, d_F_var, d_hierarchy, half_time);
        d_hier_sc_data_ops->add(
            rhs_vec->getComponentDescriptorIndex(0), rhs_vec->getComponentDescriptorIndex(0), d_F_scratch_idx);
    }

    // Account for source term of a Div U equation.
    // Note that the VCStaggeredStokes operator has -div u in the operator.
    // We therefore subract the supplied div u from the RHS vector.
    if (d_Q_fcn)
    {
        d_Q_fcn->setDataOnPatchHierarchy(d_Q_new_idx, d_Q_var, d_hierarchy, half_time);
        d_hier_cc_data_ops->subtract(
            rhs_vec->getComponentDescriptorIndex(1), rhs_vec->getComponentDescriptorIndex(1), d_Q_new_idx);
        // The Stokes operator moves the prescribed boundary velocity to the right-hand side.
        if (d_normalize_fluid_source && d_normalize_pressure)
        {
            normalizeFluidSource(
                rhs_vec->getComponentDescriptorIndex(1),
                d_bc_helper->computeNetBoundaryFlux(d_U_bc_coefs,
                                                    sol_vec->getComponentDescriptorIndex(0),
                                                    new_time,
                                                    d_hier_math_ops->getCellWeightPatchDescriptorIndex()));
        }
    }

    // Add Brinkman penalized velocity term.
    d_hier_sc_data_ops->add(
        rhs_vec->getComponentDescriptorIndex(0), rhs_vec->getComponentDescriptorIndex(0), d_velocity_L_idx);

    // Set solution components to equal most recent approximations to u(n+1) and
    // p(n+1/2).
    d_hier_sc_data_ops->copyData(sol_vec->getComponentDescriptorIndex(0), d_U_new_idx);
    d_hier_cc_data_ops->copyData(sol_vec->getComponentDescriptorIndex(1), d_P_new_idx);

    // Scale pressure approximation if necessary
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        d_hier_cc_data_ops->resetLevels(ln, ln);
        const double A_scale = d_operator_scale_factor;
        if (A_scale != 1.0)
        {
            d_hier_cc_data_ops->scale(sol_vec->getComponentDescriptorIndex(1),
                                      A_scale,
                                      d_sol_vec->getComponentDescriptorIndex(1),
                                      /*interior_only*/ true);
        }
        d_hier_cc_data_ops->resetLevels(coarsest_ln, finest_ln);
    }

    // Synchronize solution and right-hand-side data before solve.
    using SynchronizationTransactionComponent = SideDataSynchronization::SynchronizationTransactionComponent;
    SynchronizationTransactionComponent sol_synch_transaction =
        SynchronizationTransactionComponent(sol_vec->getComponentDescriptorIndex(0), d_U_coarsen_type);
    d_side_synch_op->resetTransactionComponent(sol_synch_transaction);
    d_side_synch_op->synchronizeData(current_time);
    SynchronizationTransactionComponent rhs_synch_transaction =
        SynchronizationTransactionComponent(rhs_vec->getComponentDescriptorIndex(0), d_F_coarsen_type);
    d_side_synch_op->resetTransactionComponent(rhs_synch_transaction);
    d_side_synch_op->synchronizeData(current_time);
    SynchronizationTransactionComponent default_synch_transaction =
        SynchronizationTransactionComponent(d_U_scratch_idx, d_U_coarsen_type);
    d_side_synch_op->resetTransactionComponent(default_synch_transaction);

    return;
} // setupSolverVectors

void
INSVCStaggeredConservativeHierarchyIntegrator::resetSolverVectors(
    const Pointer<SAMRAIVectorReal<NDIM, double>>& sol_vec,
    const Pointer<SAMRAIVectorReal<NDIM, double>>& rhs_vec,
    const double current_time,
    const double /*new_time*/,
    const int /*cycle_num*/)
{
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();

    // Synchronize solution data after solve.
    using SynchronizationTransactionComponent = SideDataSynchronization::SynchronizationTransactionComponent;
    SynchronizationTransactionComponent sol_synch_transaction =
        SynchronizationTransactionComponent(sol_vec->getComponentDescriptorIndex(0), d_U_coarsen_type);
    d_side_synch_op->synchronizeData(current_time);
    SynchronizationTransactionComponent default_synch_transaction =
        SynchronizationTransactionComponent(d_U_scratch_idx, d_U_coarsen_type);
    d_side_synch_op->resetTransactionComponent(default_synch_transaction);

    // Pull out solution components.
    d_hier_sc_data_ops->copyData(d_U_new_idx, sol_vec->getComponentDescriptorIndex(0));
    d_hier_cc_data_ops->copyData(d_P_new_idx, sol_vec->getComponentDescriptorIndex(1));

    // Scale pressure solution if necessary
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        d_hier_cc_data_ops->resetLevels(ln, ln);
        const double A_scale = d_operator_scale_factor;
        if (A_scale != 1.0)
        {
            d_hier_cc_data_ops->scale(d_P_new_idx,
                                      1.0 / A_scale,
                                      d_P_new_idx,
                                      /*interior_only*/ true);
        }
        d_hier_cc_data_ops->resetLevels(coarsest_ln, finest_ln);
    }

    // Reset the right-hand side vector.
    if (!d_creeping_flow)
    {
        d_hier_sc_data_ops->axpy(
            rhs_vec->getComponentDescriptorIndex(0), +1.0, d_N_full_idx, rhs_vec->getComponentDescriptorIndex(0));
    }

    if (d_F_fcn)
    {
        d_hier_sc_data_ops->subtract(
            rhs_vec->getComponentDescriptorIndex(0), rhs_vec->getComponentDescriptorIndex(0), d_F_scratch_idx);
        d_hier_sc_data_ops->copyData(d_F_new_idx, d_F_scratch_idx);
    }

    // Reset source term of Div U equation.
    if (d_Q_fcn)
    {
        d_hier_cc_data_ops->add(
            rhs_vec->getComponentDescriptorIndex(1), rhs_vec->getComponentDescriptorIndex(1), d_Q_new_idx);
    }

    d_hier_sc_data_ops->subtract(
        rhs_vec->getComponentDescriptorIndex(0), rhs_vec->getComponentDescriptorIndex(0), d_velocity_L_idx);

    return;
} // resetSolverVectors

//////////////////////////////////////////////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
