// ---------------------------------------------------------------------
//
// Copyright (c) 2014 - 2024 by the IBAMR developers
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
#include <ibamr/AdvDiffCUIConvectiveOperator.h>
#include <ibamr/AdvDiffConservativeMassScalarTransportRKIntegrator.h>
#include <ibamr/AdvDiffConvectiveOperatorManager.h>
#include <ibamr/AdvDiffHierarchyIntegrator.h>
#include <ibamr/AdvDiffSemiImplicitHierarchyIntegrator.h>
#include <ibamr/EnthalpyHierarchyIntegrator.h>
#include <ibamr/ibamr_enums.h>
#include <ibamr/ibamr_utilities.h>

#include <ibtk/CCPoissonSolverManager.h>
#include <ibtk/CCScaledLaplaceOperator.h>
#include <ibtk/CCScaledPoissonPETScLevelSolver.h>
#include <ibtk/CCScaledPoissonPointRelaxationFACOperator.h>
#include <ibtk/CartGridFunction.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/PETScKrylovPoissonSolver.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/Database.h>
#include <tbox/MathUtilities.h>
#include <tbox/MemoryDatabase.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>
#include <tbox/RestartManager.h>
#include <tbox/Utilities.h>

#include <BasePatchHierarchy.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellDataFactory.h>
#include <CellVariable.h>
#include <FaceData.h>
#include <FaceVariable.h>
#include <GriddingAlgorithm.h>
#include <HierarchyCellDataOpsReal.h>
#include <HierarchyDataOpsManager.h>
#include <HierarchyFaceDataOpsReal.h>
#include <HierarchySideDataOpsReal.h>
#include <IntVector.h>
#include <Patch.h>
#include <PatchFaceDataOpsReal.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <PoissonSpecifications.h>
#include <SideVariable.h>
#include <Variable.h>
#include <VariableContext.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include <ibamr/namespaces.h> // IWYU pragma: keep

namespace SAMRAI
{
namespace hier
{
template <int DIM>
class Box;
} // namespace hier
} // namespace SAMRAI

namespace SAMRAI
{
namespace solv
{
template <int DIM>
class RobinBcCoefStrategy;
} // namespace solv
} // namespace SAMRAI

// FORTRAN ROUTINES
#if (NDIM == 2)
#define SC_NORMAL_FC IBAMR_FC_FUNC_(sc_normal_2d, SC_NORMAL_2D)
#define NAVIER_STOKES_SIDE_TO_FACE_FC IBAMR_FC_FUNC_(navier_stokes_side_to_face2d, NAVIER_STOKES_SIDE_TO_FACE2D)
#endif

#if (NDIM == 3)
#define SC_NORMAL_FC IBAMR_FC_FUNC_(sc_normal_3d, SC_NORMAL_3D)
#define NAVIER_STOKES_SIDE_TO_FACE_FC IBAMR_FC_FUNC_(navier_stokes_side_to_face3d, NAVIER_STOKES_SIDE_TO_FACE3D)
#endif

extern "C"
{
    void SC_NORMAL_FC(double* N00,
                      double* N01,
#if (NDIM == 3)
                      double* N02,
#endif
                      double* N10,
                      double* N11,
#if (NDIM == 3)
                      double* N12,
                      double* N20,
                      double* N21,
                      double* N22,
#endif
                      const int& N_gcw,
                      const double* U,
                      const int& U_gcw,
                      const int& ilower0,
                      const int& iupper0,
                      const int& ilower1,
                      const int& iupper1,
#if (NDIM == 3)
                      const int& ilower2,
                      const int& iupper2,
#endif
                      const double* dx);

    void NAVIER_STOKES_SIDE_TO_FACE_FC(
#if (NDIM == 2)
        const int&,
        const int&,
        const int&,
        const int&,
        const double*,
        const double*,
        const int&,
        double*,
        double*,
        const int&
#endif
#if (NDIM == 3)
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const double*,
        const double*,
        const double*,
        const int&,
        double*,
        double*,
        double*,
        const int&
#endif
    );
}

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// STATIC ///////////////////////////////////////
namespace
{
// Version of EnthalpyHierarchyIntegrator restart file data.
static const int ENTHALPY_PC_HIERARCHY_INTEGRATOR_VERSION = 6;

// Number of ghosts cells used for each variable quantity.
static const int CELLG = 1;
static const int SIDEG = 1;
static const int FACEG = 1;
static const int NOGHOSTS = 0;

static const double H_LIM = 0.5;

const auto clamp = [](const double x, const double x_min, const double x_max)
{ return std::max(x_min, std::min(x, x_max)); };

/*!
 * Compute the PCM volume fraction alpha_p* of a gas--PCM cell that is consistent with the transported
 * mixture density rho and volumetric enthalpy E = rho*h, i.e., find (alpha_p*, phi) such that
 *
 *     rho = (1 - alpha_p*) rho_g + alpha_p* rho_p(phi),     rho_p(phi) = rho_s + (rho_l - rho_s) phi,
 *     E   = (1 - alpha_p*) (g0 + g1 phi) + alpha_p* (p0 + p1 phi),
 *
 * where g0 + g1 phi is the volumetric gas enthalpy and p0 + p1 phi the volumetric PCM enthalpy along the
 * mushy branch. Eliminating alpha_p* gives the quadratic F(phi) = c2 phi^2 + c1 phi + c0 = 0. F(0) <= 0
 * means the cell is in the gas-solid branch (phi = 0) and F(1) >= 0 the gas-liquid branch (phi = 1).
 * Otherwise F changes sign in (0,1) and the root gives the mushy state.
 *
 */
double
compute_mass_consistent_pcm_volume_fraction(const double rho,
                                            const double E,
                                            const double rho_g,
                                            const double rho_s,
                                            const double rho_l,
                                            const double g0,
                                            const double g1,
                                            const double p0,
                                            const double p1)
{
    // Cells whose transported density is that of the gas contain no PCM.
    static const double GAS_DENSITY_TOL = 1.0e-12;
    const double m = rho - rho_g;
    if (m <= GAS_DENSITY_TOL * rho_g) return 0.0;

    const double a = rho_s - rho_g;
    const double delta_rho = rho_l - rho_s;
    const double e = E - g0;

    // Coefficients of F(phi) = (E - g0 - g1 phi)(rho_p(phi) - rho_g) - (rho - rho_g)(p0 - g0 + (p1 - g1) phi).
    const double c2 = -g1 * delta_rho;
    const double c1 = e * delta_rho - g1 * a - m * (p1 - g1);
    const double c0 = e * a - m * (p0 - g0);

    const double F_0 = c0;
    const double F_1 = c2 + c1 + c0;

    double phi = 0.0;
    if (F_0 <= 0.0)
    {
        // Gas-solid branch.
        phi = 0.0;
    }
    else if (F_1 >= 0.0)
    {
        // Gas-liquid branch.
        phi = 1.0;
    }
    else
    {
        // Mushy branch: F(0) > 0 > F(1), so F has exactly one root in (0,1).
        static const double ROOT_TOL = 1.0e-12;
        phi = -1.0;
        if (std::abs(c2) <= 1.0e-14 * (std::abs(c1) + std::abs(c0)))
        {
            // Linear case (isothermal phase change or equal solid and liquid densities).
            if (c1 != 0.0) phi = -c0 / c1;
        }
        else
        {
            // Numerically stable form of the quadratic formula. The textbook form
            //     phi = (-c1 +/- sqrt(c1^2 - 4 c2 c0)) / (2 c2)
            // loses accuracy in one of the two roots when c1^2 >> |4 c2 c0|: sqrt(disc) is then close to |c1|, and for
            // the sign that subtracts them most significant digits cancel. Here c2 = -g1*delta_rho is small (it comes
            // from the gas heat capacity), so this is the usual case, and the root of interest is the one near
            // -c0/c1 that the textbook form computes badly. Instead, q = -(c1 + sign(c1) sqrt(disc))/2 adds two
            // numbers of the same sign, so it has no cancellation, and the two roots are
            //     r1 = q/c2 and r2 = c0/q,
            // where r2 follows from r1*r2 = c0/c2 (Vieta's formula). Both are then accurate to round-off.
            const double disc = std::max(c1 * c1 - 4.0 * c2 * c0, 0.0);
            const double q = -0.5 * (c1 + std::copysign(std::sqrt(disc), c1));
            const double r1 = q / c2;
            const double r2 = (q != 0.0) ? c0 / q : -1.0;
            if (r1 >= -ROOT_TOL && r1 <= 1.0 + ROOT_TOL)
                phi = r1;
            else if (r2 >= -ROOT_TOL && r2 <= 1.0 + ROOT_TOL)
                phi = r2;
        }

        // Fall back to bisection if round-off placed the root outside [0,1].
        if (phi < -ROOT_TOL || phi > 1.0 + ROOT_TOL)
        {
            double phi_lo = 0.0, phi_hi = 1.0;
            for (int k = 0; k < 100; ++k)
            {
                phi = 0.5 * (phi_lo + phi_hi);
                const double F = (c2 * phi + c1) * phi + c0;
                if (F > 0.0)
                    phi_lo = phi;
                else
                    phi_hi = phi;
            }
        }
        phi = clamp(phi, 0.0, 1.0);
    }

    return clamp(m / (a + delta_rho * phi), 0.0, 1.0);
} // compute_mass_consistent_pcm_volume_fraction

Pointer<PoissonSolver>
allocate_scaled_poisson_petsc_krylov_solver(const std::string& object_name,
                                            Pointer<Database> input_db,
                                            const std::string& default_options_prefix)
{
    Pointer<PETScKrylovPoissonSolver> solver =
        new PETScKrylovPoissonSolver(object_name, input_db, default_options_prefix);

    Pointer<Database> operator_db = nullptr;
    if (input_db && input_db->isDatabase("laplace_op"))
    {
        operator_db = input_db->getDatabase("laplace_op");
    }

    solver->setOperator(new CCScaledLaplaceOperator(object_name + "::CCScaledLaplaceOperator", operator_db));

    return solver;
} // allocate_scaled_poisson_petsc_krylov_solver

void
register_scaled_poisson_solvers()
{
    IBAMR_DO_ONCE({
        CCPoissonSolverManager* manager = CCPoissonSolverManager::getManager();

        manager->registerSolverFactoryFunction("SCALED_PETSC_LEVEL_SOLVER",
                                               CCScaledPoissonPETScLevelSolver::allocate_solver);

        manager->registerSolverFactoryFunction("SCALED_POINT_RELAXATION_FAC_PRECONDITIONER",
                                               CCScaledPoissonPointRelaxationFACOperator::allocate_solver);

        manager->registerSolverFactoryFunction("SCALED_PETSC_KRYLOV_SOLVER",
                                               allocate_scaled_poisson_petsc_krylov_solver);
    });

    return;
} // register_scaled_poisson_solvers

// Copy data from a side-centered variable to a face-centered variable.
void
copy_side_to_face(const int U_fc_idx, const int U_sc_idx, Pointer<PatchHierarchy<NDIM>> hierarchy)
{
    const int coarsest_ln = 0;
    const int finest_ln = hierarchy->getFinestLevelNumber();
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const hier::Index<NDIM>& ilower = patch->getBox().lower();
            const hier::Index<NDIM>& iupper = patch->getBox().upper();
            Pointer<SideData<NDIM, double>> U_sc_data = patch->getPatchData(U_sc_idx);
            Pointer<FaceData<NDIM, double>> U_fc_data = patch->getPatchData(U_fc_idx);
#if !defined(NDEBUG)
            TBOX_ASSERT(U_sc_data->getGhostCellWidth().min() == U_sc_data->getGhostCellWidth().max());
            TBOX_ASSERT(U_fc_data->getGhostCellWidth().min() == U_fc_data->getGhostCellWidth().max());
#endif
            const int U_sc_gcw = U_sc_data->getGhostCellWidth().max();
            const int U_fc_gcw = U_fc_data->getGhostCellWidth().max();
            NAVIER_STOKES_SIDE_TO_FACE_FC(ilower(0),
                                          iupper(0),
                                          ilower(1),
                                          iupper(1),
#if (NDIM == 3)
                                          ilower(2),
                                          iupper(2),
#endif
                                          U_sc_data->getPointer(0),
                                          U_sc_data->getPointer(1),
#if (NDIM == 3)
                                          U_sc_data->getPointer(2),
#endif
                                          U_sc_gcw,
                                          U_fc_data->getPointer(0),
                                          U_fc_data->getPointer(1),
#if (NDIM == 3)
                                          U_fc_data->getPointer(2),
#endif
                                          U_fc_gcw);
        }
    }
    return;
} // copy_side_to_face
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

EnthalpyHierarchyIntegrator::EnthalpyHierarchyIntegrator(const std::string& object_name,
                                                         Pointer<Database> input_db,
                                                         bool register_for_restart)
    : PhaseChangeHierarchyIntegrator(object_name, input_db, register_for_restart)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!object_name.empty());
    TBOX_ASSERT(input_db);
#endif

    // Initialize object with data read from the input and restart databases.
    bool from_restart = RestartManager::getManager()->isFromRestart();

    if (from_restart) getFromRestart();
    getFromInput(input_db, from_restart);

    // Register the factory functions of the scaled Poisson solvers
    // with solver manager.
    register_scaled_poisson_solvers();

    return;
} // EnthalpyHierarchyIntegrator

void
EnthalpyHierarchyIntegrator::initializeHierarchyIntegrator(Pointer<PatchHierarchy<NDIM>> hierarchy,
                                                           Pointer<GriddingAlgorithm<NDIM>> gridding_alg)
{
    if (d_integrator_is_initialized) return;

    PhaseChangeHierarchyIntegrator::initializeHierarchyIntegrator(hierarchy, gridding_alg);

    const IntVector<NDIM> cell_ghosts = CELLG;
    const IntVector<NDIM> side_ghosts = SIDEG;
    const IntVector<NDIM> no_ghosts = NOGHOSTS;

    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();

    registerVariable(d_h_current_idx,
                     d_h_new_idx,
                     d_h_scratch_idx,
                     d_h_var,
                     cell_ghosts,
                     "CONSERVATIVE_COARSEN",
                     "CONSERVATIVE_LINEAR_REFINE");

    if (d_visit_writer) d_visit_writer->registerPlotQuantity("enthalpy", "SCALAR", d_h_current_idx);

    if (d_lf_extrap_var)
    {
        registerVariable(d_lf_extrap_current_idx,
                         d_lf_extrap_new_idx,
                         d_lf_extrap_scratch_idx,
                         d_lf_extrap_var,
                         cell_ghosts,
                         "CONSERVATIVE_COARSEN",
                         "CONSERVATIVE_LINEAR_REFINE");
        if (d_visit_writer) d_visit_writer->registerPlotQuantity("lf_extrap", "SCALAR", d_lf_extrap_current_idx);

        const IntVector<NDIM> face_ghosts = FACEG;

        d_lf_extrap_rhs_var = new CellVariable<NDIM, double>(d_object_name + "::lf_extrap_rhs_var");
        registerVariable(d_lf_extrap_rhs_scratch_idx, d_lf_extrap_rhs_var, cell_ghosts, getScratchContext());

        d_u_adv_fc_lf_extrap_var = new FaceVariable<NDIM, double>(d_object_name + "::u_adv_fc_lf_extrap_var");
        d_u_adv_fc_lf_extrap_current_idx =
            var_db->registerVariableAndContext(d_u_adv_fc_lf_extrap_var, getCurrentContext(), face_ghosts);

        d_u_adv_sc_lf_extrap_var = new SideVariable<NDIM, double>(d_object_name + "::u_adv_sc_lf_extrap_var");
        d_u_adv_sc_lf_extrap_current_idx =
            var_db->registerVariableAndContext(d_u_adv_sc_lf_extrap_var, getCurrentContext(), side_ghosts);

        d_normal_lf_extrap_var =
            new SideVariable<NDIM, double>(d_object_name + "::normal_lf_extrap_var", /*depth*/ NDIM);
        d_normal_lf_extrap_current_idx =
            var_db->registerVariableAndContext(d_normal_lf_extrap_var, getCurrentContext(), /*gcw*/ IntVector<NDIM>(1));

        d_lf_extrap_interp_var = new FaceVariable<NDIM, double>(d_lf_extrap_var->getName() + "::interp");
        d_lf_extrap_interp_idx =
            var_db->registerVariableAndContext(d_lf_extrap_interp_var, getCurrentContext(), no_ghosts);
    }

    d_dT_dh_var = new CellVariable<NDIM, double>(d_object_name + "::dT_dh_var");
    d_dT_dh_scratch_idx = var_db->registerVariableAndContext(d_dT_dh_var, getScratchContext(), no_ghosts);

    d_delta_h_var = new CellVariable<NDIM, double>(d_object_name + "::delta_h_var");
    d_delta_h_idx = var_db->registerVariableAndContext(d_delta_h_var, getScratchContext(), no_ghosts);

    d_delta_T_var = new CellVariable<NDIM, double>(d_object_name + "::delta_T_var");
    d_delta_T_idx = var_db->registerVariableAndContext(d_delta_T_var, getScratchContext(), cell_ghosts);

    d_delta_T_rhs_var = new CellVariable<NDIM, double>(d_object_name + "::delta_T_rhs_var");
    d_delta_T_rhs_idx = var_db->registerVariableAndContext(d_delta_T_rhs_var, getScratchContext(), cell_ghosts);

    d_h_residual_var = new CellVariable<NDIM, double>(d_object_name + "::h_residual_var");
    d_h_residual_idx = var_db->registerVariableAndContext(d_h_residual_var, getScratchContext(), no_ghosts);

    if (d_use_mass_consistent_inversion)
    {
        if (!d_solve_mass_conservation)
        {
            TBOX_ERROR(
                d_object_name << "::initializeHierarchyIntegrator():\n"
                              << "  use_mass_consistent_inversion = TRUE requires solve_mass_conservation = TRUE.\n");
        }
    }

    if (d_solve_mass_conservation && d_u_adv_var)
    {
        Pointer<AdvDiffConservativeMassScalarTransportRKIntegrator> rho_integrator = d_rho_p_integrator;
        rho_integrator->setCellCenteredTransportQuantityBoundaryConditions(d_h_bc_coef);
    }

    if (d_lf_extrap_var) d_lf_extrap_convective_op = getLiquidFractionExtrapConvectiveOperator(d_lf_extrap_var);

    // Create the level set to VOF converter object.
    // NOTE: We need to pass a non-managed Pointer<T> to *this
    d_ls_to_vof_converter = new VCINSVOFUtilities::LevelSetToVOFConverter(
        d_object_name + "::vof_converter", Pointer<AdvDiffHierarchyIntegrator>(this, false), d_ls_var, d_H_var);

    d_integrator_is_initialized = true;

} // initializeHierarchyIntegrator

void
EnthalpyHierarchyIntegrator::preprocessIntegrateHierarchy(const double current_time,
                                                          const double new_time,
                                                          const int num_cycles)
{
    // Suppress any preprocess callback functions at this stage in the base classes
    d_execute_pre_process_integrate_hier_callback_fcns = false;
    PhaseChangeHierarchyIntegrator::preprocessIntegrateHierarchy(current_time, new_time, num_cycles);

    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    const bool initial_time = MathUtilities<double>::equalEps(d_integrator_time, d_start_time);
    if (initial_time)
    {
        TBOX_ASSERT(d_start_time == current_time);
    }
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();

    // Allocate the scratch and new data.
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);

        if (!level->checkAllocated(d_dT_dh_scratch_idx)) level->allocatePatchData(d_dT_dh_scratch_idx, current_time);
        if (!level->checkAllocated(d_delta_h_idx)) level->allocatePatchData(d_delta_h_idx, current_time);
        if (!level->checkAllocated(d_delta_T_idx)) level->allocatePatchData(d_delta_T_idx, current_time);
        if (!level->checkAllocated(d_delta_T_rhs_idx)) level->allocatePatchData(d_delta_T_rhs_idx, current_time);
        if (!level->checkAllocated(d_h_residual_idx)) level->allocatePatchData(d_h_residual_idx, current_time);

        if (d_lf_extrap_var)
        {
            if (!level->checkAllocated(d_u_adv_fc_lf_extrap_current_idx))
                level->allocatePatchData(d_u_adv_fc_lf_extrap_current_idx, current_time);
            if (!level->checkAllocated(d_u_adv_sc_lf_extrap_current_idx))
                level->allocatePatchData(d_u_adv_sc_lf_extrap_current_idx, current_time);
            if (!level->checkAllocated(d_normal_lf_extrap_current_idx))
                level->allocatePatchData(d_normal_lf_extrap_current_idx, current_time);
            if (!level->checkAllocated(d_lf_extrap_interp_idx))
                level->allocatePatchData(d_lf_extrap_interp_idx, current_time);
        }
    }

    if (initial_time)
    {
        const double apply_time = current_time;

        // Convert level set to VOF data
        d_ls_to_vof_converter->computeVOFFromLevelSet(apply_time, current_time, new_time);

        // Compute initial enthalpy and liquid fraction
        const int H_current_idx = var_db->mapVariableAndContextToIndex(d_H_var, getCurrentContext());
        computeEnthalpyBasedOnTemperature(d_h_current_idx, d_T_current_idx, H_current_idx, d_lf_current_idx);
        computeLiquidFractionBasedOnEnthalpy(d_lf_current_idx, d_h_current_idx, H_current_idx);

        // Update material properties based on initial enthalpy and liquid fraction.
        for (unsigned k = 0; k < d_reset_rho_fcns.size(); ++k)
        {
            d_reset_rho_fcns[k](d_rho_current_idx,
                                d_rho_var,
                                d_hier_math_ops,
                                -1 /*cycle_num*/,
                                apply_time,
                                current_time,
                                new_time,
                                d_reset_rho_fcns_ctx[k]);
        }

        for (unsigned k = 0; k < d_reset_specific_heat_fcns.size(); ++k)
        {
            d_reset_specific_heat_fcns[k](d_specific_heat_current_idx,
                                          d_specific_heat_var,
                                          d_hier_math_ops,
                                          -1 /*cycle_num*/,
                                          apply_time,
                                          current_time,
                                          new_time,
                                          d_reset_specific_heat_fcns_ctx[k]);
        }

        for (unsigned k = 0; k < d_reset_kappa_fcns.size(); ++k)
        {
            d_reset_kappa_fcns[k](d_T_diffusion_coef_cc_current_idx,
                                  d_T_diffusion_coef_cc_var,
                                  d_hier_math_ops,
                                  -1,
                                  apply_time,
                                  current_time,
                                  new_time,
                                  d_reset_kappa_fcns_ctx[k]);
        }

        d_hier_cc_data_ops->copyData(d_rho_new_idx, d_rho_current_idx);
        d_hier_cc_data_ops->copyData(d_specific_heat_new_idx, d_specific_heat_current_idx);
        d_hier_cc_data_ops->copyData(d_T_diffusion_coef_cc_new_idx, d_T_diffusion_coef_cc_current_idx);
    }

    if (d_solve_mass_conservation && d_u_adv_var)
    {
        Pointer<AdvDiffConservativeMassScalarTransportRKIntegrator> rho_integrator = d_rho_p_integrator;
        rho_integrator->setTransportQuantityPatchDataIndices(d_h_current_idx, -1);

        if (MathUtilities<double>::equalEps(d_integrator_time, d_start_time))
        {
            rho_integrator->setFluidVelocityPatchDataIndices(-1, d_u_adv_current_idx, -1);
        }
        else
        {
            rho_integrator->setFluidVelocityPatchDataIndices(d_U_old_current_idx, d_u_adv_current_idx, -1);
            rho_integrator->setPreviousTimeStepSize(d_dt_previous[0]);
        }
        rho_integrator->integrate(new_time - current_time);
    }

    d_hier_cc_data_ops->copyData(d_h_new_idx, d_h_current_idx);
    d_hier_cc_data_ops->copyData(d_T_new_idx, d_T_current_idx);
    d_hier_cc_data_ops->copyData(d_lf_new_idx, d_lf_current_idx);

    if (d_lf_extrap_var)
    {
        d_lf_extrap_convective_op->initializeOperatorState(*d_lf_extrap_sol, *d_lf_extrap_rhs);
    }

    // Enable callback functions here
    d_execute_pre_process_integrate_hier_callback_fcns = true;
    executePreprocessIntegrateHierarchyCallbackFcns(current_time, new_time, num_cycles);

    return;
} // preprocessIntegrateHierarchy

void
EnthalpyHierarchyIntegrator::integrateHierarchySpecialized(const double current_time,
                                                           const double new_time,
                                                           const int cycle_num)
{
    // First advance all quantities managed by the base advection-diffusion
    // integrator. In particular, this produces ls^{n+1} in the new context
    AdvDiffSemiImplicitHierarchyIntegrator::integrateHierarchySpecialized(current_time, new_time, cycle_num);

    // Convert level set to VOF data at the new time
    d_ls_to_vof_converter->computeVOFFromLevelSet(/*apply_time*/ new_time, current_time, new_time);

    const double dt = new_time - current_time;
    const double half_time = current_time + 0.5 * dt;
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const int H_new_idx = var_db->mapVariableAndContextToIndex(d_H_var, getNewContext());
    const int wgt_cc_idx = d_hier_math_ops->getCellWeightPatchDescriptorIndex();

    // Check to make sure that the number of cycles is what we expect it to be.
    const int expected_num_cycles = getNumberOfCycles();
    if (d_current_num_cycles != expected_num_cycles)
    {
        IBAMR_DO_ONCE({
            pout << "EnthalpyHierarchyIntegrator::integrateHierarchy():\n"
                 << "  WARNING: num_cycles = " << d_current_num_cycles
                 << " but expected num_cycles = " << expected_num_cycles << ".\n";
        });
    }

    // Update rho^n+1 and find the convective derivative term N^n+1.
    Pointer<AdvDiffConservativeMassScalarTransportRKIntegrator> rho_p_integrator = d_rho_p_integrator;

    if (d_solve_mass_conservation && d_u_adv_var)
    {
        if (cycle_num > 0)
        {
            rho_p_integrator->setSolutionTime(half_time);
            rho_p_integrator->setCycleNumber(cycle_num);
            rho_p_integrator->setConvectiveDerivativePatchDataIndex(d_T_N_scratch_idx);
            rho_p_integrator->setDensityPatchDataIndex(d_rho_current_idx);
            rho_p_integrator->setTransportQuantityPatchDataIndices(d_h_current_idx, d_h_new_idx);

            if (MathUtilities<double>::equalEps(d_integrator_time, d_start_time))
            {
                rho_p_integrator->setFluidVelocityPatchDataIndices(-1, d_u_adv_current_idx, d_u_adv_new_idx);
            }
            else
            {
                rho_p_integrator->setFluidVelocityPatchDataIndices(
                    d_U_old_current_idx, d_u_adv_current_idx, d_u_adv_new_idx);
                rho_p_integrator->setPreviousTimeStepSize(d_dt_previous[0]);
            }

            rho_p_integrator->integrate(dt);
        }

        // Cycle zero was integrated during preprocessing.
        // Use the corresponding updated density in every cycle.
        const int updated_rho_idx = rho_p_integrator->getUpdatedDensityPatchDataIndex();
        d_hier_cc_data_ops->copyData(d_rho_new_idx, updated_rho_idx, /*interior_only*/ true);
    }

    if (d_lf_extrap_var)
    {
        computeAdvectionVelocityForExtrapolation(d_u_adv_fc_lf_extrap_current_idx, current_time, new_time);
    }

    // Density, composition, and advection remain frozen during the inner iterations.
    // Specific heat and conductivity are updated from each nonlinear state.
    const auto update_material_properties = [&]()
    {
        for (unsigned k = 0; k < d_reset_specific_heat_fcns.size(); ++k)
        {
            d_reset_specific_heat_fcns[k](d_specific_heat_new_idx,
                                          d_specific_heat_var,
                                          d_hier_math_ops,
                                          -1 /*cycle_num*/,
                                          new_time,
                                          current_time,
                                          new_time,
                                          d_reset_specific_heat_fcns_ctx[k]);
        }

        for (unsigned k = 0; k < d_reset_kappa_fcns.size(); ++k)
        {
            d_reset_kappa_fcns[k](d_T_diffusion_coef_cc_new_idx,
                                  d_T_diffusion_coef_cc_var,
                                  d_hier_math_ops,
                                  -1 /*cycle_num*/,
                                  new_time,
                                  current_time,
                                  new_time,
                                  d_reset_kappa_fcns_ctx[k]);
        }
    };

    // With the mass-consistent inversion, the PCM volume fraction H_new of cells with H_new < 1 (computed above from
    // the level set) is replaced by the value consistent with the transported density and enthalpy before every
    // enthalpy-to-temperature conversion. H_new is then used unchanged by all other routines in this time step. At the
    // end of the time step, H is restored to the level set VOF and the density is reset from it, keeping the
    // temperature (see postprocessIntegrateHierarchy()).
    const auto update_pcm_volume_fraction = [&]()
    {
        if (d_use_mass_consistent_inversion) computeMassConsistentVolumeFraction(H_new_idx, d_rho_new_idx, d_h_new_idx);
    };

    // H_new may differ from H_current. Construct a consistent initial iterate.
    update_pcm_volume_fraction();
    computeTemperatureBasedOnEnthalpy(d_T_new_idx, d_h_new_idx, H_new_idx);
    computeLiquidFractionBasedOnEnthalpy(d_lf_new_idx, d_h_new_idx, H_new_idx);
    update_material_properties();

    // Reuse the temperature solver, configured through the scaled solver factories.
    Pointer<PoissonSolver> correction_solver = getEnergyEquationHelmholtzSolver(d_T_var);

    // Evaluate the heat source term F once per cycle, before the Newton iterations. F is
    // held fixed during the iterations and is stored in d_T_F_scratch_idx, where it is used
    // by computeEnthalpyResidual() and computeDivergenceVelocitySourceTerm(). This avoids
    // re-evaluating expensive source functions (e.g., laser ray tracing) at every iteration.
    if (d_T_F_fcn)
    {
        d_T_F_fcn->setDataOnPatchHierarchy(d_T_F_scratch_idx, d_T_F_var, d_hierarchy, new_time);
    }
    else
    {
        d_hier_cc_data_ops->setToScalar(d_T_F_scratch_idx, 0.0);
    }

    // Inner iterations for the Newton-Ralphson scheme.
    const double damping = 1.0;
    bool converged = false;
    double h_correction_error = 0.0;
    double lf_correction_error = 0.0;

    for (int iteration = 0; iteration < d_max_newton_iterations; ++iteration)
    {
        // beta = dT/dh at the current nonlinear iterate.
        computeTemperatureDerivative(d_dT_dh_scratch_idx, d_h_new_idx, H_new_idx);

        // Build the nonlinear residual R_h(h^m) and +kappa at side centers
        // R_h = temporal term + conservative advection - diffusion - forcing.
        computeEnthalpyResidual(d_h_residual_idx, current_time, new_time);
        const double residual_enthalpy = d_hier_cc_data_ops->L2Norm(d_h_residual_idx, wgt_cc_idx);

        // Save norms and liquid fraction before applying the correction.
        const double h_old_norm = d_hier_cc_data_ops->L2Norm(d_h_new_idx, wgt_cc_idx);
        d_hier_cc_data_ops->copyData(d_lf_pre_idx, d_lf_new_idx);
        const double lf_old_norm = d_hier_cc_data_ops->L2Norm(d_lf_pre_idx, wgt_cc_idx);

        // RHS = -beta*R_h. Initialize ghosts as well as interiors.
        d_hier_cc_data_ops->setToScalar(d_delta_T_rhs_idx, 0.0, false);
        d_hier_cc_data_ops->multiply(d_delta_T_rhs_idx, d_dT_dh_scratch_idx, d_h_residual_idx);
        d_hier_cc_data_ops->scale(d_delta_T_rhs_idx, -1.0, d_delta_T_rhs_idx);

        // Set the C = rho^{n+1}/dt coefficient of the temperature correction solver.
        // Since rho^{n+1} does not change during the Newton iterations, we need to do
        // this only at the first iteration.
        if (iteration == 0)
        {
            d_hier_cc_data_ops->scale(d_T_C_idx, 1.0 / dt, d_rho_new_idx);
        }

        // Set D = -kappa for the temperature correction solver
        // +kappa is computed on side centers during residual calculation above
        d_hier_sc_data_ops->scale(d_T_diffusion_coef_scratch_idx, -1.0, d_T_diffusion_coef_rhs_scratch_idx);

        PoissonSpecifications correction_spec(d_object_name + "::temperature_correction_spec");
        correction_spec.setCPatchDataId(d_T_C_idx);
        correction_spec.setDPatchDataId(d_T_diffusion_coef_scratch_idx);

        // Rebuild coefficient-dependent solver state as beta and kappa change.
        correction_solver->deallocateSolverState();
        correction_solver->setPoissonSpecifications(correction_spec);
        correction_solver->setPhysicalBcCoef(d_T_bc_coef);
        correction_solver->setHomogeneousBc(true);
        correction_solver->setSolutionTime(new_time);
        correction_solver->setTimeInterval(current_time, new_time);
        // Set beta = dT/dh with the correction solver
        {
            auto* krylov_solver = dynamic_cast<KrylovLinearSolver*>(correction_solver.getPointer());
            auto* scaled_op = dynamic_cast<CCScaledLaplaceOperator*>(krylov_solver->getOperator().getPointer());
            auto* fac_pc = dynamic_cast<PoissonFACPreconditioner*>(krylov_solver->getPreconditioner().getPointer());
            auto* fac_op = dynamic_cast<CCScaledPoissonPointRelaxationFACOperator*>(
                fac_pc->getFACPreconditionerStrategy().getPointer());
            scaled_op->setScalePatchDataIndex(d_dT_dh_scratch_idx);
            fac_op->setScalePatchDataIndex(d_dT_dh_scratch_idx);
            krylov_solver->setInitialGuessNonzero(false);
        }

        // Solve the temperature correction equation
        d_hier_cc_data_ops->setToScalar(d_delta_T_idx, 0.0, false);
        correction_solver->initializeSolverState(*d_delta_T_sol, *d_delta_T_rhs);
        correction_solver->solveSystem(*d_delta_T_sol, *d_delta_T_rhs);

        // Evaluate L(delta_T) = div(kappa*grad(delta_T)).
        PoissonSpecifications diffusion_spec(d_object_name + "::temperature_correction_diffusion_spec");
        diffusion_spec.setCZero();
        diffusion_spec.setDPatchDataId(d_T_diffusion_coef_rhs_scratch_idx);

        Pointer<LaplaceOperator> diffusion_op = d_T_rhs_op;
        diffusion_op->setPoissonSpecifications(diffusion_spec);
        diffusion_op->setPhysicalBcCoef(d_T_bc_coef);
        diffusion_op->setHomogeneousBc(true);
        diffusion_op->setSolutionTime(new_time);
        diffusion_op->setTimeInterval(current_time, new_time);

        // Reuse the existing temperature solution and RHS vectors.
        d_hier_cc_data_ops->copyData(d_T_scratch_idx, d_delta_T_idx);

        if (d_T_rhs_op_needs_init)
        {
            diffusion_op->initializeOperatorState(*d_T_sol, *d_T_rhs);
            d_T_rhs_op_needs_init = false;
        }
        diffusion_op->apply(*d_T_sol, *d_T_rhs);

        // Reset the BC type for the RHS diffusion operator
        // which is used again in evaluating the residual of the enthalpy
        diffusion_op->setHomogeneousBc(false);

        // Recover delta_h = dt/rho * (L(delta_T) - R_h).
        // This requires the original energy residual, not beta*R_h.
        d_hier_cc_data_ops->subtract(d_delta_h_idx, d_T_rhs_scratch_idx, d_h_residual_idx);
        d_hier_cc_data_ops->divide(d_delta_h_idx, d_delta_h_idx, d_rho_new_idx);
        d_hier_cc_data_ops->scale(d_delta_h_idx, dt, d_delta_h_idx);

        // Update enthalpy, then enforce the nonlinear constitutive relation.
        d_hier_cc_data_ops->axpy(d_h_new_idx, damping, d_delta_h_idx, d_h_new_idx);
        update_pcm_volume_fraction();
        computeTemperatureBasedOnEnthalpy(d_T_new_idx, d_h_new_idx, H_new_idx);
        computeLiquidFractionBasedOnEnthalpy(d_lf_new_idx, d_h_new_idx, H_new_idx);
        update_material_properties();

        // Compute norms for determining convergence
        const double delta_h_norm = d_hier_cc_data_ops->L2Norm(d_delta_h_idx, wgt_cc_idx);
        h_correction_error = std::abs(damping) * delta_h_norm / (1.0 + h_old_norm);
        d_hier_cc_data_ops->subtract(d_lf_pre_idx, d_lf_new_idx, d_lf_pre_idx);
        lf_correction_error = d_hier_cc_data_ops->L2Norm(d_lf_pre_idx, wgt_cc_idx) / (1.0 + lf_old_norm);

        plog << "At Newton iteration: " << iteration + 1 << "\n"
             << "Residual of enthalpy equation before correction: " << residual_enthalpy << "\n"
             << "Relative liquid fraction correction error:       " << lf_correction_error << "\n"
             << "Relative enthalpy correction error:              " << h_correction_error << "\n";

        if (h_correction_error <= d_newton_error_tolerance)
        {
            converged = true;
            break;
        }
    }

    if (!converged)
    {
        TBOX_WARNING(d_object_name << "::integrateHierarchySpecialized():\n"
                                   << "  nonlinear iteration failed to converge within " << d_max_newton_iterations
                                   << " iterations.\n"
                                   << "  relative enthalpy correction error = " << h_correction_error << "\n"
                                   << "  relative liquid fraction correction error = " << lf_correction_error << "\n");
    }

    computeDivergenceVelocitySourceTerm(d_Div_U_F_idx, new_time);
    if (d_enable_logging)
    {
        plog << d_object_name << "::integrateHierarchySpecialized(): integral of the Div U source = "
             << d_hier_cc_data_ops->integral(d_Div_U_F_idx, wgt_cc_idx) << "\n";
    }

    if (d_lf_extrap_var)
    {
        extrapolateLiquidFractionToGasRegion(d_lf_new_idx);
    }

    return;
} // integrateHierarchySpecialized

void
EnthalpyHierarchyIntegrator::postprocessIntegrateHierarchy(const double current_time,
                                                           const double new_time,
                                                           const bool skip_synchronize_new_state_data,
                                                           const int num_cycles)
{
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();

    // Deallocate the non-hierarchy maintained scratch data.
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);

        level->deallocatePatchData(d_dT_dh_scratch_idx);
        level->deallocatePatchData(d_delta_h_idx);
        level->deallocatePatchData(d_delta_T_idx);
        level->deallocatePatchData(d_delta_T_rhs_idx);
        level->deallocatePatchData(d_h_residual_idx);

        if (d_lf_extrap_var)
        {
            level->deallocatePatchData(d_u_adv_fc_lf_extrap_current_idx);
            level->deallocatePatchData(d_u_adv_sc_lf_extrap_current_idx);
            level->deallocatePatchData(d_normal_lf_extrap_current_idx);
            level->deallocatePatchData(d_lf_extrap_interp_idx);
        }
    }

    // With the mass-consistent inversion, H_new holds the PCM volume fraction consistent with the transported density.
    // At the end of the time step, it is restored to the level set VOF, lf_new is set to H_new*phi, and the density is
    // reset from them. The specific enthalpy is recomputed from the temperature, so that the reset keeps the
    // temperature of every cell; keeping h instead would give the material of a cell whose composition changes the
    // specific enthalpy of its previous composition (e.g., gas with the specific enthalpy of water). This is done here,
    // and not at the start of the next time step, so that the densities reset at the start of the next time step by
    // this integrator and by the Navier-Stokes integrator are both computed from the level set VOF.
    if (d_use_mass_consistent_inversion)
    {
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        const int H_new_idx = var_db->mapVariableAndContextToIndex(d_H_var, getNewContext());
        const int wgt_cc_idx = d_hier_math_ops->getCellWeightPatchDescriptorIndex();
        const double E_before = d_hier_cc_data_ops->dot(d_rho_new_idx, d_h_new_idx, wgt_cc_idx);
        const double delta_T = d_liquidus_temperature - d_solidus_temperature;

        // PCM mass rho_s*H + (rho_l - rho_s)*lf of the initial state, conserved by conservePCMMass(). It is computed at
        // the first time step (or read from the restart file).
        if (d_conserve_pcm_mass && std::isnan(d_pcm_mass_init))
        {
            const int H_current_idx = var_db->mapVariableAndContextToIndex(d_H_var, getCurrentContext());
            d_pcm_mass_init = d_rho_solid * d_hier_cc_data_ops->integral(H_current_idx, wgt_cc_idx) +
                              (d_rho_liquid - d_rho_solid) * d_hier_cc_data_ops->integral(d_lf_current_idx, wgt_cc_idx);
        }

        // Liquid fraction within the PCM, phi = lf/H, stored temporarily in lf. In cells that hold no PCM by mass,
        // phi is set from the temperature.
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                const Box<NDIM>& patch_box = patch->getBox();
                Pointer<CellData<NDIM, double>> H_data = patch->getPatchData(H_new_idx);
                Pointer<CellData<NDIM, double>> lf_data = patch->getPatchData(d_lf_new_idx);
                Pointer<CellData<NDIM, double>> T_data = patch->getPatchData(d_T_new_idx);
                for (Box<NDIM>::Iterator it(patch_box); it; it++)
                {
                    CellIndex<NDIM> ci(it());
                    const double H = (*H_data)(ci);
                    const double T = (*T_data)(ci);
                    if (H > 0.0)
                    {
                        // The cell holds PCM by mass. Here H is the mass-consistent PCM volume fraction and
                        // lf = H*phi, so phi = lf/H recovers the liquid fraction within the PCM computed in the step.
                        (*lf_data)(ci) = clamp((*lf_data)(ci) / H, 0.0, 1.0);
                    }
                    else if (delta_T > 0.0)
                    {
                        // The cell holds no PCM by mass (H = lf = 0), but the level set may place PCM in it. In the
                        // non-isothermal formulation, T = T_solidus + delta_T*phi in the mushy region, so phi is
                        // obtained from the temperature: 0 below the solidus and 1 above the liquidus.
                        (*lf_data)(ci) = clamp((T - d_solidus_temperature) / delta_T, 0.0, 1.0);
                    }
                    else
                    {
                        // As above, but for the isothermal formulation. T alone does not determine phi at the melting
                        // temperature, so the PCM is taken as liquid above it and solid otherwise.
                        (*lf_data)(ci) = (T > d_solidus_temperature) ? 1.0 : 0.0;
                    }
                }
            }
        }

        // Restore the level set VOF, after shifting the level set so that the PCM mass is conserved if requested,
        // and set lf = H*phi.
        if (d_conserve_pcm_mass)
        {
            conservePCMMass(current_time, new_time);
        }
        else
        {
            d_ls_to_vof_converter->computeVOFFromLevelSet(new_time, current_time, new_time);
        }
        d_hier_cc_data_ops->multiply(d_lf_new_idx, d_lf_new_idx, H_new_idx);

        // Reset the density from the level set VOF.
        for (unsigned k = 0; k < d_reset_rho_fcns.size(); ++k)
        {
            d_reset_rho_fcns[k](d_rho_new_idx,
                                d_rho_var,
                                d_hier_math_ops,
                                -1 /*cycle_num*/,
                                new_time,
                                current_time,
                                new_time,
                                d_reset_rho_fcns_ctx[k]);
        }

        // Keep the temperature: recompute the specific enthalpy of the reset composition.
        computeEnthalpyBasedOnTemperature(d_h_new_idx, d_T_new_idx, H_new_idx, d_lf_new_idx);

        if (d_enable_logging)
        {
            const double E_after = d_hier_cc_data_ops->dot(d_rho_new_idx, d_h_new_idx, wgt_cc_idx);
            plog << d_object_name << "::postprocessIntegrateHierarchy(): change in rho*h due to the density reset = "
                 << E_after - E_before << "\n";
        }
    }

    // Suppress any postprocess callback functions at this stage in the base classes
    d_execute_post_process_integrate_hier_callback_fcns = false;
    PhaseChangeHierarchyIntegrator::postprocessIntegrateHierarchy(
        current_time, new_time, skip_synchronize_new_state_data, num_cycles);

    // Execute any registered callbacks.
    d_execute_post_process_integrate_hier_callback_fcns = true;
    executePostprocessIntegrateHierarchyCallbackFcns(
        current_time, new_time, skip_synchronize_new_state_data, num_cycles);

    return;
} // postprocessIntegrateHierarchy

void
EnthalpyHierarchyIntegrator::regridHierarchyEndSpecialized()
{
    PhaseChangeHierarchyIntegrator::regridHierarchyEndSpecialized();

    // The hierarchy is also regridded before the first time step. At that point h has not been computed yet: it is
    // computed from the initial temperature in preprocessIntegrateHierarchy(), which is called after this regrid. So
    // there is nothing to make consistent at the initial time.
    const bool initial_time = MathUtilities<double>::equalEps(d_integrator_time, d_start_time);
    if (initial_time) return;

    // Regridding refines h, T, H, and lf separately, so these are not consistent with each other in new fine cells.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const int H_current_idx = var_db->mapVariableAndContextToIndex(d_H_var, getCurrentContext());

    if (!d_use_mass_consistent_inversion)
    {
        // The specific enthalpy is the primary variable. Keep the refined h and recompute lf and T from it.
        computeLiquidFractionBasedOnEnthalpy(d_lf_current_idx, d_h_current_idx, H_current_idx);
        computeTemperatureBasedOnEnthalpy(d_T_current_idx, d_h_current_idx, H_current_idx);
        return;
    }

    // With the mass-consistent inversion, the temperature is held fixed. Recompute lf and then h from T.
    const double delta_T = d_liquidus_temperature - d_solidus_temperature;
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();

            Pointer<CellData<NDIM, double>> H_data = patch->getPatchData(H_current_idx);
            Pointer<CellData<NDIM, double>> lf_data = patch->getPatchData(d_lf_current_idx);
            Pointer<CellData<NDIM, double>> T_data = patch->getPatchData(d_T_current_idx);
            for (Box<NDIM>::Iterator it(patch_box); it; it++)
            {
                CellIndex<NDIM> ci(it());
                const double H = clamp((*H_data)(ci), 0.0, 1.0);
                if (delta_T > 0.0)
                {
                    const double phi = clamp(((*T_data)(ci)-d_solidus_temperature) / delta_T, 0.0, 1.0);
                    (*lf_data)(ci) = H * phi;
                }
                else
                {
                    // For the isothermal formulation, T does not determine lf. Keep the refined lf in [0, H].
                    (*lf_data)(ci) = clamp((*lf_data)(ci), 0.0, H);
                }
            }
        }
    }
    computeEnthalpyBasedOnTemperature(d_h_current_idx, d_T_current_idx, H_current_idx, d_lf_current_idx);
    return;
} // regridHierarchyEndSpecialized

void
EnthalpyHierarchyIntegrator::registerSpecificEnthalpyVariable(Pointer<CellVariable<NDIM, double>> h_var,
                                                              const bool output_h_var)
{
    d_h_var = h_var;
    d_output_h = output_h_var;

    return;
} // registerLiquidFractionVariable

void
EnthalpyHierarchyIntegrator::setEnthalpyBcCoef(RobinBcCoefStrategy<NDIM>* h_bc_coef)
{
    d_h_bc_coef = h_bc_coef;
    return;
} // setEnthalpyBcCoef

void
EnthalpyHierarchyIntegrator::putToDatabaseSpecialized(Pointer<Database> db)
{
    db->putInteger("ENTHALPY_PC_HIERARCHY_INTEGRATOR_VERSION", ENTHALPY_PC_HIERARCHY_INTEGRATOR_VERSION);
    db->putDouble("specific_heat_liquid", d_specific_heat_liquid);
    db->putDouble("specific_heat_solid", d_specific_heat_solid);
    db->putDouble("specific_heat_gas", d_specific_heat_gas);
    db->putDouble("liquidus_temperature", d_liquidus_temperature);
    db->putDouble("solidus_temperature", d_solidus_temperature);
    db->putDouble("reference_temperature", d_reference_temperature);
    db->putDouble("specific_heat_mushy", d_specific_heat_mushy);
    db->putDouble("gas_liquid_fraction", d_gas_liquid_fraction);
    db->putInteger("max_newton_iterations", d_max_newton_iterations);
    db->putDouble("newton_error_tolerance", d_newton_error_tolerance);
    db->putBool("require_lf_extrapolation", d_require_lf_extrapolation);
    db->putBool("use_non_isothermal_formulation", d_use_non_isothermal_formulation);
    if (!std::isnan(d_pcm_mass_init)) db->putDouble("pcm_mass_init", d_pcm_mass_init);
    if (d_require_lf_extrapolation)
    {
        db->putInteger("lf_extrap_max_num_time_steps", d_lf_extrap_max_num_time_steps);
        db->putDouble("lf_extrap_cell_size", d_lf_extrap_cell_size);
    }

    PhaseChangeHierarchyIntegrator::putToDatabaseSpecialized(db);
    return;
} // putToDatabaseSpecialized

void
EnthalpyHierarchyIntegrator::registerLiquidFractionVariableForExtrapolation(
    Pointer<CellVariable<NDIM, double>> lf_extrap_var)
{
    d_lf_extrap_var = lf_extrap_var;
    return;
} // registerLiquidFractionVariableForExtrapolation

/////////////////////////////// PROTECTED //////////////////////////////////////

void
EnthalpyHierarchyIntegrator::resetHierarchyConfigurationSpecialized(
    const Pointer<BasePatchHierarchy<NDIM>> base_hierarchy,
    const int coarsest_level,
    const int finest_level)
{
    PhaseChangeHierarchyIntegrator::resetHierarchyConfigurationSpecialized(
        base_hierarchy, coarsest_level, finest_level);

    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const int finest_hier_level = d_hierarchy->getFinestLevelNumber();
    const int wgt_idx = d_hier_math_ops->getCellWeightPatchDescriptorIndex();

    // Construct the Newton correction solution vector.
    // The unknown is delta_T, stored in d_delta_T_idx.
    d_delta_T_sol = new SAMRAIVectorReal<NDIM, double>(
        d_object_name + "::sol_vec::" + d_delta_T_var->getName(), d_hierarchy, 0, finest_hier_level);
    d_delta_T_sol->addComponent(d_delta_T_var, d_delta_T_idx, wgt_idx, d_hier_cc_data_ops);

    // Construct the Newton correction right-hand-side vector.
    // The right-hand side is -beta * R_h and is stored in d_delta_T_rhs_idx.
    d_delta_T_rhs = new SAMRAIVectorReal<NDIM, double>(
        d_object_name + "::rhs_vec::" + d_delta_T_rhs_var->getName(), d_hierarchy, 0, finest_hier_level);
    d_delta_T_rhs->addComponent(d_delta_T_rhs_var, d_delta_T_rhs_idx, wgt_idx, d_hier_cc_data_ops);

    d_T_solver_needs_init = true;

    if (d_lf_extrap_var)
    {
        const int lf_extrap_scratch_idx = var_db->mapVariableAndContextToIndex(d_lf_extrap_var, getScratchContext());
        d_lf_extrap_sol = new SAMRAIVectorReal<NDIM, double>(
            d_object_name + "::sol_vec::" + d_lf_var->getName(), d_hierarchy, 0, finest_hier_level);
        d_lf_extrap_sol->addComponent(d_lf_extrap_var, lf_extrap_scratch_idx, wgt_idx, d_hier_cc_data_ops);

        const int lf_extrap_rhs_scratch_idx =
            var_db->mapVariableAndContextToIndex(d_lf_extrap_rhs_var, getScratchContext());
        d_lf_extrap_rhs = new SAMRAIVectorReal<NDIM, double>(
            d_object_name + "::rhs_vec::" + d_lf_extrap_var->getName(), d_hierarchy, 0, finest_hier_level);
        d_lf_extrap_rhs->addComponent(d_lf_extrap_rhs_var, lf_extrap_rhs_scratch_idx, wgt_idx, d_hier_cc_data_ops);

        d_lf_extrap_convective_op_needs_init = true;
    }
    return;
} // resetHierarchyConfigurationSpecialized

/////////////////////////////// PRIVATE //////////////////////////////////////

void
EnthalpyHierarchyIntegrator::computeDivergenceVelocitySourceTerm(int Div_U_F_idx, const double new_time)
{
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();

    const double current_time = d_integrator_time;
    const double half_time = current_time + 0.5 * (new_time - current_time);

    const double delta_T = d_liquidus_temperature - d_solidus_temperature;
    const double delta_rho = d_rho_liquid - d_rho_solid;
    const double hp_s = d_specific_heat_solid * (d_solidus_temperature - d_reference_temperature);
    const double B = d_latent_heat + d_specific_heat_mushy * delta_T;

    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const int H_new_idx = var_db->mapVariableAndContextToIndex(d_H_var, getNewContext());

    // Build the physical side-centered conductivity.
    // This is kappa_T, not the correction coefficient kappa_T*dT/dh.
    d_hier_cc_data_ops->copyData(d_T_diffusion_coef_cc_scratch_idx, d_T_diffusion_coef_cc_new_idx);
    d_k_bdry_bc_fill_op->fillData(new_time);

    if (d_k_vc_interp_type == VC_AVERAGE_INTERP)
    {
        interpolateCCToSCSimpleAveraging(d_T_diffusion_coef_rhs_scratch_idx, d_T_diffusion_coef_cc_scratch_idx);
    }
    else if (d_k_vc_interp_type == VC_HARMONIC_INTERP)
    {
        interpolateCCToSCHarmonicAveraging(d_T_diffusion_coef_rhs_scratch_idx, d_T_diffusion_coef_cc_scratch_idx);
    }
    else
    {
        TBOX_ERROR(d_object_name << "::computeDivergenceVelocitySourceTerm():\n"
                                 << "Unsupported conductivity interpolation type.\n");
    }

    // C = 0 and D = +kappa give div(kappa*grad(T)).
    PoissonSpecifications T_rhs_op_spec(d_object_name + "::divergence_source_spec");
    T_rhs_op_spec.setCZero();
    T_rhs_op_spec.setDPatchDataId(d_T_diffusion_coef_rhs_scratch_idx);

    Pointer<LaplaceOperator> T_rhs_op = d_T_rhs_op;
    T_rhs_op->setPoissonSpecifications(T_rhs_op_spec);
    T_rhs_op->setPhysicalBcCoef(d_T_bc_coef);
    T_rhs_op->setHomogeneousBc(false);
    T_rhs_op->setSolutionTime(new_time);
    T_rhs_op->setTimeInterval(current_time, new_time);

    if (d_T_rhs_op_needs_init)
    {
        T_rhs_op->initializeOperatorState(*d_T_sol, *d_T_rhs);
        d_T_rhs_op_needs_init = false;
    }

    d_hier_cc_data_ops->copyData(d_T_scratch_idx, d_T_new_idx, false);
    T_rhs_op->apply(*d_T_sol, *d_T_rhs);

    // Temporarily store Q = div(kappa*grad(T)) + S in Div_U_F_idx.
    d_hier_cc_data_ops->copyData(Div_U_F_idx, d_T_rhs_scratch_idx);

    // The source term was computed in integrateHierarchySpecialized() before the Newton
    // iterations and is stored in d_T_F_scratch_idx.
    d_hier_cc_data_ops->axpy(Div_U_F_idx, 1.0, d_T_F_scratch_idx, Div_U_F_idx);

    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();

            Pointer<CellData<NDIM, double>> h_data = patch->getPatchData(d_h_new_idx);
            Pointer<CellData<NDIM, double>> lf_data = patch->getPatchData(d_lf_new_idx);
            Pointer<CellData<NDIM, double>> H_data = patch->getPatchData(H_new_idx);
            Pointer<CellData<NDIM, double>> Div_U_F_data = patch->getPatchData(Div_U_F_idx);

            for (Box<NDIM>::Iterator it(patch_box); it; it++)
            {
                CellIndex<NDIM> ci(it());

                const double alpha_p = clamp((*H_data)(ci), 0.0, 1.0);
                const double alpha_g = 1.0 - alpha_p;
                const double h_cell = (*h_data)(ci);
                const double Q_cell = (*Div_U_F_data)(ci);

                (*Div_U_F_data)(ci) = 0.0;

                if (alpha_p <= 0.0) continue;

                const double R0 = alpha_g * d_rho_gas + alpha_p * d_rho_solid;
                const double R1 = alpha_p * delta_rho;

                const double H0 =
                    alpha_g * d_rho_gas * d_specific_heat_gas * (d_solidus_temperature - d_reference_temperature) +
                    alpha_p * d_rho_solid * hp_s;

                const double H1 = alpha_g * d_rho_gas * d_specific_heat_gas * delta_T +
                                  alpha_p * (delta_rho * hp_s + d_rho_liquid * B);

                const double hs = H0 / R0;
                const double hl = (H0 + H1) / (R0 + R1);

                // No phase-change divergence outside the active interval.
                if (h_cell < hs || h_cell > hl) continue;

                const double phi_p =
                    clamp((*lf_data)(ci) / alpha_p, 0.0, 1.0); // alpha_p .ne. 0.0 is already checked above
                const double rho_p = (1.0 - phi_p) * d_rho_solid + phi_p * d_rho_liquid;

                const double denominator = alpha_g * d_rho_gas * d_specific_heat_gas * rho_p * delta_T +
                                           alpha_p * d_rho_solid * d_rho_liquid * B;

                (*Div_U_F_data)(ci) = alpha_p * (d_rho_solid - d_rho_liquid) * Q_cell / denominator;
            }
        }
    }

    return;
} // computeDivergenceVelocitySourceTerm

void
EnthalpyHierarchyIntegrator::computeEnthalpyBasedOnTemperature(int h_idx, const int T_idx, const int H_idx, int lf_idx)
{
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();

    const double delta_T = d_liquidus_temperature - d_solidus_temperature;
    const double delta_rho = d_rho_liquid - d_rho_solid;

    const double hp_s = d_specific_heat_solid * (d_solidus_temperature - d_reference_temperature);
    const double B = d_latent_heat + d_specific_heat_mushy * delta_T;

    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            Pointer<CellData<NDIM, double>> T_data = patch->getPatchData(T_idx);
            Pointer<CellData<NDIM, double>> h_data = patch->getPatchData(h_idx);
            Pointer<CellData<NDIM, double>> H_data = patch->getPatchData(H_idx);
            Pointer<CellData<NDIM, double>> lf_data = patch->getPatchData(lf_idx);

            for (Box<NDIM>::Iterator it(patch_box); it; it++)
            {
                CellIndex<NDIM> ci(it());

                const double alpha_p = clamp((*H_data)(ci), 0.0, 1.0);
                const double alpha_g = 1.0 - alpha_p;

                const double R0 = alpha_g * d_rho_gas + alpha_p * d_rho_solid;
                const double R1 = alpha_p * delta_rho;

                const double H0 =
                    alpha_g * d_rho_gas * d_specific_heat_gas * (d_solidus_temperature - d_reference_temperature) +
                    alpha_p * d_rho_solid * hp_s;
                const double H1 = alpha_g * d_rho_gas * d_specific_heat_gas * delta_T +
                                  alpha_p * (delta_rho * hp_s + d_rho_liquid * B);

                const double c_gs =
                    (alpha_g * d_rho_gas * d_specific_heat_gas + alpha_p * d_rho_solid * d_specific_heat_solid) / R0;

                const double c_gl =
                    (alpha_g * d_rho_gas * d_specific_heat_gas + alpha_p * d_rho_liquid * d_specific_heat_liquid) /
                    (R0 + R1);

                const double T = (*T_data)(ci);
                double& h = (*h_data)(ci);

                if (T < d_solidus_temperature) // It should not be <= here to avoid partial melting case with isothermal
                                               // phase change, where Tsol = Tliq = Tm
                {
                    h = c_gs * (T - d_reference_temperature);
                }
                else if (T > d_liquidus_temperature)
                {
                    const double hl = (H0 + H1) / (R0 + R1);

                    h = hl + c_gl * (T - d_liquidus_temperature);
                }
                else
                {
                    double phi_p = 0.0;
                    if (d_use_non_isothermal_formulation)
                    {
                        phi_p = clamp((T - d_solidus_temperature) / delta_T, 0.0, 1.0);
                    }
                    else
                    {
                        // At T_melt, use the independently initialized liquid fraction.
                        const double alpha_l = (*lf_data)(ci);

                        if (!std::isfinite(alpha_l) || alpha_l < 0.0 || alpha_l > alpha_p)
                        {
                            TBOX_ERROR(d_object_name << ": liquid fraction must satisfy 0 <= lf <= H.\n");
                        }

                        if (alpha_p > 0.0)
                        {
                            phi_p = alpha_l / alpha_p;
                        }
                    }

                    h = (H0 + H1 * phi_p) / (R0 + R1 * phi_p);
                }
            }
        }
    }
    return;
} // computeEnthalpyBasedOnTemperature

void
EnthalpyHierarchyIntegrator::computeTemperatureBasedOnEnthalpy(const int T_idx, const int h_idx, const int H_idx)
{
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();

    const double delta_rho = d_rho_liquid - d_rho_solid;
    const double delta_T =
        d_liquidus_temperature - d_solidus_temperature; // For isothermal formulation, this becomes zero correctly.
    const double hp_s = d_specific_heat_solid * (d_solidus_temperature - d_reference_temperature);
    const double B = d_latent_heat + d_specific_heat_mushy * delta_T;

    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);

        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();

            Pointer<CellData<NDIM, double>> T_data = patch->getPatchData(T_idx);
            Pointer<CellData<NDIM, double>> h_data = patch->getPatchData(h_idx);
            Pointer<CellData<NDIM, double>> H_data = patch->getPatchData(H_idx);

            for (Box<NDIM>::Iterator it(patch_box); it; it++)
            {
                CellIndex<NDIM> ci(it());

                const double alpha_p = clamp((*H_data)(ci), 0.0, 1.0);
                const double alpha_g = 1.0 - alpha_p;

                const double R0 = alpha_g * d_rho_gas + alpha_p * d_rho_solid;
                const double R1 = alpha_p * delta_rho;

                const double H0 =
                    alpha_g * d_rho_gas * d_specific_heat_gas * (d_solidus_temperature - d_reference_temperature) +
                    alpha_p * d_rho_solid * hp_s;

                const double H1 = alpha_g * d_rho_gas * d_specific_heat_gas * delta_T +
                                  alpha_p * (delta_rho * hp_s + d_rho_liquid * B);

                const double c_gs =
                    (alpha_g * d_rho_gas * d_specific_heat_gas + alpha_p * d_rho_solid * d_specific_heat_solid) / R0;

                const double c_gl =
                    (alpha_g * d_rho_gas * d_specific_heat_gas + alpha_p * d_rho_liquid * d_specific_heat_liquid) /
                    (R0 + R1);

                const double hs = H0 / R0;
                const double hl = (H0 + H1) / (R0 + R1);

                const double h = (*h_data)(ci);
                double& T = (*T_data)(ci);

                if (h <= hs)
                {
                    T = d_reference_temperature + h / c_gs;
                }
                else if (h >= hl)
                {
                    T = d_liquidus_temperature + (h - hl) / c_gl;
                }
                else
                {
                    if (d_use_non_isothermal_formulation)
                    {
                        const double phi = clamp((h * R0 - H0) / (H1 - h * R1), 0.0, 1.0);
                        T = d_solidus_temperature + delta_T * phi;
                    }
                    else
                    {
                        T = d_T_melt;
                    }
                }
            }
        }
    }
    return;
} // computeTemperatureBasedOnEnthalpy

void
EnthalpyHierarchyIntegrator::computeTemperatureDerivative(const int dT_dh_idx, const int h_idx, const int H_idx)
{
    const double delta_T = d_liquidus_temperature - d_solidus_temperature;
    const double delta_rho = d_rho_liquid - d_rho_solid;
    const double hp_s = d_specific_heat_solid * (d_solidus_temperature - d_reference_temperature);
    const double B = d_latent_heat + d_specific_heat_mushy * delta_T;

    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);

        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();

            Pointer<CellData<NDIM, double>> dT_dh_data = patch->getPatchData(dT_dh_idx);
            Pointer<CellData<NDIM, double>> h_data = patch->getPatchData(h_idx);
            Pointer<CellData<NDIM, double>> H_data = patch->getPatchData(H_idx);

            for (Box<NDIM>::Iterator it(patch_box); it; it++)
            {
                CellIndex<NDIM> ci(it());

                const double alpha_p = clamp((*H_data)(ci), 0.0, 1.0);
                const double alpha_g = 1.0 - alpha_p;

                const double R0 = alpha_g * d_rho_gas + alpha_p * d_rho_solid;
                const double R1 = alpha_p * delta_rho;

                const double H0 =
                    alpha_g * d_rho_gas * d_specific_heat_gas * (d_solidus_temperature - d_reference_temperature) +
                    alpha_p * d_rho_solid * hp_s;

                const double H1 = alpha_g * d_rho_gas * d_specific_heat_gas * delta_T +
                                  alpha_p * (delta_rho * hp_s + d_rho_liquid * B);

                const double c_gs =
                    (alpha_g * d_rho_gas * d_specific_heat_gas + alpha_p * d_rho_solid * d_specific_heat_solid) / R0;

                const double c_gl =
                    (alpha_g * d_rho_gas * d_specific_heat_gas + alpha_p * d_rho_liquid * d_specific_heat_liquid) /
                    (R0 + R1);

                const double hs = H0 / R0;
                const double hl = (H0 + H1) / (R0 + R1);

                const double h = (*h_data)(ci);
                double& beta = (*dT_dh_data)(ci);

                if (h <= hs)
                {
                    beta = 1.0 / c_gs;
                }
                else if (h >= hl)
                {
                    beta = 1.0 / c_gl;
                }
                else
                {
                    if (d_use_non_isothermal_formulation)
                    {
                        const double denominator = H1 - h * R1;
                        const double D = H1 * R0 - H0 * R1;
                        beta = delta_T * D / (denominator * denominator);
                    }
                    else
                    {
                        beta = 0.0; // Latent heat changes while temperature remains at T_melt.
                    }
                }
            }
        }
    }
} // computeTemperatureDerivative

void
EnthalpyHierarchyIntegrator::computeMassConsistentVolumeFraction(const int H_idx, const int rho_idx, const int h_idx)
{
    const double delta_T = d_liquidus_temperature - d_solidus_temperature;
    const double delta_rho = d_rho_liquid - d_rho_solid;
    const double hp_s = d_specific_heat_solid * (d_solidus_temperature - d_reference_temperature);
    const double B = d_latent_heat + d_specific_heat_mushy * delta_T;

    // Volumetric gas enthalpy g0 + g1*phi and PCM enthalpy p0 + p1*phi along the mushy branch.
    // These are the per-unit-volume-fraction parts of H0 and H1 used in the other routines.
    const double g0 = d_rho_gas * d_specific_heat_gas * (d_solidus_temperature - d_reference_temperature);
    const double g1 = d_rho_gas * d_specific_heat_gas * delta_T;
    const double p0 = d_rho_solid * hp_s;
    const double p1 = delta_rho * hp_s + d_rho_liquid * B;

    // The inversion distinguishes gas from PCM by density, so it needs a gas density below the PCM densities. This is
    // checked only in cells cut by the gas--PCM interface, so cases without gas do not need a valid gas density.
    const bool valid_gas_density = d_rho_gas < d_rho_solid && d_rho_gas < d_rho_liquid;

    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();

            Pointer<CellData<NDIM, double>> H_data = patch->getPatchData(H_idx);
            Pointer<CellData<NDIM, double>> rho_data = patch->getPatchData(rho_idx);
            Pointer<CellData<NDIM, double>> h_data = patch->getPatchData(h_idx);

            for (Box<NDIM>::Iterator it(patch_box); it; it++)
            {
                CellIndex<NDIM> ci(it());

                // Cells that are entirely PCM keep H = 1.
                if ((*H_data)(ci) >= 1.0) continue;

                if (!valid_gas_density)
                {
                    TBOX_ERROR(d_object_name << "::computeMassConsistentVolumeFraction():\n"
                                             << "  use_mass_consistent_inversion = TRUE requires rho_gas < rho_solid "
                                                "and rho_gas < rho_liquid in cases with a gas--PCM interface.\n");
                }

                const double rho = (*rho_data)(ci);
                const double E = rho * (*h_data)(ci);
                (*H_data)(ci) = compute_mass_consistent_pcm_volume_fraction(
                    rho, E, d_rho_gas, d_rho_solid, d_rho_liquid, g0, g1, p0, p1);
            }
        }
    }
    return;
} // computeMassConsistentVolumeFraction

void
EnthalpyHierarchyIntegrator::conservePCMMass(const double current_time, const double new_time)
{
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const int H_new_idx = var_db->mapVariableAndContextToIndex(d_H_var, getNewContext());
    const int ls_new_idx = var_db->mapVariableAndContextToIndex(d_ls_var, getNewContext());
    const int wgt_cc_idx = d_hier_math_ops->getCellWeightPatchDescriptorIndex();
    const double delta_rho = d_rho_liquid - d_rho_solid;
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();

    d_ls_to_vof_converter->computeVOFFromLevelSet(new_time, current_time, new_time);
    if (!(d_pcm_mass_init > 0.0)) return;

    // Newton iterations for the shift q of the level set: M(q) = M0. The derivative dM/dq = sum (rho_s +
    // delta_rho*phi) dH/dphi dV is approximated with the smoothed delta function, as in
    // LevelSetUtilities::fixMassLoss2PhaseFlows(). The residual uses the level set VOF, so the iterations converge to
    // the root of M(q) = M0; the approximation of the derivative only affects the convergence rate.
    double q = 0.0;
    for (int iter = 0; iter < d_mass_correction_max_iterations; ++iter)
    {
        // PCM mass of the level set VOF. The liquid fraction within the PCM, phi, is stored in lf and is held fixed.
        const double pcm_mass = d_rho_solid * d_hier_cc_data_ops->integral(H_new_idx, wgt_cc_idx) +
                                delta_rho * d_hier_cc_data_ops->dot(H_new_idx, d_lf_new_idx, wgt_cc_idx);
        if (std::abs(pcm_mass - d_pcm_mass_init) <= d_mass_correction_rel_tol * d_pcm_mass_init) break;

        double dM_dq = 0.0;
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                const Box<NDIM>& patch_box = patch->getBox();
                Pointer<CartesianPatchGeometry<NDIM>> patch_geom = patch->getPatchGeometry();
                const double* const patch_dx = patch_geom->getDx();
                double cell_size = 1.0;
                for (int d = 0; d < NDIM; ++d) cell_size *= patch_dx[d];
                cell_size = std::pow(cell_size, 1.0 / static_cast<double>(NDIM));
                const double alpha = d_mass_correction_half_width * cell_size;

                Pointer<CellData<NDIM, double>> ls_data = patch->getPatchData(ls_new_idx);
                Pointer<CellData<NDIM, double>> lf_data = patch->getPatchData(d_lf_new_idx);
                Pointer<CellData<NDIM, double>> wgt_data = patch->getPatchData(wgt_cc_idx);
                for (Box<NDIM>::Iterator it(patch_box); it; it++)
                {
                    CellIndex<NDIM> ci(it());
                    const double rho_p = d_rho_solid + delta_rho * (*lf_data)(ci);
                    dM_dq += rho_p * IBTK::smooth_delta((*ls_data)(ci), alpha) * (*wgt_data)(ci);
                }
            }
        }
        dM_dq = IBTK_MPI::sumReduction(dM_dq);

        // No gas--PCM interface in the domain: the PCM mass does not depend on q.
        if (dM_dq <= 0.0) break;

        const double dq = -(pcm_mass - d_pcm_mass_init) / dM_dq;
        d_hier_cc_data_ops->addScalar(ls_new_idx, ls_new_idx, dq);
        d_ls_to_vof_converter->computeVOFFromLevelSet(new_time, current_time, new_time);
        q += dq;
    }

    if (d_enable_logging)
    {
        const double pcm_mass = d_rho_solid * d_hier_cc_data_ops->integral(H_new_idx, wgt_cc_idx) +
                                delta_rho * d_hier_cc_data_ops->dot(H_new_idx, d_lf_new_idx, wgt_cc_idx);
        plog << d_object_name << "::conservePCMMass(): level set shift = " << q
             << ", relative PCM mass error = " << pcm_mass / d_pcm_mass_init - 1.0 << "\n";
    }
    return;
} // conservePCMMass

void
EnthalpyHierarchyIntegrator::computeEnthalpyResidual(const int residual_idx,
                                                     const double current_time,
                                                     const double new_time)
{
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    const double dt = new_time - current_time;
    const bool advection_is_computed = (d_solve_mass_conservation && d_u_adv_var);

    // The forcing term F was evaluated in integrateHierarchySpecialized() before the Newton
    // iterations and is stored in d_T_F_scratch_idx.

    /* Compute the temporal, advective, and source contributions:
     *
     *      R_h = (rho_new h_new - rho_current h_current) / dt + N_h - F.
     *
     */
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);

        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();

            Pointer<CellData<NDIM, double>> residual_data = patch->getPatchData(residual_idx);
            Pointer<CellData<NDIM, double>> rho_new_data = patch->getPatchData(d_rho_new_idx);
            Pointer<CellData<NDIM, double>> rho_current_data = patch->getPatchData(d_rho_current_idx);
            Pointer<CellData<NDIM, double>> h_new_data = patch->getPatchData(d_h_new_idx);
            Pointer<CellData<NDIM, double>> h_current_data = patch->getPatchData(d_h_current_idx);
            Pointer<CellData<NDIM, double>> F_data = patch->getPatchData(d_T_F_scratch_idx);
            Pointer<CellData<NDIM, double>> N_data = patch->getPatchData(d_T_N_scratch_idx);

            for (Box<NDIM>::Iterator it(patch_box); it; it++)
            {
                CellIndex<NDIM> ci(it());

                const double temporal_term =
                    ((*rho_new_data)(ci) * (*h_new_data)(ci) - (*rho_current_data)(ci) * (*h_current_data)(ci)) / dt;

                const double advection_term = advection_is_computed ? (*N_data)(ci) : 0.0;
                (*residual_data)(ci) = temporal_term + advection_term - (*F_data)(ci);
            }
        }
    }

    // Construct kappa(T) for the residual diffusion operator.
    // The cell-centered coefficient is interpolated to side centers.
    d_hier_cc_data_ops->copyData(d_T_diffusion_coef_cc_scratch_idx, d_T_diffusion_coef_cc_new_idx);
    d_k_bdry_bc_fill_op->fillData(new_time);

    if (d_k_vc_interp_type == VC_AVERAGE_INTERP)
    {
        interpolateCCToSCSimpleAveraging(d_T_diffusion_coef_rhs_scratch_idx, d_T_diffusion_coef_cc_scratch_idx);
    }
    else if (d_k_vc_interp_type == VC_HARMONIC_INTERP)
    {
        interpolateCCToSCHarmonicAveraging(d_T_diffusion_coef_rhs_scratch_idx, d_T_diffusion_coef_cc_scratch_idx);
    }
    else
    {
        TBOX_ERROR("Unsupported diffusion coefficient interpolation type.");
    }

    PoissonSpecifications diffusion_spec(d_object_name + "::enthalpy_residual_diffusion_spec");
    diffusion_spec.setCZero();
    diffusion_spec.setDPatchDataId(d_T_diffusion_coef_rhs_scratch_idx);

    Pointer<LaplaceOperator> diffusion_op = d_T_rhs_op;
    diffusion_op->setPoissonSpecifications(diffusion_spec);
    diffusion_op->setPhysicalBcCoef(d_T_bc_coef);
    diffusion_op->setHomogeneousBc(false);
    diffusion_op->setSolutionTime(new_time);
    diffusion_op->setTimeInterval(current_time, new_time);

    // d_T_sol uses d_T_scratch_idx as its solution component.
    // Copy the current nonlinear temperature iterate into it.
    d_hier_cc_data_ops->copyData(d_T_scratch_idx, d_T_new_idx, false);

    /*
     * The operator writes
     *
     *     div(kappa grad(T_new))
     *
     * into d_T_rhs_scratch_idx through d_T_rhs.
     */
    if (d_T_rhs_op_needs_init)
    {
        diffusion_op->initializeOperatorState(*d_T_sol, *d_T_rhs);
        d_T_rhs_op_needs_init = false;
    }
    diffusion_op->apply(*d_T_sol, *d_T_rhs);

    /*
     * Add the diffusion contribution to the residual.
     *
     *  R_h =  (rho_new h_new - rho_current h_current) / dt + N_h -div(kappa grad(T_new)) - F.
     */
    d_hier_cc_data_ops->axpy(residual_idx, -1.0, d_T_rhs_scratch_idx, residual_idx);

    return;
} // computeEnthalpyResidual

void
EnthalpyHierarchyIntegrator::computeLiquidFractionBasedOnEnthalpy(const int lf_idx, const int h_idx, const int H_idx)
{
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();

    const double delta_T = d_liquidus_temperature - d_solidus_temperature;
    const double delta_rho = d_rho_liquid - d_rho_solid;

    const double hp_s = d_specific_heat_solid * (d_solidus_temperature - d_reference_temperature);
    const double B = d_latent_heat + d_specific_heat_mushy * delta_T;

    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);

        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();

            Pointer<CellData<NDIM, double>> lf_data = patch->getPatchData(lf_idx);
            Pointer<CellData<NDIM, double>> h_data = patch->getPatchData(h_idx);
            Pointer<CellData<NDIM, double>> H_data = patch->getPatchData(H_idx);

            for (Box<NDIM>::Iterator it(patch_box); it; it++)
            {
                CellIndex<NDIM> ci(it());

                const double alpha_p = clamp((*H_data)(ci), 0.0, 1.0);
                const double alpha_g = 1.0 - alpha_p;

                if (alpha_p <= 0.0)
                {
                    (*lf_data)(ci) = 0.0;
                    continue;
                }

                const double R0 = alpha_g * d_rho_gas + alpha_p * d_rho_solid;
                const double R1 = alpha_p * delta_rho;

                const double H0 =
                    alpha_g * d_rho_gas * d_specific_heat_gas * (d_solidus_temperature - d_reference_temperature) +
                    alpha_p * d_rho_solid * hp_s;

                const double H1 = alpha_g * d_rho_gas * d_specific_heat_gas * delta_T +
                                  alpha_p * (delta_rho * hp_s + d_rho_liquid * B);

                const double hs = H0 / R0;
                const double hl = (H0 + H1) / (R0 + R1);
                const double h = (*h_data)(ci);

                if (h <= hs)
                {
                    (*lf_data)(ci) = 0.0;
                }
                else if (h >= hl)
                {
                    (*lf_data)(ci) = alpha_p;
                }
                else
                {
                    const double phi = (h * R0 - H0) / (H1 - h * R1);
                    (*lf_data)(ci) = alpha_p * clamp(phi, 0.0, 1.0);
                }
            }
        }
    }
    return;
} // computeLiquidFractionBasedOnEnthalpy

void
EnthalpyHierarchyIntegrator::extrapolateLiquidFractionToGasRegion(int lf_new_idx)
{
    const double CFL_extrap = 0.3; // CFL is fixed to be 0.3.
    const double dt_adv = CFL_extrap * d_lf_extrap_cell_size;
    const double H_eps = 1.0e-6; // PCM volume fraction threshold in a cell.

    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const int H_new_idx = var_db->mapVariableAndContextToIndex(d_H_var, getNewContext());
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            Pointer<CellData<NDIM, double>> H_data = patch->getPatchData(H_new_idx);
            Pointer<CellData<NDIM, double>> lf_data = patch->getPatchData(lf_new_idx);
            Pointer<CellData<NDIM, double>> lf_extrap_data = patch->getPatchData(d_lf_extrap_current_idx);

            for (Box<NDIM>::Iterator it(patch_box); it; it++)
            {
                CellIndex<NDIM> ci(it());

                const double H = (*H_data)(ci);    // PCM volume fraction in the cell
                const double phi = (*lf_data)(ci); // Liquid fraction in the cell

                double phi_p = 0.0;
                if ((*H_data)(ci) > H_eps)
                {
                    // Find liquid fraction in the PCM volume from liquid fraction in the cell.
                    // Note: The extrapolated liquid fraction is used to turn on or off Brinkman and surface tension
                    // forces. Therefore, liquid fraction in the PCM volume is the correct quantity to use for that
                    // purpose.
                    phi_p = phi / H;
                    phi_p = clamp(phi_p, 0.0, 1.0);
                }

                (*lf_extrap_data)(ci) = phi_p;
            }
        }
    }

    // Initialize variables for extrapolation.
    d_hier_cc_data_ops->copyData(d_lf_extrap_scratch_idx, d_lf_extrap_current_idx);
    d_hier_cc_data_ops->copyData(d_lf_extrap_new_idx, d_lf_extrap_current_idx);
    d_hier_cc_data_ops->setToScalar(d_lf_extrap_rhs_scratch_idx, 0.0);

    int current_time_step = 0;
    while (current_time_step < d_lf_extrap_max_num_time_steps)
    {
        // Using CUI limiter, limit \varphi.
        d_lf_extrap_convective_op->interpolateToFaceOnHierarchy(
            d_lf_extrap_interp_idx, d_lf_extrap_scratch_idx, d_u_adv_fc_lf_extrap_current_idx, /*synch_cf_bdry*/ false);

        // Compute N = u . \grad{\varphi}.
        d_lf_extrap_convective_op->computeAdvectiveDerivativeOnHierarchy(d_lf_extrap_rhs_scratch_idx,
                                                                         d_lf_extrap_interp_idx,
                                                                         d_u_adv_fc_lf_extrap_current_idx,
                                                                         /*synch_cf_bdry*/ false);

        d_hier_cc_data_ops->scale(d_lf_extrap_rhs_scratch_idx, -dt_adv, d_lf_extrap_rhs_scratch_idx);
        d_hier_cc_data_ops->add(d_lf_extrap_rhs_scratch_idx, d_lf_extrap_rhs_scratch_idx, d_lf_extrap_current_idx);
        d_hier_cc_data_ops->copyData(d_lf_extrap_new_idx, d_lf_extrap_rhs_scratch_idx);
        current_time_step += 1;

        // For visit writing and for next iteration.
        d_hier_cc_data_ops->copyData(d_lf_extrap_scratch_idx, d_lf_extrap_new_idx);
        d_hier_cc_data_ops->copyData(d_lf_extrap_current_idx, d_lf_extrap_new_idx);
    }
    return;
} // extrapolateLiquidFractionToGasRegion

void
EnthalpyHierarchyIntegrator::computeAdvectionVelocityForExtrapolation(int u_adv_fc_lf_extrap_current_idx,
                                                                      const double current_time,
                                                                      const double new_time)
{
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const int ls_new_idx = var_db->mapVariableAndContextToIndex(d_ls_var, getNewContext());
    const int ls_scratch_idx = var_db->mapVariableAndContextToIndex(d_ls_var, getScratchContext());

    const int H_new_idx = var_db->mapVariableAndContextToIndex(d_H_var, getNewContext());
    const int H_scratch_idx = var_db->mapVariableAndContextToIndex(d_H_var, getScratchContext());

    // Fill the ghost cell values of level set at new_time.
    std::vector<RobinBcCoefStrategy<NDIM>*> ls_bc_coef = getPhysicalBcCoefs(d_ls_var);
    using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
    std::vector<InterpolationTransactionComponent> interface_transaction(2);
    interface_transaction[0] = InterpolationTransactionComponent(ls_scratch_idx,
                                                                 ls_new_idx,
                                                                 "CONSERVATIVE_LINEAR_REFINE",
                                                                 true,
                                                                 "CONSERVATIVE_COARSEN",
                                                                 "LINEAR",
                                                                 false,
                                                                 ls_bc_coef);

    std::vector<RobinBcCoefStrategy<NDIM>*> H_bc_coef = getPhysicalBcCoefs(d_H_var);
    interface_transaction[1] = InterpolationTransactionComponent(H_scratch_idx,
                                                                 H_new_idx,
                                                                 "CONSERVATIVE_LINEAR_REFINE",
                                                                 true,
                                                                 "CONSERVATIVE_COARSEN",
                                                                 "LINEAR",
                                                                 false,
                                                                 H_bc_coef);

    Pointer<HierarchyGhostCellInterpolation> interface_fill_op = new HierarchyGhostCellInterpolation();
    interface_fill_op->initializeOperatorState(interface_transaction, d_hierarchy);
    interface_fill_op->fillData(new_time);

    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            const double* const dx = pgeom->getDx();

            Pointer<SideData<NDIM, double>> u_sc_data = patch->getPatchData(d_u_adv_sc_lf_extrap_current_idx);
            Pointer<SideData<NDIM, double>> normal_data = patch->getPatchData(d_normal_lf_extrap_current_idx);
            Pointer<CellData<NDIM, double>> ls_data = patch->getPatchData(ls_scratch_idx);
            Pointer<CellData<NDIM, double>> H_data = patch->getPatchData(H_scratch_idx);

            // Compute normal = grad(phi_data)
            // phi is -ve in the gas region and +ve in the pcm region.
            // grad(phi) points from gas to pcm region.
            SC_NORMAL_FC(normal_data->getPointer(0, 0),
                         normal_data->getPointer(0, 1),
#if (NDIM == 3)
                         normal_data->getPointer(0, 2),
#endif
                         normal_data->getPointer(1, 0),
                         normal_data->getPointer(1, 1),
#if (NDIM == 3)
                         normal_data->getPointer(1, 2),
                         normal_data->getPointer(2, 0),
                         normal_data->getPointer(2, 1),
                         normal_data->getPointer(2, 2),
#endif
                         normal_data->getGhostCellWidth().max(),
                         ls_data->getPointer(),
                         ls_data->getGhostCellWidth().max(),
                         patch_box.lower(0),
                         patch_box.upper(0),
                         patch_box.lower(1),
                         patch_box.upper(1),
#if (NDIM == 3)
                         patch_box.lower(2),
                         patch_box.upper(2),
#endif
                         dx);

            for (unsigned int axis = 0; axis < NDIM; axis++)
            {
                for (Box<NDIM>::Iterator it(SideGeometry<NDIM>::toSideBox(patch_box, axis)); it; it++)
                {
                    SideIndex<NDIM> si(it(), axis, SideIndex<NDIM>::Lower);
                    const double H_lower = (*H_data)(si.toCell(0));
                    const double H_upper = (*H_data)(si.toCell(1));

                    const double H = 0.5 * (H_lower + H_upper);

                    (*u_sc_data)(si) =
                        -(1.0 - H) * (*normal_data)(si, axis); // -ve sign to point the normal towards gas region;
                }
            }
        }
    }

    // copy side-centered H*n to face-centered.
    copy_side_to_face(u_adv_fc_lf_extrap_current_idx, d_u_adv_sc_lf_extrap_current_idx, d_hierarchy);

    return;
} // computeAdvectionVelocityForExtrapolation

Pointer<CellConvectiveOperator>
EnthalpyHierarchyIntegrator::getLiquidFractionExtrapConvectiveOperator(
    SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> lf_extrap_var)
{
    // Allocate convective operator. // using H_bc for lf_var.
    std::vector<RobinBcCoefStrategy<NDIM>*> lf_bc_coef = getPhysicalBcCoefs(d_H_var);
    const ConvectiveDifferencingType lf_difference_form =
        IBAMR::string_to_enum<ConvectiveDifferencingType>("ADVECTIVE");

    // Set the convective operator.
    if (!d_lf_extrap_convective_op)
    {
        d_lf_extrap_convective_op = new AdvDiffCUIConvectiveOperator(d_object_name + "::lfExtrapConvectiveOperator",
                                                                     lf_extrap_var,
                                                                     d_lf_extrap_convective_op_input_db,
                                                                     lf_difference_form,
                                                                     lf_bc_coef);
    }

    return d_lf_extrap_convective_op;
} // getLiquidFractionExtrapConvectiveOperator

void
EnthalpyHierarchyIntegrator::getFromInput(Pointer<Database> input_db, bool is_from_restart)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(input_db);
#endif
    // The mass-consistent inversion is read from the input database also when restarting, so that it can be
    // switched on or off for a restarted run.
    d_use_mass_consistent_inversion =
        input_db->getBoolWithDefault("use_mass_consistent_inversion", d_use_mass_consistent_inversion);
    d_conserve_pcm_mass = input_db->getBoolWithDefault("conserve_pcm_mass", d_conserve_pcm_mass);
    d_mass_correction_max_iterations =
        input_db->getIntegerWithDefault("mass_correction_max_iterations", d_mass_correction_max_iterations);
    d_mass_correction_rel_tol = input_db->getDoubleWithDefault("mass_correction_rel_tol", d_mass_correction_rel_tol);
    d_mass_correction_half_width =
        input_db->getDoubleWithDefault("mass_correction_half_width", d_mass_correction_half_width);

    // Read in data members from input database.
    if (!is_from_restart)
    {
        d_use_non_isothermal_formulation =
            input_db->getBoolWithDefault("use_non_isothermal_formulation", d_use_non_isothermal_formulation);

        if (d_use_non_isothermal_formulation)
        {
            d_solidus_temperature = input_db->getDouble("solidus_temperature");
            d_liquidus_temperature = input_db->getDouble("liquidus_temperature");
        }
        else
        {
            // T_melt is already read by PhaseChangeHierarchyIntegrator.
            d_solidus_temperature = d_T_melt;
            d_liquidus_temperature = d_T_melt;
        }
        d_reference_temperature = input_db->getDouble("reference_temperature");

        d_specific_heat_liquid = input_db->getDouble("specific_heat_liquid");
        d_specific_heat_solid = input_db->getDouble("specific_heat_solid");
        d_specific_heat_gas = input_db->getDouble("specific_heat_gas");

        if (input_db->keyExists("specific_heat_mushy"))
            d_specific_heat_mushy = input_db->getDouble("specific_heat_mushy");
        else
            d_specific_heat_mushy = 0.5 * (d_specific_heat_liquid + d_specific_heat_solid);
        if (input_db->keyExists("gas_liquid_fraction"))
            d_gas_liquid_fraction = input_db->getDouble("gas_liquid_fraction");
        if (input_db->keyExists("max_newton_iterations"))
            d_max_newton_iterations = input_db->getInteger("max_newton_iterations");
        if (input_db->keyExists("newton_error_tolerance"))
            d_newton_error_tolerance = input_db->getDouble("newton_error_tolerance");
        if (input_db->keyExists("require_lf_extrapolation"))
            d_require_lf_extrapolation = input_db->getBool("require_lf_extrapolation");
        if (d_require_lf_extrapolation)
        {
            d_lf_extrap_max_num_time_steps = input_db->getInteger("lf_extrap_max_num_time_steps");
            d_lf_extrap_cell_size = input_db->getDouble("lf_extrap_cell_size");
        }
    }
    return;
} // getFromInput

void
EnthalpyHierarchyIntegrator::getFromRestart()
{
    Pointer<Database> restart_db = RestartManager::getManager()->getRootDatabase();
    Pointer<Database> db;
    if (restart_db->isDatabase(d_object_name))
    {
        db = restart_db->getDatabase(d_object_name);
    }
    else
    {
        TBOX_ERROR(d_object_name << ":  Restart database corresponding to " << d_object_name
                                 << " not found in restart file." << std::endl);
    }
    int ver = db->getInteger("ENTHALPY_PC_HIERARCHY_INTEGRATOR_VERSION");
    if (ver != ENTHALPY_PC_HIERARCHY_INTEGRATOR_VERSION)
    {
        TBOX_ERROR(d_object_name << ":  Restart file version different than class version." << std::endl);
    }

    d_specific_heat_liquid = db->getDouble("specific_heat_liquid");
    d_specific_heat_solid = db->getDouble("specific_heat_solid");
    d_specific_heat_gas = db->getDouble("specific_heat_gas");
    d_liquidus_temperature = db->getDouble("liquidus_temperature");
    d_solidus_temperature = db->getDouble("solidus_temperature");
    d_reference_temperature = db->getDouble("reference_temperature");
    d_specific_heat_mushy = db->getDouble("specific_heat_mushy");
    d_gas_liquid_fraction = db->getDouble("gas_liquid_fraction");
    d_max_newton_iterations = db->getInteger("max_newton_iterations");
    d_newton_error_tolerance = db->getDouble("newton_error_tolerance");
    d_require_lf_extrapolation = db->getBool("require_lf_extrapolation");
    d_use_non_isothermal_formulation = db->getBool("use_non_isothermal_formulation");
    if (db->keyExists("pcm_mass_init")) d_pcm_mass_init = db->getDouble("pcm_mass_init");
    if (d_require_lf_extrapolation)
    {
        d_lf_extrap_max_num_time_steps = db->getInteger("lf_extrap_max_num_time_steps");
        d_lf_extrap_cell_size = db->getDouble("lf_extrap_cell_size");
    }

    return;
} // getFromRestart

//////////////////////////////////////////////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
