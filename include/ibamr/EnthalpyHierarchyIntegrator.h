// ---------------------------------------------------------------------
//
// Copyright (c) 2014 - 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

/////////////////////////////// INCLUDE GUARD ////////////////////////////////

#ifndef included_IBAMR_EnthalpyHierarchyIntegrator
#define included_IBAMR_EnthalpyHierarchyIntegrator

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

#include <ibamr/CellConvectiveOperator.h>
#include <ibamr/PhaseChangeHierarchyIntegrator.h>
#include <ibamr/vc_ins_vof_utilities.h>

#include <limits>

namespace IBTK
{
class CartGridFunction;
class LaplaceOperator;
class PoissonSolver;
} // namespace IBTK

namespace SAMRAI
{
namespace hier
{
template <int DIM>
class BasePatchHierarchy;
template <int DIM>
class PatchHierarchy;
} // namespace hier
namespace mesh
{
template <int DIM>
class GriddingAlgorithm;
} // namespace mesh
namespace pdat
{
template <int DIM, class TYPE>
class CellVariable;
} // namespace pdat
} // namespace SAMRAI

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBAMR
{
/*!
 * \brief Class EnthalpyHierarchyIntegrator is a concrete class that manages the
 * time integration of energy and phase change equations using the enthalpy approach.
 */
class EnthalpyHierarchyIntegrator : public PhaseChangeHierarchyIntegrator
{
public:
    /*!
     * The constructor of EnthalpyHierarchyIntegrator class sets
     * some default values, reads in configuration information from input and
     * restart databases, and registers the integrator object with the restart
     * manager when requested.
     */
    EnthalpyHierarchyIntegrator(const std::string& object_name,
                                SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> input_db,
                                bool register_for_restart = true);

    /*!
     * The destructor of EnthalpyHierarchyIntegrator class
     * unregisters the integrator object with the restart manager when the
     * object is so registered.
     */
    ~EnthalpyHierarchyIntegrator() = default;

    /*!
     * Initialize the variables, basic communications algorithms, solvers, and
     * other data structures used by this time integrator object.
     *
     * This method is called automatically by initializePatchHierarchy() prior
     * to the construction of the patch hierarchy.  It is also possible for
     * users to make an explicit call to initializeHierarchyIntegrator() prior
     * to calling initializePatchHierarchy().
     */
    void
    initializeHierarchyIntegrator(SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> hierarchy,
                                  SAMRAI::tbox::Pointer<SAMRAI::mesh::GriddingAlgorithm<NDIM>> gridding_alg) override;

    /*!
     * Prepare to advance the data from current_time to new_time.
     */
    void preprocessIntegrateHierarchy(double current_time, double new_time, int num_cycles = 1) override;

    /*!
     * Clean up data following call(s) to integrateHierarchy().
     */
    void postprocessIntegrateHierarchy(double current_time,
                                       double new_time,
                                       bool skip_synchronize_new_state_data,
                                       int num_cycles = 1) override;

    /*!
     * Compute the source term for the Div U equation.
     */
    void computeDivergenceVelocitySourceTerm(int Div_U_F_idx, double new_time) override;

    /*!
     * \brief Register specific enthalpy variable \f$ h \f$.
     */
    virtual void registerSpecificEnthalpyVariable(SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> h_var,
                                                  bool output_h_var = true);

    /*!
     * \brief Set boundary conditions for \f$ h \f$ variable.
     *
     * Note: This boundary condition object is used only during the advection of enthalpy.
     * The remaining boundary conditions for the enthalpy correction equation are set using the
     * EnthalpyCorrectionBcCoefs class.
     */
    void setEnthalpyBcCoef(SAMRAI::solv::RobinBcCoefStrategy<NDIM>* h_bc_coef);

    /*!
     * Write out specialized object state to the given database.
     */
    void putToDatabaseSpecialized(SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> db) override;

    /*!
     * \brief Register liquid fraction variable for extrapolation.
     */
    void registerLiquidFractionVariableForExtrapolation(
        SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> lf_var);

protected:
    /*!
     * Synchronously advance each level in the hierarchy over the given time
     * increment.
     */
    void integrateHierarchySpecialized(double current_time, double new_time, int cycle_num = 0) override;

    /*!
     * Make h, T, and lf consistent after regridding. By default, lf and T are recomputed from h. With the
     * mass-consistent inversion, lf and h are recomputed from T.
     */
    void regridHierarchyEndSpecialized() override;

    /*!
     * Reset cached hierarchy dependent data for solvers and operators.
     */
    void resetHierarchyConfigurationSpecialized(SAMRAI::tbox::Pointer<SAMRAI::hier::BasePatchHierarchy<NDIM>> hierarchy,
                                                int coarsest_level,
                                                int finest_level) override;

private:
    /*!
     * \brief Default constructor.
     *
     * \note This constructor is not implemented and should not be used.
     */
    EnthalpyHierarchyIntegrator() = delete;

    /*!
     * \brief Copy constructor.
     *
     * \note This constructor is not implemented and should not be used.
     *
     * \param from The value to copy to this object.
     */
    EnthalpyHierarchyIntegrator(const EnthalpyHierarchyIntegrator& from) = delete;

    /*!
     * \brief Assignment operator.
     *
     * \note This operator is not implemented and should not be used.
     *
     * \param that The value to assign to this object.
     *
     * \return A reference to this object.
     */
    EnthalpyHierarchyIntegrator& operator=(const EnthalpyHierarchyIntegrator& that) = delete;

    /*!
     * Read input values from a given database.
     */
    void getFromInput(SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> input_db, bool is_from_restart);

    /*!
     * \brief Read object state from the restart file and initialize class data
     * members.
     */
    void getFromRestart();

    /*!
     * \brief Compute enthalpy based on (nonlinear) h-T relation.
     */
    void computeEnthalpyBasedOnTemperature(int h_idx, int T_idx, int H_idx, int lf_idx);

    /*!
     * \brief Compute temperature based on (nonlinear) h-T relation.
     */
    void computeTemperatureBasedOnEnthalpy(int T_idx, int h_idx, int H_idx);

    /*!
     * \brief Compute temperature derivative \f$ \beta = \frac{\partial T}{\partial h} \f$ with respect to enthalpy.
     */
    void computeTemperatureDerivative(int dT_dh_idx, int h_idx, int H_idx);

    /*!
     * \brief Compute the residual of the enthalpy equation.
     *
     * \note The heat source term must already be stored in d_T_F_scratch_idx. It is
     * evaluated once per cycle in integrateHierarchySpecialized(), before the Newton
     * iterations.
     */
    void computeEnthalpyResidual(int h_residual_idx, double current_time, double new_time);

    /*!
     * \brief Compute liquid fraction.
     */
    void computeLiquidFractionBasedOnEnthalpy(int lf_idx, int h_idx, int H_idx);

    /*!
     * \brief Replace the PCM volume fraction H of cells with H < 1 by the value \f$ \alpha_p^* \f$ consistent with the
     * transported density and enthalpy.
     *
     * In every cell with \f$ H < 1 \f$, \f$ \alpha_p^* \f$ and the liquid volume fraction in the PCM are found such
     * that the mixture density equals the transported density \f$ \breve{\rho} \f$ and the mixture volumetric enthalpy
     * equals \f$ \breve{\rho} h \f$. Cells with \f$ H \ge 1 \f$ are not modified.
     *
     * \note Used only when use_mass_consistent_inversion = TRUE.
     */
    void computeMassConsistentVolumeFraction(int H_idx, int rho_idx, int h_idx);

    /*!
     * \brief Compute the level set VOF H at the new time, after shifting the level set by a constant so that the PCM
     * mass is conserved.
     *
     * The shift \f$ q \f$ solves \f$ \sum_i H_i(\phi_i + q) (\rho_s + \Delta\rho\,\varphi_i) V_i = M^0 \f$, where
     * \f$ \varphi_i \f$ is the liquid fraction within the PCM, held fixed, and \f$ M^0 \f$ is the PCM mass at the
     * initial time. It is found with Newton's method, with the derivative approximated by the smoothed delta function.
     *
     * \note The liquid fraction within the PCM must be stored in the new liquid fraction patch data index when this
     * function is called. Used only when use_mass_consistent_inversion = TRUE.
     */
    void conservePCMMass(double current_time, double new_time);

    /*!
     * \brief The surface tension force is multiplied by a liquid fraction to zero out the surface tension
     * contribution in the liquid-solid and gas-solid interfaces. However, the liquid fraction is arbitrary in the gas
     * phase. so extrapolation of liquid fraction from PCM into the gas is necessary to get the correct results. Forward
     * Euler time stepping scheme is used to perfom constant extrapolation with fixed 15 iterations and CFL = 0.3.
     */
    void extrapolateLiquidFractionToGasRegion(int lf_new_idx);

    /*!
     * \brief Compute advection velocity \f$ u_{\rm adv} = H(-\phi) n \f$.
     */
    void
    computeAdvectionVelocityForExtrapolation(int u_adv_fc_lf_extrap_current_idx, double current_time, double new_time);

    /*!
     * \brief Boolean to control which formulation, non-isothermal or isothermal to use.
     */
    bool d_use_non_isothermal_formulation = true;

    /*!
     * \brief Boolean to replace the level set VOF H of cells cut by the gas--PCM interface by the PCM volume fraction
     * consistent with the transported density and enthalpy. Default is true.
     */
    bool d_use_mass_consistent_inversion = true;

    /*!
     * \brief Boolean to shift the level set at the end of each time step so that the PCM mass is conserved (see
     * conservePCMMass()). Used only when use_mass_consistent_inversion = TRUE. Default is false.
     */
    bool d_conserve_pcm_mass = false;

    /*!
     * \brief PCM mass at the initial time, conserved by conservePCMMass().
     */
    double d_pcm_mass_init = std::numeric_limits<double>::quiet_NaN();

    /*!
     * \brief Parameters of the Newton iterations in conservePCMMass(): maximum number of iterations, relative
     * tolerance of the PCM mass, and the half width of the smoothed delta function in number of cells.
     */
    int d_mass_correction_max_iterations = 4;
    double d_mass_correction_rel_tol = 1.0e-12;
    double d_mass_correction_half_width = 2.0;

    /*!
     * Get the convective operator for solving lf extrapolation equation.
     *
     * If the convective operator has not already been constructed, then this
     * function will initialize a default convective operator.
     */
    SAMRAI::tbox::Pointer<CellConvectiveOperator> getLiquidFractionExtrapConvectiveOperator(
        SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> lf_extrap_var);

    // Convert level set to VOF variable.
    SAMRAI::tbox::Pointer<IBAMR::VCINSVOFUtilities::LevelSetToVOFConverter> d_ls_to_vof_converter;

    /*!
     * Solver variables related to enthalpy, temperature, and their correction.
     */
    SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> d_h_var;
    SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> d_delta_h_var;
    SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> d_delta_T_var;
    SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> d_delta_T_rhs_var;
    SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> d_h_residual_var;
    SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> d_dT_dh_var;
    SAMRAI::solv::RobinBcCoefStrategy<NDIM>* d_h_bc_coef = nullptr;

    SAMRAI::tbox::Pointer<SAMRAI::solv::SAMRAIVectorReal<NDIM, double>> d_delta_T_sol;
    SAMRAI::tbox::Pointer<SAMRAI::solv::SAMRAIVectorReal<NDIM, double>> d_delta_T_rhs;

    /*!
     * Patch data descriptor indices for all "state" variables managed by the
     * integrator.
     *
     * State variables have three contexts: current, scratch, and new.
     */
    int d_h_scratch_idx = IBTK::invalid_index, d_h_current_idx = IBTK::invalid_index, d_h_new_idx = IBTK::invalid_index;

    /*!
     * Patch data descriptor indices for all "scratch" variables managed by the
     * integrator.
     *
     * Scratch variables have only one context: scratch.
     */
    int d_dT_dh_scratch_idx = IBTK::invalid_index;
    int d_delta_h_idx = IBTK::invalid_index;
    int d_delta_T_idx = IBTK::invalid_index;
    int d_delta_T_rhs_idx = IBTK::invalid_index;
    int d_h_residual_idx = IBTK::invalid_index;

    /*!
     * Boolean to output the enthalpy in visit.
     */
    bool d_output_h = false;

    /*!
     * Energy equation parameters.
     */
    double d_liquidus_temperature, d_solidus_temperature, d_reference_temperature, d_specific_heat_liquid,
        d_specific_heat_solid, d_specific_heat_gas, d_specific_heat_mushy;

    /*!
     * Liquid fraction value in the gas. Default is set to be zero.
     */
    double d_gas_liquid_fraction = 0.0;

    /*!
     * Inner iteration parameters.
     */
    int d_max_newton_iterations = 5;
    double d_newton_error_tolerance = 1e-8;

    /*!
     * Machineries related to constant extrapolation.
     */
    SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> d_lf_extrap_var, d_lf_extrap_rhs_var;
    SAMRAI::tbox::Pointer<SAMRAI::pdat::FaceVariable<NDIM, double>> d_lf_extrap_interp_var;
    SAMRAI::tbox::Pointer<SAMRAI::pdat::FaceVariable<NDIM, double>> d_u_adv_fc_lf_extrap_var;
    SAMRAI::tbox::Pointer<SAMRAI::pdat::SideVariable<NDIM, double>> d_u_adv_sc_lf_extrap_var;
    SAMRAI::tbox::Pointer<SAMRAI::pdat::SideVariable<NDIM, double>> d_normal_lf_extrap_var;

    int d_lf_extrap_current_idx = IBTK::invalid_index, d_lf_extrap_new_idx = IBTK::invalid_index,
        d_lf_extrap_scratch_idx = IBTK::invalid_index;
    int d_lf_extrap_interp_idx = IBTK::invalid_index;
    int d_u_adv_fc_lf_extrap_current_idx = IBTK::invalid_index;
    int d_u_adv_sc_lf_extrap_current_idx = IBTK::invalid_index;
    int d_normal_lf_extrap_current_idx = IBTK::invalid_index;
    int d_lf_extrap_rhs_scratch_idx = IBTK::invalid_index;

    SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> d_lf_extrap_convective_op_input_db = d_default_convective_op_input_db;
    SAMRAI::tbox::Pointer<CellConvectiveOperator> d_lf_extrap_convective_op = nullptr;
    SAMRAI::tbox::Pointer<SAMRAI::solv::SAMRAIVectorReal<NDIM, double>> d_lf_extrap_sol, d_lf_extrap_rhs;
    bool d_lf_extrap_convective_op_needs_init;

    bool d_require_lf_extrapolation = false;
    int d_lf_extrap_max_num_time_steps;
    double d_lf_extrap_cell_size;
};
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_EnthalpyHierarchyIntegrator
