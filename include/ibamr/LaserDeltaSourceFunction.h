// ---------------------------------------------------------------------
//
// Copyright (c) 2017 - 2020 by the IBAMR developers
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

#ifndef included_IBAMR_LaserDeltaSourceFunction
#define included_IBAMR_LaserDeltaSourceFunction

#include <ibamr/PhaseChangeHierarchyIntegrator.h>

#include <ibtk/CartGridFunction.h>

#include <CellVariable.h>

#include <string>

namespace IBAMR
{

/*!
 * \brief Class LaserDeltaSourceFunction is used to model heat deposition from a laser
 * onto the gas-PCM interface. It acts as a source term into the energy
 * equation.
 *
 * This class supplies delta_epsilon(phi), optionally multiplied by |grad(phi)|. The
 * callback can supply the strength of the heat flux, time cutoff, and the application
 * specific heat flux weighting, e.g., rho*Cp weight.
 *
 * <h2>Source monitoring</h2>
 *
 * With enable_source_monitoring = TRUE, every evaluation also measures the source Q
 * that is handed to the energy equation, after the heat flux callback has been applied:
 *
 *   - the volume integral of Q on the composite grid, sum of Q dV over the cells that
 *     are not covered by a finer level (cell weights of the HierarchyMathOps object of
 *     the phase change integrator). This is the heat that enters the energy equation per
 *     unit time (W in 3D, W/m in 2D). For a ray traced laser it must equal the sum of the
 *     powers absorbed at the contact points; a difference points to an error in the
 *     deposition (e.g., power lost at patch or level boundaries, or counted twice).
 *   - its parts in the PCM, sum of H Q dV, and in the gas, sum of (1 - H) Q dV, where H
 *     is the Heaviside (PCM volume fraction) variable of the integrator at the new time,
 *     clipped to [0, 1]. They show how much of the smeared source falls on the gas side
 *     of the interface. The integrator must have a Heaviside variable.
 *
 * The source itself is not changed. The values of the last evaluation are returned by
 * getSourceIntegral(), getSourceIntegralInPCM(), getSourceIntegralInGas() and
 * getSourceEvaluationTime(); they are the same on all ranks.
 * Monitoring costs one pass over the patch data and two global reductions per
 * evaluation. The energy deposited over a time step is dt times getSourceIntegral() of
 * the evaluation used in that step.
 *
 * Sample input:
 * \verbatim
 LaserDeltaSourceFunction {
    num_interface_cells      = 2.0               // half-width of delta_epsilon, in cells
    multiply_by_grad_phi_mag = FALSE             // multiply by |grad(phi)| (coarea factor)
    time_stepping_type       = "BACKWARD_EULER"  // phi at the new time; or FORWARD_EULER, MIDPOINT_RULE
    enable_source_monitoring = TRUE              // default FALSE
 }
 \endverbatim
 */

class LaserDeltaSourceFunction : public IBTK::CartGridFunction
{
public:
    /*!
     * \brief Constructor.
     */
    LaserDeltaSourceFunction(const std::string& object_name,
                             SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> input_db,
                             IBAMR::PhaseChangeHierarchyIntegrator* phase_change_solver,
                             SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> level_set_var);

    /*!
     * \brief Destructor.
     */
    ~LaserDeltaSourceFunction() override;

    /*!
     * \name Methods to set the data.
     */
    //\{

    /*!
     * \note This concrete IBTK::CartGridFunction is time-dependent.
     */

    bool isTimeDependent() const override;

    /*!
     * \brief Callback function to compute the imposed heat flux.
     */
    using HeatFluxPtr = void (*)(int F_idx,
                                 SAMRAI::tbox::Pointer<IBTK::HierarchyMathOps> hier_math_ops,
                                 int cycle_num,
                                 double time,
                                 double current_time,
                                 double new_time,
                                 void* ctx);

    /*!
     * \brief Register function to compute the imposed heat flux.
     */
    void registerHeatFlux(HeatFluxPtr callback, void* context);

    /*!
     * \brief Evaluate the function on the patch interiors on the specified
     * levels of the patch hierarchy using the virtual function
     * setDataOnPatch().
     *
     * \see setDataOnPatch
     */
    void setDataOnPatchHierarchy(int data_idx,
                                 SAMRAI::tbox::Pointer<SAMRAI::hier::Variable<NDIM>> var,
                                 SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> hierarchy,
                                 double time,
                                 bool initial_time = false,
                                 int coarsest_ln = -1,
                                 int finest_ln = -1) override;
    /*!
     * Set the data on the patch interior.
     */
    void setDataOnPatch(int data_idx,
                        SAMRAI::tbox::Pointer<SAMRAI::hier::Variable<NDIM>> var,
                        SAMRAI::tbox::Pointer<SAMRAI::hier::Patch<NDIM>> patch,
                        double time,
                        bool initial_time = false,
                        SAMRAI::tbox::Pointer<SAMRAI::hier::PatchLevel<NDIM>> level = nullptr) override;

    /*!
     * \name Source monitoring (requires enable_source_monitoring = TRUE).
     *
     * Values of the last evaluation, the same on all ranks.
     */
    //\{

    /*!
     * \brief Volume integral of the source on the composite grid (W in 3D, W/m in 2D).
     */
    double getSourceIntegral() const;

    /*!
     * \brief Part of the source integral in the PCM, sum of H Q dV.
     */
    double getSourceIntegralInPCM() const;

    /*!
     * \brief Part of the source integral in the gas, sum of (1 - H) Q dV.
     */
    double getSourceIntegralInGas() const;

    /*!
     * \brief Time at which the source was last evaluated.
     */
    double getSourceEvaluationTime() const;

    //\}

private:
    /*!
     * \brief Integrate the source stored in Q_idx.
     */
    void monitorSource(int Q_idx, SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> hierarchy, double time);

    /*!
     * \brief Stop with an error if source monitoring is not enabled.
     */
    void checkSourceMonitoringEnabled(const std::string& method_name) const;

    /*!
     * \brief Default constructor.
     *
     * \note This constructor is not implemented and should not be used.
     */
    LaserDeltaSourceFunction(const LaserDeltaSourceFunction&) = delete;

    /*!
     * \brief Assignment operator.
     *
     * \note This operator is not implemented and should not be used.
     *
     * \param that The value to assign to this object.
     *
     * \return A reference to this object.
     */
    LaserDeltaSourceFunction& operator=(const LaserDeltaSourceFunction& that) = delete;

    // Non-owning: the integrator will likely own this source. Avoid a reference-count cycle.
    IBAMR::PhaseChangeHierarchyIntegrator* d_phase_change_solver;

    SAMRAI::tbox::Pointer<SAMRAI::pdat::CellVariable<NDIM, double>> d_ls_var, d_grad_phi_var;
    int d_grad_phi_idx = IBTK::invalid_index;

    IBAMR::TimeSteppingType d_time_stepping_type;

    double d_num_interface_cells = 2.0;
    bool d_multiply_by_grad_phi_mag = false;

    HeatFluxPtr d_heat_flux = nullptr;
    void* d_heat_flux_context = nullptr;

    // Source monitoring.
    bool d_enable_source_monitoring = false;
    double d_source_integral = 0.0, d_source_integral_pcm = 0.0, d_source_integral_gas = 0.0;
    double d_source_time = 0.0;
};

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_LaserDeltaSourceFunction
