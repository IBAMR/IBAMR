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

#ifndef included_IBAMR_StaggeredStokesFACPreconditionerStrategy
#define included_IBAMR_StaggeredStokesFACPreconditionerStrategy

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

#include <ibamr/StaggeredStokesPhysicalBoundaryHelper.h>
#include <ibamr/StaggeredStokesSolver.h>

#include <ibtk/CoarseFineInterpolationScheme.h>
#include <ibtk/FACPreconditionerStrategy.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/Database.h>
#include <tbox/Pointer.h>

#include <CoarsenAlgorithm.h>
#include <CoarsenOperator.h>
#include <IntVector.h>
#include <PatchHierarchy.h>
#include <PoissonSpecifications.h>
#include <RefineAlgorithm.h>
#include <RefineOperator.h>
#include <RefinePatchStrategy.h>
#include <SAMRAIVectorReal.h>
#include <VariableContext.h>
#include <VariableFillPattern.h>

#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace IBAMR
{
class StaggeredStokesSolver;
} // namespace IBAMR
namespace IBTK
{
class HierarchyGhostCellInterpolation;
class HierarchyMathOps;
namespace detail
{
class CoarseFineGhostFill;
class PhysicalBoundaryGhostFill;
} // namespace detail
} // namespace IBTK
namespace SAMRAI
{
namespace math
{
template <int DIM, class TYPE>
class HierarchyCellDataOpsReal;
template <int DIM, class TYPE>
class HierarchySideDataOpsReal;
} // namespace math
namespace solv
{
template <int DIM>
class RobinBcCoefStrategy;
} // namespace solv
namespace xfer
{
template <int DIM>
class CoarsenSchedule;
template <int DIM>
class RefineSchedule;
} // namespace xfer
} // namespace SAMRAI

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBAMR
{
/*!
 * \brief Class StaggeredStokesFACPreconditionerStrategy is an abstract
 * FACPreconditionerStrategy implementing many of the operations required by
 * smoothers for staggered-grid (MAC) discretizations of the incompressible
 * Stokes equations and related problems.
 *
 * The solution and right-hand-side vectors must have equal velocity ghost cell widths and equal pressure ghost cell
 * widths, each at least the ghost cell width given to the constructor.
 *
 * Sample parameters for initialization from database (and their default
 * values): \verbatim

 U_prolongation_method = "CONSTANT_REFINE"      // see setProlongationMethods()
 P_prolongation_method = "LINEAR_REFINE"        // see setProlongationMethods()
 average_reentrant_ghost_values_after_prolongation = FALSE  // see StaggeredStokesFACPreconditionerStrategy
 U_restriction_method = "CONSERVATIVE_COARSEN"  // see setRestrictionMethods()
 P_restriction_method = "CONSERVATIVE_COARSEN"  // see setRestrictionMethods()
 coarse_solver_type = "LEVEL_SMOOTHER"          // or the type of a Stokes solver for the coarsest level
 coarse_solver_rel_residual_tol = 1.0e-5        // see setCoarseSolverRelativeTolerance()
 coarse_solver_abs_residual_tol = 1.0e-50       // see setCoarseSolverAbsoluteTolerance()
 coarse_solver_max_iterations = 10              // see setCoarseSolverMaxIterations()
 coarse_solver_db = { ... }                     // SAMRAI::tbox::Database for initializing
 coarse
 level solver
 \endverbatim
 *
 * The key average_reentrant_ghost_values_after_prolongation is a bool, which is FALSE by default.
 * If TRUE, after prolongation with no pre-sweeps, exchange fine values between neighboring patches so that each
 * coarse-fine ghost value read from two or more directions (at reentrant corners and edges of the coarse-fine
 * interface) is the average of the coarse-fine interpolation values, as in every ghost fill. This costs one exchange
 * per level. If FALSE, those ghost values keep the refine operator's values.
 *
 * With the key FALSE, a level smoother keeps the refine operator's values at those ghosts for the whole smoothing
 * call, and point and box smoothers keep them in the first sweep. Ghosts read from one direction are refreshed as
 * before.
 *
 * By default, a PETSc level solver used as the coarse solver applies coarse_solver_max_iterations Richardson iterations
 * with no convergence test. A KSP type set in coarse_solver_db or in the PETSc options database takes precedence.
 *
 * A Krylov coarse solver or smoother, a coarse solver that stops on a convergence tolerance, or a slope-limiting
 * prolongation method (for example CONSERVATIVE_LINEAR_REFINE) makes the preconditioner nonlinear; see
 * IBTK::FACPreconditioner.
*/
class StaggeredStokesFACPreconditionerStrategy : public IBTK::FACPreconditionerStrategy
{
public:
    /*!
     * \brief Constructor.
     */
    StaggeredStokesFACPreconditionerStrategy(const std::string& object_name,
                                             int ghost_cell_width,
                                             SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> input_db,
                                             const std::string& default_options_prefix);

    /*!
     * \brief Destructor.
     */
    ~StaggeredStokesFACPreconditionerStrategy();

    /*!
     * \brief Set the PoissonSpecifications object used to specify the
     * coefficients for the momentum equation in the incompressible Stokes
     * operator.
     */
    virtual void setVelocityPoissonSpecifications(const SAMRAI::solv::PoissonSpecifications& U_problem_coefs);

    /*!
     * \brief Set if velocity and pressure have nullspace.
     */
    virtual void setComponentsHaveNullSpace(const bool has_velocity_nullspace, const bool has_pressure_nullspace);

    /*!
     * \brief Set the SAMRAI::solv::RobinBcCoefStrategy objects used to specify
     * physical boundary conditions.
     *
     * \note Any of the elements of \a U_bc_coefs may be nullptr.  In this case,
     * homogeneous Dirichlet boundary conditions are employed for that data
     * depth.  \a P_bc_coef may also be nullptr; in that case, homogeneous Neumann
     * boundary conditions are employed for the pressure.
     *
     * \param U_bc_coefs  IBTK::Vector of pointers to objects that can set the Robin boundary
     *condition coefficients for the velocity
     * \param P_bc_coef   Pointer to object that can set the Robin boundary condition
     *coefficients
     *for the pressure
     */
    virtual void setPhysicalBcCoefs(const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& U_bc_coefs,
                                    SAMRAI::solv::RobinBcCoefStrategy<NDIM>* P_bc_coef);

    /*!
     * \brief Set the StokesSpecifications object and timestep size used to specify
     * the coefficients for the time-dependent incompressible Stokes operator.
     */
    virtual void setPhysicalBoundaryHelper(SAMRAI::tbox::Pointer<StaggeredStokesPhysicalBoundaryHelper> bc_helper);

    /*!
     * \name Functions for configuring the solver.
     */
    //\{

    /*!
     * \brief Specify the levels that need to be reset the next time the
     * operator is re-initialized.
     *
     * When the operator is initialized, then only the specified range of levels
     * are reset in the operator state the next time that the operator is
     * initialized.  If the operator is not initialized, this method has no
     * effect.
     *
     * To ensure the range of levels that is reset includes all levels in the
     * patch hierarchy, use \a coarsest_ln = \a finest_ln = \p -1.
     *
     * \note This function is used to save some unnecessary computations when
     * the hierarchy is regridded.  The range of levels specified must include
     * all levels which need to be reset by
     * SAMRAI::mesh::StandardTagAndInitStrategy::resetHierarchyConfiguration().
     * Any data residing outside of this range of levels will not be reset.
     * This \b is \b not what you want to have happen if, for instance, the
     * Poisson specifications changes.
     */
    void setResetLevels(int coarsest_ln, int finest_ln);

    /*!
     * \brief Set the maximum number of iterations for the coarse level solve.
     *
     * If the coarse level solver uses a maximum number of iterations parameter,
     * the specified value is used.  If the coarse level solver does not use
     * such a stopping parameter, implementations are free to ignore this value.
     */
    void setCoarseSolverMaxIterations(int coarse_solver_max_iterations);

    /*!
     * \brief Set the absolute residual tolerance for convergence for coarse
     * level solve.
     *
     * If the coarse level solver uses a absolute convergence tolerance
     * parameter, the specified value is used.  If the coarse level solver does
     * not use such a stopping parameter, implementations are free to ignore
     * this value.
     */
    void setCoarseSolverAbsoluteTolerance(double coarse_solver_abs_residual_tol);

    /*!
     * \brief Set the relative residual tolerance for convergence for coarse
     * level solve.
     *
     * If the coarse level solver uses a relative convergence tolerance
     * parameter, the specified value is used.  If the coarse level solver does
     * not use such a stopping parameter, implementations are free to ignore
     * this value.
     */
    void setCoarseSolverRelativeTolerance(double coarse_solver_rel_residual_tol);

    /*!
     * \brief Set the scheme that fills fine ghost values at coarse-fine interfaces. The default is the quadratic
     * scheme. The function must be called before the operator state is initialized.
     * A scheme that fills no ghost values leaves them to the prolongation refine operator, which is never "NONE".
     */
    void setCoarseFineInterpolationScheme(IBTK::CoarseFineInterpolationScheme scheme);

    /*!
     * \brief Set the prolongation methods.
     */
    void setProlongationMethods(const std::string& U_prolongation_method, const std::string& P_prolongation_method);

    /*!
     * \brief Set the restriction methods.
     */
    void setRestrictionMethods(const std::string& U_restriction_method, const std::string& P_restriction_method);

    //\}

    /*!
     * \name Partial implementation of FACPreconditionerStrategy interface.
     */
    //\{

    /*!
     * \brief Zero the supplied vector.
     */
    void setToZero(SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& vec, int level_num) override;

    /*!
     * \brief Restrict the residual quantity to the specified level from the
     * next finer level.
     *
     * The result does not depend on the ghost values of src. dst is overwritten
     * on level dst_ln, including when src and dst alias.
     *
     * \param src source residual
     * \param dst destination residual
     * \param dst_ln destination level number
     */
    void restrictResidual(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& src,
                          SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& dst,
                          int dst_ln) override;

    /*!
     * \brief Prolong the error quantity to the specified level from the next
     * coarser level.
     *
     * \param src source error vector
     * \param dst destination error vector
     * \param dst_ln destination level number of data transfer
     */
    void prolongError(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& src,
                      SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& dst,
                      int dst_ln) override;

    /*!
     * \brief Prolong the error quantity to the specified level from the next
     * coarser level and apply the correction to the fine-level error.
     *
     * \param src source error vector
     * \param dst destination error vector
     * \param dst_ln destination level number of data transfer
     */
    void prolongErrorAndCorrect(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& src,
                                SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& dst,
                                int dst_ln) override;

    /*!
     * \brief Solve the residual equation Ae=r on the coarsest level of the
     * patch hierarchy.
     *
     * \param error error vector
     * \param residual residual vector
     * \param coarsest_ln coarsest level number
     */
    bool solveCoarsestLevel(SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& error,
                            SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& residual,
                            int coarsest_ln) override;

    /*!
     * \brief Compute the composite-grid residual on the specified range of
     * levels of the patch hierarchy.
     *
     * With TRACTION conditions, the momentum residual at the faces on the physical boundary is that of
     * StaggeredStokesOperator.
     */
    void computeResidual(SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& residual,
                         SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& solution,
                         const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& rhs,
                         int coarsest_level_num,
                         int finest_level_num) override;

    /*!
     * \brief Compute hierarchy-dependent data.
     *
     * The vector arguments given to other methods in this class may differ from those given to this method but have the
     * same:
     *
     * - hierarchy configuration (hierarchy pointer and level range)
     * - number, type, and alignment of vector component data
     * - ghost cell width of data in the solution (or solution-like) and right-hand-side vectors
     *
     * The program stops with an error if the ghost cell widths of the solution and right-hand-side vectors differ or
     * are less than the ghost cell width given to the constructor.
     *
     * \param solution solution vector u
     * \param rhs right hand side vector f
     */
    void initializeOperatorState(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& solution,
                                 const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& rhs) override;

    /*!
     * \brief Remove all hierarchy-dependent data.
     *
     * Remove all hierarchy-dependent data set by initializeOperatorState().
     *
     * \see initializeOperatorState
     */
    void deallocateOperatorState() override;

    //\}

protected:
    /*!
     * \brief Compute implementation-specific hierarchy-dependent data.
     */
    virtual void initializeOperatorStateSpecialized(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& solution,
                                                    const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& rhs,
                                                    int coarsest_reset_ln,
                                                    int finest_reset_ln) = 0;

    /*!
     * \brief Remove implementation-specific hierarchy-dependent data.
     */
    virtual void deallocateOperatorStateSpecialized(int coarsest_reset_ln, int finest_reset_ln) = 0;

    /*!
     * \name Methods for executing, caching, and resetting communication
     * schedules.
     */
    //\{

    /*!
     * \brief Execute a refinement schedule for prolonging data.
     *
     * \a dst_idxs refer to the scratch data or to data with the ghost cell widths of the solution vector. \a src_idxs
     * refer to data with the ghost cell widths of the solution vector.
     */
    void xeqScheduleProlongation(const std::pair<int, int>& dst_idxs, const std::pair<int, int>& src_idxs, int dst_ln);

    /*!
     * \brief Execute schedule for restricting solution or residual to the
     * specified level.
     *
     * \a dst_idxs refer to data with the ghost cell widths of the right-hand-side vector. \a src_idxs refer to the
     * scratch data or to data with the ghost cell widths of the right-hand-side vector.
     */
    void xeqScheduleRestriction(const std::pair<int, int>& dst_idxs, const std::pair<int, int>& src_idxs, int dst_ln);

    /*!
     * \brief Execute schedule for filling ghosts on the specified level.
     *
     * \a dst_idxs refer to the scratch data or to data with the ghost cell widths of the solution vector.
     */
    void xeqScheduleGhostFillNoCoarse(const std::pair<int, int>& dst_idxs, int dst_ln);

    /*!
     * \brief Execute schedule for filling ghosts on the specified level, and compute the coarse-fine ghost values from
     * the coarse parts that the last prolongation or zeroing on the level stored.
     *
     * The fine values of other patches that the coarse-fine ghost values use are sent while the same-level fill
     * runs.
     *
     * \a dst_idxs refer to data with the ghost cell widths of the solution vector.
     */
    void xeqScheduleGhostFill(const std::pair<int, int>& dst_idxs, int dst_ln);

    /*!
     * \brief Execute schedule for synchronizing data on the specified level.
     *
     * \a dst_idx refers to data with the ghost cell width of the solution vector.
     */
    void xeqScheduleDataSynch(int dst_idx, int dst_ln);

    //\}

    /*
     * Problem specification.
     */
    SAMRAI::solv::PoissonSpecifications d_U_problem_coefs;
    SAMRAI::solv::RobinBcCoefStrategy<NDIM>* d_default_U_bc_coef;
    std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*> d_U_bc_coefs;
    SAMRAI::solv::RobinBcCoefStrategy<NDIM>* d_default_P_bc_coef;
    SAMRAI::solv::RobinBcCoefStrategy<NDIM>* d_P_bc_coef;

    /*
     * Boundary condition helper object.
     */
    SAMRAI::tbox::Pointer<StaggeredStokesPhysicalBoundaryHelper> d_bc_helper;

    /*
     * Whether any of the velocity boundary condition objects imposes TRACTION conditions, for which the operator adds a
     * normal stress term.
     */
    bool d_has_normal_stress_term = false;

    /*
     * Ghost cell width.
     */
    const int d_gcw;

    /*!
     * \name Hierarchy-dependent objects.
     */
    //\{

    /*
     * Solution and rhs vectors.
     */
    SAMRAI::tbox::Pointer<SAMRAI::solv::SAMRAIVectorReal<NDIM, double>> d_solution, d_rhs;

    /*
     * Reference patch hierarchy and range of levels involved in the solve.
     *
     * This variable is non-null between the initializeOperatorState() and
     * deallocateOperatorState() calls.  It is not truly needed, because the
     * hierarchy is obtainable through variables in most function argument
     * lists.  We use it to enforce working on one hierarchy at a time.
     */
    SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> d_hierarchy;
    int d_coarsest_ln = IBTK::invalid_level_number, d_finest_ln = IBTK::invalid_level_number;

    /*
     * HierarchySideDataOpsReal (velocity) and HierarchyCellDataOpsReal
     * (pressure) objects restricted to a single level of the patch hierarchy.
     */
    std::vector<SAMRAI::tbox::Pointer<SAMRAI::math::HierarchySideDataOpsReal<NDIM, double>>> d_level_U_data_ops;
    std::vector<SAMRAI::tbox::Pointer<SAMRAI::math::HierarchyCellDataOpsReal<NDIM, double>>> d_level_P_data_ops;

    /*
     * Level operators, used to compute composite-grid residuals.
     */
    std::vector<SAMRAI::tbox::Pointer<IBTK::HierarchyGhostCellInterpolation>> d_level_bdry_fill_ops;
    std::vector<SAMRAI::tbox::Pointer<IBTK::HierarchyMathOps>> d_level_math_ops;

    /*
     * Range of levels to be reset the next time the operator is initialized.
     */
    bool d_in_initialize_operator_state = false;
    int d_coarsest_reset_ln = IBTK::invalid_level_number, d_finest_reset_ln = IBTK::invalid_level_number;

    //\}

    /*!
     * \name Solver configuration variables.
     */
    //\{

    /*
     * The names of the refinement operators used to prolong the coarse grid
     * correction.
     */
    std::string d_U_prolongation_method = "CONSTANT_REFINE", d_P_prolongation_method = "LINEAR_REFINE";

    /*
     * Whether the prolongation that precedes smoothing with no pre-sweeps exchanges the inputs of the coarse-fine ghost
     * values that several directions determine.
     */
    bool d_average_reentrant_ghost_values_after_prolongation = false;

    /*
     * The names of the coarsening operators used to restrict the fine grid
     * error or residual.
     */
    std::string d_U_restriction_method = "CONSERVATIVE_COARSEN", d_P_restriction_method = "CONSERVATIVE_COARSEN";

    /*
     * Coarse level solver parameters.
     */
    bool d_coarse_solver_init_subclass = false;
    std::string d_coarse_solver_type = "LEVEL_SMOOTHER", d_coarse_solver_default_options_prefix;
    double d_coarse_solver_rel_residual_tol = 1.0e-5;
    double d_coarse_solver_abs_residual_tol = 1.0e-50;
    int d_coarse_solver_max_iterations = 10;
    SAMRAI::tbox::Pointer<IBAMR::StaggeredStokesSolver> d_coarse_solver;
    SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> d_coarse_solver_db;

    /*
     * Null space info.
     */
    bool d_has_velocity_nullspace = false, d_has_pressure_nullspace = false;

    //\}

    /*!
     * \name Internal context and scratch data.
     */
    //\{

    /*
     * Variable context for internally maintained hierarchy data.
     */
    SAMRAI::tbox::Pointer<SAMRAI::hier::VariableContext> d_context;

    /*
     * Patch descriptor indices for scratch data.
     */
    int d_side_scratch_idx = IBTK::invalid_index, d_cell_scratch_idx = IBTK::invalid_index;

    //\}

    /*!
     * \name Various refine and coarsen objects.
     */
    //\{

    /*
     * Physical boundary fill objects for the velocity and the pressure.
     */
    std::unique_ptr<IBTK::detail::PhysicalBoundaryGhostFill> d_U_bc_fill, d_P_bc_fill;

    /*
     * Coarse-fine interface ghost fill object of the velocity and the pressure in the prolongation and ghost fill
     * schedules.
     */
    IBTK::CoarseFineInterpolationScheme d_cf_scheme = IBTK::make_quadratic_coarse_fine_interpolation_scheme();
    std::unique_ptr<IBTK::detail::CoarseFineGhostFill> d_cf_fill;

    /*
     * Variable fill pattern object.
     */
    SAMRAI::tbox::Pointer<SAMRAI::xfer::VariableFillPattern<NDIM>> d_U_op_stencil_fill_pattern,
        d_P_op_stencil_fill_pattern, d_U_synch_fill_pattern;

    //\}

private:
    /*!
     * \brief Default constructor.
     *
     * \note This constructor is not implemented and should not be used.
     */
    StaggeredStokesFACPreconditionerStrategy() = delete;

    /*!
     * \brief Copy constructor.
     *
     * \note This constructor is not implemented and should not be used.
     *
     * \param from The value to copy to this object.
     */
    StaggeredStokesFACPreconditionerStrategy(const StaggeredStokesFACPreconditionerStrategy& from) = delete;

    /*!
     * \brief Assignment operator.
     *
     * \note This operator is not implemented and should not be used.
     *
     * \param that The value to assign to this object.
     *
     * \return A reference to this object.
     */
    StaggeredStokesFACPreconditionerStrategy& operator=(const StaggeredStokesFACPreconditionerStrategy& that) = delete;

    /*!
     * \brief Execute schedule for filling ghosts on the specified level, with or without the coarse-fine interface
     * ghost values.
     */
    void xeqScheduleGhostFillImpl(const std::pair<int, int>& dst_idxs, int dst_ln, bool fill_coarse_fine);

    /*!
     * \brief With TRACTION conditions, set the momentum residual \a U_res_idx at the faces on the physical boundary to
     * that of StaggeredStokesOperator, after computeResidual() has evaluated its interior terms.
     */
    void setBoundaryMomentumResidual(int U_res_idx, int U_sol_idx, int coarsest_ln, int finest_ln);

    /*
     * Combined U & P physical boundary operator.
     */
    SAMRAI::xfer::RefinePatchStrategy<NDIM>* d_U_P_bc_op;

    /*!
     * \name Various refine and coarsen objects.
     *
     * Schedules are created on first use and discarded when the operator state is reset.
     */
    //\{

    /*
     * Error prolongation (refinement) operator. The wide schedules prolong into data with the ghost cell widths of the
     * solution vector.
     */
    SAMRAI::tbox::Pointer<SAMRAI::xfer::RefineOperator<NDIM>> d_U_prolongation_refine_operator,
        d_P_prolongation_refine_operator;
    SAMRAI::tbox::Pointer<SAMRAI::xfer::RefinePatchStrategy<NDIM>> d_prolongation_refine_patch_strategy;
    SAMRAI::tbox::Pointer<SAMRAI::xfer::RefineAlgorithm<NDIM>> d_prolongation_refine_algorithm,
        d_prolongation_wide_refine_algorithm;
    std::vector<SAMRAI::tbox::Pointer<SAMRAI::xfer::RefineSchedule<NDIM>>> d_prolongation_refine_schedules,
        d_prolongation_wide_refine_schedules;

    /*
     * Residual restriction (coarsening) operator. The scratch schedules restrict from the scratch data.
     */
    SAMRAI::tbox::Pointer<SAMRAI::xfer::CoarsenOperator<NDIM>> d_U_restriction_coarsen_operator,
        d_P_restriction_coarsen_operator;
    SAMRAI::tbox::Pointer<SAMRAI::xfer::CoarsenAlgorithm<NDIM>> d_restriction_coarsen_algorithm,
        d_restriction_scratch_coarsen_algorithm;
    std::vector<SAMRAI::tbox::Pointer<SAMRAI::xfer::CoarsenSchedule<NDIM>>> d_restriction_coarsen_schedules,
        d_restriction_scratch_coarsen_schedules;

    /*
     * Refine operator for side and cell data from same level. The scratch schedules fill the scratch data.
     */
    SAMRAI::tbox::Pointer<SAMRAI::xfer::RefineAlgorithm<NDIM>> d_ghostfill_nocoarse_refine_algorithm,
        d_ghostfill_nocoarse_scratch_refine_algorithm;
    std::vector<SAMRAI::tbox::Pointer<SAMRAI::xfer::RefineSchedule<NDIM>>> d_ghostfill_nocoarse_refine_schedules,
        d_ghostfill_nocoarse_scratch_refine_schedules;

    /*
     * Operator for side data synchronization on same level.
     */
    SAMRAI::tbox::Pointer<SAMRAI::xfer::RefineAlgorithm<NDIM>> d_synch_refine_algorithm;
    std::vector<SAMRAI::tbox::Pointer<SAMRAI::xfer::RefineSchedule<NDIM>>> d_synch_refine_schedules;

    //\}
};
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_StaggeredStokesFACPreconditionerStrategy
