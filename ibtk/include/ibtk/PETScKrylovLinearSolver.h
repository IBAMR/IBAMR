// ---------------------------------------------------------------------
//
// Copyright (c) 2011 - 2026 by the IBAMR developers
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

#ifndef included_IBTK_PETScKrylovLinearSolver
#define included_IBTK_PETScKrylovLinearSolver

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/KrylovLinearSolver.h>
#include <ibtk/LinearSolver.h>

#include <tbox/Database.h>
#include <tbox/Pointer.h>

#include <petscksp.h>
#include <petscmat.h>
#include <petscpc.h>
#include <petscsys.h>
#include <petscvec.h>

#include <IntVector.h>
#include <MultiblockDataTranslator.h>
#include <SAMRAIVectorReal.h>
#include <mpi.h>

#include <iosfwd>
#include <string>
#include <vector>

namespace IBTK
{
class LinearOperator;
} // namespace IBTK

/////////////////////////////// FORWARD DECLARATION //////////////////////////

namespace IBTK
{
}

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
/*!
 * \brief Class PETScKrylovLinearSolver provides a KrylovLinearSolver interface
 * for a <A HREF="http://www.mcs.anl.gov/petsc">PETSc</A> Krylov subspace
 * iterative linear solver (KSP).
 *
 * This solver class provides access to a large number of Krylov subspace
 * solvers for linear problems of the form \f$Ax=b\f$ using the PETSc KSP linear
 * solver interface.  See <A
 *
 HREF="http://www.mcs.anl.gov/petsc/documentation/linearsolvertable.html">http://www.mcs.anl.gov/petsc/documentation/linearsolvertable.html</A>
 * for a complete list of the Krylov solvers provided by this class.  Solver
 * configuration is typically done at runtime via command line options.
 *
 * \note
 * - Preconditioners and direct solvers provided by PETSc \em cannot be used
 *   within the present IBTK solver framework.  However, this <em>does not
 *   mean</em> that preconditioners cannot be used with the
 *   PETScKrylovLinearSolver class; see, for instance, classes FACPreconditioner
 *   and CCPoissonPointRelaxationFACOperator.  \par
 * - Users have the \em option of supplying the PETScKrylovLinearSolver class
 *   constructor with a KSP object.  If a KSP object is provided to the class
 *   constructor, the PETScKrylovLinearSolver class acts as a \em wrapper for
 *   the supplied KSP object.  \par
 * - The functionality of the PETScKrylovLinearSolver class is essentially
 *   identical regardless of whether a PETSc KSP object is provided to the
 *   class constructor.  The main exception is that if an external KSP object
 *   is provided to the class constructor, memory management of that object is
 *   \em NOT handled by the PETScKrylovLinearSolver.  In particular, it is the
 *   caller's responsibility to ensure that the supplied KSP object is properly
 *   destroyed via KSPDestroy().
 *
 * If this class creates its own KSP object and <code>-ksp_norm_type</code> is
 * not set, a Richardson solve limited to one iteration uses KSP_NORM_NONE (no
 * convergence test).  Any other solve uses the PETSc default norm type.
 *
 * PETSc removes the transpose null space from the right-hand side.  If this class creates its own KSP object, it also
 * removes the null space set by setNullSpace() from the solution, for either preconditioning side.  The class sets
 * no post-solve hook on a KSP object that it wraps instead of creating.
 *
 * Sample parameters for initialization from database (and their default
 * values): \verbatim

 options_prefix = ""           // see setOptionsPrefix()
 ksp_type = "gmres"            // see setKSPType()
 initial_guess_nonzero = TRUE  // see setInitialGuessNonzero()
 rel_residual_tol = 1.0e-5     // see setRelativeTolerance()
 abs_residual_tol = 1.0e-50    // see setAbsoluteTolerance()
 max_iterations = 10000        // see setMaxIterations()
 enable_logging = FALSE        // see setLoggingEnabled()
 check_preconditioner_linearity = FALSE  // see below
 \endverbatim
 *
 * If check_preconditioner_linearity is TRUE (or the PETSc option
 * <code>-ibtk_check_preconditioner_linearity</code> is set, which takes
 * precedence), the first solveSystem() after each initializeSolverState()
 * applies the preconditioner \f$B\f$ set by setPreconditioner() to pseudo-random
 * \f$x\f$, \f$y\f$, and \f$x+y\f$, and logs \f$\|B(x+y)-B(x)-B(y)\|/\|B(x+y)\|\f$,
 * which is at the level of roundoff for a linear preconditioner.  A ratio above
 * \f$10^{-8}\f$ causes a warning unless the KSP type is flexible, "richardson",
 * or "preonly".  The check applies the preconditioner three more times after
 * the solve.
 *
 * PETSc is developed in the Mathematics and Computer Science (MCS) Division at
 * Argonne National Laboratory (ANL).  For more information about PETSc, see <A
 * HREF="http://www.mcs.anl.gov/petsc">http://www.mcs.anl.gov/petsc</A>.
 */
class PETScKrylovLinearSolver : public KrylovLinearSolver
{
public:
    friend class PETScNewtonKrylovSolver;

    /*!
     * \brief Constructor for a concrete KrylovLinearSolver that employs the
     * PETSc KSP solver framework.
     */
    PETScKrylovLinearSolver(std::string object_name,
                            SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> input_db,
                            std::string default_options_prefix,
                            MPI_Comm petsc_comm = PETSC_COMM_WORLD);

    /*!
     * \brief Constructor for a concrete KrylovLinearSolver that acts as a
     * "wrapper" for a supplied PETSc KSP object.
     *
     * \param object_name     Name of the solver
     * \param petsc_ksp       PETSc KSP object
     *
     * \note This constructor initializes a PETScKrylovLinearSolver object that
     * acts as a "wrapper" for the provided KSP object.  Note that memory
     * management of the provided KSP object is \em NOT handled by this class.
     */
    PETScKrylovLinearSolver(std::string object_name, const KSP& petsc_ksp);

    /*!
     * \brief Destructor.
     */
    ~PETScKrylovLinearSolver();

    /*!
     * \brief Static function to construct a PETScKrylovLinearSolver.
     */
    static SAMRAI::tbox::Pointer<KrylovLinearSolver>
    allocate_solver(const std::string& object_name,
                    SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> input_db,
                    const std::string& default_options_prefix)
    {
        return new PETScKrylovLinearSolver(object_name, input_db, default_options_prefix);
    } // allocate_solver

    /*!
     * \brief Set the KSP type.
     */
    void setKSPType(const std::string& ksp_type);

    /*!
     * \brief Set the options prefix used by this PETSc solver object.
     */
    void setOptionsPrefix(const std::string& options_prefix);

    /*!
     * \name Functions to access the underlying PETSc objects.
     */
    //\{

    /*!
     * \brief Get the PETSc KSP object.
     */
    const KSP& getPETScKSP() const;

    //\}

    /*!
     * \name Krylov solver functionality.
     */
    //\{

    /*!
     * \brief Set the linear operator used when solving \f$Ax=b\f$.
     */
    void setOperator(SAMRAI::tbox::Pointer<LinearOperator> A) override;

    /*!
     * \brief Set the preconditioner used by the Krylov subspace method when
     * solving \f$Ax=b\f$.
     *
     * \note If the preconditioner is nullptr, no preconditioning is performed.
     */
    void setPreconditioner(SAMRAI::tbox::Pointer<LinearSolver> pc_solver = nullptr) override;

    /*!
     * \brief Set the nullspace of the linear system.
     *
     * Basis vectors must be orthogonal but are not required to be orthonormal.  The solver normalizes them in place,
     * and skips the normalization if the same vector objects are passed again, so pass new vectors if their values or
     * control volumes change.
     *
     * \note The nullspace takes effect at the next initializeSolverState() or solveSystem().
     */
    void setNullSpace(
        bool contains_constant_vec,
        const std::vector<SAMRAI::tbox::Pointer<SAMRAI::solv::SAMRAIVectorReal<NDIM, double>>>& nullspace_basis_vecs =
            std::vector<SAMRAI::tbox::Pointer<SAMRAI::solv::SAMRAIVectorReal<NDIM, double>>>()) override;

    /*!
     * \brief Solve the linear system of equations \f$Ax=b\f$ for \f$x\f$.
     *
     * Before calling solveSystem(), the form of the solution \a x and
     * right-hand-side \a b vectors must be set properly by the user on all
     * patch interiors on the specified range of levels in the patch hierarchy.
     * The user is responsible for all data management for the quantities
     * associated with the solution and right-hand-side vectors.  In particular,
     * patch data in these vectors must be allocated prior to calling this
     * method.
     *
     * \param x solution vector
     * \param b right-hand-side vector
     *
     * <b>Conditions on Parameters:</b>
     * - vectors \a x and \a b must have same patch hierarchy
     * - vectors \a x and \a b must have same structure, depth, etc.
     *
     * \note The vector arguments for solveSystem() need not match those for
     * initializeSolverState().  However, there must be a certain degree of
     * similarity, including:\par
     * - hierarchy configuration (hierarchy pointer and range of levels)
     * - number, type and alignment of vector component data
     * - ghost cell widths of data in the solution \a x and right-hand-side \a b
     *   vectors
     *
     * \note The solver need not be initialized prior to calling solveSystem();
     * however, see initializeSolverState() and deallocateSolverState() for
     * opportunities to save overhead when performing multiple consecutive
     * solves.
     *
     * \see initializeSolverState
     * \see deallocateSolverState
     *
     * \return \p true if the solver converged to the specified tolerances, \p
     * false otherwise
     *
     * \note The solver stops with an error if the residual norm is not finite
     * (KSP_DIVERGED_NANORINF), because the solution is then not usable.
     */
    bool solveSystem(SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& x,
                     SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& b) override;

    /*!
     * \brief Compute hierarchy dependent data required for solving \f$Ax=b\f$.
     *
     * By default, the solveSystem() method computes some required hierarchy
     * dependent data before solving and removes that data after the solve.  For
     * multiple solves that use the same hierarchy configuration, it is more
     * efficient to:
     *
     * -# initialize the hierarchy-dependent data required by the solver via
     *    initializeSolverState(),
     * -# solve the system one or more times via solveSystem(), and
     * -# remove the hierarchy-dependent data via deallocateSolverState().
     *
     * Note that it is generally necessary to reinitialize the solver state when
     * the hierarchy configuration changes.
     *
     * When linear operator or preconditioner objects have been registered with
     * this class via setOperator() and setPreconditioner(), they are also
     * initialized by this member function.
     *
     * \param x solution vector
     * \param b right-hand-side vector
     *
     * <b>Conditions on Parameters:</b>
     * - vectors \a x and \a b must have same patch hierarchy
     * - vectors \a x and \a b must have same structure, depth, etc.
     *
     * \note The vector arguments for solveSystem() need not match those for
     * initializeSolverState().  However, there must be a certain degree of
     * similarity, including:\par
     * - hierarchy configuration (hierarchy pointer and range of levels)
     * - number, type and alignment of vector component data
     * - ghost cell widths of data in the solution \a x and right-hand-side \a b
     *   vectors
     *
     * \note It is safe to call initializeSolverState() when the state is
     * already initialized.  In this case, the solver state is first deallocated
     * and then reinitialized.
     *
     * \see deallocateSolverState
     */
    void initializeSolverState(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& x,
                               const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& b) override;

    /*!
     * \brief Remove all hierarchy dependent data allocated by
     * initializeSolverState().
     *
     * When linear operator or preconditioner objects have been registered with
     * this class via setOperator() and setPreconditioner(), they are also
     * deallocated by this member function.
     *
     * \note It is safe to call deallocateSolverState() when the solver state is
     * already deallocated.
     *
     * \see initializeSolverState
     */
    void deallocateSolverState() override;

    //\}

protected:
    /*!
     * \brief Return whether the null space is also a left null space of the operator in the control-volume-weighted
     * inner product, in which case it is also attached as the transpose null space.  The default returns false.
     */
    virtual bool nullSpaceIsLeftNullSpace() const;

private:
    /*!
     * \brief Default constructor.
     *
     * \note This constructor is not implemented and should not be used.
     */
    PETScKrylovLinearSolver() = delete;

    /*!
     * \brief Copy constructor.
     *
     * \note This constructor is not implemented and should not be used.
     *
     * \param from The value to copy to this object.
     */
    PETScKrylovLinearSolver(const PETScKrylovLinearSolver& from) = delete;

    /*!
     * \brief Assignment operator.
     *
     * \note This operator is not implemented and should not be used.
     *
     * \param that The value to assign to this object.
     *
     * \return A reference to this object.
     */
    PETScKrylovLinearSolver& operator=(const PETScKrylovLinearSolver& that) = delete;

    /*!
     * \brief Common routine used by all class constructors.
     */
    void common_ctor();

    /*!
     * \brief Reset the KSP wrapped by this solver class.
     */
    void resetWrappedKSP(KSP& petsc_ksp);

    /*!
     * \brief Reset the values of the convergence tolerances for the PETSc KSP
     * object.
     */
    void resetKSPOptions();

    /*!
     * \brief Reset the KSP operators to correspond to the supplied
     * LinearOperator.
     */
    void resetKSPOperators();

    /*!
     * \brief Reset the KSP PC to correspond to the supplied preconditioner.
     */
    void resetKSPPC();

    /*!
     * \brief Apply the preconditioner to \a x and store the result in \a y.
     */
    void applyPreconditioner(SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& x,
                             SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& y);

    /*!
     * \brief Log the additivity defect of the preconditioner, with a warning if
     * the KSP type requires a linear preconditioner.
     */
    void checkPreconditionerLinearity();

    /*!
     * \brief Reset the Mat nullspace object to correspond to the supplied
     * nullspace basis vectors.
     */
    void resetMatNullSpace();

    /*!
     * \brief Destroy data allocated to describe nullspace.
     */
    void deallocateNullSpaceData();

    /*!
     * \name Static functions for use by PETSc KSP and MatShell objects.
     */
    //\{

    /*!
     * \brief Compute the matrix vector product \f$y=Ax\f$.
     */
    static PetscErrorCode MatVecMult_SAMRAI(Mat A, Vec x, Vec y);

    /*!
     * \brief Apply the preconditioner to \a x and store the result in \a y.
     */
    static PetscErrorCode PCApply_SAMRAI(PC pc, Vec x, Vec y);

    //\}

    std::string d_ksp_type;

    bool d_reinitializing_solver = false;

    Vec d_petsc_x = nullptr, d_petsc_b = nullptr;

    std::string d_options_prefix;

    MPI_Comm d_petsc_comm;
    KSP d_petsc_ksp = nullptr;
    Mat d_petsc_mat = nullptr;
    MatNullSpace d_petsc_nullsp = nullptr;
    bool d_managing_petsc_ksp = true;
    bool d_user_provided_mat = false;
    bool d_user_provided_pc = false;
    bool d_check_preconditioner_linearity = false;
    bool d_checked_preconditioner_linearity = false;

    SAMRAI::tbox::Pointer<SAMRAI::solv::SAMRAIVectorReal<NDIM, double>> d_nullspace_constant_vec;
    Vec d_petsc_nullspace_constant_vec = nullptr;
    std::vector<Vec> d_petsc_nullspace_basis_vecs;
    std::vector<SAMRAI::tbox::Pointer<SAMRAI::solv::SAMRAIVectorReal<NDIM, double>>> d_normalized_null_space_basis_vecs;
    bool d_solver_has_attached_nullspace = false;
    bool d_nullspace_out_of_date = false;
};
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_PETScKrylovLinearSolver
