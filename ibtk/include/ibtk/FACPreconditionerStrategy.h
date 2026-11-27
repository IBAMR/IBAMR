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

#ifndef included_IBTK_FACPreconditionerStrategy
#define included_IBTK_FACPreconditionerStrategy

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/FACPreconditioner.h>
#include <ibtk/private/HierarchyLevelsIdentity.h>
#include <ibtk/private/VectorSignature.h>

#include <tbox/ConstPointer.h>
#include <tbox/DescribedClass.h>
#include <tbox/Pointer.h>

#include <functional>
#include <iosfwd>
#include <string>
#include <utility>
#include <vector>

namespace SAMRAI
{
namespace solv
{
template <int DIM, class TYPE>
class SAMRAIVectorReal;
} // namespace solv
} // namespace SAMRAI

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
/*!
 * \brief Class FACPreconditionerStrategy provides an interface for specifying
 * the problem-specific operations needed to implement a specific FAC
 * preconditioner.
 *
 * This class is similar to the SAMRAI class SAMRAI::solv::FACOperatorStrategy,
 * except that certain methods required by the SAMRAI::solv::FACOperatorStrategy
 * interface have been modified (specifically, smoothError()) or removed
 * (specifically, restrictSolution() and postprocessOneCycle()).  This interface
 * also requires the implementation of a method, prolongError(), that is
 * optimized for the case in which the FAC preconditioner algorithm is
 * configured not to use pre-smoothing sweeps.
 *
 * \see FACPreconditioner
 */
class FACPreconditionerStrategy : public virtual SAMRAI::tbox::DescribedClass
{
public:
    /*!
     * \brief Whether boundary conditions are homogeneous: always, because an
     * FAC preconditioner solves the error equation.
     */
    static constexpr bool ALWAYS_HOMOGENEOUS_BC = true;

    /*!
     * \brief Constructor.
     */
    FACPreconditionerStrategy(std::string object_name);

    /*!
     * \brief Empty virtual desctructor.
     */
    virtual ~FACPreconditionerStrategy() = default;

    /*!
     * \brief Return the object name.
     */
    const std::string& getName() const;

    /*!
     * \brief Return whether the operator is initialized.
     */
    virtual bool getIsInitialized() const;

    /*!
     * \brief Method to allow the FACPreconditioner object to register itself
     * with the concrete FACPreconditionerStrategy.
     */
    virtual void setFACPreconditioner(SAMRAI::tbox::ConstPointer<FACPreconditioner> preconditioner);

    /*!
     * \brief Set the time at which the solution is to be evaluated.
     */
    virtual void setSolutionTime(double solution_time);

    /*!
     * \brief Get the time at which the solution is being evaluated.
     */
    virtual double getSolutionTime() const;

    /*!
     * \brief Set the current time interval.
     */
    virtual void setTimeInterval(double current_time, double new_time);

    /*!
     * \brief Get the current time interval.
     */
    virtual std::pair<double, double> getTimeInterval() const;

    /*!
     * \brief Get the current time step size.
     */
    virtual double getDt() const;

    /*!
     * \brief Zero all components of the provided vector on the specified
     * level, including patch interiors and ghost cells.
     */
    virtual void setToZero(SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& error, int level_num) = 0;

    /*!
     * \brief Restrict the residual from the source vector to the destination
     * vector on the specified level of the patch hierarchy.
     *
     * \note Implementations must support the case in which source and dest are
     * the same vector.
     */
    virtual void restrictResidual(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& source,
                                  SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& dest,
                                  int dest_level_num) = 0;

    /*!
     * \brief Prolong the error from the source vector to the destination
     * vector on the specified level of the patch hierarchy.
     *
     * \note Implementations must support the case in which source and dest are
     * the same vector.
     */
    virtual void prolongError(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& source,
                              SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& dest,
                              int dest_level_num) = 0;

    /*!
     * \brief Prolong the error from the source vector to the destination vector
     * on the specified level of the patch hierarchy and correct the fine-grid
     * error.
     *
     * \note Implementations must support the case in which source and dest are
     * the same vector.
     */
    virtual void prolongErrorAndCorrect(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& source,
                                        SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& dest,
                                        int dest_level_num) = 0;

    /*!
     * \brief Smooth the error by the specified number of sweeps on the
     * specified level of the patch hierarchy.
     *
     * Ghost values of \a residual may be overwritten. If \a performing_pre_sweeps is true, \a error is zero on the
     * specified level and on every coarser level, including ghost values. On a level above the coarsest level of the
     * solve, \a performing_pre_sweeps or \a performing_post_sweeps must be true: post-smoothing follows a prolongation
     * to the level.
     */
    virtual void smoothError(SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& error,
                             SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& residual,
                             int level_num,
                             int num_sweeps,
                             bool performing_pre_sweeps,
                             bool performing_post_sweeps) = 0;

    /*!
     * \brief Solve the system of equations on the coarsest level of the patch
     * hierarchy.
     *
     * Ghost values of \a residual may be overwritten.
     *
     * \return true if the solver converged to specified tolerance, false otherwise
     */
    virtual bool solveCoarsestLevel(SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& error,
                                    SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& residual,
                                    int coarsest_level_num) = 0;

    /*!
     * \brief Compute the composite-grid residual on the specified range of
     * levels of the patch hierarchy.
     *
     * The vectors must not alias. \a rhs is not modified. Ghost values of
     * \a solution, and its values on coarse cells covered by finer levels,
     * may be overwritten. Ghost values of \a residual, and its values on
     * coarse-fine interfaces, are unspecified.
     */
    virtual void computeResidual(SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& residual,
                                 SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& solution,
                                 const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& rhs,
                                 int coarsest_level_num,
                                 int finest_level_num) = 0;

    /*!
     * \brief Initialize any hierarchy-dependent data.
     */
    virtual void initializeOperatorState(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& solution,
                                         const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& rhs);

    /*!
     * \brief Reinitialize the initialized operator for \a solution and \a rhs, between calls to
     * deallocateScratchData() and allocateScratchData(). The result must equal that of deallocateOperatorState()
     * followed by initializeOperatorState(), which the default implementation calls.
     */
    virtual void reinitializeOperatorState(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& solution,
                                           const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& rhs);

    /*!
     * \brief Deallocate any hierarchy-dependent data initialized by
     * initializeOperatorState().
     */
    virtual void deallocateOperatorState();

    /*!
     * \brief Allocate scratch data.
     */
    virtual void allocateScratchData();

    /*!
     * \brief Deallocate scratch data.
     */
    virtual void deallocateScratchData();

    /*!
     * \name Logging functions.
     */
    //\{

    /*!
     * \brief Print class data to stream.
     */
    virtual void printClassData(std::ostream& stream);

    //\}

protected:
    /*!
     * \brief Return a SAMRAIVectorReal object that corresponds to the given
     * object but restricted to a single level of the patch hierarchy.
     */
    virtual SAMRAI::tbox::Pointer<SAMRAI::solv::SAMRAIVectorReal<NDIM, double>>
    getLevelSAMRAIVectorReal(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& vec, int level_num) const;

    /*!
     * \brief Append to \a key the values, besides the hierarchy configuration and the structure of the vectors, that
     * the data which depend only on the layout depend on. The default appends nothing.
     */
    virtual void getLayoutKeySpecialized(std::vector<int>& key) const;

    /*!
     * \brief Return true inside the deallocation and initialization functions of a subclass that reuse its layout
     * data. Each such call must call reusingLayout(), directly or through the function it overrides.
     */
    bool reusingLayout();

    /*!
     * \brief Call \a function, which calls the function \a function_name of a subclass, with reusingLayout() true, and
     * stop with an error if the call did not call reusingLayout().
     */
    void callReusingLayout(const std::string& function_name, const std::function<void()>& function);

    /*!
     * \brief Return true if the hierarchy levels 0 through the finest level of the hierarchy of \a solution, the
     * level range \a coarsest_ln through \a finest_ln, the structure of \a solution and \a rhs, and the layout key
     * equal those that recordLayout() recorded. The function records the current levels, so a false result must be
     * followed by deallocateOperatorState(), which clears the record.
     */
    bool canReuseLayout(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& solution,
                        const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& rhs,
                        int coarsest_ln,
                        int finest_ln);

    /*!
     * \brief Record the hierarchy levels, the vector structure, and the layout key of an initialization.
     */
    void recordLayout(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& solution,
                      const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& rhs);

    /*!
     * \brief Clear the record of recordLayout().
     */
    void clearLayoutRecord();

    /*!
     * \brief Whether a subclass's reinitializeOperatorState() may reuse the layout. A subclass that sets it calls its
     * deallocation and initialization functions through callReusingLayout() when it reuses the layout. A subclass
     * constructor sets it.
     */
    bool d_reuse_layout = false;

    /*!
     * \brief Whether reinitializeOperatorState() is deallocating the operator to initialize it again. Then
     * deallocateOperatorState() does not deallocate the coarse and level solvers or free the solution and rhs
     * clones.
     */
    bool d_reinitializing = false;

    /*!
     * \brief Whether a subclass's reinitializeOperatorState() is calling deallocateOperatorState() and
     * initializeOperatorState() on a reused layout.
     */
    bool d_in_layout_reuse_pair = false;

    /*!
     * \brief Make \a clone a clone of \a vec.
     *
     * If \a clone is not null and has the structure of \a vec, reuse it with its descriptor indices and reset its
     * levels to those of \a vec. Otherwise, free \a clone, if it is not null, and clone \a vec.
     */
    static void clone_or_reuse_vector(SAMRAI::tbox::Pointer<SAMRAI::solv::SAMRAIVectorReal<NDIM, double>>& clone,
                                      const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& vec);

    // Pointer to the FACPreconditioner that is using this operator.
    SAMRAI::tbox::ConstPointer<IBTK::FACPreconditioner> d_preconditioner;

    // Object name.
    const std::string d_object_name;

    // Boolean value to indicate whether the preconditioner is presently
    // initialized.
    bool d_is_initialized = false;

    // Solver configuration.
    double d_solution_time = std::numeric_limits<double>::quiet_NaN(),
           d_current_time = std::numeric_limits<double>::quiet_NaN(),
           d_new_time = std::numeric_limits<double>::quiet_NaN();

private:
    /*
     * The hierarchy levels, vector structure, and layout key of the initialization, which canReuseLayout() compares
     * with those of the next one. The record is empty unless the operator is initialized.
     */
    IBTK::detail::HierarchyLevelsIdentity d_levels_identity;
    IBTK::detail::VectorSignature d_solution_signature, d_rhs_signature;
    std::vector<int> d_layout_key;

    /*
     * Whether callReusingLayout() is calling a function, and whether that call called reusingLayout().
     */
    bool d_reusing_layout = false, d_reusing_layout_called = false;

    /*!
     * \brief Stop with an error if the function \a function_name did not call reusingLayout().
     */
    void checkReusingLayoutCalled(const std::string& function_name) const;

    /*!
     * \brief Default constructor.
     *
     * \note This constructor is not implemented and should not be used.
     */
    FACPreconditionerStrategy() = delete;

    /*!
     * \brief Copy constructor.
     *
     * \note This constructor is not implemented and should not be used.
     *
     * \param from The value to copy to this object.
     */
    FACPreconditionerStrategy(const FACPreconditionerStrategy& from) = delete;

    /*!
     * \brief Assignment operator.
     *
     * \note This operator is not implemented and should not be used.
     *
     * \param that The value to assign to this object.
     *
     * \return A reference to this object.
     */
    FACPreconditionerStrategy& operator=(const FACPreconditionerStrategy& that) = delete;
};
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_FACPreconditionerStrategy
