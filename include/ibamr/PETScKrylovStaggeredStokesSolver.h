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

#ifndef included_IBAMR_PETScKrylovStaggeredStokesSolver
#define included_IBAMR_PETScKrylovStaggeredStokesSolver

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

#include <ibamr/KrylovLinearSolverStaggeredStokesSolverInterface.h>

#include <ibtk/PETScKrylovLinearSolver.h>

#include <tbox/Pointer.h>

#include <SAMRAIVectorReal.h>

#include <string>
#include <vector>

namespace SAMRAI
{
namespace tbox
{
class Database;
} // namespace tbox
} // namespace SAMRAI

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBAMR
{
/*!
 * \brief Class PETScKrylovStaggeredStokesSolver is an extension of class
 * PETScKrylovLinearSolver that provides an implementation of the
 * StaggeredStokesSolver interface.
 */
class PETScKrylovStaggeredStokesSolver : public IBTK::PETScKrylovLinearSolver,
                                         public KrylovLinearSolverStaggeredStokesSolverInterface
{
public:
    /*!
     * \brief Constructor.
     */
    PETScKrylovStaggeredStokesSolver(const std::string& object_name,
                                     SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> input_db,
                                     const std::string& default_options_prefix);

    /*!
     * \brief Destructor.
     */
    ~PETScKrylovStaggeredStokesSolver();

    /*!
     * \brief Compute hierarchy dependent data required for solving \f$Ax=b\f$.
     *
     * The null space declared by setComponentsHaveNullSpace() becomes the null space of this solver, unless
     * setNullSpace() set one.  On more than one level, the components in that null space need control volumes.
     *
     * Stop with an error if the solver applies the boundary interpolation type QUADRATIC with the KSP type preonly,
     * which applies only the preconditioner, whose boundary interpolation is LINEAR.
     */
    void initializeSolverState(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& x,
                               const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& b) override;

    /*!
     * \brief Remove all hierarchy dependent data allocated by initializeSolverState().
     */
    void deallocateSolverState() override;

protected:
private:
    /*!
     * \brief Default constructor.
     *
     * \note This constructor is not implemented and should not be used.
     */
    PETScKrylovStaggeredStokesSolver() = delete;

    /*!
     * \brief Copy constructor.
     *
     * \note This constructor is not implemented and should not be used.
     *
     * \param from The value to copy to this object.
     */
    PETScKrylovStaggeredStokesSolver(const PETScKrylovStaggeredStokesSolver& from) = delete;

    /*!
     * \brief Assignment operator.
     *
     * \note This operator is not implemented and should not be used.
     *
     * \param that The value to assign to this object.
     *
     * \return A reference to this object.
     */
    PETScKrylovStaggeredStokesSolver& operator=(const PETScKrylovStaggeredStokesSolver& that) = delete;

    /*!
     * \brief Set the null space declared by setComponentsHaveNullSpace() on the levels of \a x, unless the solver has
     * a null space.
     */
    void initializeNullSpace(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& x);

    /*!
     * \brief Free the vectors of initializeNullSpace(), and reset the null space if it is still theirs.
     */
    void deallocateNullSpace();

    // Null space vectors built from the flags of setComponentsHaveNullSpace().
    std::vector<SAMRAI::tbox::Pointer<SAMRAI::solv::SAMRAIVectorReal<NDIM, double>>> d_nul_vecs;
};
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_PETScKrylovStaggeredStokesSolver
