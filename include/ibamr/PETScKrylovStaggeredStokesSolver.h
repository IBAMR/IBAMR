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

#include <string>
#include <vector>

namespace SAMRAI
{
namespace hier
{
template <int DIM>
class PatchLevel;
} // namespace hier
namespace solv
{
template <int DIM, class TYPE>
class SAMRAIVectorReal;
} // namespace solv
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
 *
 * If setComponentsHaveNullSpace() declares a pressure null space and no velocity null space, and every null vector is
 * a constant pressure with zero velocity, the null space is also attached as the transpose null space, with which PETSc
 * projects the right-hand side. The check is redone only for different vector objects, so pass new vectors if their
 * values change. Other null spaces are not attached as transpose null spaces.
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
     * \brief Initialize the solver state, including the null space declared by setComponentsHaveNullSpace().
     *
     * Unless setNullSpace() set another null space, build one from the flags if the coarsest level of \a x covers the
     * domain. A multilevel \a x requires control volumes, the same ones while its levels are unchanged.
     */
    void initializeSolverState(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& x,
                               const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& b) override;

    /*!
     * \brief Deallocate the solver state, and the null space vectors if a regrid has replaced or removed a level
     * they were built for.
     */
    void deallocateSolverState() override;

protected:
    /*!
     * \brief Return true if the null space is a pressure null space of constant pressures with zero velocity, which
     * are left null vectors of the staggered Stokes operator in the control-volume-weighted inner product.
     */
    bool nullSpaceIsLeftNullSpace() const override;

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
     * The arguments of the last check of the null space, and its result.
     */
    //\{

    mutable bool d_checked_contains_constant_vec = false;
    mutable std::vector<SAMRAI::tbox::Pointer<SAMRAI::solv::SAMRAIVectorReal<NDIM, double>>>
        d_checked_null_space_basis_vecs;
    mutable bool d_null_space_is_left_null_space = false;

    //\}

    /*!
     * \brief Build the null space declared by setComponentsHaveNullSpace() on the levels of \a x, unless a caller has
     * set a null space, and set it with setNullSpace().
     */
    void initializeNullSpace(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& x);

    /*!
     * \brief Reset the null space if it is the one built by the solver, and free the vectors of that null space.
     */
    void deallocateNullSpace();

    /*!
     * The null space vectors built from the flags of setComponentsHaveNullSpace(), the flags and the range of levels
     * for which they were built, and the levels themselves.
     */
    //\{

    std::vector<SAMRAI::tbox::Pointer<SAMRAI::solv::SAMRAIVectorReal<NDIM, double>>> d_nul_vecs;
    bool d_nul_vecs_have_velocity = false, d_nul_vecs_have_pressure = false;
    int d_nul_vecs_coarsest_ln = -1, d_nul_vecs_finest_ln = -1;
    std::vector<SAMRAI::tbox::Pointer<SAMRAI::hier::PatchLevel<NDIM>>> d_nul_vecs_levels;

    //\}
};
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_PETScKrylovStaggeredStokesSolver
