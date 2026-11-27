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

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/FACPreconditioner.h>
#include <ibtk/FACPreconditionerStrategy.h>
#include <ibtk/LinearSolver.h>
#include <ibtk/ibtk_enums.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/Database.h>
#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <MultiblockDataTranslator.h>
#include <PatchHierarchy.h>
#include <SAMRAIVectorReal.h>

#include <ostream>
#include <string>
#include <utility>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Return a vector on levels coarsest_ln through finest_ln that refers to the patch data of vector.
Pointer<SAMRAIVectorReal<NDIM, double>>
get_range_vector(const SAMRAIVectorReal<NDIM, double>& vector, const int coarsest_ln, const int finest_ln)
{
    Pointer<SAMRAIVectorReal<NDIM, double>> view = new SAMRAIVectorReal<NDIM, double>(
        vector.getName() + "::range", vector.getPatchHierarchy(), coarsest_ln, finest_ln);
    for (int comp = 0; comp < vector.getNumberOfComponents(); ++comp)
    {
        view->addComponent(vector.getComponentVariable(comp),
                           vector.getComponentDescriptorIndex(comp),
                           vector.getControlVolumeIndex(comp));
    }
    return view;
} // get_range_vector

// Allocate a zero vector with the components of vector on levels up to finest_ln.
Pointer<SAMRAIVectorReal<NDIM, double>>
allocate_range_vector(const SAMRAIVectorReal<NDIM, double>& vector, const std::string& name, const int finest_ln)
{
    Pointer<SAMRAIVectorReal<NDIM, double>> scratch =
        get_range_vector(vector, vector.getCoarsestLevelNumber(), finest_ln)->cloneVector(name);
    scratch->allocateVectorData();
    scratch->setToScalar(0.0, /*interior_only*/ false);
    return scratch;
} // allocate_range_vector
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

FACPreconditioner::FACPreconditioner(std::string object_name,
                                     Pointer<FACPreconditionerStrategy> fac_strategy,
                                     tbox::Pointer<tbox::Database> input_db,
                                     const std::string& /*default_options_prefix*/)
    : d_fac_strategy(fac_strategy)
{
    // Set up default options.
    GeneralSolver::init(std::move(object_name), FACPreconditionerStrategy::ALWAYS_HOMOGENEOUS_BC);
    d_initial_guess_nonzero = false;
    d_rel_residual_tol = 1.0e-5;
    d_abs_residual_tol = 1.0e-50;
    d_max_iterations = 1;

    // Register this class with the FACPreconditionerStrategy object.
    d_fac_strategy->setFACPreconditioner(Pointer<FACPreconditioner>(this, false));

    // Initialize object with data read from input database.
    if (input_db)
    {
        getFromInput(input_db);
    }
    return;
} // FACPreconditioner

FACPreconditioner::~FACPreconditioner()
{
    if (d_is_initialized) deallocateSolverState();
    return;
} // ~FACPreconditioner

void
FACPreconditioner::setHomogeneousBc(const bool homogeneous_bc)
{
    if (homogeneous_bc != FACPreconditionerStrategy::ALWAYS_HOMOGENEOUS_BC)
    {
        TBOX_ERROR(d_object_name << "::setHomogeneousBc()\n"
                                 << "  class IBTK::FACPreconditioner requires homogeneous boundary conditions\n");
    }
    LinearSolver::setHomogeneousBc(homogeneous_bc);
    return;
} // setHomogeneousBc

void
FACPreconditioner::setSolutionTime(const double solution_time)
{
    LinearSolver::setSolutionTime(solution_time);
    d_fac_strategy->setSolutionTime(solution_time);
    return;
} // setSolutionTime

void
FACPreconditioner::setTimeInterval(const double current_time, const double new_time)
{
    LinearSolver::setTimeInterval(current_time, new_time);
    d_fac_strategy->setTimeInterval(current_time, new_time);
    return;
} // setTimeInterval

bool
FACPreconditioner::solveSystem(SAMRAIVectorReal<NDIM, double>& x, SAMRAIVectorReal<NDIM, double>& b)
{
    // Initialize the solver, when necessary.
    const bool deallocate_after_solve = !d_is_initialized;
    if (deallocate_after_solve) initializeSolverState(x, b);

#if !defined(NDEBUG)
    TBOX_ASSERT(x.getPatchHierarchy() == d_hierarchy && b.getPatchHierarchy() == d_hierarchy);
    TBOX_ASSERT(x.getCoarsestLevelNumber() == d_coarsest_ln && b.getCoarsestLevelNumber() == d_coarsest_ln);
    TBOX_ASSERT(x.getFinestLevelNumber() == d_finest_ln && b.getFinestLevelNumber() == d_finest_ln);
#endif

    // Allocate the scratch data that the current cycle options require.
    allocateCycleScratchData(x, b);

    // Set the initial guess to equal zero.
    x.setToScalar(0.0, /*interior_only*/ false);

    // Apply a single FAC cycle.
    zeroStartCycle(x, b, d_finest_ln, d_cycle_type);

    // Deallocate the solver, when necessary.
    if (deallocate_after_solve) deallocateSolverState();
    return true;
} // solveSystem

void
FACPreconditioner::initializeSolverState(const SAMRAIVectorReal<NDIM, double>& solution,
                                         const SAMRAIVectorReal<NDIM, double>& rhs)
{
    const int coarsest_ln = solution.getCoarsestLevelNumber();
    const int finest_ln = solution.getFinestLevelNumber();

#if !defined(NDEBUG)
    TBOX_ASSERT(solution.getPatchHierarchy() == rhs.getPatchHierarchy());
    TBOX_ASSERT(coarsest_ln == rhs.getCoarsestLevelNumber());
    TBOX_ASSERT(finest_ln == rhs.getFinestLevelNumber());
#endif
    if (coarsest_ln > 0 && finest_ln > coarsest_ln)
    {
        TBOX_ERROR(d_object_name << "::initializeSolverState()\n"
                                 << "  vectors that span more than one level must start at level zero\n");
    }

    // Deallocate an initialized preconditioner through the virtual function, which a subclass may extend; the library
    // deallocation then frees only the cycle vectors and the scratch data, and the operator reinitializes its state.
    const bool was_initialized = d_is_initialized;
    if (was_initialized)
    {
        d_reinitializing = true;
        deallocateSolverState();
        d_reinitializing = false;
    }

    // Setup operator state.
    d_hierarchy = solution.getPatchHierarchy();
    d_coarsest_ln = coarsest_ln;
    d_finest_ln = finest_ln;
    if (was_initialized)
    {
        d_fac_strategy->reinitializeOperatorState(solution, rhs);
    }
    else
    {
        d_fac_strategy->initializeOperatorState(solution, rhs);
    }

    // Allocate scratch data.
    d_fac_strategy->allocateScratchData();
    d_residual_vectors.resize(d_finest_ln + 1);
    d_rhs_vectors.resize(d_finest_ln + 1);
    d_correction_vectors.resize(d_finest_ln + 1);

    // Indicate the operator is initialized.
    d_is_initialized = true;
    return;
} // initializeSolverState

void
FACPreconditioner::deallocateSolverState()
{
    if (!d_is_initialized) return;

    // Free the patch data and their descriptor indices.
    freeCycleVectors();

    // Deallocate scratch data.
    d_fac_strategy->deallocateScratchData();

    // A reinitialization lets the operator reinitialize its state.
    if (d_reinitializing)
    {
        d_is_initialized = false;
        return;
    }

    // Deallocate operator state.
    d_fac_strategy->deallocateOperatorState();

    // Indicate that the operator is NOT initialized.
    d_is_initialized = false;
    return;
} // deallocateSolverState

void
FACPreconditioner::setInitialGuessNonzero(bool initial_guess_nonzero)
{
    if (initial_guess_nonzero)
    {
        TBOX_ERROR(d_object_name << "::setInitialGuessNonzero()\n"
                                 << "  class IBTK::FACPreconditioner requires a zero initial guess" << std::endl);
    }
    return;
} // setInitialGuessNonzero

void
FACPreconditioner::setMaxIterations(int max_iterations)
{
    if (max_iterations != 1)
    {
        TBOX_ERROR(d_object_name << "::setMaxIterations()\n"
                                 << "  class IBTK::FACPreconditioner only performs a single iteration" << std::endl);
    }
    return;
} // setMaxIterations

void
FACPreconditioner::setMGCycleType(MGCycleType cycle_type)
{
    if (cycle_type != V_CYCLE && cycle_type != W_CYCLE && cycle_type != F_CYCLE)
    {
        TBOX_ERROR(d_object_name << "::setMGCycleType()\n"
                                 << "  unsupported cycle type: " << enum_to_string<MGCycleType>(cycle_type) << "\n"
                                 << "  supported types: V_CYCLE, W_CYCLE, F_CYCLE\n");
    }
    d_cycle_type = cycle_type;
    return;
} // setMGCycleType

MGCycleType
FACPreconditioner::getMGCycleType() const
{
    return d_cycle_type;
} // getMGCycleType

void
FACPreconditioner::setNumPreSmoothingSweeps(int num_pre_sweeps)
{
    d_num_pre_sweeps = num_pre_sweeps;
    return;
} // setNumPreSmoothingSweeps

int
FACPreconditioner::getNumPreSmoothingSweeps() const
{
    return d_num_pre_sweeps;
} // getNumPreSmoothingSweeps

void
FACPreconditioner::setNumPostSmoothingSweeps(int num_post_sweeps)
{
    d_num_post_sweeps = num_post_sweeps;
    return;
} // setNumPostSmoothingSweeps

int
FACPreconditioner::getNumPostSmoothingSweeps() const
{
    return d_num_post_sweeps;
} // getNumPostSmoothingSweeps

Pointer<FACPreconditionerStrategy>
FACPreconditioner::getFACPreconditionerStrategy() const
{
    return d_fac_strategy;
} // getFACPreconditionerStrategy

/////////////////////////////// PROTECTED ////////////////////////////////////

/////////////////////////////// PRIVATE //////////////////////////////////////

void
FACPreconditioner::zeroStartCycle(SAMRAIVectorReal<NDIM, double>& u,
                                  SAMRAIVectorReal<NDIM, double>& f,
                                  const int level_num,
                                  const MGCycleType cycle_type)
{
    if (level_num == d_coarsest_ln)
    {
        d_fac_strategy->solveCoarsestLevel(u, f, level_num);
    }
    else
    {
        // Without presmoothing the residual is f.
        SAMRAIVectorReal<NDIM, double>& residual = d_num_pre_sweeps > 0 ? *d_residual_vectors[level_num] : f;
        if (d_num_pre_sweeps > 0)
        {
            d_fac_strategy->smoothError(u, f, level_num, d_num_pre_sweeps, true, false);

            // Although u is nonzero only on level_num, the composite-grid
            // residual also differs from f on the coarser levels.
            d_fac_strategy->computeResidual(residual, u, f, d_coarsest_ln, level_num);
            d_fac_strategy->restrictResidual(residual, residual, level_num - 1);

            // Zero the coarser levels before the coarse correction, because
            // computeResidual() overwrites u on covered coarse cells.
            for (int ln = d_coarsest_ln; ln < level_num; ++ln)
            {
                d_fac_strategy->setToZero(u, ln);
            }
        }
        else
        {
            d_fac_strategy->restrictResidual(f, f, level_num - 1);
        }

        zeroStartCycle(u, residual, level_num - 1, cycle_type);

        // Visit the coarser levels a second time: with a W-cycle in a W-cycle
        // and with a V-cycle in an F-cycle.
        if (cycle_type == W_CYCLE)
        {
            improveCycle(u, residual, level_num - 1, W_CYCLE);
        }
        else if (cycle_type == F_CYCLE)
        {
            improveCycle(u, residual, level_num - 1, V_CYCLE);
        }

        if (d_num_pre_sweeps > 0)
        {
            // Add the prolongation of the coarse correction to u, which is
            // nonzero on level_num after presmoothing.
            d_fac_strategy->prolongErrorAndCorrect(u, u, level_num);
        }
        else
        {
            // Because u is zero on level_num, including its ghost values, the
            // prolongation of the coarse correction is the correction.
            d_fac_strategy->prolongError(u, u, level_num);
        }
        if (d_num_post_sweeps > 0)
        {
            d_fac_strategy->smoothError(u, f, level_num, d_num_post_sweeps, false, true);
        }
    }
    return;
} // zeroStartCycle

void
FACPreconditioner::improveCycle(SAMRAIVectorReal<NDIM, double>& u,
                                const SAMRAIVectorReal<NDIM, double>& f,
                                const int level_num,
                                const MGCycleType cycle_type)
{
    Pointer<SAMRAIVectorReal<NDIM, double>> solution = get_range_vector(u, d_coarsest_ln, level_num);
    Pointer<SAMRAIVectorReal<NDIM, double>> rhs = d_rhs_vectors[level_num];
    Pointer<SAMRAIVectorReal<NDIM, double>> correction = d_correction_vectors[level_num];
    d_fac_strategy->computeResidual(*rhs, *solution, f, d_coarsest_ln, level_num);
    correction->setToScalar(0.0, /*interior_only*/ false);
    zeroStartCycle(*correction, *rhs, level_num, cycle_type);
    solution->add(solution, correction, /*interior_only*/ false);
    return;
} // improveCycle

void
FACPreconditioner::freeCycleVectors()
{
    for (auto* vectors : { &d_residual_vectors, &d_rhs_vectors, &d_correction_vectors })
    {
        for (auto& vector : *vectors)
        {
            if (vector)
            {
                free_vector_components(*vector);
            }
        }
        vectors->clear();
    }
    return;
} // freeCycleVectors

void
FACPreconditioner::allocateCycleScratchData(const SAMRAIVectorReal<NDIM, double>& solution,
                                            const SAMRAIVectorReal<NDIM, double>& rhs)
{
    // The FAC preconditioner requires no scratch data on a single level.
    if (d_coarsest_ln == d_finest_ln)
    {
        return;
    }
    if (d_num_pre_sweeps > 0)
    {
        for (int ln = d_coarsest_ln + 1; ln <= d_finest_ln; ++ln)
        {
            if (!d_residual_vectors[ln])
            {
                d_residual_vectors[ln] =
                    allocate_range_vector(rhs, d_object_name + "::residual::level_" + std::to_string(ln), ln);
            }
        }
    }
    if (d_cycle_type == W_CYCLE || d_cycle_type == F_CYCLE)
    {
        for (int ln = d_coarsest_ln; ln < d_finest_ln; ++ln)
        {
            const std::string suffix = "::level_" + std::to_string(ln);
            if (!d_rhs_vectors[ln])
            {
                d_rhs_vectors[ln] = allocate_range_vector(rhs, d_object_name + "::rhs" + suffix, ln);
            }
            if (!d_correction_vectors[ln])
            {
                d_correction_vectors[ln] = allocate_range_vector(solution, d_object_name + "::correction" + suffix, ln);
            }
        }
    }
    return;
} // allocateCycleScratchData

void
FACPreconditioner::getFromInput(tbox::Pointer<tbox::Database> db)
{
    if (!db) return;
    if (db->keyExists("cycle_type")) setMGCycleType(string_to_enum<MGCycleType>(db->getString("cycle_type")));
    if (db->keyExists("num_pre_sweeps")) setNumPreSmoothingSweeps(db->getInteger("num_pre_sweeps"));
    if (db->keyExists("num_post_sweeps")) setNumPostSmoothingSweeps(db->getInteger("num_post_sweeps"));
    if (db->keyExists("enable_logging")) setLoggingEnabled(db->getBool("enable_logging"));
    return;
} // getFromInput

//////////////////////////////////////////////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
