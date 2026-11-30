// ---------------------------------------------------------------------
//
// Copyright (c) 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

// Set-up of the Stokes FAC preconditioner shared by the stokes_fac_restriction and stokes_fac_sweep_ghost_values tests.

#ifndef included_ibamr_stokes_fac_tests_h
#define included_ibamr_stokes_fac_tests_h

#include <ibamr/StaggeredStokesFACPreconditioner.h>
#include <ibamr/StaggeredStokesFACPreconditionerStrategy.h>
#include <ibamr/StaggeredStokesPhysicalBoundaryHelper.h>

#include <tbox/Database.h>
#include <tbox/Pointer.h>

#include <PatchHierarchy.h>
#include <PoissonSpecifications.h>
#include <RobinBcCoefStrategy.h>
#include <SAMRAIVectorReal.h>

#include <memory>
#include <vector>

#include <ibamr/app_namespaces.h>

namespace stokes_fac_tests
{
// The Stokes FAC preconditioner with the strategy fac_op and the database fac_db for the operator with C = 1 and
// D = -1, the velocity conditions u_bc_coefs, and the pressure conditions p_bc_coef, initialized on x_vec and f_vec.
inline std::unique_ptr<StaggeredStokesFACPreconditioner>
make_stokes_fac_preconditioner(Pointer<StaggeredStokesFACPreconditionerStrategy> fac_op,
                               Pointer<Database> fac_db,
                               const std::vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
                               RobinBcCoefStrategy<NDIM>* const p_bc_coef,
                               Pointer<PatchHierarchy<NDIM>> hierarchy,
                               const SAMRAIVectorReal<NDIM, double>& x_vec,
                               const SAMRAIVectorReal<NDIM, double>& f_vec)
{
    auto fac = std::make_unique<StaggeredStokesFACPreconditioner>("fac", fac_op, fac_db, "fac_");
    PoissonSpecifications poisson_spec("poisson_spec");
    poisson_spec.setCConstant(1.0);
    poisson_spec.setDConstant(-1.0);
    fac->setVelocityPoissonSpecifications(poisson_spec);
    fac->setComponentsHaveNullSpace(false, true);
    fac->setPhysicalBcCoefs(u_bc_coefs, p_bc_coef);
    Pointer<StaggeredStokesPhysicalBoundaryHelper> bc_helper = new StaggeredStokesPhysicalBoundaryHelper();
    bc_helper->cacheBcCoefData(u_bc_coefs, 0.0, hierarchy);
    fac->setPhysicalBoundaryHelper(bc_helper);
    fac->setTimeInterval(0.0, 1.0);
    fac->setSolutionTime(1.0);
    fac->initializeSolverState(x_vec, f_vec);
    return fac;
} // make_stokes_fac_preconditioner
} // namespace stokes_fac_tests

#endif // included_ibamr_stokes_fac_tests_h
