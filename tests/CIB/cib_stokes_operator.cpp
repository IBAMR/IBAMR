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

#include <ibamr/CIBMethod.h>
#include <ibamr/CIBStaggeredStokesOperator.h>
#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IBStandardInitializer.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>
#include <ibamr/StaggeredStokesOperator.h>
#include <ibamr/StaggeredStokesPhysicalBoundaryHelper.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/HierarchyMathOps.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/LDataManager.h>
#include <ibtk/LMesh.h>
#include <ibtk/LNode.h>
#include <ibtk/PETScSAMRAIVectorReal.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <LoadBalancer.h>
#include <PoissonSpecifications.h>
#include <SAMRAIVectorReal.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>

#include "../tests.h"

#include <ibamr/app_namespaces.h>

// Prescribe the velocity of the center of mass of the structure, which the CIB method requires.
static void
constrained_com_velocity(double /*data_time*/, Eigen::Vector3d& U_com, Eigen::Vector3d& W_com, void* /*ctx*/)
{
    U_com.setZero();
    W_com.setZero();
    U_com[0] = 1.0;
    return;
} // constrained_com_velocity

// Check that the velocity and pressure components of the homogeneous CIB Stokes operator equal those of
// StaggeredStokesOperator when the constraint force and the rigid body velocity are zero. The two operators have the
// same coefficients, boundary conditions, boundary helper, and boundary interpolation type. At a TRACTION boundary the
// velocity components include the viscous part of the normal stress condition.
static void
check_stokes_components(Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
                        Pointer<INSStaggeredHierarchyIntegrator> navier_stokes_integrator,
                        Pointer<IBHierarchyIntegrator> time_integrator,
                        Pointer<CIBMethod> ib_method_ops,
                        const vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs,
                        Pointer<Database> stokes_op_db,
                        const bool use_bc_helper)
{
    const int coarsest_ln = 0;
    const int finest_ln = patch_hierarchy->getFinestLevelNumber();
    Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(finest_ln);
    const double current_time = time_integrator->getIntegratorTime();
    const double new_time = current_time + time_integrator->getMaximumTimeStepSize();
    const double dt = new_time - current_time;

    // The operators, configured alike.
    Pointer<CIBStaggeredStokesOperator> A = new CIBStaggeredStokesOperator(
        "CIBStaggeredStokesOperator", ib_method_ops, /*homogeneous_bc*/ true, stokes_op_db);
    A->setInterpScaleFactor(1.0);
    A->setSpreadScaleFactor(1.0);
    A->setRegularizeMobilityFactor(0.0);
    A->setNormalizeSpreadForce(false);
    Pointer<StaggeredStokesOperator> S =
        new StaggeredStokesOperator("StaggeredStokesOperator", /*homogeneous_bc*/ true, stokes_op_db);
    const StokesSpecifications* problem_coefs = navier_stokes_integrator->getStokesSpecifications();
    PoissonSpecifications U_problem_coefs("U_problem_coefs");
    U_problem_coefs.setCConstant(problem_coefs->getRho() / dt + problem_coefs->getLambda());
    U_problem_coefs.setDConstant(-problem_coefs->getMu());
    Pointer<StaggeredStokesPhysicalBoundaryHelper> bc_helper = new StaggeredStokesPhysicalBoundaryHelper();
    bc_helper->cacheBcCoefData(u_bc_coefs, new_time, patch_hierarchy);
    for (StaggeredStokesOperator* op : { static_cast<StaggeredStokesOperator*>(A.getPointer()), S.getPointer() })
    {
        op->setVelocityPoissonSpecifications(U_problem_coefs);
        op->setPhysicalBcCoefs(navier_stokes_integrator->getVelocityBoundaryConditions(),
                               navier_stokes_integrator->getPressureBoundaryConditions());
        if (use_bc_helper) op->setPhysicalBoundaryHelper(bc_helper);
        op->setSolutionTime(new_time);
        op->setTimeInterval(current_time, new_time);
    }

    // Eulerian vectors with the ghost cell width that the IB operators require.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> ctx = var_db->getContext("check_stokes_components");
    Pointer<hier::Variable<NDIM>> u_var = navier_stokes_integrator->getVelocityVariable();
    Pointer<hier::Variable<NDIM>> p_var = navier_stokes_integrator->getPressureVariable();
    const int u_idx = var_db->registerVariableAndContext(u_var, ctx, ib_method_ops->getMinimumGhostCellWidth());
    const int p_idx = var_db->registerVariableAndContext(p_var, ctx, IntVector<NDIM>(1));
    const int A_u_idx = var_db->registerClonedPatchDataIndex(u_var, u_idx);
    const int A_p_idx = var_db->registerClonedPatchDataIndex(p_var, p_idx);
    const int S_u_idx = var_db->registerClonedPatchDataIndex(u_var, u_idx);
    const int S_p_idx = var_db->registerClonedPatchDataIndex(p_var, p_idx);
    Pointer<HierarchyMathOps> hier_math_ops = navier_stokes_integrator->getHierarchyMathOps();
    const int wgt_sc_idx = hier_math_ops->getSideWeightPatchDescriptorIndex();
    const int wgt_cc_idx = hier_math_ops->getCellWeightPatchDescriptorIndex();
    auto make_vector = [&](const std::string& name, const int vel_idx, const int pres_idx)
    {
        Pointer<SAMRAIVectorReal<NDIM, double>> v =
            new SAMRAIVectorReal<NDIM, double>(name, patch_hierarchy, coarsest_ln, finest_ln);
        v->addComponent(u_var, vel_idx, wgt_sc_idx);
        v->addComponent(p_var, pres_idx, wgt_cc_idx);
        v->allocateVectorData(current_time);
        v->setToScalar(0.0);
        return v;
    };
    Pointer<SAMRAIVectorReal<NDIM, double>> x = make_vector("x", u_idx, p_idx);
    Pointer<SAMRAIVectorReal<NDIM, double>> y_A = make_vector("y_A", A_u_idx, A_p_idx);
    Pointer<SAMRAIVectorReal<NDIM, double>> y_S = make_vector("y_S", S_u_idx, S_p_idx);
    A->initializeOperatorState(*x, *y_A);
    S->initializeOperatorState(*x, *y_S);

    // Zero constraint force and rigid body velocity, combined as the CIB solver combines them.
    Vec L_ref, U_ref;
    ib_method_ops->getConstraintForce(&L_ref, current_time);
    ib_method_ops->getFreeRigidVelocities(&U_ref, current_time);
    Vec L, U, V, F;
    VecDuplicate(L_ref, &L);
    VecDuplicate(U_ref, &U);
    VecDuplicate(L, &V);
    VecDuplicate(U, &F);
    VecSet(L, 0.0);
    VecSet(U, 0.0);
    Vec u_p = PETScSAMRAIVectorReal::createPETScVector(x);
    Vec g_f = PETScSAMRAIVectorReal::createPETScVector(y_A);
    std::vector<Vec> vx = { u_p, L, U };
    std::vector<Vec> vy = { g_f, V, F };
    Vec mv_x, mv_y;
    VecCreateNest(PETSC_COMM_WORLD, 3, nullptr, vx.data(), &mv_x);
    VecCreateNest(PETSC_COMM_WORLD, 3, nullptr, vy.data(), &mv_y);

    // An arbitrary velocity and pressure that depend only on position.
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const Box<NDIM>& patch_box = patch->getBox();
        Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
        const double* const x_lower = pgeom->getXLower();
        const double* const dx = pgeom->getDx();
        Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_idx);
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch_box, axis)); b; b++)
            {
                double phase = 1.7 * axis;
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    const double X = x_lower[d] + dx[d] * (b()(d) - patch_box.lower(d) + (d == axis ? 0.0 : 0.5));
                    phase += (3.1 + 2.2 * d) * X;
                }
                u_data->getArrayData(axis)(b(), 0) = std::sin(phase);
            }
        }
        Pointer<CellData<NDIM, double>> p_data = patch->getPatchData(p_idx);
        for (Box<NDIM>::Iterator b(patch_box); b; b++)
        {
            double phase = 0.4;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                const double X = x_lower[d] + dx[d] * (b()(d) - patch_box.lower(d) + 0.5);
                phase += (1.3 + 0.9 * d) * X;
            }
            (*p_data)(b()) = std::cos(phase);
        }
    }

    A->apply(mv_x, mv_y);
    S->apply(*x, *y_S);

    // Compare the components on the sides and cells of the patches.
    double u_max = 0.0, u_diff_max = 0.0, p_max = 0.0, p_diff_max = 0.0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const Box<NDIM>& patch_box = patch->getBox();
        Pointer<SideData<NDIM, double>> A_u_data = patch->getPatchData(A_u_idx);
        Pointer<SideData<NDIM, double>> S_u_data = patch->getPatchData(S_u_idx);
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch_box, axis)); b; b++)
            {
                const double A_u = A_u_data->getArrayData(axis)(b(), 0);
                const double S_u = S_u_data->getArrayData(axis)(b(), 0);
                u_max = std::max(u_max, std::abs(S_u));
                u_diff_max = std::max(u_diff_max, std::abs(A_u - S_u));
            }
        }
        Pointer<CellData<NDIM, double>> A_p_data = patch->getPatchData(A_p_idx);
        Pointer<CellData<NDIM, double>> S_p_data = patch->getPatchData(S_p_idx);
        for (Box<NDIM>::Iterator b(patch_box); b; b++)
        {
            p_max = std::max(p_max, std::abs((*S_p_data)(b())));
            p_diff_max = std::max(p_diff_max, std::abs((*A_p_data)(b()) - (*S_p_data)(b())));
        }
    }
    u_max = IBTK_MPI::maxReduction(u_max);
    u_diff_max = IBTK_MPI::maxReduction(u_diff_max);
    p_max = IBTK_MPI::maxReduction(p_max);
    p_diff_max = IBTK_MPI::maxReduction(p_diff_max);
    if (u_diff_max > 1.0e-12 * u_max || p_diff_max > 1.0e-12 * p_max)
    {
        TBOX_ERROR("the components of the CIB Stokes operator differ from those of StaggeredStokesOperator:\n"
                   << "  velocity: max norm " << u_max << ", max difference " << u_diff_max << "\n"
                   << "  pressure: max norm " << p_max << ", max difference " << p_diff_max << "\n");
    }
    pout << std::setprecision(10) << "max norm of the velocity components = " << u_max << '\n'
         << "max norm of the pressure components = " << p_max << '\n'
         << "the components of the two operators agree to a relative tolerance of 1e-12\n";

    // Cleanup.
    A->deallocateOperatorState();
    S->deallocateOperatorState();
    VecDestroy(&mv_x);
    VecDestroy(&mv_y);
    PETScSAMRAIVectorReal::destroyPETScVector(u_p);
    PETScSAMRAIVectorReal::destroyPETScVector(g_f);
    VecDestroy(&L);
    VecDestroy(&U);
    VecDestroy(&V);
    VecDestroy(&F);
    x->deallocateVectorData();
    y_A->deallocateVectorData();
    y_S->deallocateVectorData();
    return;
} // check_stokes_components

// Check that the coupling operators of the homogeneous CIB Stokes operator are adjoint: (L, J u) = (S L, u) for
// constraint force L, velocity u, interpolation J, and spreading S, with each face counted once and weighted by the
// cell volume, or by half of it on a physical boundary. The operator scales J by -beta and S by -gamma.
static void
check_coupling_adjoint(Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
                       Pointer<INSStaggeredHierarchyIntegrator> navier_stokes_integrator,
                       Pointer<IBHierarchyIntegrator> time_integrator,
                       Pointer<CIBMethod> ib_method_ops,
                       const vector<RobinBcCoefStrategy<NDIM>*>& u_bc_coefs)
{
    // The Eulerian inner product is taken over the finest level, because the hierarchy has a single level.
    const int coarsest_ln = 0;
    const int finest_ln = patch_hierarchy->getFinestLevelNumber();
    Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(finest_ln);
    const double current_time = time_integrator->getIntegratorTime();
    const double new_time = current_time + time_integrator->getMaximumTimeStepSize();
    const double dt = new_time - current_time;

    // Configure the operator as CIBStaggeredStokesSolver does, but with
    // homogeneous boundary conditions and non-unit scale factors.
    const double scale_interp = 2.0;
    const double scale_spread = 0.5;
    Pointer<CIBStaggeredStokesOperator> A =
        new CIBStaggeredStokesOperator("CIBStaggeredStokesOperator", ib_method_ops, /*homogeneous_bc*/ true);
    A->setInterpScaleFactor(scale_interp);
    A->setSpreadScaleFactor(scale_spread);
    A->setRegularizeMobilityFactor(0.0);
    A->setNormalizeSpreadForce(false);
    const StokesSpecifications* problem_coefs = navier_stokes_integrator->getStokesSpecifications();
    PoissonSpecifications U_problem_coefs("U_problem_coefs");
    U_problem_coefs.setCConstant(problem_coefs->getRho() / dt + problem_coefs->getLambda());
    U_problem_coefs.setDConstant(-problem_coefs->getMu());
    A->setVelocityPoissonSpecifications(U_problem_coefs);
    A->setPhysicalBcCoefs(navier_stokes_integrator->getVelocityBoundaryConditions(),
                          navier_stokes_integrator->getPressureBoundaryConditions());
    Pointer<StaggeredStokesPhysicalBoundaryHelper> bc_helper = new StaggeredStokesPhysicalBoundaryHelper();
    bc_helper->cacheBcCoefData(u_bc_coefs, new_time, patch_hierarchy);
    A->setPhysicalBoundaryHelper(bc_helper);
    A->setSolutionTime(new_time);
    A->setTimeInterval(current_time, new_time);

    // Eulerian vectors with the ghost cell width that the IB operators require.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> ctx = var_db->getContext("check_coupling_adjoint");
    Pointer<hier::Variable<NDIM>> u_var = navier_stokes_integrator->getVelocityVariable();
    Pointer<hier::Variable<NDIM>> p_var = navier_stokes_integrator->getPressureVariable();
    const int u_idx = var_db->registerVariableAndContext(u_var, ctx, ib_method_ops->getMinimumGhostCellWidth());
    const int p_idx = var_db->registerVariableAndContext(p_var, ctx, IntVector<NDIM>(1));
    const int A_u_idx = var_db->registerClonedPatchDataIndex(u_var, u_idx);
    const int A_p_idx = var_db->registerClonedPatchDataIndex(p_var, p_idx);
    const int u_save_idx = var_db->registerClonedPatchDataIndex(u_var, u_idx);
    Pointer<HierarchyMathOps> hier_math_ops = navier_stokes_integrator->getHierarchyMathOps();
    const int wgt_sc_idx = hier_math_ops->getSideWeightPatchDescriptorIndex();
    const int wgt_cc_idx = hier_math_ops->getCellWeightPatchDescriptorIndex();
    Pointer<SAMRAIVectorReal<NDIM, double>> x =
        new SAMRAIVectorReal<NDIM, double>("x", patch_hierarchy, coarsest_ln, finest_ln);
    x->addComponent(u_var, u_idx, wgt_sc_idx);
    x->addComponent(p_var, p_idx, wgt_cc_idx);
    Pointer<SAMRAIVectorReal<NDIM, double>> y =
        new SAMRAIVectorReal<NDIM, double>("y", patch_hierarchy, coarsest_ln, finest_ln);
    y->addComponent(u_var, A_u_idx, wgt_sc_idx);
    y->addComponent(p_var, A_p_idx, wgt_cc_idx);
    x->allocateVectorData(current_time);
    y->allocateVectorData(current_time);
    x->setToScalar(0.0);
    y->setToScalar(0.0);
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        patch_hierarchy->getPatchLevel(ln)->allocatePatchData(u_save_idx, current_time);
    }
    A->initializeOperatorState(*x, *y);

    // Rigid body vectors, combined as the solver combines them.
    Vec L_ref, U_ref;
    ib_method_ops->getConstraintForce(&L_ref, current_time);
    ib_method_ops->getFreeRigidVelocities(&U_ref, current_time);
    Vec L, U, V, F;
    VecDuplicate(L_ref, &L);
    VecDuplicate(U_ref, &U);
    VecDuplicate(L, &V);
    VecDuplicate(U, &F);
    VecSet(L, 0.0);
    VecSet(U, 0.0);
    Vec u_p = PETScSAMRAIVectorReal::createPETScVector(x);
    Vec g_f = PETScSAMRAIVectorReal::createPETScVector(y);
    std::vector<Vec> vx = { u_p, L, U };
    std::vector<Vec> vy = { g_f, V, F };
    Vec mv_x, mv_y;
    VecCreateNest(PETSC_COMM_WORLD, 3, nullptr, vx.data(), &mv_x);
    VecCreateNest(PETSC_COMM_WORLD, 3, nullptr, vy.data(), &mv_y);

    // Set an arbitrary velocity that depends only on position, with zero
    // values on the Dirichlet boundary faces.
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const Box<NDIM>& patch_box = patch->getBox();
        Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
        const double* const x_lower = pgeom->getXLower();
        const double* const dx = pgeom->getDx();
        Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_save_idx);
        u_data->fillAll(0.0);
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch_box, axis)); b; b++)
            {
                double phase = 1.7 * axis;
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    const double X = x_lower[d] + dx[d] * (b()(d) - patch_box.lower(d) + (d == axis ? 0.0 : 0.5));
                    phase += (3.1 + 2.2 * d) * X;
                }
                u_data->getArrayData(axis)(b(), 0) = std::sin(phase);
            }
        }
    }
    bc_helper->copyDataAtDirichletBoundaries(u_save_idx, A_u_idx);

    // Constraint row of A [u; 0; 0]: V = -beta J u.
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_idx);
        Pointer<SideData<NDIM, double>> u_save_data = patch->getPatchData(u_save_idx);
        u_data->copy(*u_save_data);
    }
    A->apply(mv_x, mv_y);
    Vec Ju;
    VecDuplicate(V, &Ju);
    VecCopy(V, Ju);
    VecScale(Ju, -1.0 / scale_interp);

    // Momentum row of A [0; L; 0]: A_u = -gamma S L, with an arbitrary
    // constraint force that depends only on the Lagrangian index.
    x->setToScalar(0.0);
    LDataManager* l_data_manager = ib_method_ops->getLDataManager();
    {
        double* L_array;
        VecGetArray(L, &L_array);
        for (const auto& node : l_data_manager->getLMesh(finest_ln)->getLocalNodes())
        {
            const int lag_idx = node->getLagrangianIndex();
            const int petsc_idx = node->getLocalPETScIndex();
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                L_array[petsc_idx * NDIM + d] = std::cos(1.3 * lag_idx + 0.7 * d + 0.2);
            }
        }
        VecRestoreArray(L, &L_array);
    }
    A->apply(mv_x, mv_y);
    double L_dot_Ju = 0.0;
    VecDot(L, Ju, &L_dot_Ju);
    double SL_dot_u = 0.0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const Box<NDIM>& patch_box = patch->getBox();
        Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
        const double* const dx = pgeom->getDx();
        double cell_volume = 1.0;
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            cell_volume *= dx[d];
        }
        Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_save_idx);
        Pointer<SideData<NDIM, double>> A_u_data = patch->getPatchData(A_u_idx);
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch_box, axis)); b; b++)
            {
                // Faces on the boundary of a patch that are not on a physical
                // boundary are shared with another patch.
                const bool on_lower_face = b()(axis) == patch_box.lower(axis);
                const bool on_upper_face = b()(axis) == patch_box.upper(axis) + 1;
                const bool shared = (on_lower_face && !pgeom->getTouchesRegularBoundary(axis, 0)) ||
                                    (on_upper_face && !pgeom->getTouchesRegularBoundary(axis, 1));
                // The momentum equation of a face on a physical boundary has half the control volume of a cell. The
                // velocity is zero at the faces where the normal velocity is prescribed.
                const bool physical = (on_lower_face && pgeom->getTouchesRegularBoundary(axis, 0)) ||
                                      (on_upper_face && pgeom->getTouchesRegularBoundary(axis, 1));
                const double weight = (shared || physical) ? 0.5 * cell_volume : cell_volume;
                SL_dot_u -= weight * A_u_data->getArrayData(axis)(b(), 0) * u_data->getArrayData(axis)(b(), 0);
            }
        }
    }
    SL_dot_u = IBTK_MPI::sumReduction(SL_dot_u) / scale_spread;

    if (!IBTK::rel_equal_eps(L_dot_Ju, SL_dot_u, 1.0e-12))
    {
        TBOX_ERROR("(L, J u) = " << L_dot_Ju << " and (S L, u) = " << SL_dot_u << " differ\n");
    }
    pout << "patches on the level = " << level->getNumberOfPatches() << '\n';
    pout << std::setprecision(12) << "(L, J u) = " << L_dot_Ju << '\n' << "(S L, u) = " << SL_dot_u << '\n';

    // Cleanup.
    A->deallocateOperatorState();
    VecDestroy(&Ju);
    VecDestroy(&mv_x);
    VecDestroy(&mv_y);
    PETScSAMRAIVectorReal::destroyPETScVector(u_p);
    PETScSAMRAIVectorReal::destroyPETScVector(g_f);
    VecDestroy(&L);
    VecDestroy(&U);
    VecDestroy(&V);
    VecDestroy(&F);
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        patch_hierarchy->getPatchLevel(ln)->deallocatePatchData(u_save_idx);
    }
    x->deallocateVectorData();
    y->deallocateVectorData();
    return;
} // check_coupling_adjoint

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

#ifndef IBTK_HAVE_SILO
    // Suppress warnings caused by running without Silo.
    SAMRAI::tbox::Logger::getInstance()->setWarning(false);
#endif

    // The structure mesh file named in the input file must exist in the current working directory. Copy it there,
    // because tests run in temporary directories.
    if (IBTK_MPI::getRank() == 0)
    {
        std::ifstream plate_vertex_stream(SOURCE_DIR "/plate2d.vertex");
        std::ofstream plate_vertex_cwd("plate2d.vertex");
        plate_vertex_cwd << plate_vertex_stream.rdbuf();
    }

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "CIB.log");
        // Write abort messages without file names or line numbers.
        Logger::getInstance()->setAbortAppender(new TestAppender());
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        Pointer<Database> test_db =
            input_db->keyExists("test") ? input_db->getDatabase("test") : Pointer<Database>(nullptr);
        const bool use_bc_helper = test_db ? test_db->getBoolWithDefault("use_bc_helper", true) : true;

        Pointer<INSStaggeredHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<CIBMethod> ib_method_ops = new CIBMethod(
            "CIBMethod", app_initializer->getComponentDatabase("CIBMethod"), input_db->getInteger("num_structures"));
        Pointer<IBHierarchyIntegrator> time_integrator =
            new IBExplicitHierarchyIntegrator("IBHierarchyIntegrator",
                                              app_initializer->getComponentDatabase("IBHierarchyIntegrator"),
                                              ib_method_ops,
                                              navier_stokes_integrator);
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<StandardTagAndInitialize<NDIM>> error_detector =
            new StandardTagAndInitialize<NDIM>("StandardTagAndInitialize",
                                               time_integrator,
                                               app_initializer->getComponentDatabase("StandardTagAndInitialize"));
        Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
        Pointer<LoadBalancer<NDIM>> load_balancer =
            new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
        Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
            new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                        app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                        error_detector,
                                        box_generator,
                                        load_balancer);
        Pointer<IBStandardInitializer> ib_initializer = new IBStandardInitializer(
            "IBStandardInitializer", app_initializer->getComponentDatabase("IBStandardInitializer"));
        ib_method_ops->registerLInitStrategy(ib_initializer);

        // Specify structure kinematics
        FreeRigidDOFVector plate_free_dofs;
        plate_free_dofs << 0, 0, 0;
        ib_method_ops->setSolveRigidBodyVelocity(0, plate_free_dofs);

        ib_method_ops->registerConstrainedVelocityFunction(nullptr, &constrained_com_velocity, nullptr, 0);

        vector<RobinBcCoefStrategy<NDIM>*> u_bc_coefs(NDIM);
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            u_bc_coefs[d] =
                new muParserRobinBcCoefs("u_bc_coefs_" + std::to_string(d),
                                         app_initializer->getComponentDatabase("VelocityBcCoefs_" + std::to_string(d)),
                                         grid_geometry);
        }
        navier_stokes_integrator->registerPhysicalBoundaryConditions(u_bc_coefs);

        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);
        ib_method_ops->setVelocityPhysBdryOp(time_integrator->getVelocityPhysBdryOp());

        // Regrid first, as advanceHierarchy() does at the initial time, to set up the Lagrangian indices in ghost
        // cells. Preprocessing then sets up the boundary conditions and the Lagrangian data of the time step.
        time_integrator->regridHierarchy();
        const double current_time = time_integrator->getIntegratorTime();
        time_integrator->preprocessIntegrateHierarchy(
            current_time, current_time + time_integrator->getMaximumTimeStepSize(), 1);

        check_stokes_components(patch_hierarchy,
                                navier_stokes_integrator,
                                time_integrator,
                                ib_method_ops,
                                u_bc_coefs,
                                app_initializer->getComponentDatabase("StokesOperator"),
                                use_bc_helper);
        check_coupling_adjoint(patch_hierarchy, navier_stokes_integrator, time_integrator, ib_method_ops, u_bc_coefs);

        for (unsigned int d = 0; d < NDIM; ++d)
        {
            delete u_bc_coefs[d];
        }
    }
} // main
