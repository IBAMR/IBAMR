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

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/PoissonUtilities.h>
#include <ibtk/VCSCViscousPETScLevelSolver.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <tbox/Database.h>

#include <CartesianPatchGeometry.h>
#include <CoarseFineBoundary.h>
#if (NDIM == 2)
#include <NodeData.h>
#include <NodeGeometry.h>
#include <NodeVariable.h>
#elif (NDIM == 3)
#include <EdgeData.h>
#include <EdgeGeometry.h>
#include <EdgeVariable.h>
#endif
#include <LocationIndexRobinBcCoefs.h>
#include <PoissonSpecifications.h>
#include <SAMRAIVectorReal.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideVariable.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <memory>
#include <string>
#include <vector>

#include "../tests.h"

#include <ibtk/app_namespaces.h>

// Solve a side-centered viscous system with variable viscosity on the finest level of a hierarchy. The solver
// reproduces the constant solution only if the correction at coarse-fine boundaries is exact and each identity row has
// its boundary value on the right-hand side. With solution = "LINEAR", the exact solution is x + 2 y in every
// component, which the solver also reproduces if the coarse-fine correction is exact for quadratic ghost values.
int
main(int argc, char* argv[])
{
    IBTKInit init(argc, argv, MPI_COMM_WORLD);
    Pointer<AppInitializer> app = new AppInitializer(argc, argv, "output");
    Pointer<Database> input_db = app->getInputDatabase();
    const auto hierarchy_data = setup_hierarchy<NDIM>(app);
    Pointer<PatchHierarchy<NDIM>> hierarchy = std::get<0>(hierarchy_data);
    const int ln = hierarchy->getFinestLevelNumber();
    Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
    const bool dirichlet = input_db->getString("bc_type") == "DIRICHLET";
    const bool linear = input_db->getStringWithDefault("solution", "CONSTANT") == "LINEAR";
    // The exact value at the side i of the patch: axis + 1, or x + 2 y.
    const auto exact_value = [linear](Pointer<Patch<NDIM>> patch, const SideIndex<NDIM>& i)
    {
        Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
        double x[NDIM];
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            x[d] = pgeom->getXLower()[d] +
                   (i(d) - patch->getBox().lower(d) + (d == static_cast<unsigned int>(i.getAxis()) ? 0.0 : 0.5)) *
                       pgeom->getDx()[d];
        }
        return linear ? x[0] + 2.0 * x[1] : i.getAxis() + 1.0;
    };

    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> context = var_db->getContext("vc_viscous_level_solver_boundary");
    Pointer<SideVariable<NDIM, double>> u_var = new SideVariable<NDIM, double>("u");
    Pointer<SideVariable<NDIM, double>> f_var = new SideVariable<NDIM, double>("f");
    const int u_idx = var_db->registerVariableAndContext(u_var, context, IntVector<NDIM>(1));
    const int f_idx = var_db->registerVariableAndContext(f_var, context, IntVector<NDIM>(0));
    level->allocatePatchData(u_idx);
    level->allocatePatchData(f_idx);

    // The viscosity is a positive linear function of position.
#if (NDIM == 2)
    Pointer<NodeVariable<NDIM, double>> mu_var = new NodeVariable<NDIM, double>("mu");
#elif (NDIM == 3)
    Pointer<EdgeVariable<NDIM, double>> mu_var = new EdgeVariable<NDIM, double>("mu");
#endif
    const int mu_idx = var_db->registerVariableAndContext(mu_var, context, IntVector<NDIM>(1));
    level->allocatePatchData(mu_idx);
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
        const double* const x_lower = pgeom->getXLower();
        const double* const dx = pgeom->getDx();
        const Box<NDIM>& patch_box = patch->getBox();
        const Box<NDIM> ghost_box = Box<NDIM>::grow(patch_box, IntVector<NDIM>(1));
#if (NDIM == 2)
        Pointer<NodeData<NDIM, double>> mu_data = patch->getPatchData(mu_idx);
        for (Box<NDIM>::Iterator b(NodeGeometry<NDIM>::toNodeBox(ghost_box)); b; b++)
        {
            double mu = 1.0;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                mu += 0.4 / (d + 1.0) * (x_lower[d] + (b()(d) - patch_box.lower(d)) * dx[d]);
            }
            (*mu_data)(NodeIndex<NDIM>(b(), NodeIndex<NDIM>::LowerLeft)) = mu;
        }
#elif (NDIM == 3)
        Pointer<EdgeData<NDIM, double>> mu_data = patch->getPatchData(mu_idx);
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            for (Box<NDIM>::Iterator b(EdgeGeometry<NDIM>::toEdgeBox(ghost_box, axis)); b; b++)
            {
                double mu = 1.0;
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    mu += 0.4 / (d + 1.0) *
                          (x_lower[d] + (b()(d) - patch_box.lower(d) + (d == axis ? 0.5 : 0.0)) * dx[d]);
                }
                (*mu_data)(EdgeIndex<NDIM>(b(), axis, EdgeIndex<NDIM>::LowerLeft)) = mu;
            }
        }
#endif
    }
    PoissonSpecifications poisson_spec("poisson_spec");
    poisson_spec.setCZero();
    poisson_spec.setDPatchDataId(mu_idx);

    std::vector<std::unique_ptr<LocationIndexRobinBcCoefs<NDIM>>> bc_storage;
    std::vector<RobinBcCoefStrategy<NDIM>*> bc_coefs(NDIM, nullptr);
    std::unique_ptr<muParserRobinBcCoefs> linear_bc;
    if (linear)
    {
        linear_bc = std::make_unique<muParserRobinBcCoefs>(
            "linear_bc", input_db->getDatabase("LinearBcCoefs"), hierarchy->getGridGeometry());
    }
    for (int axis = 0; axis < NDIM; ++axis)
    {
        bc_storage.push_back(std::make_unique<LocationIndexRobinBcCoefs<NDIM>>("bc_coef", nullptr));
        for (int face = 0; face < 2 * NDIM; ++face)
        {
            if (linear)
            {
                continue;
            }
            if (dirichlet)
            {
                bc_storage.back()->setBoundaryValue(face, axis + 1.0);
            }
            else
            {
                bc_storage.back()->setBoundarySlope(face, 0.0);
            }
        }
        bc_coefs[axis] = linear ? static_cast<RobinBcCoefStrategy<NDIM>*>(linear_bc.get()) : bc_storage.back().get();
    }

    // The exact solution is axis + 1 in each component, or x + 2 y. The initial guess is zero, with exact ghost values.
    // The right-hand side equals the boundary data at Dirichlet sides on the physical boundary. Elsewhere it is zero,
    // or, for x + 2 y, the constant div(mu (grad u + (grad u)^T)) = sum_j (d mu / d x_j) (g_i + g_j) with g = (1, 2,
    // 0).
    std::array<double, NDIM> rhs{};
    if (linear)
    {
        const std::array<double, 3> g = { 1.0, 2.0, 0.0 };
        for (unsigned int i = 0; i < NDIM; ++i)
        {
            for (unsigned int j = 0; j < NDIM; ++j)
            {
                rhs[i] += 0.4 / (j + 1.0) * (g[i] + g[j]);
            }
        }
    }
    const Box<NDIM>& domain_box = level->getPhysicalDomain()[0];
    const IntVector<NDIM>& periodic_shift = hierarchy->getGridGeometry()->getPeriodicShift();
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_idx);
        Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_idx);
        f_data->fillAll(0.0);
        for (int axis = 0; axis < NDIM; ++axis)
        {
            f_data->getArrayData(axis).fillAll(rhs[axis]);
            for (Box<NDIM>::Iterator b(u_data->getArrayData(axis).getBox()); b; b++)
            {
                const SideIndex<NDIM> i(b(), axis, SideIndex<NDIM>::Lower);
                (*u_data)(i) = exact_value(patch, i);
            }
            const Box<NDIM> domain_side_box = SideGeometry<NDIM>::toSideBox(domain_box, axis);
            for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch->getBox(), axis)); b; b++)
            {
                const SideIndex<NDIM> i(b(), axis, SideIndex<NDIM>::Lower);
                (*u_data)(i) = 0.0;
                const bool at_boundary = periodic_shift(axis) == 0 && (b()(axis) == domain_side_box.lower(axis) ||
                                                                       b()(axis) == domain_side_box.upper(axis));
                if (dirichlet && at_boundary)
                {
                    (*f_data)(i) = exact_value(patch, i);
                }
            }
        }
    }

    // The correction of the right-hand side at the coarse-fine boundary, for a right-hand side without ghost cells.
    CoarseFineBoundary<NDIM> cf_boundary(*hierarchy, ln, IntVector<NDIM>(1));
    double correction_l1 = 0.0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_idx);
        const SAMRAI::tbox::Array<BoundaryBox<NDIM>>& type_1_cf_bdry =
            cf_boundary.getBoundaries(patch->getPatchNumber(), 1);
        const SAMRAI::tbox::Array<BoundaryBox<NDIM>>& type_2_cf_bdry =
            cf_boundary.getBoundaries(patch->getPatchNumber(), 2);
        SideData<NDIM, double> correction(patch->getBox(), 1, IntVector<NDIM>(0));
        correction.fillAll(0.0);
        PoissonUtilities::adjustVCSCViscousOpRHSAtCoarseFineBoundary(
            correction, *u_data, patch, poisson_spec, 1.0, type_1_cf_bdry, type_2_cf_bdry, bc_coefs, 0.0);
        for (int axis = 0; axis < NDIM; ++axis)
        {
            for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch->getBox(), axis)); b; b++)
            {
                correction_l1 += std::abs(correction(SideIndex<NDIM>(b(), axis, SideIndex<NDIM>::Lower)));
            }
        }
    }
    correction_l1 = IBTK_MPI::sumReduction(correction_l1);

    VCSCViscousPETScLevelSolver solver("solver", input_db->getDatabase("solver_db"), "solver_");
    solver.setPoissonSpecifications(poisson_spec);
    // An arithmetic average of the linear viscosity is exact, so the discrete operator reproduces x + 2 y exactly.
    if (linear) solver.setViscosityInterpolationType(VC_AVERAGE_INTERP);
    solver.setPhysicalBcCoefs(bc_coefs);
    solver.setHomogeneousBc(false);
    SAMRAIVectorReal<NDIM, double> u("u", hierarchy, ln, ln), f("f", hierarchy, ln, ln);
    u.addComponent(u_var, u_idx);
    f.addComponent(f_var, f_idx);
    solver.initializeSolverState(u, f);
    const bool converged = solver.solveSystem(u, f);
    solver.deallocateSolverState();
    if (!converged)
    {
        TBOX_ERROR("The solver did not converge.\n");
    }

    double error = 0.0;
    bool solution_is_finite = true;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_idx);
        for (int axis = 0; axis < NDIM; ++axis)
        {
            for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch->getBox(), axis)); b; b++)
            {
                const SideIndex<NDIM> i(b(), axis, SideIndex<NDIM>::Lower);
                const double difference = std::abs((*u_data)(i)-exact_value(patch, i));
                solution_is_finite = solution_is_finite && std::isfinite(difference);
                error = std::max(error, difference);
            }
        }
    }
    error = IBTK_MPI::maxReduction(error);
    if (!solution_is_finite)
    {
        TBOX_ERROR("The solution is not finite.\n");
    }
    if (!(error < 1.0e-9))
    {
        TBOX_ERROR("The error of the solution is " << error << ".\n");
    }

    plog << "number_of_patches = " << level->getNumberOfPatches() << '\n';
    if (ln > 0)
    {
        plog << "correction_l1 = " << correction_l1 << '\n';
    }
    if (linear)
    {
        plog << std::fixed << std::setprecision(10) << "largest error = " << error << '\n';
    }
    return 0;
}
