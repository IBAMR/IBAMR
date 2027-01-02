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

#include <ibamr/IBHydrodynamicForceEvaluator.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <LoadBalancer.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <cmath>
#include <iomanip>
#include <memory>
#include <string>
#include <vector>

#include <ibamr/app_namespaces.h>

// Check the force that IBHydrodynamicForceEvaluator computes on a control volume with a face on a TRACTION boundary.
// The velocity is u = (a x, -a y) and the pressure is p = p0 + c x. The viscous stress is constant, so the integral of
// the stress over the surface of a control volume V is the integral of -grad p over V, (-c |V|, 0). With rho = 0 the
// momentum terms vanish, and this is the exact force. All stencils are exact for this flow.
int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "IB.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        Pointer<INSStaggeredHierarchyIntegrator> ins_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<StandardTagAndInitialize<NDIM>> error_detector =
            new StandardTagAndInitialize<NDIM>("StandardTagAndInitialize",
                                               ins_integrator,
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

        std::vector<std::unique_ptr<muParserRobinBcCoefs>> u_bc_coef_owners;
        std::vector<RobinBcCoefStrategy<NDIM>*> u_bc_coefs;
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            u_bc_coef_owners.push_back(std::make_unique<muParserRobinBcCoefs>(
                "u_bc_coefs_" + std::to_string(d),
                app_initializer->getComponentDatabase("VelocityBcCoefs_" + std::to_string(d)),
                grid_geometry));
            u_bc_coefs.push_back(u_bc_coef_owners.back().get());
        }
        ins_integrator->registerPhysicalBoundaryConditions(u_bc_coefs);

        ins_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);

        // Start a time step. Until the integrator sets up its solvers in preprocessIntegrateHierarchy(), its boundary
        // condition objects give homogeneous conditions.
        const double current_time = ins_integrator->getIntegratorTime();
        const double dt = ins_integrator->getMaximumTimeStepSize();
        ins_integrator->preprocessIntegrateHierarchy(current_time, current_time + dt, 1);

        // Set the velocity and the pressure of the integrator.
        Pointer<Database> test_db = input_db->getDatabase("test");
        const double a = test_db->getDouble("A");
        const double p0 = test_db->getDouble("P0");
        const double c = test_db->getDouble("C");
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        const int u_idx = var_db->mapVariableAndContextToIndex(ins_integrator->getVelocityVariable(),
                                                               ins_integrator->getCurrentContext());
        const int p_idx = var_db->mapVariableAndContextToIndex(ins_integrator->getPressureVariable(),
                                                               ins_integrator->getCurrentContext());
        for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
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
                        const double X = x_lower[axis] + dx[axis] * (b()(axis) - patch_box.lower(axis));
                        u_data->getArrayData(axis)(b(), 0) = (axis == 0 ? a : -a) * X;
                    }
                }
                Pointer<CellData<NDIM, double>> p_data = patch->getPatchData(p_idx);
                for (Box<NDIM>::Iterator b(patch_box); b; b++)
                {
                    const double X = x_lower[0] + dx[0] * (b()(0) - patch_box.lower(0) + 0.5);
                    (*p_data)(b()) = p0 + c * X;
                }
            }
        }

        // The control volume has its upper x face on the TRACTION boundary. It does not move, and the structure has no
        // momentum.
        const double mu = ins_integrator->getStokesSpecifications()->getMu();
        IBHydrodynamicForceEvaluator force_evaluator(
            "IBHydrodynamicForceEvaluator", /*rho*/ 0.0, mu, /*current_time*/ 0.0, /*register_for_restart*/ false);
        IBTK::Vector3d box_X_lower = IBTK::Vector3d::Zero(), box_X_upper = IBTK::Vector3d::Zero();
        test_db->getDoubleArray("CV_X_LOWER", box_X_lower.data(), NDIM);
        test_db->getDoubleArray("CV_X_UPPER", box_X_upper.data(), NDIM);
        force_evaluator.registerStructure(box_X_lower, box_X_upper, patch_hierarchy);
        force_evaluator.updateStructureDomain(IBTK::Vector3d::Zero(), dt, patch_hierarchy);
        force_evaluator.updateStructureMomentum(IBTK::Vector3d::Zero(), IBTK::Vector3d::Zero());
        force_evaluator.computeHydrodynamicForce(u_idx,
                                                 p_idx,
                                                 /*f_idx*/ -1,
                                                 patch_hierarchy,
                                                 dt,
                                                 ins_integrator->getVelocityBoundaryConditions(),
                                                 ins_integrator->getPressureBoundaryConditions());

        // The tolerance is relative to the force of each part of the stress on the faces of the control volume.
        const IBTK::Vector3d& F = force_evaluator.getHydrodynamicForceObject(0).F_new;
        double perimeter = 0.0, volume = 1.0;
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            perimeter += 2.0 * (box_X_upper[d] - box_X_lower[d]);
            volume *= box_X_upper[d] - box_X_lower[d];
        }
        const double tol = 1.0e-12 * (std::abs(p0) + std::abs(c) + 2.0 * mu * std::abs(a)) * perimeter;
        const double F_x_exact = -c * volume;
        pout << std::setprecision(10) << "F_x = " << F[0] << ", exact " << F_x_exact << '\n';
        if (std::abs(F[0] - F_x_exact) > tol || std::abs(F[1]) > tol)
        {
            TBOX_ERROR("the force on the control volume is (" << F[0] << ", " << F[1] << "), but it should be ("
                                                              << F_x_exact << ", 0)\n");
        }
        pout << "the force on the control volume equals the exact force to within " << tol << '\n';
    }
} // main
