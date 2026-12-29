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

#include <ibamr/INSVCStaggeredNonConservativeHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/muParserCartGridFunction.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CellData.h>
#include <EdgeData.h>
#include <EdgeGeometry.h>
#include <LoadBalancer.h>
#include <NodeData.h>
#include <NodeGeometry.h>
#include <StandardTagAndInitialize.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "../tests.h"

#include <ibamr/app_namespaces.h>

// Check that the integrator sets a positive viscosity for the linear operators in the ghost cells outside the physical
// boundaries and at the nodes (two spatial dimensions) or edges (three spatial dimensions). The cases have boundary
// data far below the viscosity in the domain, or no viscosity boundary conditions. On request, also check the ghost
// cells of the finest level that lie in the domain and outside the level, which the integrator fills by interpolation
// from the next coarser level. Only values that the integrator sets are checked.
int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    Logger::getInstance()->setAbortAppender(new TestAppender());

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "INS.log");
        Pointer<Database> test_db = app_initializer->getInputDatabase()->getDatabase("test");
        // A warning prints the absolute path of its source file, which an output must not contain.
        if (test_db->getBoolWithDefault("suppress_warnings", false)) Logger::getInstance()->setWarning(false);
        Pointer<INSVCStaggeredHierarchyIntegrator> ins_integrator =
            new INSVCStaggeredNonConservativeHierarchyIntegrator(
                "INSVCStaggeredNonConservativeHierarchyIntegrator",
                app_initializer->getComponentDatabase("INSVCStaggeredNonConservativeHierarchyIntegrator"));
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

        std::vector<std::unique_ptr<muParserRobinBcCoefs>> u_bc_coef_owners(NDIM);
        std::vector<RobinBcCoefStrategy<NDIM>*> u_bc_coefs(NDIM);
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            u_bc_coef_owners[d] = std::make_unique<muParserRobinBcCoefs>(
                "u_bc_coefs_" + std::to_string(d),
                app_initializer->getComponentDatabase("VelocityBcCoefs_" + std::to_string(d)),
                grid_geometry);
            u_bc_coefs[d] = u_bc_coef_owners[d].get();
        }
        ins_integrator->registerPhysicalBoundaryConditions(u_bc_coefs);

        Pointer<CellVariable<NDIM, double>> mu_var = new CellVariable<NDIM, double>("mu");
        Pointer<CartGridFunction> mu_fcn = new muParserCartGridFunction(
            "mu_fcn", app_initializer->getComponentDatabase("ViscosityFunction"), grid_geometry);
        ins_integrator->registerViscosityVariable(mu_var);
        ins_integrator->registerViscosityInitialConditions(mu_fcn);
        ins_integrator->registerResetFluidViscosityFcn(&callSetFluidPropertyCallbackFunction,
                                                       static_cast<void*>(mu_fcn.getPointer()));
        std::unique_ptr<muParserRobinBcCoefs> mu_bc_coef;
        if (test_db->getBoolWithDefault("register_viscosity_boundary_conditions", true))
        {
            mu_bc_coef = std::make_unique<muParserRobinBcCoefs>(
                "mu_bc_coef", app_initializer->getComponentDatabase("ViscosityBoundaryConditions"), grid_geometry);
            ins_integrator->registerViscosityBoundaryConditions(mu_bc_coef.get());
        }

        ins_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);
        const double current_time = ins_integrator->getIntegratorTime();
        ins_integrator->preprocessIntegrateHierarchy(
            current_time, current_time + ins_integrator->getMaximumTimeStepSize(), 1);

        // Find the smallest value, or NaN if any value is NaN. A value that is not positive is a failure.
        const double nan = std::numeric_limits<double>::quiet_NaN();
        double min_cell = std::numeric_limits<double>::max(), min_node = std::numeric_limits<double>::max();
        const auto update_min = [&](double& minimum, const double value)
        { minimum = std::isnan(value) ? nan : (std::isnan(minimum) ? minimum : std::min(minimum, value)); };
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(0);
        const Box<NDIM> domain_box = patch_hierarchy->getGridGeometry()->getPhysicalDomain()[0];
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<CellData<NDIM, double>> cell_data =
                patch->getPatchData(ins_integrator->getLinearOperatorMuPatchDataIndex());
            for (Box<NDIM>::Iterator b(cell_data->getGhostBox()); b; b++)
            {
                update_min(min_cell, (*cell_data)(CellIndex<NDIM>(b())));
            }
            const Box<NDIM> patch_ghost_box = Box<NDIM>::grow(patch->getBox(), 1);
#if (NDIM == 2)
            Pointer<NodeData<NDIM, double>> mu_data =
                patch->getPatchData(ins_integrator->getInterpolatedLinearOperatorMuPatchDataIndex());
            const Box<NDIM> set_box = NodeGeometry<NDIM>::toNodeBox(patch_ghost_box);
            const Box<NDIM> domain_set_box = NodeGeometry<NDIM>::toNodeBox(domain_box);
            for (Box<NDIM>::Iterator b(mu_data->getGhostBox()); b; b++)
            {
                if (set_box.contains(b()) || domain_set_box.contains(b()))
                {
                    update_min(min_node, (*mu_data)(NodeIndex<NDIM>(b(), NodeIndex<NDIM>::LowerLeft)));
                }
            }
#elif (NDIM == 3)
            Pointer<EdgeData<NDIM, double>> mu_data =
                patch->getPatchData(ins_integrator->getInterpolatedLinearOperatorMuPatchDataIndex());
            for (int axis = 0; axis < NDIM; ++axis)
            {
                const Box<NDIM> set_box = EdgeGeometry<NDIM>::toEdgeBox(patch_ghost_box, axis);
                const Box<NDIM> domain_set_box = EdgeGeometry<NDIM>::toEdgeBox(domain_box, axis);
                const ArrayData<NDIM, double>& array = mu_data->getArrayData(axis);
                for (Box<NDIM>::Iterator b(array.getBox()); b; b++)
                {
                    if (set_box.contains(b()) || domain_set_box.contains(b()))
                    {
                        update_min(min_node, array(b(), 0));
                    }
                }
            }
#endif
        }
#if (NDIM == 2)
        const char* const node_name = "nodes";
#elif (NDIM == 3)
        const char* const node_name = "edges";
#endif
        pout << std::setprecision(6) << "smallest viscosity in the cells, including ghost cells = " << min_cell << '\n'
             << "smallest viscosity at the " << node_name << ", including ghost " << node_name << " = " << min_node
             << '\n';

        // Find the smallest value in the coarse-fine ghost cells of the finest level.
        double min_coarse_fine = std::numeric_limits<double>::max();
        const bool print_coarse_fine = test_db->getBoolWithDefault("print_smallest_coarse_fine_ghost_viscosity", false);
        if (print_coarse_fine)
        {
            const int finest_ln = patch_hierarchy->getFinestLevelNumber();
            Pointer<PatchLevel<NDIM>> fine_level = patch_hierarchy->getPatchLevel(finest_ln);
            BoxArray<NDIM> domain = grid_geometry->getPhysicalDomain();
            domain.refine(fine_level->getRatio());
            const BoxArray<NDIM>& fine_boxes = fine_level->getBoxes();
            for (PatchLevel<NDIM>::Iterator p(fine_level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = fine_level->getPatch(p());
                Pointer<CellData<NDIM, double>> cell_data =
                    patch->getPatchData(ins_integrator->getLinearOperatorMuPatchDataIndex());
                for (Box<NDIM>::Iterator b(cell_data->getGhostBox()); b; b++)
                {
                    if (domain.contains(b()) && !fine_boxes.contains(b()))
                    {
                        update_min(min_coarse_fine, (*cell_data)(CellIndex<NDIM>(b())));
                    }
                }
            }
            pout << "smallest viscosity in the coarse-fine ghost cells of the finest level = " << min_coarse_fine
                 << '\n';
        }
        if (!(min_cell > 0.0) || !(min_node > 0.0) || !(min_coarse_fine > 0.0))
        {
            TBOX_ERROR("the viscosity is not positive everywhere\n");
        }
    }
} // main
