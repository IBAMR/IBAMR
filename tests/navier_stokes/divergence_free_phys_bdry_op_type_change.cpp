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

#include <ibamr/INSHierarchyIntegrator.h>
#include <ibamr/INSStaggeredDivergenceFreePhysBdryOp.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <LoadBalancer.h>
#include <SideData.h>
#include <StandardTagAndInitialize.h>

#include <array>
#include <cmath>
#include <iomanip>
#include <memory>
#include <string>
#include <vector>

#include <ibamr/app_namespaces.h>

// Fill the ghost values at the time t1, fill at the time t2, at which the boundary conditions have other types, and
// fill at t1 and t2 again. Check that every fill is bitwise equal to that of a new operator that makes only that fill,
// whose types and values are those of its time.
static void
check_type_change(Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
                  INSHierarchyIntegrator* ins_integrator,
                  const double t1,
                  const double t2,
                  const int fill_ghost_width,
                  const int u_idx)
{
    INSStaggeredDivergenceFreePhysBdryOp bdry_op(ins_integrator, /*homogeneous_bc*/ false);
    INSStaggeredDivergenceFreePhysBdryOp new_bdry_op_t1(ins_integrator, /*homogeneous_bc*/ false);
    INSStaggeredDivergenceFreePhysBdryOp new_bdry_op_t2(ins_integrator, /*homogeneous_bc*/ false);
    bdry_op.initializeOperatorState(invalid_index);
    new_bdry_op_t1.initializeOperatorState(invalid_index);
    new_bdry_op_t2.initializeOperatorState(invalid_index);
    bdry_op.setPatchDataIndex(u_idx);
    new_bdry_op_t1.setPatchDataIndex(u_idx);
    new_bdry_op_t2.setPatchDataIndex(u_idx);
    int num_values = 0, num_different = 0, num_other_fills = 0, num_changed = 0;
    for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
        level->allocatePatchData(u_idx, t1);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_idx);
            const auto fill = [&](INSStaggeredDivergenceFreePhysBdryOp& op, const double time)
            {
                for (unsigned int axis = 0; axis < NDIM; ++axis)
                {
                    for (Box<NDIM>::Iterator b(u_data->getArrayData(axis).getBox()); b; b++)
                    {
                        double phase = 4.1 * axis;
                        for (unsigned int d = 0; d < NDIM; ++d)
                        {
                            phase += (12.9898 + 30.0 * d) * b()(d);
                        }
                        u_data->getArrayData(axis)(b(), 0) = std::sin(phase);
                    }
                }
                op.setPhysicalBoundaryConditions(*patch, time, IntVector<NDIM>(fill_ghost_width));
                std::vector<double> values;
                for (unsigned int axis = 0; axis < NDIM; ++axis)
                {
                    for (Box<NDIM>::Iterator b(u_data->getArrayData(axis).getBox()); b; b++)
                    {
                        values.push_back(u_data->getArrayData(axis)(b(), 0));
                    }
                }
                return values;
            };
            fill(bdry_op, t1);
            const std::vector<double> values_t2 = fill(bdry_op, t2);
            const std::vector<double> again_values_t1 = fill(bdry_op, t1);
            const std::vector<double> again_values_t2 = fill(bdry_op, t2);
            const std::vector<double> new_values_t1 = fill(new_bdry_op_t1, t1);
            const std::vector<double> new_values_t2 = fill(new_bdry_op_t2, t2);
            for (std::size_t n = 0; n < values_t2.size(); ++n)
            {
                const auto same = [](const double a, const double b)
                { return (std::isnan(a) && std::isnan(b)) || a == b; };
                ++num_values;
                num_different += same(values_t2[n], new_values_t2[n]) ? 0 : 1;
                num_other_fills += same(again_values_t1[n], new_values_t1[n]) ? 0 : 1;
                num_other_fills += same(again_values_t2[n], new_values_t2[n]) ? 0 : 1;
                num_changed += same(new_values_t1[n], new_values_t2[n]) ? 0 : 1;
            }
        }
        level->deallocatePatchData(u_idx);
    }
    num_values = IBTK_MPI::sumReduction(num_values);
    num_different = IBTK_MPI::sumReduction(num_different);
    num_other_fills = IBTK_MPI::sumReduction(num_other_fills);
    num_changed = IBTK_MPI::sumReduction(num_changed);
    if (num_different != 0 || num_other_fills != 0 || num_changed == 0)
    {
        TBOX_ERROR("check_type_change():\n"
                   << "  " << num_different << " values at t2 differ from those of a new operator\n"
                   << "  " << num_other_fills << " values of the other fills differ from those of a new "
                   << "operator\n"
                   << "  " << num_changed << " values differ between t1 and t2\n"
                   << "  the first two counts must be zero\n"
                   << "  the third count must be positive\n");
    }
    pout << "values at t2 that differ from a new operator = " << num_different << " of " << num_values << '\n'
         << "values that change from t1 to t2 = " << num_changed << '\n';
    return;
} // check_type_change

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "INS.log");
        Pointer<Database> test_db = app_initializer->getInputDatabase()->getDatabase("test");

        Pointer<INSHierarchyIntegrator> ins_integrator = new INSStaggeredHierarchyIntegrator(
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

        // The filled velocity has ghost width extension_ghost_width.
        const int extension_ghost_width = test_db->getInteger("extension_ghost_width");
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        const Pointer<Variable<NDIM>> u_var = ins_integrator->getVelocityVariable();
        const int u_idx = var_db->registerVariableAndContext(
            u_var, var_db->getContext("divergence_free_extension"), IntVector<NDIM>(extension_ghost_width));

        ins_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);
        check_type_change(patch_hierarchy,
                          ins_integrator,
                          test_db->getDouble("t1"),
                          test_db->getDouble("t2"),
                          extension_ghost_width,
                          u_idx);
    }
} // main
