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

#include <ibamr/INSStaggeredHierarchyIntegrator.h>
#include <ibamr/INSStaggeredVelocityBcCoef.h>
#include <ibamr/INSVCStaggeredNonConservativeHierarchyIntegrator.h>
#include <ibamr/INSVCStaggeredVelocityBcCoef.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/CartSideRobinPhysBdryOp.h>
#include <ibtk/ExtendedRobinBcCoefStrategy.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/muParserCartGridFunction.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <ArrayData.h>
#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CellVariable.h>
#include <LoadBalancer.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <StandardTagAndInitialize.h>

#include <cmath>
#include <iomanip>
#include <memory>
#include <string>
#include <vector>

#include "../tests.h"

#include <ibamr/app_namespaces.h>

// A boundary condition object that passes the data of another one through and reports that they depend on the target
// patch data.
class TargetDependentBoundaryConditionCoefficients : public ExtendedRobinBcCoefStrategy
{
public:
    explicit TargetDependentBoundaryConditionCoefficients(RobinBcCoefStrategy<NDIM>* bc_coef) : d_bc_coef(bc_coef)
    {
    }

    void setBcCoefs(Pointer<ArrayData<NDIM, double>>& acoef_data,
                    Pointer<ArrayData<NDIM, double>>& bcoef_data,
                    Pointer<ArrayData<NDIM, double>>& gcoef_data,
                    const Pointer<hier::Variable<NDIM>>& variable,
                    const Patch<NDIM>& patch,
                    const BoundaryBox<NDIM>& bdry_box,
                    double fill_time) const override
    {
        d_bc_coef->setBcCoefs(acoef_data, bcoef_data, gcoef_data, variable, patch, bdry_box, fill_time);
    }

    IntVector<NDIM> numberOfExtensionsFillable() const override
    {
        return d_bc_coef->numberOfExtensionsFillable();
    }

    bool dependsOnTargetPatchData(const Patch<NDIM>& /*patch*/,
                                  const BoundaryBox<NDIM>& /*bdry_box*/,
                                  double /*fill_time*/) const override
    {
        return true;
    }

private:
    RobinBcCoefStrategy<NDIM>* const d_bc_coef;
};

// Check that the accumulation of the ghost values is the transpose of the fill, (f, E u) = (E^T f, u), with E the fill
// with homogeneous conditions. If the boundary data depend on the velocity, as for TRACTION conditions on the
// tangential component, the accumulation is an error.
static void
check_traction_velocity_transpose(Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
                                  Pointer<INSHierarchyIntegrator> ins_integrator,
                                  const int u_idx,
                                  const int ghost_cell_width)
{
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const Pointer<hier::Variable<NDIM>> u_var = ins_integrator->getVelocityVariable();
    const IntVector<NDIM> ghost_width(ghost_cell_width);
    const int f_idx = var_db->registerClonedPatchDataIndex(u_var, u_idx);
    const std::vector<RobinBcCoefStrategy<NDIM>*>& U_bc_coefs = ins_integrator->getVelocityBoundaryConditions();
    CartSideRobinPhysBdryOp homogeneous_bdry_op(u_idx, U_bc_coefs, /*homogeneous_bc*/ true);
    const double fill_time = ins_integrator->getIntegratorTime();

    double f_dot_Eu = 0.0;
    double ETf_dot_u = 0.0;
    for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
        if (level->getNumberOfPatches() != 1)
        {
            TBOX_ERROR("this test requires one patch per level\n"
                       << "  set largest_patch_size in the input so that each level has one patch\n");
        }
        level->allocatePatchData(u_idx, fill_time);
        level->allocatePatchData(f_idx, fill_time);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            Pointer<SideData<NDIM, double>> u_data = patch->getPatchData(u_idx);
            Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_idx);
            // Call fcn(axis, i, is_interior) for each side index i of the patch data.
            const auto for_each_side = [&](const auto& fcn)
            {
                for (unsigned int axis = 0; axis < NDIM; ++axis)
                {
                    const Box<NDIM> side_box = SideGeometry<NDIM>::toSideBox(patch_box, axis);
                    for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(u_data->getGhostBox(), axis)); b; b++)
                    {
                        fcn(axis, b(), side_box.contains(b()));
                    }
                }
            };

            // Set u in the interior and f everywhere. A first fill zeroes the prescribed boundary values of u. Then
            // zero the ghost values, so that the second fill depends only on the interior values.
            for_each_side(
                [&](const unsigned int axis, const hier::Index<NDIM>& i, const bool is_interior)
                {
                    double phase = 0.5 * axis;
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        phase += (0.7 + 0.6 * d) * i(d);
                    }
                    u_data->getArrayData(axis)(i, 0) = is_interior ? std::sin(phase) : 0.0;
                    f_data->getArrayData(axis)(i, 0) = std::cos(phase);
                });
            homogeneous_bdry_op.setPatchDataIndex(u_idx);
            homogeneous_bdry_op.setPhysicalBoundaryConditions(*patch, fill_time, ghost_width);
            for_each_side(
                [&](const unsigned int axis, const hier::Index<NDIM>& i, const bool is_interior)
                {
                    if (!is_interior)
                    {
                        u_data->getArrayData(axis)(i, 0) = 0.0;
                    }
                });
            homogeneous_bdry_op.setPhysicalBoundaryConditions(*patch, fill_time, ghost_width);
            for_each_side([&](const unsigned int axis, const hier::Index<NDIM>& i, const bool /*is_interior*/)
                          { f_dot_Eu += f_data->getArrayData(axis)(i, 0) * u_data->getArrayData(axis)(i, 0); });
            homogeneous_bdry_op.setPatchDataIndex(f_idx);
            homogeneous_bdry_op.accumulateFromPhysicalBoundaryData(*patch, fill_time, ghost_width);
            for_each_side(
                [&](const unsigned int axis, const hier::Index<NDIM>& i, const bool is_interior)
                {
                    if (is_interior)
                    {
                        ETf_dot_u += f_data->getArrayData(axis)(i, 0) * u_data->getArrayData(axis)(i, 0);
                    }
                });
        }
        level->deallocatePatchData(u_idx);
        level->deallocatePatchData(f_idx);
    }

    if (!std::isfinite(f_dot_Eu) || !(std::abs(f_dot_Eu - ETf_dot_u) <= 1.0e-12 * std::abs(f_dot_Eu)))
    {
        TBOX_ERROR("(f, E u) = " << f_dot_Eu << " and (E^T f, u) = " << ETf_dot_u << " differ\n");
    }
    pout << std::setprecision(10) << std::fixed << "(f, E u)   = " << f_dot_Eu << '\n'
         << "(E^T f, u) = " << ETf_dot_u << '\n';
    return;
} // check_traction_velocity_transpose

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    // A case that ends with the expected error records its message in the output.
    Pointer<Logger::Appender> abort_append(new TestAppender());
    Logger::getInstance()->setAbortAppender(abort_append);
    // SAMRAI warnings contain source file paths, which differ between builds.
    Logger::getInstance()->setWarning(false);

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "INS.log");

        // integrator_type = "STAGGERED" selects the constant-coefficient integrator.
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        const Pointer<Database> test_db = input_db->keyExists("test") ? input_db->getDatabase("test") : nullptr;
        const bool staggered =
            test_db && test_db->getStringWithDefault("integrator_type", "VC_STAGGERED") == "STAGGERED";
        Pointer<INSHierarchyIntegrator> ins_integrator;
        if (staggered)
        {
            ins_integrator = new INSStaggeredHierarchyIntegrator(
                "INSStaggeredHierarchyIntegrator",
                app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        }
        else
        {
            ins_integrator = new INSVCStaggeredNonConservativeHierarchyIntegrator(
                "INSVCStaggeredNonConservativeHierarchyIntegrator",
                app_initializer->getComponentDatabase("INSVCStaggeredNonConservativeHierarchyIntegrator"));
        }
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

        // nested_target_dependent = TRUE wraps each boundary condition object in one whose data depend on the target
        // patch data.
        const bool nested_target_dependent = test_db && test_db->getBoolWithDefault("nested_target_dependent", false);
        std::vector<std::unique_ptr<RobinBcCoefStrategy<NDIM>>> bc_coef_storage;
        std::vector<RobinBcCoefStrategy<NDIM>*> u_bc_coefs(NDIM);
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            bc_coef_storage.push_back(std::make_unique<muParserRobinBcCoefs>(
                "u_bc_coefs_" + std::to_string(d),
                app_initializer->getComponentDatabase("VelocityBcCoefs_" + std::to_string(d)),
                grid_geometry));
            if (nested_target_dependent)
            {
                bc_coef_storage.push_back(
                    std::make_unique<TargetDependentBoundaryConditionCoefficients>(bc_coef_storage.back().get()));
            }
            u_bc_coefs[d] = bc_coef_storage.back().get();
        }
        ins_integrator->registerPhysicalBoundaryConditions(u_bc_coefs);

        // The variable-coefficient integrator requires the density or the viscosity to be a field.
        if (!staggered)
        {
            Pointer<INSVCStaggeredHierarchyIntegrator> vc_integrator = ins_integrator;
            Pointer<CellVariable<NDIM, double>> rho_var = new CellVariable<NDIM, double>("rho");
            Pointer<CartGridFunction> rho_fcn = new muParserCartGridFunction(
                "rho_fcn", app_initializer->getComponentDatabase("DensityFunction"), grid_geometry);
            vc_integrator->registerMassDensityVariable(rho_var);
            vc_integrator->registerMassDensityInitialConditions(rho_fcn);
        }

        const int ghost_width = 3;
        ins_integrator->initializeHierarchyIntegrator(patch_hierarchy, gridding_algorithm);
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        const int u_idx = var_db->registerVariableAndContext(ins_integrator->getVelocityVariable(),
                                                             var_db->getContext("traction_velocity_bc"),
                                                             IntVector<NDIM>(ghost_width));
        ins_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);

        // Configure the integrator's velocity boundary condition objects, as it does at the start of a time step.
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            RobinBcCoefStrategy<NDIM>* const U_bc_coef = ins_integrator->getVelocityBoundaryConditions()[d];
            if (auto p_U_bc_coef = dynamic_cast<INSStaggeredVelocityBcCoef*>(U_bc_coef))
            {
                p_U_bc_coef->setStokesSpecifications(ins_integrator->getStokesSpecifications());
                p_U_bc_coef->setPhysicalBcCoefs(u_bc_coefs);
                p_U_bc_coef->setSolutionTime(ins_integrator->getIntegratorTime());
            }
            else
            {
                auto p_VC_U_bc_coef = dynamic_cast<INSVCStaggeredVelocityBcCoef*>(U_bc_coef);
                p_VC_U_bc_coef->setStokesSpecifications(ins_integrator->getStokesSpecifications());
                p_VC_U_bc_coef->setPhysicalBcCoefs(u_bc_coefs);
                p_VC_U_bc_coef->setSolutionTime(ins_integrator->getIntegratorTime());
            }
        }
        check_traction_velocity_transpose(patch_hierarchy, ins_integrator, u_idx, ghost_width);
    }
} // main
