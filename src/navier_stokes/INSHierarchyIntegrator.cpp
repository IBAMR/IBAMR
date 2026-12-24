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

#include <ibamr/AdvDiffHierarchyIntegrator.h>
#include <ibamr/ConvectiveOperator.h>
#include <ibamr/INSHierarchyIntegrator.h>
#include <ibamr/INSIntermediateVelocityBcCoef.h>
#include <ibamr/INSProjectionBcCoef.h>
#include <ibamr/StaggeredStokesSolver.h>
#include <ibamr/StokesSpecifications.h>
#include <ibamr/ibamr_enums.h>
#include <ibamr/private/ins_staggered_traction_stencil.h>
#include <ibamr/private/solver_input_utilities.h>

#include <ibtk/CartGridFunction.h>
#include <ibtk/CartGridFunctionSet.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/HierarchyIntegrator.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/PoissonSolver.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/Array.h>
#include <tbox/Database.h>
#include <tbox/MathUtilities.h>
#include <tbox/MemoryDatabase.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>
#include <tbox/RestartManager.h>
#include <tbox/Utilities.h>

#include <BoundaryBox.h>
#include <CellData.h>
#include <FaceVariable.h>
#include <HierarchyCellDataOpsReal.h>
#include <IntVector.h>
#include <LocationIndexRobinBcCoefs.h>
#include <MultiblockDataTranslator.h>
#include <Patch.h>
#include <PatchData.h>
#include <PatchGeometry.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <RobinBcCoefStrategy.h>
#include <SAMRAIVectorReal.h>
#include <SideData.h>
#include <Variable.h>

#include <algorithm>
#include <limits>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Version of INSHierarchyIntegrator restart file data.
static const int INS_HIERARCHY_INTEGRATOR_VERSION = 4;

// Set the velocity stored in component 0 of vec to the unit vector in direction k.
void
set_unit_velocity(const Pointer<PatchHierarchy<NDIM>>& hierarchy,
                  const Pointer<SAMRAIVectorReal<NDIM, double>>& vec,
                  const unsigned int k)
{
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<PatchData<NDIM>> data = patch->getPatchData(vec->getComponentDescriptorIndex(0));
            Pointer<SideData<NDIM, double>> sc_data = data;
            Pointer<CellData<NDIM, double>> cc_data = data;
            if (sc_data)
            {
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    sc_data->getArrayData(d).fillAll(d == k ? 1.0 : 0.0);
                }
            }
            else if (cc_data)
            {
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    cc_data->fill(d == k ? 1.0 : 0.0, d);
                }
            }
            else
            {
                TBOX_ERROR("set_unit_velocity():\n"
                           << "  the velocity must be side-centered or cell-centered\n");
            }
        }
    }
}
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

INSHierarchyIntegrator::~INSHierarchyIntegrator()
{
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        delete d_U_star_bc_coefs[d];
        d_U_star_bc_coefs[d] = nullptr;
    }
    for (const auto& nul_vec : d_nul_vecs)
    {
        if (nul_vec) free_vector_components(*nul_vec);
    }
    for (const auto& U_nul_vec : d_U_nul_vecs)
    {
        if (U_nul_vec) free_vector_components(*U_nul_vec);
    }
    return;
} // ~INSHierarchyIntegrator

TimeSteppingType
INSHierarchyIntegrator::getViscousTimeSteppingType() const
{
    return d_viscous_time_stepping_type;
} // getViscousTimeSteppingType

double
INSHierarchyIntegrator::getPressureTime(const double current_time, const double new_time) const
{
    return current_time + 0.5 * (new_time - current_time);
} // getPressureTime

TimeSteppingType
INSHierarchyIntegrator::getConvectiveTimeSteppingType() const
{
    return d_convective_time_stepping_type;
} // getConvectiveTimeSteppingType

TimeSteppingType
INSHierarchyIntegrator::getInitialConvectiveTimeSteppingType() const
{
    return d_init_convective_time_stepping_type;
} // getInitialConvectiveTimeSteppingType

void
INSHierarchyIntegrator::registerAdvDiffHierarchyIntegrator(Pointer<AdvDiffHierarchyIntegrator> adv_diff_hier_integrator)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(adv_diff_hier_integrator);
    // Bad things happen if the same integrator is registered twice.
    auto pointer_compare = [adv_diff_hier_integrator](Pointer<AdvDiffHierarchyIntegrator> integrator) -> bool
    { return adv_diff_hier_integrator.getPointer() == integrator.getPointer(); };
    TBOX_ASSERT(std::find_if(d_adv_diff_hier_integrators.begin(), d_adv_diff_hier_integrators.end(), pointer_compare) ==
                d_adv_diff_hier_integrators.end());
#endif
    d_adv_diff_hier_integrators.push_back(adv_diff_hier_integrator);
    registerChildHierarchyIntegrator(adv_diff_hier_integrator);
    adv_diff_hier_integrator->registerAdvectionVelocity(d_U_adv_diff_var);
    adv_diff_hier_integrator->setAdvectionVelocityIsDivergenceFree(d_U_adv_diff_var, !d_Q_fcn);
    return;
} // registerAdvDiffHierarchyIntegrator

void
INSHierarchyIntegrator::setStokesSpecifications(StokesSpecifications problem_coefs)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
#endif
    d_problem_coefs = problem_coefs;
    return;
} // setStokesSpecifications

const StokesSpecifications*
INSHierarchyIntegrator::getStokesSpecifications() const
{
    return &d_problem_coefs;
} // getStokesSpecifications

void
INSHierarchyIntegrator::registerPhysicalBoundaryConditions(const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
    TBOX_ASSERT(bc_coefs.size() == NDIM);
#endif
    if (d_uses_traction_ghost_cell_width)
    {
        TBOX_ERROR(d_object_name << "::registerPhysicalBoundaryConditions():\n"
                                 << "  the conditions must be registered before usesTractionGhostCellWidth() decides "
                                    "the ghost cell width of the velocity from them\n");
    }
    d_bc_coefs = bc_coefs;
    setSolverPhysicalBcCoefs(SolverPhysicalBcCoefs::REGISTERED);
    return;
} // registerPhysicalBoundaryConditions

const std::vector<RobinBcCoefStrategy<NDIM>*>&
INSHierarchyIntegrator::getVelocityBoundaryConditions() const
{
    return d_U_bc_coefs;
} // getVelocityBoundaryConditions

const std::vector<RobinBcCoefStrategy<NDIM>*>&
INSHierarchyIntegrator::getRegisteredVelocityBoundaryConditions() const
{
    return d_bc_coefs;
} // getRegisteredVelocityBoundaryConditions

TractionBcType
INSHierarchyIntegrator::getTractionBcType() const
{
    return d_traction_bc_type;
} // getTractionBcType

void
INSHierarchyIntegrator::preprocessIntegrateHierarchy(const double current_time,
                                                     const double new_time,
                                                     const int num_cycles)
{
    HierarchyIntegrator::preprocessIntegrateHierarchy(current_time, new_time, num_cycles);

    // With one ghost cell, the coarse-fine fills of a TRACTION boundary with b != 0 lack the second layer, and the IB
    // methods would interpolate NaN velocities at IB points next to that boundary that have moved out of their patch
    // since the last regrid. The coarsest-level patches cover every side of the domain, so the processes together
    // check all of it.
    if (!d_uses_traction_ghost_cell_width || *d_uses_traction_ghost_cell_width || d_traction_bc_type != TRACTION)
    {
        return;
    }
    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(0);
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        Pointer<PatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
        if (!pgeom->getTouchesRegularBoundary()) continue;
        const Array<BoundaryBox<NDIM>>& bdry_boxes = pgeom->getCodimensionBoundaries(1);
        for (int k = 0; k < bdry_boxes.size(); ++k)
        {
            for (const double time : { current_time, new_time })
            {
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    if (d_bc_coefs[d] && detail::has_nonzero_robin_b(d_bc_coefs[d], d, *patch, bdry_boxes[k], time))
                    {
                        TBOX_ERROR(d_object_name << "::preprocessIntegrateHierarchy():\n"
                                                 << "  the velocity has TRACTION conditions with b != 0 on the "
                                                    "physical boundary with location index "
                                                 << bdry_boxes[k].getLocationIndex() << " at time " << time
                                                 << ", but its data have one ghost cell, because there were no such "
                                                    "conditions at the start or restart of the run\n"
                                                 << "  set the input key use_traction_ghost_cell_width = TRUE so that "
                                                    "such a boundary may appear later\n");
                    }
                }
            }
        }
    }
    return;
} // preprocessIntegrateHierarchy

bool
INSHierarchyIntegrator::usesTractionGhostCellWidth(const CartesianGridGeometry<NDIM>& grid_geom)
{
    // The registered conditions are used, before the integrator switches its coefficients to homogeneous conditions,
    // which would hide a nonzero b.
    if (!d_uses_traction_ghost_cell_width)
    {
        d_uses_traction_ghost_cell_width =
            d_use_traction_ghost_cell_width ||
            (d_traction_bc_type == TRACTION &&
             detail::has_nonzero_robin_b_on_domain_side(d_bc_coefs, grid_geom, getIntegratorTime()));
    }
    return *d_uses_traction_ghost_cell_width;
} // usesTractionGhostCellWidth

bool
INSHierarchyIntegrator::usesTractionGhostCellWidth() const
{
    if (!d_uses_traction_ghost_cell_width)
    {
        TBOX_ERROR(d_object_name << "::usesTractionGhostCellWidth():\n"
                                 << "  the ghost cell width of the velocity has not been decided; "
                                    "usesTractionGhostCellWidth(grid_geom) decides it\n");
    }
    return *d_uses_traction_ghost_cell_width;
} // usesTractionGhostCellWidth

IBTK::RobinPhysBdryPatchStrategy*
INSHierarchyIntegrator::getDivergenceFreeVelocityPhysBdryOp()
{
    return nullptr;
} // getDivergenceFreeVelocityPhysBdryOp

RobinBcCoefStrategy<NDIM>*
INSHierarchyIntegrator::getPressureBoundaryConditions() const
{
    return d_P_bc_coef;
} // getPressureBoundaryConditions

void
INSHierarchyIntegrator::registerVelocityInitialConditions(Pointer<CartGridFunction> U_init)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
#endif
    d_U_init = U_init;
    return;
} // registerVelocityInitialConditions

void
INSHierarchyIntegrator::registerPressureInitialConditions(Pointer<CartGridFunction> P_init)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
#endif
    d_P_init = P_init;
    return;
} // registerPressureInitialConditions

void
INSHierarchyIntegrator::registerBodyForceFunction(Pointer<CartGridFunction> F_fcn)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
#endif
    if (d_F_fcn)
    {
        Pointer<CartGridFunctionSet> p_F_fcn = d_F_fcn;
        if (!p_F_fcn)
        {
            pout << d_object_name << "::registerBodyForceFunction(): WARNING:\n"
                 << "  body force function has already been set.\n"
                 << "  functions will be evaluated in the order in which they were "
                    "registered "
                    "with "
                    "the solver\n"
                 << "  when evaluating the body force term value.\n";
            p_F_fcn = new CartGridFunctionSet(d_object_name + "::body_force_function_set");
            p_F_fcn->addFunction(d_F_fcn);
        }
        p_F_fcn->addFunction(F_fcn);
        d_F_fcn = p_F_fcn;
    }
    else
    {
        d_F_fcn = F_fcn;
    }
    return;
} // registerBodyForceFunction

void
INSHierarchyIntegrator::registerFluidSourceFunction(Pointer<CartGridFunction> Q_fcn)
{
    registerVelocityDivergenceFunction(Q_fcn);
    return;
} // registerFluidSourceFunction

void
INSHierarchyIntegrator::registerVelocityDivergenceFunction(Pointer<CartGridFunction> Q_fcn)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
#endif
    if (d_Q_fcn)
    {
        Pointer<CartGridFunctionSet> p_Q_fcn = d_Q_fcn;
        if (!p_Q_fcn)
        {
            pout << d_object_name << "::registerVelocityDivergenceFunction(): WARNING:\n"
                 << "  velocity divergence function has already been set.\n"
                 << "  functions will be evaluated in the order in which they were "
                    "registered with the solver\n"
                 << "  when evaluating the fluid source term value.\n";
            p_Q_fcn = new CartGridFunctionSet(d_object_name + "::fluid_source_function_set");
            p_Q_fcn->addFunction(d_Q_fcn);
        }
        p_Q_fcn->addFunction(Q_fcn);
    }
    else
    {
        d_Q_fcn = Q_fcn;
    }
    return;
} // registerVelocityDivergenceFunction

bool
INSHierarchyIntegrator::hasVelocityDivergenceFunction() const
{
    return static_cast<bool>(d_Q_fcn);
} // hasVelocityDivergenceFunction

Pointer<Variable<NDIM>>
INSHierarchyIntegrator::getVelocityVariable() const
{
    return d_U_var;
} // getVelocityVariable

Pointer<Variable<NDIM>>
INSHierarchyIntegrator::getPressureVariable() const
{
    return d_P_var;
} // getPressureVariable

Pointer<Variable<NDIM>>
INSHierarchyIntegrator::getBodyForceVariable() const
{
    return d_F_var;
} // getBodyForceVariable

Pointer<Variable<NDIM>>
INSHierarchyIntegrator::getFluidSourceVariable() const
{
    return d_Q_var;
} // getFluidSourceVariable

Pointer<Variable<NDIM>>
INSHierarchyIntegrator::getVelocityDivergenceVariable() const
{
    return d_Q_var;
} // getVelocityDivergenceVariable

Pointer<FaceVariable<NDIM, double>>
INSHierarchyIntegrator::getAdvectionVelocityVariable() const
{
    return d_U_adv_diff_var;
} // getAdvectionVelocityVariable

std::vector<RobinBcCoefStrategy<NDIM>*>
INSHierarchyIntegrator::getIntermediateVelocityBoundaryConditions() const
{
    return d_U_star_bc_coefs;
} // getIntermediateVelocityBoundaryConditions

RobinBcCoefStrategy<NDIM>*
INSHierarchyIntegrator::getProjectionBoundaryConditions() const
{
    return d_Phi_bc_coef.get();
} // getProjectionBoundaryConditions

void
INSHierarchyIntegrator::setCreepingFlow(bool creeping_flow)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
#endif
    d_creeping_flow = creeping_flow;
    d_convective_op.setNull();
    d_convective_difference_form = UNKNOWN_CONVECTIVE_DIFFERENCING_TYPE;
    return;
} // setCreepingFlow

bool
INSHierarchyIntegrator::getCreepingFlow() const
{
    return d_creeping_flow;
} // getCreepingFlow

void
INSHierarchyIntegrator::setConvectiveOperatorType(const std::string& op_type)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
    TBOX_ASSERT(!d_convective_op);
    TBOX_ASSERT(!d_creeping_flow);
#endif
    d_convective_op_type = op_type;
    return;
} // setConvectiveOperatorType

const std::string&
INSHierarchyIntegrator::getConvectiveOperatorType() const
{
    return d_convective_op_type;
} // getConvectiveOperatorType

void
INSHierarchyIntegrator::setConvectiveDifferencingType(ConvectiveDifferencingType difference_form)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
    TBOX_ASSERT(!d_convective_op);
    TBOX_ASSERT(!d_creeping_flow);
#endif
    d_convective_difference_form = difference_form;
    return;
} // setConvectiveDifferencingType

ConvectiveDifferencingType
INSHierarchyIntegrator::getConvectiveDifferencingType() const
{
    return d_convective_difference_form;
} // getConvectiveDifferencingType

void
INSHierarchyIntegrator::setConvectiveOperator(Pointer<ConvectiveOperator> convective_op)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
    TBOX_ASSERT(!d_convective_op);
#endif
    d_convective_op = convective_op;
    d_creeping_flow = !d_convective_op;
    return;
} // setConvectiveOperator

void
INSHierarchyIntegrator::setConvectiveOperatorNeedsInit()
{
    d_convective_op_needs_init = true;
    return;
}

void
INSHierarchyIntegrator::setVelocitySubdomainSolver(Pointer<PoissonSolver> velocity_solver)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
    TBOX_ASSERT(!d_velocity_solver);
#endif
    d_velocity_solver = velocity_solver;
    return;
} // setVelocitySubdomainSolver

void
INSHierarchyIntegrator::setVelocitySubdomainSolverNeedsInit()
{
    d_velocity_solver_needs_init = true;
    return;
}

void
INSHierarchyIntegrator::setPressureSubdomainSolver(Pointer<PoissonSolver> pressure_solver)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(!d_integrator_is_initialized);
    TBOX_ASSERT(!d_pressure_solver);
#endif
    d_pressure_solver = pressure_solver;
    return;
} // setPressureSubdomainSolver

void
INSHierarchyIntegrator::setPressureSubdomainSolverNeedsInit()
{
    d_pressure_solver_needs_init = true;
    return;
}

int
INSHierarchyIntegrator::getNumberOfCycles() const
{
    int num_cycles = d_num_cycles;
    if (!d_creeping_flow && d_integrator_step == 0 &&
        is_multistep_time_stepping_type(d_convective_time_stepping_type) &&
        d_init_convective_time_stepping_type != FORWARD_EULER)
    {
        num_cycles = std::max(2, num_cycles);
    }
    return num_cycles;
} // getNumberOfCycles

double
INSHierarchyIntegrator::getCurrentCFLNumber() const
{
    return d_cfl_current;
} // getCurrentCFLNumber

void
INSHierarchyIntegrator::postprocessIntegrateHierarchy(const double current_time,
                                                      const double new_time,
                                                      const bool skip_synchronize_new_state_data,
                                                      const int num_cycles)
{
    // The child class has the data indices so we have to look them up manually at this point
    auto* var_db = VariableDatabase<NDIM>::getDatabase();
    updateCurrentCFLNumber(var_db->mapVariableAndContextToIndex(getVelocityVariable(), getNewContext()),
                           new_time - current_time);

    if (!d_parent_integrator && d_enable_logging)
    {
        plog << d_object_name << "::postprocessIntegrateHierarchy(): CFL number = " << d_cfl_current << "\n";
    }

    HierarchyIntegrator::postprocessIntegrateHierarchy(
        current_time, new_time, skip_synchronize_new_state_data, num_cycles);
    return;
} // postprocessIntegrateHierarchy

/////////////////////////////// PROTECTED ////////////////////////////////////

INSHierarchyIntegrator::INSHierarchyIntegrator(std::string object_name,
                                               Pointer<Database> input_db,
                                               Pointer<Variable<NDIM>> U_var,
                                               Pointer<Variable<NDIM>> P_var,
                                               Pointer<Variable<NDIM>> F_var,
                                               Pointer<Variable<NDIM>> Q_var,
                                               bool register_for_restart)
    : INSHierarchyIntegrator(std::move(object_name),
                             input_db,
                             U_var,
                             "CONSERVATIVE_COARSEN",
                             "CONSERVATIVE_LINEAR_REFINE",
                             P_var,
                             "CONSERVATIVE_COARSEN",
                             "LINEAR_REFINE",
                             F_var,
                             "CONSERVATIVE_COARSEN",
                             "CONSERVATIVE_LINEAR_REFINE",
                             Q_var,
                             "CONSERVATIVE_COARSEN",
                             "CONSTANT_REFINE",
                             register_for_restart)
{
}

INSHierarchyIntegrator::INSHierarchyIntegrator(std::string object_name,
                                               Pointer<Database> input_db,
                                               Pointer<Variable<NDIM>> U_var,
                                               std::string U_default_coarsen_type,
                                               std::string U_default_refine_type,
                                               Pointer<Variable<NDIM>> P_var,
                                               std::string P_default_coarsen_type,
                                               std::string P_default_refine_type,
                                               Pointer<Variable<NDIM>> F_var,
                                               std::string F_default_coarsen_type,
                                               std::string F_default_refine_type,
                                               Pointer<Variable<NDIM>> Q_var,
                                               std::string Q_default_coarsen_type,
                                               std::string Q_default_refine_type,
                                               bool register_for_restart)
    : HierarchyIntegrator(std::move(object_name), input_db, register_for_restart),
      d_U_var(U_var),
      d_U_coarsen_type(std::move(U_default_coarsen_type)),
      d_U_refine_type(std::move(U_default_refine_type)),
      d_P_var(P_var),
      d_P_coarsen_type(std::move(P_default_coarsen_type)),
      d_P_refine_type(std::move(P_default_refine_type)),
      d_F_var(F_var),
      d_F_coarsen_type(std::move(F_default_coarsen_type)),
      d_F_refine_type(std::move(F_default_refine_type)),
      d_Q_var(Q_var),
      d_Q_coarsen_type(std::move(Q_default_coarsen_type)),
      d_Q_refine_type(std::move(Q_default_refine_type)),
      d_default_bc_coefs(d_object_name + "::default_bc_coefs", Pointer<Database>(nullptr)),
      d_bc_coefs(NDIM, nullptr)
{
    // Set some default values.
    d_convective_op_input_db = new MemoryDatabase(d_object_name + "::convective_op_input_db");

    // Setup default boundary condition objects that specify homogeneous
    // Dirichlet (solid-wall) boundary conditions for the velocity.
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        d_default_bc_coefs.setBoundaryValue(2 * d, 0.0);
        d_default_bc_coefs.setBoundaryValue(2 * d + 1, 0.0);
    }
    registerPhysicalBoundaryConditions(std::vector<RobinBcCoefStrategy<NDIM>*>(NDIM, &d_default_bc_coefs));

    // Setup physical boundary conditions objects.
    d_U_star_bc_coefs.resize(NDIM);
    d_intermediate_velocity_bc_coefs.resize(NDIM);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        d_intermediate_velocity_bc_coefs[d] = new INSIntermediateVelocityBcCoef(d, d_bc_coefs);
        d_U_star_bc_coefs[d] = d_intermediate_velocity_bc_coefs[d];
    }
    auto Phi_bc_coef = std::make_unique<INSProjectionBcCoef>(d_bc_coefs);
    d_projection_bc_coef = Phi_bc_coef.get();
    d_Phi_bc_coef = std::move(Phi_bc_coef);

    // Initialize object with data read from the input and restart databases.
    bool from_restart = RestartManager::getManager()->isFromRestart();
    if (from_restart) getFromRestart();
    if (input_db) getFromInput(input_db, from_restart);

    // Initialize an advection velocity variable.  NOTE: Patch data are
    // allocated for this variable only when an advection-diffusion solver is
    // registered with the INSHierarchyIntegrator.
    d_U_adv_diff_var = new FaceVariable<NDIM, double>(d_object_name + "::U_adv_diff");
    return;
} // INSHierarchyIntegrator

void
INSHierarchyIntegrator::updateCurrentCFLNumber(const int data_idx, const double dt)
{
    double cfl_max = 0.0;
    PatchCellDataOpsReal<NDIM, double> patch_cc_ops;
    PatchSideDataOpsReal<NDIM, double> patch_sc_ops;
    for (int ln = 0; ln <= d_hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            const Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            const double* const dx = pgeom->getDx();
            const double dx_min = *(std::min_element(dx, dx + NDIM));
            Pointer<CellData<NDIM, double>> u_cc_new_data = patch->getPatchData(data_idx);
            Pointer<SideData<NDIM, double>> u_sc_new_data = patch->getPatchData(data_idx);
#ifndef NDEBUG
            TBOX_ASSERT(u_cc_new_data || u_sc_new_data);
#endif
            double u_max = 0.0;
            if (u_cc_new_data) u_max = patch_cc_ops.maxNorm(u_cc_new_data, patch_box);
            if (u_sc_new_data) u_max = patch_sc_ops.maxNorm(u_sc_new_data, patch_box);
            cfl_max = std::max(cfl_max, u_max * dt / dx_min);
        }
    }

    d_cfl_current = IBTK_MPI::maxReduction(cfl_max);
} // updateCurrentCFLNumber

double
INSHierarchyIntegrator::getMaximumVorticityMagnitude(const int Omega_idx)
{
    TBOX_ASSERT(d_hier_math_ops);
    const int wgt_cc_idx = d_hier_math_ops->getCellWeightPatchDescriptorIndex();
    double max_vorticity_norm = 0.0;
    for (int ln = 0; ln <= d_hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            Pointer<CellData<NDIM, double>> Omega_data_ptr = patch->getPatchData(Omega_idx);
            Pointer<CellData<NDIM, double>> cc_wgt_data_ptr = patch->getPatchData(wgt_cc_idx);
            TBOX_ASSERT(Omega_data_ptr);
            TBOX_ASSERT(cc_wgt_data_ptr);
            const CellData<NDIM, double>& Omega_data = *Omega_data_ptr;
            const CellData<NDIM, double>& cc_wgt_data = *cc_wgt_data_ptr;
            for (CellIterator<NDIM> ic(patch_box); ic; ic++)
            {
                const hier::Index<NDIM>& i = ic();
                if (cc_wgt_data(i) > 0.0)
                {
                    if (NDIM == 2)
                    {
                        max_vorticity_norm = std::max(max_vorticity_norm, std::abs(Omega_data(i)));
                    }
                    else
                    {
                        double norm_Omega_sq = 0.0;
                        for (unsigned int d = 0; d < NDIM; ++d)
                        {
                            const double o = Omega_data(i, d);
                            norm_Omega_sq += o * o;
                        }
                        max_vorticity_norm = std::max(max_vorticity_norm, std::sqrt(norm_Omega_sq));
                    }
                }
            }
        }
    }

    return IBTK_MPI::maxReduction(max_vorticity_norm);
}

void
INSHierarchyIntegrator::tagCellsByVorticityMagnitude(const int level_number, const int Omega_idx, const int tag_idx)
{
    Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(level_number);
    const double Omega_max = getMaximumVorticityMagnitude(Omega_idx);

    // Tag cells based on the magnitude of the vorticity.
    //
    // Note that if either the relative or absolute threshold is zero for a
    // particular level, no tagging is performed on that level.
    double Omega_rel_thresh = 0.0;
    if (d_Omega_rel_thresh.size() > 0)
    {
        Omega_rel_thresh = d_Omega_rel_thresh[std::max(std::min(level_number, d_Omega_rel_thresh.size() - 1), 0)];
    }
    double Omega_abs_thresh = 0.0;
    if (d_Omega_abs_thresh.size() > 0)
    {
        Omega_abs_thresh = d_Omega_abs_thresh[std::max(std::min(level_number, d_Omega_abs_thresh.size() - 1), 0)];
    }
    if (Omega_rel_thresh > 0.0 || Omega_abs_thresh > 0.0)
    {
        double thresh = std::numeric_limits<double>::max();
        if (Omega_rel_thresh > 0.0) thresh = std::min(thresh, Omega_rel_thresh * Omega_max);
        if (Omega_abs_thresh > 0.0) thresh = std::min(thresh, Omega_abs_thresh);
        thresh += std::sqrt(std::numeric_limits<double>::epsilon());
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            Pointer<CellData<NDIM, double>> Omega_data_ptr = patch->getPatchData(Omega_idx);
            Pointer<CellData<NDIM, int>> tag_data_ptr = patch->getPatchData(tag_idx);
            TBOX_ASSERT(Omega_data_ptr);
            TBOX_ASSERT(tag_data_ptr);
            const CellData<NDIM, double>& Omega_data = *Omega_data_ptr;
            CellData<NDIM, int>& tag_data = *tag_data_ptr;
            for (CellIterator<NDIM> ic(patch_box); ic; ic++)
            {
                const hier::Index<NDIM>& i = ic();
                double norm_Omega = 0.0;
                if (NDIM == 2)
                {
                    norm_Omega = std::abs(Omega_data(i));
                }
                else
                {
                    double norm_Omega_sq = 0.0;
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        const double o = Omega_data(i, d);
                        norm_Omega_sq += o * o;
                    }
                    norm_Omega = std::sqrt(norm_Omega_sq);
                }
                if (norm_Omega > thresh)
                {
                    tag_data(i) = 1;
                }
            }
        }
    }
    return;
}

void
INSHierarchyIntegrator::normalizeFluidSource(const int rhs_idx, const double boundary_flux)
{
    HierarchyCellDataOpsReal<NDIM, double> hier_cc_data_ops(d_hierarchy, 0, d_hierarchy->getFinestLevelNumber());
    const double integral = hier_cc_data_ops.integral(rhs_idx, d_hier_math_ops->getCellWeightPatchDescriptorIndex());
    hier_cc_data_ops.addScalar(
        rhs_idx, rhs_idx, -(integral + boundary_flux) / d_hier_math_ops->getVolumeOfPhysicalDomain());
    if (d_enable_logging)
    {
        const double imbalance =
            hier_cc_data_ops.integral(rhs_idx, d_hier_math_ops->getCellWeightPatchDescriptorIndex()) + boundary_flux;
        plog << d_object_name << "::normalizeFluidSource(): net boundary flux             = " << boundary_flux << "\n";
        plog << d_object_name << "::normalizeFluidSource(): imbalance after normalization = " << imbalance << "\n";
    }
    return;
}

std::vector<RobinBcCoefStrategy<NDIM>*>
INSHierarchyIntegrator::getSolverPhysicalBcCoefs(const SolverPhysicalBcCoefs bc_coefs)
{
    if (bc_coefs == SolverPhysicalBcCoefs::HOMOGENEOUS)
    {
        return std::vector<RobinBcCoefStrategy<NDIM>*>(NDIM, &d_default_bc_coefs);
    }
    return d_bc_coefs;
} // getSolverPhysicalBcCoefs

void
INSHierarchyIntegrator::setSolverPhysicalBcCoefs(const SolverPhysicalBcCoefs bc_coefs)
{
    const std::vector<RobinBcCoefStrategy<NDIM>*> physical_bc_coefs = getSolverPhysicalBcCoefs(bc_coefs);
    for (const auto& U_star_bc_coef : d_intermediate_velocity_bc_coefs)
    {
        U_star_bc_coef->setPhysicalBcCoefs(physical_bc_coefs);
    }
    if (d_projection_bc_coef)
    {
        d_projection_bc_coef->setPhysicalBcCoefs(physical_bc_coefs);
    }
    return;
} // setSolverPhysicalBcCoefs

bool
INSHierarchyIntegrator::usePhysicalBcCoefsBeforeFirstTimeStep() const
{
    return d_U_init || RestartManager::getManager()->isFromRestart();
} // usePhysicalBcCoefsBeforeFirstTimeStep

void
INSHierarchyIntegrator::updateNullSpaceVectors(const double current_time,
                                               const bool has_velocity_nullspace,
                                               const bool has_pressure_nullspace,
                                               const Pointer<SAMRAIVectorReal<NDIM, double>>& U_vec,
                                               const Pointer<SAMRAIVectorReal<NDIM, double>>& sol_vec)
{
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    const bool has_stokes_vec = !sol_vec.isNull();
    const int n_nul_vecs = has_stokes_vec ? (has_pressure_nullspace ? 1 : 0) + (has_velocity_nullspace ? NDIM : 0) : 0;

    if (d_nul_vecs_need_init)
    {
        for (const auto& nul_vec : d_nul_vecs)
        {
            if (nul_vec) free_vector_components(*nul_vec);
        }
        d_nul_vecs.resize(n_nul_vecs);

        for (const auto& U_nul_vec : d_U_nul_vecs)
        {
            if (U_nul_vec) free_vector_components(*U_nul_vec);
        }
        const int n_U_nul_vecs = (has_velocity_nullspace ? NDIM : 0);
        d_U_nul_vecs.resize(n_U_nul_vecs);

        if (has_velocity_nullspace)
        {
            for (unsigned int k = 0; k < NDIM; ++k)
            {
                if (has_stokes_vec)
                {
                    d_nul_vecs[k] = sol_vec->cloneVector(d_object_name + "::nul_vec_U_" + std::to_string(k));
                    d_nul_vecs[k]->allocateVectorData(current_time);
                    d_nul_vecs[k]->setToScalar(0.0);
                    set_unit_velocity(d_hierarchy, d_nul_vecs[k], k);
                }
                d_U_nul_vecs[k] = U_vec->cloneVector(d_object_name + "::U_nul_vec_U_" + std::to_string(k));
                d_U_nul_vecs[k]->allocateVectorData(current_time);
                set_unit_velocity(d_hierarchy, d_U_nul_vecs[k], k);
            }
        }

        if (has_stokes_vec && has_pressure_nullspace)
        {
            d_nul_vecs.back() = sol_vec->cloneVector(d_object_name + "::nul_vec_p");
            d_nul_vecs.back()->allocateVectorData(current_time);
            d_nul_vecs.back()->setToScalar(0.0);
            for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
            {
                Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
                for (PatchLevel<NDIM>::Iterator p(level); p; p++)
                {
                    Pointer<Patch<NDIM>> patch = level->getPatch(p());
                    Pointer<CellData<NDIM, double>> P_nul_data =
                        patch->getPatchData(d_nul_vecs.back()->getComponentDescriptorIndex(1));
                    P_nul_data->fill(1.0, patch->getBox());
                }
            }
        }

        // Normalize the basis vectors for the nullspace.
        for (const auto& nul_vec : d_nul_vecs)
        {
            const double nul_L2_norm = sqrt(nul_vec->dot(nul_vec));
            nul_vec->scale(1.0 / nul_L2_norm, nul_vec);
        }

        for (const auto& nul_vec : d_U_nul_vecs)
        {
            const double nul_L2_norm = sqrt(nul_vec->dot(nul_vec));
            nul_vec->scale(1.0 / nul_L2_norm, nul_vec);
        }

#if !defined(NDEBUG)
        for (unsigned int j = 0; j < d_nul_vecs.size(); ++j)
        {
            for (unsigned int i = 0; i < d_nul_vecs.size(); ++i)
            {
                auto dot_product = d_nul_vecs[i]->dot(d_nul_vecs[j]);
                TBOX_ASSERT(IBTK::abs_equal_eps(dot_product, (i == j) ? 1.0 : 0.0));
            }
        }

        for (unsigned int j = 0; j < d_U_nul_vecs.size(); ++j)
        {
            for (unsigned int i = 0; i < d_U_nul_vecs.size(); ++i)
            {
                auto dot_product = d_U_nul_vecs[i]->dot(d_U_nul_vecs[j]);
                TBOX_ASSERT(IBTK::abs_equal_eps(dot_product, (i == j) ? 1.0 : 0.0));
            }
        }
#endif

        d_nul_vecs_need_init = false;
    }
    return;
} // updateNullSpaceVectors

void
INSHierarchyIntegrator::readBoundaryInterpType(Pointer<Database> input_db)
{
    d_bdry_interp_type = input_db->getStringWithDefault("bdry_interp_type", d_bdry_interp_type);
    return;
} // readBoundaryInterpType

void
INSHierarchyIntegrator::setStokesSolverBoundaryInterpType(Pointer<Database> stokes_solver_db)
{
    // The Stokes operator of the Krylov Stokes solver reads stokes_solver_db.
    if (!stokes_solver_db->keyExists("bdry_interp_type"))
    {
        stokes_solver_db->putString("bdry_interp_type", d_bdry_interp_type);
    }
    return;
} // setStokesSolverBoundaryInterpType

void
INSHierarchyIntegrator::checkStokesSolverBoundaryInterpType(const StaggeredStokesSolver& stokes_solver) const
{
    if (stokes_solver.getBoundaryInterpType() != d_bdry_interp_type)
    {
        TBOX_ERROR(d_object_name << "::checkStokesSolverBoundaryInterpType():\n"
                                 << "  the Stokes solver applies bdry_interp_type = "
                                 << stokes_solver.getBoundaryInterpType()
                                 << ", but the integrator uses bdry_interp_type = " << d_bdry_interp_type << "\n"
                                 << "  set the integrator's value in stokes_solver_db, or use a Stokes solver that "
                                    "applies it\n");
    }
    return;
} // checkStokesSolverBoundaryInterpType

double
INSHierarchyIntegrator::getMaximumTimeStepSizeSpecialized()
{
    double dt = HierarchyIntegrator::getMaximumTimeStepSizeSpecialized();
    for (int ln = 0; ln <= d_hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        dt = std::min(dt, d_cfl_max * getStableTimestep(level));
    }
    return dt;
} // getMaximumTimeStepSizeSpecialized

double
INSHierarchyIntegrator::getStableTimestep(Pointer<PatchLevel<NDIM>> level) const
{
    double stable_dt = std::numeric_limits<double>::max();
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        stable_dt = std::min(stable_dt, getStableTimestep(patch));
    }
    stable_dt = IBTK_MPI::minReduction(stable_dt);
    return stable_dt;
} // getStableTimestep

void
INSHierarchyIntegrator::putToDatabaseSpecialized(Pointer<Database> db)
{
    db->putInteger("INS_HIERARCHY_INTEGRATOR_VERSION", INS_HIERARCHY_INTEGRATOR_VERSION);
    db->putString("d_viscous_time_stepping_type", enum_to_string<TimeSteppingType>(d_viscous_time_stepping_type));
    db->putString("d_convective_time_stepping_type", enum_to_string<TimeSteppingType>(d_convective_time_stepping_type));
    db->putString("d_init_convective_time_stepping_type",
                  enum_to_string<TimeSteppingType>(d_init_convective_time_stepping_type));
    db->putDouble("d_rho", d_problem_coefs.getRho());
    db->putDouble("d_mu", d_problem_coefs.getMu());
    db->putDouble("d_lambda", d_problem_coefs.getLambda());
    db->putDouble("d_cfl_current", d_cfl_current);
    db->putDouble("d_cfl_max", d_cfl_max);
    db->putBool("d_using_vorticity_tagging", d_using_vorticity_tagging);
    if (d_Omega_rel_thresh.size() > 0) db->putDoubleArray("d_Omega_rel_thresh", d_Omega_rel_thresh);
    if (d_Omega_abs_thresh.size() > 0) db->putDoubleArray("d_Omega_abs_thresh", d_Omega_abs_thresh);
    db->putBool("d_normalize_pressure", d_normalize_pressure);
    db->putBool("d_normalize_velocity", d_normalize_velocity);
    db->putString("d_convective_op_type", d_convective_op_type);
    db->putString("d_convective_difference_form",
                  enum_to_string<ConvectiveDifferencingType>(d_convective_difference_form));
    db->putBool("d_creeping_flow", d_creeping_flow);
    db->putDouble("d_regrid_max_div_growth_factor", d_regrid_max_div_growth_factor);
    db->putDouble("d_U_scale", d_U_scale);
    db->putDouble("d_P_scale", d_P_scale);
    db->putDouble("d_F_scale", d_F_scale);
    db->putDouble("d_Q_scale", d_Q_scale);
    db->putDouble("d_Omega_scale", d_Omega_scale);
    db->putDouble("d_Div_U_scale", d_Div_U_scale);
    db->putDouble("d_EE_scale", d_EE_scale);
    db->putBool("d_output_U", d_output_U);
    db->putBool("d_output_P", d_output_P);
    db->putBool("d_output_F", d_output_F);
    db->putBool("d_output_Q", d_output_Q);
    db->putBool("d_output_Omega", d_output_Omega);
    db->putBool("d_output_Div_U", d_output_Div_U);
    db->putBool("d_output_EE", d_output_EE);
    return;
} // putToDatabaseSpecialized

/////////////////////////////// PRIVATE //////////////////////////////////////

void
INSHierarchyIntegrator::getFromInput(Pointer<Database> db, const bool is_from_restart)
{
    if (!is_from_restart)
    {
        if (db->keyExists("viscous_time_stepping_type"))
            d_viscous_time_stepping_type =
                string_to_enum<TimeSteppingType>(db->getString("viscous_time_stepping_type"));
        else if (db->keyExists("viscous_timestepping_type"))
            d_viscous_time_stepping_type = string_to_enum<TimeSteppingType>(db->getString("viscous_timestepping_type"));
        if (db->keyExists("convective_time_stepping_type"))
            d_convective_time_stepping_type =
                string_to_enum<TimeSteppingType>(db->getString("convective_time_stepping_type"));
        else if (db->keyExists("convective_timestepping_type"))
            d_convective_time_stepping_type =
                string_to_enum<TimeSteppingType>(db->getString("convective_timestepping_type"));
        if (db->keyExists("init_convective_time_stepping_type"))
            d_init_convective_time_stepping_type =
                string_to_enum<TimeSteppingType>(db->getString("init_convective_time_stepping_type"));
        else if (db->keyExists("init_convective_timestepping_type"))
            d_init_convective_time_stepping_type =
                string_to_enum<TimeSteppingType>(db->getString("init_convective_timestepping_type"));
        if (db->keyExists("rho"))
        {
            d_problem_coefs.setRho(db->getDouble("rho"));
        }
        else
        {
            TBOX_WARNING("INSHierarchyIntegrator::getFromInput()\n"
                         << "  no constant density specified;\n"
                         << "  setting to quiet_NaN");
            d_problem_coefs.setRho(std::numeric_limits<double>::quiet_NaN());
        }

        if (db->keyExists("mu"))
        {
            d_problem_coefs.setMu(db->getDouble("mu"));
        }
        else
        {
            TBOX_WARNING("INSHierarchyIntegrator::getFromInput()\n"
                         << "  no constant viscosity specified;\n"
                         << "  setting to quiet_NaN");
            d_problem_coefs.setMu(std::numeric_limits<double>::quiet_NaN());
        }

        if (db->keyExists("lambda"))
        {
            d_problem_coefs.setLambda(db->getDouble("lambda"));
        }
        else
        {
            d_problem_coefs.setLambda(0.0);
        }
    }
    if (db->keyExists("num_cycles")) d_num_cycles = db->getInteger("num_cycles");
    if (db->keyExists("cfl"))
        d_cfl_max = db->getDouble("cfl");
    else if (db->keyExists("cfl_max"))
        d_cfl_max = db->getDouble("cfl_max");
    else if (db->keyExists("CFL"))
        d_cfl_max = db->getDouble("CFL");
    else if (db->keyExists("CFL_max"))
        d_cfl_max = db->getDouble("CFL_max");
    if (db->keyExists("using_vorticity_tagging")) d_using_vorticity_tagging = db->getBool("using_vorticity_tagging");
    if (db->keyExists("Omega_rel_thresh"))
        d_Omega_rel_thresh = db->getDoubleArray("Omega_rel_thresh");
    else if (db->keyExists("omega_rel_thresh"))
        d_Omega_rel_thresh = db->getDoubleArray("omega_rel_thresh");
    else if (db->keyExists("vorticity_rel_thresh"))
        d_Omega_rel_thresh = db->getDoubleArray("vorticity_rel_thresh");
    if (db->keyExists("Omega_abs_thresh"))
        d_Omega_abs_thresh = db->getDoubleArray("Omega_abs_thresh");
    else if (db->keyExists("omega_abs_thresh"))
        d_Omega_abs_thresh = db->getDoubleArray("omega_abs_thresh");
    else if (db->keyExists("vorticity_abs_thresh"))
        d_Omega_abs_thresh = db->getDoubleArray("vorticity_abs_thresh");
    if (db->keyExists("normalize_pressure")) d_normalize_pressure = db->getBool("normalize_pressure");
    if (db->keyExists("normalize_fluid_source")) d_normalize_fluid_source = db->getBool("normalize_fluid_source");
    if (db->keyExists("normalize_velocity")) d_normalize_velocity = db->getBool("normalize_velocity");
    if (db->keyExists("convective_op_type"))
        d_convective_op_type = db->getString("convective_op_type");
    else if (db->keyExists("convective_operator_type"))
        d_convective_op_type = db->getString("convective_operator_type");
    else if (db->keyExists("default_convective_op_type"))
        d_convective_op_type = db->getString("default_convective_op_type");
    else if (db->keyExists("default_convective_operator_type"))
        d_convective_op_type = db->getString("default_convective_operator_type");
    if (db->keyExists("convective_difference_form"))
        d_convective_difference_form =
            string_to_enum<ConvectiveDifferencingType>(db->getString("convective_difference_form"));
    else if (db->keyExists("convective_difference_type"))
        d_convective_difference_form =
            string_to_enum<ConvectiveDifferencingType>(db->getString("convective_difference_type"));
    else if (db->keyExists("default_convective_difference_form"))
        d_convective_difference_form =
            string_to_enum<ConvectiveDifferencingType>(db->getString("default_convective_difference_form"));
    else if (db->keyExists("default_convective_difference_type"))
        d_convective_difference_form =
            string_to_enum<ConvectiveDifferencingType>(db->getString("default_convective_difference_type"));
    if (db->keyExists("convective_op_db"))
        d_convective_op_input_db = db->getDatabase("convective_op_db");
    else if (db->keyExists("default_convective_op_db"))
        d_convective_op_input_db = db->getDatabase("default_convective_op_db");
    if (db->keyExists("creeping_flow")) d_creeping_flow = db->getBool("creeping_flow");
    if (db->keyExists("regrid_max_div_growth_factor"))
        d_regrid_max_div_growth_factor = db->getDouble("regrid_max_div_growth_factor");
    if (db->keyExists("U_scale")) d_U_scale = db->getDouble("U_scale");
    if (db->keyExists("P_scale")) d_P_scale = db->getDouble("P_scale");
    if (db->keyExists("F_scale")) d_F_scale = db->getDouble("F_scale");
    if (db->keyExists("Q_scale")) d_Q_scale = db->getDouble("Q_scale");
    if (db->keyExists("Omega_scale")) d_Omega_scale = db->getDouble("Omega_scale");
    if (db->keyExists("Div_U_scale")) d_Div_U_scale = db->getDouble("Div_U_scale");
    if (db->keyExists("EE_scale")) d_EE_scale = db->getDouble("EE_scale");
    if (db->keyExists("output_U")) d_output_U = db->getBool("output_U");
    if (db->keyExists("output_P")) d_output_P = db->getBool("output_P");
    if (db->keyExists("output_F")) d_output_F = db->getBool("output_F");
    if (db->keyExists("output_Q")) d_output_Q = db->getBool("output_Q");
    if (db->keyExists("output_Omega")) d_output_Omega = db->getBool("output_Omega");
    if (db->keyExists("output_Div_U")) d_output_Div_U = db->getBool("output_Div_U");
    if (db->keyExists("output_EE")) d_output_EE = db->getBool("output_EE");
    if (db->keyExists("traction_bc_type"))
        d_traction_bc_type = string_to_enum<TractionBcType>(db->getString("traction_bc_type"));
    d_use_traction_ghost_cell_width =
        db->getBoolWithDefault("use_traction_ghost_cell_width", d_use_traction_ghost_cell_width);
    if (db->keyExists("use_div_sink_drag_term")) d_use_div_sink_drag_term = db->getBool("use_div_sink_drag_term");

    // Reject a solver or preconditioner database given without its type key.
    for (const std::string prefix : { "velocity_solver",
                                      "velocity_precond",
                                      "velocity_sub_precond",
                                      "pressure_solver",
                                      "pressure_precond",
                                      "pressure_sub_precond",
                                      "regrid_projection_solver",
                                      "regrid_projection_precond",
                                      "regrid_projection_sub_precond" })
    {
        detail::require_type_key_for_solver_database(
            *db, prefix + "_db", { prefix + "_type" }, d_object_name + "::getFromInput()");
    }

    if (db->keyExists("velocity_solver_type"))
    {
        d_velocity_solver_type = db->getString("velocity_solver_type");
        if (db->keyExists("velocity_solver_db")) d_velocity_solver_db = db->getDatabase("velocity_solver_db");
    }
    if (!d_velocity_solver_db) d_velocity_solver_db = new MemoryDatabase("velocity_solver_db");

    if (db->keyExists("velocity_precond_type"))
    {
        d_velocity_precond_type = db->getString("velocity_precond_type");
        if (db->keyExists("velocity_precond_db")) d_velocity_precond_db = db->getDatabase("velocity_precond_db");
    }
    if (!d_velocity_precond_db) d_velocity_precond_db = new MemoryDatabase("velocity_precond_db");

    if (db->keyExists("velocity_sub_precond_type"))
    {
        d_velocity_sub_precond_type = db->getString("velocity_sub_precond_type");
        if (db->keyExists("velocity_sub_precond_db"))
            d_velocity_sub_precond_db = db->getDatabase("velocity_sub_precond_db");
    }
    if (!d_velocity_sub_precond_db) d_velocity_sub_precond_db = new MemoryDatabase("velocity_sub_precond_db");

    if (db->keyExists("pressure_solver_type"))
    {
        d_pressure_solver_type = db->getString("pressure_solver_type");
        if (db->keyExists("pressure_solver_db")) d_pressure_solver_db = db->getDatabase("pressure_solver_db");
    }
    if (!d_pressure_solver_db) d_pressure_solver_db = new MemoryDatabase("pressure_solver_db");

    if (db->keyExists("pressure_precond_type"))
    {
        d_pressure_precond_type = db->getString("pressure_precond_type");
        if (db->keyExists("pressure_precond_db")) d_pressure_precond_db = db->getDatabase("pressure_precond_db");
    }
    if (!d_pressure_precond_db) d_pressure_precond_db = new MemoryDatabase("pressure_precond_db");

    if (db->keyExists("pressure_sub_precond_type"))
    {
        d_pressure_sub_precond_type = db->getString("pressure_sub_precond_type");
        if (db->keyExists("pressure_sub_precond_db"))
            d_pressure_sub_precond_db = db->getDatabase("pressure_sub_precond_db");
    }
    if (!d_pressure_sub_precond_db) d_pressure_sub_precond_db = new MemoryDatabase("pressure_sub_precond_db");

    if (db->keyExists("regrid_projection_solver_type"))
    {
        d_regrid_projection_solver_type = db->getString("regrid_projection_solver_type");
        if (db->keyExists("regrid_projection_solver_db"))
            d_regrid_projection_solver_db = db->getDatabase("regrid_projection_solver_db");
    }
    if (!d_regrid_projection_solver_db)
        d_regrid_projection_solver_db = new MemoryDatabase("regrid_projection_solver_db");

    if (db->keyExists("regrid_projection_precond_type"))
    {
        d_regrid_projection_precond_type = db->getString("regrid_projection_precond_type");
        if (db->keyExists("regrid_projection_precond_db"))
            d_regrid_projection_precond_db = db->getDatabase("regrid_projection_precond_db");
    }
    if (!d_regrid_projection_precond_db)
        d_regrid_projection_precond_db = new MemoryDatabase("regrid_projection_precond_db");

    if (db->keyExists("regrid_projection_sub_precond_type"))
    {
        d_regrid_projection_sub_precond_type = db->getString("regrid_projection_sub_precond_type");
        if (db->keyExists("regrid_projection_sub_precond_db"))
            d_regrid_projection_sub_precond_db = db->getDatabase("regrid_projection_sub_precond_db");
    }
    if (!d_regrid_projection_sub_precond_db)
        d_regrid_projection_sub_precond_db = new MemoryDatabase("regrid_projection_sub_precond_db");
    if (db->keyExists("U_coarsen_type")) d_U_coarsen_type = db->getString("U_coarsen_type");
    if (db->keyExists("P_coarsen_type")) d_P_coarsen_type = db->getString("P_coarsen_type");
    if (db->keyExists("F_coarsen_type")) d_F_coarsen_type = db->getString("F_coarsen_type");
    if (db->keyExists("Q_coarsen_type")) d_Q_coarsen_type = db->getString("Q_coarsen_type");
    return;
} // getFromInput

void
INSHierarchyIntegrator::getFromRestart()
{
    Pointer<Database> restart_db = RestartManager::getManager()->getRootDatabase();
    Pointer<Database> db;
    if (restart_db->isDatabase(d_object_name))
    {
        db = restart_db->getDatabase(d_object_name);
    }
    else
    {
        TBOX_ERROR(d_object_name << ":  Restart database corresponding to " << d_object_name
                                 << " not found in restart file." << std::endl);
    }
    int ver = db->getInteger("INS_HIERARCHY_INTEGRATOR_VERSION");
    if (ver != INS_HIERARCHY_INTEGRATOR_VERSION)
    {
        TBOX_ERROR(d_object_name << ":  Restart file version different than class version." << std::endl);
    }
    d_viscous_time_stepping_type = string_to_enum<TimeSteppingType>(db->getString("d_viscous_time_stepping_type"));
    d_convective_time_stepping_type =
        string_to_enum<TimeSteppingType>(db->getString("d_convective_time_stepping_type"));
    d_init_convective_time_stepping_type =
        string_to_enum<TimeSteppingType>(db->getString("d_init_convective_time_stepping_type"));
    d_problem_coefs.setRho(db->getDouble("d_rho"));
    d_problem_coefs.setMu(db->getDouble("d_mu"));
    d_problem_coefs.setLambda(db->getDouble("d_lambda"));
    d_num_cycles = db->getInteger("d_num_cycles");
    d_cfl_current = db->getDouble("d_cfl_current");
    d_cfl_max = db->getDouble("d_cfl_max");
    d_using_vorticity_tagging = db->getBool("d_using_vorticity_tagging");
    if (db->keyExists("d_Omega_rel_thresh"))
        d_Omega_rel_thresh = db->getDoubleArray("d_Omega_rel_thresh");
    else
        d_Omega_rel_thresh.resizeArray(0);
    if (db->keyExists("d_Omega_abs_thresh"))
        d_Omega_abs_thresh = db->getDoubleArray("d_Omega_abs_thresh");
    else
        d_Omega_abs_thresh.resizeArray(0);
    d_normalize_pressure = db->getBool("d_normalize_pressure");
    d_normalize_velocity = db->getBool("d_normalize_velocity");
    d_convective_op_type = db->getString("d_convective_op_type");
    d_convective_difference_form =
        string_to_enum<ConvectiveDifferencingType>(db->getString("d_convective_difference_form"));
    d_creeping_flow = db->getBool("d_creeping_flow");
    d_regrid_max_div_growth_factor = db->getDouble("d_regrid_max_div_growth_factor");
    d_U_scale = db->getDouble("d_U_scale");
    d_P_scale = db->getDouble("d_P_scale");
    d_F_scale = db->getDouble("d_F_scale");
    d_Q_scale = db->getDouble("d_Q_scale");
    d_Omega_scale = db->getDouble("d_Omega_scale");
    d_Div_U_scale = db->getDouble("d_Div_U_scale");
    d_EE_scale = db->getDouble("d_EE_scale");
    d_output_U = db->getBool("d_output_U");
    d_output_P = db->getBool("d_output_P");
    d_output_F = db->getBool("d_output_F");
    d_output_Q = db->getBool("d_output_Q");
    d_output_Omega = db->getBool("d_output_Omega");
    d_output_Div_U = db->getBool("d_output_Div_U");
    d_output_EE = db->getBool("d_output_EE");
    return;
} // getFromRestart

//////////////////////////////////////////////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
