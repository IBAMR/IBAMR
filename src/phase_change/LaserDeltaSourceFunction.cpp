// ---------------------------------------------------------------------
//
// Copyright (c) 2017 - 2020 by the IBAMR developers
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

#include <ibamr/LaserDeltaSourceFunction.h>

#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/HierarchyMathOps.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/ibtk_utilities.h>

#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <HierarchyCellDataOpsReal.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <cmath>

#include <ibamr/app_namespaces.h>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
////////////////////////////// PUBLIC ///////////////////////////////////////

LaserDeltaSourceFunction::LaserDeltaSourceFunction(const std::string& object_name,
                                                   Pointer<Database> input_db,
                                                   PhaseChangeHierarchyIntegrator* phase_change_solver,
                                                   Pointer<CellVariable<NDIM, double>> level_set_var)
    : CartGridFunction(object_name),
      d_phase_change_solver(phase_change_solver),
      d_ls_var(level_set_var),
      d_time_stepping_type(BACKWARD_EULER)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(d_phase_change_solver);
    TBOX_ASSERT(!d_ls_var.isNull());
#endif

    if (input_db)
    {
        d_num_interface_cells = input_db->getDoubleWithDefault("num_interface_cells", 2.0);
        d_multiply_by_grad_phi_mag = input_db->getBoolWithDefault("multiply_by_grad_phi_mag", false);
        d_enable_source_monitoring = input_db->getBoolWithDefault("enable_source_monitoring", false);

        if (input_db->keyExists("time_stepping_type"))
        {
            d_time_stepping_type =
                IBAMR::string_to_enum<IBAMR::TimeSteppingType>(input_db->getString("time_stepping_type"));

            if (d_time_stepping_type != BACKWARD_EULER && d_time_stepping_type != FORWARD_EULER &&
                d_time_stepping_type != MIDPOINT_RULE)
            {
                TBOX_ERROR("Laser delta supports BACKWARD_EULER, FORWARD_EULER, or MIDPOINT_RULE geometry.\n");
            }
        }
    }

    if (d_num_interface_cells <= 0.0)
    {
        TBOX_ERROR(d_object_name << "::LaserDeltaSourceFunction(): num_interface_cells must be positive.\n");
    }

    if (d_multiply_by_grad_phi_mag)
    {
        auto var_db = VariableDatabase<NDIM>::getDatabase();
        auto context = var_db->getContext(object_name + "::SCRATCH");
        d_grad_phi_var = new CellVariable<NDIM, double>(object_name + "::grad_phi", NDIM);
        d_grad_phi_idx = var_db->registerVariableAndContext(d_grad_phi_var, context, IntVector<NDIM>(0));
    }

    return;
} // LaserDeltaSourceFunction

LaserDeltaSourceFunction::~LaserDeltaSourceFunction()
{
    auto var_db = VariableDatabase<NDIM>::getDatabase();
    if (d_grad_phi_idx >= 0) var_db->removePatchDataIndex(d_grad_phi_idx);
    return;
} // ~LaserDeltaSourceFunction

bool
LaserDeltaSourceFunction::isTimeDependent() const
{
    return true;
} // isTimeDependent

void
LaserDeltaSourceFunction::registerHeatFlux(HeatFluxPtr callback, void* context)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(callback);
#endif

    d_heat_flux = callback;
    d_heat_flux_context = context;

    return;
} // registerHeatFlux

void
LaserDeltaSourceFunction::setDataOnPatchHierarchy(int dst,
                                                  Pointer<Variable<NDIM>> var,
                                                  Pointer<PatchHierarchy<NDIM>> hierarchy,
                                                  double time,
                                                  bool initial_time,
                                                  int coarsest_ln,
                                                  int finest_ln)
{
    const int finest = hierarchy->getFinestLevelNumber();
    HierarchyCellDataOpsReal<NDIM, double> cell_ops(hierarchy, 0, finest);

    if (initial_time)
    {
        cell_ops.setToScalar(dst, 0.0);
        d_source_integral = 0.0;
        d_source_integral_pcm = 0.0;
        d_source_integral_gas = 0.0;
        d_source_time = time;
        return;
    }

    auto math = d_phase_change_solver->getHierarchyMathOps();
    auto var_db = VariableDatabase<NDIM>::getDatabase();
    const int current_idx = var_db->mapVariableAndContextToIndex(d_ls_var, d_phase_change_solver->getCurrentContext());
    const int new_idx = var_db->mapVariableAndContextToIndex(d_ls_var, d_phase_change_solver->getNewContext());
    const int scratch_idx = var_db->mapVariableAndContextToIndex(d_ls_var, d_phase_change_solver->getScratchContext());

#if !defined(NDEBUG)
    TBOX_ASSERT(current_idx >= 0);
    TBOX_ASSERT(new_idx >= 0);
    TBOX_ASSERT(scratch_idx >= 0);

    const auto factory = var_db->getPatchDescriptor()->getPatchDataFactory(scratch_idx);
    TBOX_ASSERT(!factory.isNull());
    if (d_multiply_by_grad_phi_mag)
    {
        TBOX_ASSERT(factory->getGhostCellWidth().min() >= 1);
    }
#endif

    for (int ln = 0; ln <= finest; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        if (d_multiply_by_grad_phi_mag) level->allocatePatchData(d_grad_phi_idx, time);
    }

    if (d_time_stepping_type == MIDPOINT_RULE)
        cell_ops.linearSum(scratch_idx, 0.5, current_idx, 0.5, new_idx);
    else
        cell_ops.copyData(scratch_idx, d_time_stepping_type == BACKWARD_EULER ? new_idx : current_idx);

    if (d_multiply_by_grad_phi_mag)
    {
        using Transaction = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
        Transaction transaction(scratch_idx,
                                "CONSERVATIVE_LINEAR_REFINE",
                                true,
                                "CONSERVATIVE_COARSEN",
                                "LINEAR",
                                false,
                                d_phase_change_solver->getPhysicalBcCoefs(d_ls_var).front());

        HierarchyGhostCellInterpolation fill;
        fill.initializeOperatorState(transaction, hierarchy);
        fill.fillData(time);

        math->grad(d_grad_phi_idx, d_grad_phi_var, 1.0, scratch_idx, d_ls_var, nullptr, time);
    }

    CartGridFunction::setDataOnPatchHierarchy(dst, var, hierarchy, time, false, 0, finest);
    if (d_heat_flux != nullptr)
    {
        d_heat_flux(dst, math, -1, time, time, time, d_heat_flux_context);
    }

    for (int ln = 0; ln <= finest; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        if (d_multiply_by_grad_phi_mag) level->deallocatePatchData(d_grad_phi_idx);
    }

    if (d_enable_source_monitoring) monitorSource(dst, hierarchy, time);
    return;
} // setDataOnPatchHierarchy

void
LaserDeltaSourceFunction::setDataOnPatch(int dst,
                                         Pointer<Variable<NDIM>> /*var*/,
                                         Pointer<Patch<NDIM>> patch,
                                         double /*data_time*/,
                                         bool initial_time,
                                         Pointer<PatchLevel<NDIM>> /*level*/)
{
    Pointer<CellData<NDIM, double>> Q = patch->getPatchData(dst);
    TBOX_ASSERT(Q);
    Q->fillAll(0.0);
    if (initial_time) return;

    auto var_db = VariableDatabase<NDIM>::getDatabase();
    const int scratch_idx = var_db->mapVariableAndContextToIndex(d_ls_var, d_phase_change_solver->getScratchContext());

    Pointer<CellData<NDIM, double>> phi = patch->getPatchData(scratch_idx);
    Pointer<CellData<NDIM, double>> gradient;
    if (d_multiply_by_grad_phi_mag)
    {
        gradient = patch->getPatchData(d_grad_phi_idx);
    }
    Pointer<CartesianPatchGeometry<NDIM>> geometry = patch->getPatchGeometry();
    double volume = 1.0;
    for (int axis = 0; axis < NDIM; ++axis) volume *= geometry->getDx()[axis];
    const double half_width = d_num_interface_cells * std::pow(volume, 1.0 / NDIM);

    for (Box<NDIM>::Iterator it(patch->getBox()); it; it++)
    {
        const CellIndex<NDIM> ci(it());
        const double phi_value = (*phi)(ci);
        (*Q)(ci) = IBTK::smooth_delta(phi_value, half_width);

        if (d_multiply_by_grad_phi_mag)
        {
            double grad_phi_mag = 0.0;
            for (int axis = 0; axis < NDIM; ++axis)
            {
                const double component = (*gradient)(ci, axis);
                grad_phi_mag = std::hypot(grad_phi_mag, component);
            }
            (*Q)(ci) *= grad_phi_mag;
        }
    }

    return;
} // setDataOnPatch

double
LaserDeltaSourceFunction::getSourceIntegral() const
{
    checkSourceMonitoringEnabled("getSourceIntegral");
    return d_source_integral;
} // getSourceIntegral

double
LaserDeltaSourceFunction::getSourceIntegralInPCM() const
{
    checkSourceMonitoringEnabled("getSourceIntegralInPCM");
    return d_source_integral_pcm;
} // getSourceIntegralInPCM

double
LaserDeltaSourceFunction::getSourceIntegralInGas() const
{
    checkSourceMonitoringEnabled("getSourceIntegralInGas");
    return d_source_integral_gas;
} // getSourceIntegralInGas

double
LaserDeltaSourceFunction::getSourceEvaluationTime() const
{
    checkSourceMonitoringEnabled("getSourceEvaluationTime");
    return d_source_time;
} // getSourceEvaluationTime

/////////////////////////////// PRIVATE //////////////////////////////////////

void
LaserDeltaSourceFunction::monitorSource(const int Q_idx, Pointer<PatchHierarchy<NDIM>> hierarchy, const double time)
{
    // The cell weights are the cell volumes, and zero in cells covered by a finer level, so
    // the sums below are over the composite grid.
    const int wgt_idx = d_phase_change_solver->getHierarchyMathOps()->getCellWeightPatchDescriptorIndex();

    // The Heaviside variable at the new time.
    Pointer<CellVariable<NDIM, double>> H_var = d_phase_change_solver->getHeavisideVariable();
#if !defined(NDEBUG)
    TBOX_ASSERT(H_var);
#endif
    const int H_idx = VariableDatabase<NDIM>::getDatabase()->mapVariableAndContextToIndex(
        H_var, d_phase_change_solver->getNewContext());
#if !defined(NDEBUG)
    TBOX_ASSERT(H_idx >= 0);
#endif

    double integral = 0.0, integral_pcm = 0.0;
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<CellData<NDIM, double>> Q_data = patch->getPatchData(Q_idx);
            Pointer<CellData<NDIM, double>> wgt_data = patch->getPatchData(wgt_idx);
            Pointer<CellData<NDIM, double>> H_data = patch->getPatchData(H_idx);
            for (Box<NDIM>::Iterator it(patch->getBox()); it; it++)
            {
                const CellIndex<NDIM> ci(it());
                const double dV = (*wgt_data)(ci);
                if (dV <= 0.0) continue;
                const double Q = (*Q_data)(ci);
                integral += Q * dV;
                integral_pcm += std::max(0.0, std::min(1.0, (*H_data)(ci))) * Q * dV;
            }
        }
    }

    d_source_integral = IBTK_MPI::sumReduction(integral);
    d_source_integral_pcm = IBTK_MPI::sumReduction(integral_pcm);
    d_source_integral_gas = d_source_integral - d_source_integral_pcm;
    d_source_time = time;
    return;
} // monitorSource

void
LaserDeltaSourceFunction::checkSourceMonitoringEnabled(const std::string& method_name) const
{
    if (!d_enable_source_monitoring)
    {
        TBOX_ERROR(d_object_name << "::" << method_name
                                 << "(): source monitoring is off. Set enable_source_monitoring = TRUE in the "
                                    "input database.\n");
    }
    return;
} // checkSourceMonitoringEnabled

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
