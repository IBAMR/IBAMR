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

#include <ibtk/FACPreconditionerStrategy.h>
#include <ibtk/HierarchyMathOps.h>

#include <tbox/ConstPointer.h>
#include <tbox/Utilities.h>

#include <Box.h>
#include <CellVariable.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <SAMRAIVectorReal.h>
#include <SideVariable.h>

#include <ostream>
#include <string>
#include <utility>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

/////////////////////////////// PUBLIC ///////////////////////////////////////

FACPreconditionerStrategy::FACPreconditionerStrategy(std::string object_name) : d_object_name(std::move(object_name))
{
    // intentionally blank
    return;
} // FACPreconditionerStrategy

const std::string&
FACPreconditionerStrategy::getName() const
{
    return d_object_name;
} // getName

bool
FACPreconditionerStrategy::getIsInitialized() const
{
    return d_is_initialized;
} // getIsInitialized

void
FACPreconditionerStrategy::setFACPreconditioner(ConstPointer<FACPreconditioner> preconditioner)
{
    d_preconditioner = preconditioner;
    return;
} // setFACPreconditioner

void
FACPreconditionerStrategy::setSolutionTime(double solution_time)
{
    d_solution_time = solution_time;
    return;
} // setSolutionTime

double
FACPreconditionerStrategy::getSolutionTime() const
{
    return d_solution_time;
} // getSolutionTime

void
FACPreconditionerStrategy::setTimeInterval(double current_time, double new_time)
{
    d_current_time = current_time;
    d_new_time = new_time;
    return;
} // setTimeInterval

std::pair<double, double>
FACPreconditionerStrategy::getTimeInterval() const
{
    return std::make_pair(d_current_time, d_new_time);
} // getTimeInterval

double
FACPreconditionerStrategy::getDt() const
{
    return d_new_time - d_current_time;
} // getDt

void
FACPreconditionerStrategy::initializeOperatorState(const SAMRAIVectorReal<NDIM, double>& /*solution*/,
                                                   const SAMRAIVectorReal<NDIM, double>& /*rhs*/)
{
    d_is_initialized = true;
    return;
} // initializeOperatorState

void
FACPreconditionerStrategy::deallocateOperatorState()
{
    d_is_initialized = false;
    return;
} // deallocateOperatorState

void
FACPreconditionerStrategy::allocateScratchData()
{
    // intentionally blank
    return;
}

void
FACPreconditionerStrategy::deallocateScratchData()
{
    // intentionally blank
    return;
}

/////////////////////////////// PROTECTED ////////////////////////////////////

void
FACPreconditionerStrategy::allocateLevelControlVolumes(const SAMRAIVectorReal<NDIM, double>& vec,
                                                       const int coarsest_ln,
                                                       const int finest_ln)
{
    if (coarsest_ln > finest_ln) return;

    bool has_cell_control_volumes = false, has_side_control_volumes = false;
    for (int comp = 0; comp < vec.getNumberOfComponents(); ++comp)
    {
        if (vec.getControlVolumeIndex(comp) < 0)
        {
            continue;
        }
        Pointer<Variable<NDIM>> var = vec.getComponentVariable(comp);
        Pointer<CellVariable<NDIM, double>> cc_var = var;
        Pointer<SideVariable<NDIM, double>> sc_var = var;
        if (cc_var)
        {
            has_cell_control_volumes = true;
        }
        if (sc_var)
        {
            has_side_control_volumes = true;
        }
    }

    // Weights on a one-level range are unmasked by finer levels.
    HierarchyMathOps level_math_ops(
        d_object_name + "::level_control_volumes", vec.getPatchHierarchy(), coarsest_ln, coarsest_ln);
    d_level_cell_control_volume_idx =
        has_cell_control_volumes ? level_math_ops.getCellWeightPatchDescriptorIndex() : invalid_index;
    d_level_side_control_volume_idx =
        has_side_control_volumes ? level_math_ops.getSideWeightPatchDescriptorIndex() : invalid_index;
    for (int ln = coarsest_ln + 1; ln <= finest_ln; ++ln)
    {
        level_math_ops.resetLevels(ln, ln);
    }
    return;
} // allocateLevelControlVolumes

void
FACPreconditionerStrategy::deallocateLevelControlVolumes(Pointer<PatchHierarchy<NDIM>> hierarchy,
                                                         const int coarsest_ln,
                                                         const int finest_ln)
{
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        if (d_level_cell_control_volume_idx != invalid_index && level->checkAllocated(d_level_cell_control_volume_idx))
        {
            level->deallocatePatchData(d_level_cell_control_volume_idx);
        }
        if (d_level_side_control_volume_idx != invalid_index && level->checkAllocated(d_level_side_control_volume_idx))
        {
            level->deallocatePatchData(d_level_side_control_volume_idx);
        }
    }
    return;
} // deallocateLevelControlVolumes

Pointer<SAMRAIVectorReal<NDIM, double>>
FACPreconditionerStrategy::getLevelSAMRAIVectorReal(const SAMRAIVectorReal<NDIM, double>& vec, int level_num) const
{
    Pointer<SAMRAIVectorReal<NDIM, double>> level_vec = new SAMRAIVectorReal<NDIM, double>(
        vec.getName() + "::level_" + std::to_string(level_num), vec.getPatchHierarchy(), level_num, level_num);
    for (int comp = 0; comp < vec.getNumberOfComponents(); ++comp)
    {
        Pointer<Variable<NDIM>> var = vec.getComponentVariable(comp);
        Pointer<CellVariable<NDIM, double>> cc_var = var;
        Pointer<SideVariable<NDIM, double>> sc_var = var;
        int cvol_idx = vec.getControlVolumeIndex(comp);
        if (cvol_idx >= 0)
        {
            if (cc_var)
            {
                cvol_idx = d_level_cell_control_volume_idx;
            }
            else if (sc_var)
            {
                cvol_idx = d_level_side_control_volume_idx;
            }
            else
            {
                TBOX_ERROR(d_object_name << "::getLevelSAMRAIVectorReal():\n"
                                         << "  component " << comp << " of vector " << vec.getName()
                                         << " is neither cell-centered nor side-centered\n");
            }
        }
        level_vec->addComponent(var, vec.getComponentDescriptorIndex(comp), cvol_idx);
    }
    return level_vec;
} // getLevelSAMRAIVectorReal

void
FACPreconditionerStrategy::printClassData(std::ostream& stream)
{
    stream << "\n"
           << "object_name = " << d_object_name << "\n"
           << "is_initialized = " << d_is_initialized << "\n"
           << "solution_time = " << d_solution_time << "\n"
           << "current_time = " << d_current_time << "\n"
           << "new_time = " << d_new_time << "\n";
    return;
} // printClassData

/////////////////////////////// PRIVATE //////////////////////////////////////

//////////////////////////////////////////////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
