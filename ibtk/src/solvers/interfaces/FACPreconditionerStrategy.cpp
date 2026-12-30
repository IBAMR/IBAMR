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
#include <ibtk/GeneralSolver.h>
#include <ibtk/HierarchyMathOps.h>

#include <tbox/ConstPointer.h>
#include <tbox/Utilities.h>

#include <Box.h>
#include <CellVariable.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <SAMRAIVectorReal.h>
#include <SideVariable.h>
#include <Variable.h>

#include <ostream>
#include <string>
#include <utility>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// The name of the variables of the level control volumes, which all strategies share.
const std::string s_level_control_volume_name = "IBTK::FACPreconditionerStrategy::level_control_volumes";
} // namespace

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
FACPreconditionerStrategy::initializeLevelSolverState(GeneralSolver& solver,
                                                      const SAMRAIVectorReal<NDIM, double>& solution,
                                                      const SAMRAIVectorReal<NDIM, double>& rhs,
                                                      const int ln)
{
    Pointer<PatchHierarchy<NDIM>> hierarchy = solution.getPatchHierarchy();
    Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
    if (static_cast<int>(d_level_control_volume_levels.size()) <= ln)
    {
        d_level_control_volume_levels.resize(ln + 1);
        d_level_control_volume_ops.resize(ln + 1);
    }
    if (d_level_control_volume_levels[ln].getPointer() != level.getPointer())
    {
        // The hierarchy has replaced the level, at a regrid, since its control volumes were computed. Weights on a
        // one-level range are not masked by finer levels. The constructor deallocates the shared cell weights unless
        // they are requested, so request them at once.
        d_level_control_volume_ops[ln] = new HierarchyMathOps(s_level_control_volume_name, hierarchy, ln, ln);
        d_level_control_volume_ops[ln]->getCellWeightPatchDescriptorIndex();
        d_level_control_volume_levels[ln] = level;
    }
    Pointer<HierarchyMathOps> level_math_ops = d_level_control_volume_ops[ln];
    for (const SAMRAIVectorReal<NDIM, double>* vec : { &solution, &rhs })
    {
        for (int comp = 0; comp < vec->getNumberOfComponents(); ++comp)
        {
            const int cvol_idx = vec->getControlVolumeIndex(comp);
            if (cvol_idx < 0) continue;
            Pointer<Variable<NDIM>> var = vec->getComponentVariable(comp);
            Pointer<CellVariable<NDIM, double>> cc_var = var;
            Pointer<SideVariable<NDIM, double>> sc_var = var;
            if (cc_var)
            {
                d_level_control_volume_idx[cvol_idx] = level_math_ops->getCellWeightPatchDescriptorIndex();
            }
            else if (sc_var)
            {
                d_level_control_volume_idx[cvol_idx] = level_math_ops->getSideWeightPatchDescriptorIndex();
            }
            else
            {
                TBOX_ERROR(d_object_name << "::initializeLevelSolverState():\n"
                                         << "  component " << comp << " of vector " << vec->getName()
                                         << " has control volumes but is neither cell-centered nor side-centered\n");
            }
        }
    }
    solver.initializeSolverState(*getLevelSAMRAIVectorReal(solution, ln), *getLevelSAMRAIVectorReal(rhs, ln));
    return;
} // initializeLevelSolverState

void
FACPreconditionerStrategy::releaseReplacedLevelControlVolumes(Pointer<PatchHierarchy<NDIM>> hierarchy)
{
    for (int ln = 0; ln < static_cast<int>(d_level_control_volume_levels.size()); ++ln)
    {
        if (!d_level_control_volume_levels[ln]) continue;
        if (ln > hierarchy->getFinestLevelNumber() ||
            hierarchy->getPatchLevel(ln).getPointer() != d_level_control_volume_levels[ln].getPointer())
        {
            d_level_control_volume_levels[ln].setNull();
            d_level_control_volume_ops[ln].setNull();
        }
    }
    return;
} // releaseReplacedLevelControlVolumes

Pointer<SAMRAIVectorReal<NDIM, double>>
FACPreconditionerStrategy::getLevelSAMRAIVectorReal(const SAMRAIVectorReal<NDIM, double>& vec, int level_num) const
{
    Pointer<SAMRAIVectorReal<NDIM, double>> level_vec = new SAMRAIVectorReal<NDIM, double>(
        vec.getName() + "::level_" + std::to_string(level_num), vec.getPatchHierarchy(), level_num, level_num);
    const bool has_level_control_volumes = level_num < static_cast<int>(d_level_control_volume_levels.size()) &&
                                           d_level_control_volume_levels[level_num] &&
                                           d_level_control_volume_levels[level_num].getPointer() ==
                                               vec.getPatchHierarchy()->getPatchLevel(level_num).getPointer();
    for (int comp = 0; comp < vec.getNumberOfComponents(); ++comp)
    {
        int cvol_idx = vec.getControlVolumeIndex(comp);
        if (has_level_control_volumes && cvol_idx >= 0)
        {
            const auto it = d_level_control_volume_idx.find(cvol_idx);
            if (it != d_level_control_volume_idx.end()) cvol_idx = it->second;
        }
        level_vec->addComponent(vec.getComponentVariable(comp), vec.getComponentDescriptorIndex(comp), cvol_idx);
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
