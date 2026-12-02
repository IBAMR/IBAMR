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
#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/VectorSignature.h>

#include <tbox/ConstPointer.h>
#include <tbox/Utilities.h>

#include <Box.h>
#include <PatchHierarchy.h>
#include <SAMRAIVectorReal.h>

#include <functional>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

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
FACPreconditionerStrategy::reinitializeOperatorState(const SAMRAIVectorReal<NDIM, double>& solution,
                                                     const SAMRAIVectorReal<NDIM, double>& rhs)
{
    deallocateOperatorState();
    initializeOperatorState(solution, rhs);
    return;
} // reinitializeOperatorState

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

Pointer<SAMRAIVectorReal<NDIM, double>>
FACPreconditionerStrategy::getLevelSAMRAIVectorReal(const SAMRAIVectorReal<NDIM, double>& vec, int level_num) const
{
    Pointer<SAMRAIVectorReal<NDIM, double>> level_vec = new SAMRAIVectorReal<NDIM, double>(
        vec.getName() + "::level_" + std::to_string(level_num), vec.getPatchHierarchy(), level_num, level_num);
    for (int comp = 0; comp < vec.getNumberOfComponents(); ++comp)
    {
        level_vec->addComponent(
            vec.getComponentVariable(comp), vec.getComponentDescriptorIndex(comp), vec.getControlVolumeIndex(comp));
    }
    return level_vec;
} // getLevelSAMRAIVectorReal

void
FACPreconditionerStrategy::getLayoutKeySpecialized(std::vector<int>& /*key*/) const
{
    return;
} // getLayoutKeySpecialized

bool
FACPreconditionerStrategy::reusingLayout()
{
    d_reusing_layout_called = true;
    return d_reusing_layout;
} // reusingLayout

void
FACPreconditionerStrategy::callReusingLayout(const std::string& function_name, const std::function<void()>& function)
{
    d_reusing_layout = true;
    d_reusing_layout_called = false;
    function();
    d_reusing_layout = false;
    checkReusingLayoutCalled(function_name);
    return;
} // callReusingLayout

bool
FACPreconditionerStrategy::canReuseLayout(const SAMRAIVectorReal<NDIM, double>& solution,
                                          const SAMRAIVectorReal<NDIM, double>& rhs,
                                          const int coarsest_ln,
                                          const int finest_ln)
{
    std::vector<int> layout_key;
    getLayoutKeySpecialized(layout_key);
    const Pointer<PatchHierarchy<NDIM>> hierarchy = solution.getPatchHierarchy();
    return layout_key == d_layout_key && solution.getCoarsestLevelNumber() == coarsest_ln &&
           solution.getFinestLevelNumber() == finest_ln &&
           detail::VectorSignature(solution).hasSameStructure(d_solution_signature) &&
           detail::VectorSignature(rhs).hasSameStructure(d_rhs_signature) &&
           !d_levels_identity.changed(*hierarchy, 0, hierarchy->getFinestLevelNumber());
} // canReuseLayout

void
FACPreconditionerStrategy::recordLayout(const SAMRAIVectorReal<NDIM, double>& solution,
                                        const SAMRAIVectorReal<NDIM, double>& rhs)
{
    const Pointer<PatchHierarchy<NDIM>> hierarchy = solution.getPatchHierarchy();
    d_levels_identity.changed(*hierarchy, 0, hierarchy->getFinestLevelNumber());
    d_solution_signature = detail::VectorSignature(solution);
    d_rhs_signature = detail::VectorSignature(rhs);
    d_layout_key.clear();
    getLayoutKeySpecialized(d_layout_key);
    return;
} // recordLayout

void
FACPreconditionerStrategy::clearLayoutRecord()
{
    d_levels_identity = detail::HierarchyLevelsIdentity();
    d_solution_signature = detail::VectorSignature();
    d_rhs_signature = detail::VectorSignature();
    d_layout_key.clear();
    return;
} // clearLayoutRecord

void
FACPreconditionerStrategy::clone_or_reuse_vector(Pointer<SAMRAIVectorReal<NDIM, double>>& clone,
                                                 const SAMRAIVectorReal<NDIM, double>& vec)
{
    if (clone && detail::VectorSignature(*clone).hasSameStructure(detail::VectorSignature(vec)))
    {
        clone->resetLevels(vec.getCoarsestLevelNumber(), vec.getFinestLevelNumber());
        return;
    }
    if (clone)
    {
        free_vector_components(*clone);
    }
    clone = vec.cloneVector(vec.getName());
    return;
} // clone_or_reuse_vector

void
FACPreconditionerStrategy::checkReusingLayoutCalled(const std::string& function_name) const
{
    if (!d_reusing_layout_called)
    {
        TBOX_ERROR(d_object_name << "::reinitializeOperatorState():\n"
                                 << "  " << function_name << " did not call reusingLayout() on reused layout data\n"
                                 << "  an override must call the function it overrides or reusingLayout(), or the\n"
                                 << "  subclass constructor must set d_reuse_layout to false\n");
    }
    return;
} // checkReusingLayoutCalled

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
