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

/////////////////////////////// INCLUDE GUARD ////////////////////////////////

#ifndef included_IBTK_FillBoundarySetup
#define included_IBTK_FillBoundarySetup

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/HierarchyGhostCellInterpolation.h>

#include <string>
#include <vector>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief Physical-boundary set-up of the components of a HierarchyGhostCellInterpolation, which detects when it
 * changes.
 *
 * The set-up of a component is its extrapolation type and which of its Robin boundary condition coefficient objects are
 * null. A fill creates its physical boundary operators from this set-up when it is built, and
 * resetTransactionComponents() does not replace them. A class that resets a cached fill at every call therefore
 * rebuilds the fill whenever changed() returns true, together with HierarchyLevelsIdentity.
 *
 * The set-up stores no pointers: the reset installs the current coefficient objects, so changed() ignores the
 * replacement of one non-null object by another.
 */
class FillBoundarySetup
{
public:
    /*!
     * \brief Construct an empty set-up, which differs from the set-up of every component list.
     */
    FillBoundarySetup() = default;

    /*!
     * \brief Replace this set-up by the set-up of \a comps.
     *
     * \return true if the number of components, the extrapolation type of any component, or the pattern of null
     * Robin boundary condition coefficient objects of any component differs from the previous call, which includes the
     * first call. The list must contain at least one component.
     */
    bool changed(const std::vector<HierarchyGhostCellInterpolation::InterpolationTransactionComponent>& comps);

private:
    /*!
     * \name Data that determine the set-up: for each component, the extrapolation type and whether each Robin boundary
     * condition coefficient object is null.
     */
    //\{
    std::vector<std::string> d_extrap_types;
    std::vector<std::vector<bool>> d_null_robin_bc_coefs;
    //\}
};
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_FillBoundarySetup
