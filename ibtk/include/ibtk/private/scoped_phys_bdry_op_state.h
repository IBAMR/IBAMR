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

#ifndef included_IBTK_private_scoped_phys_bdry_op_state
#define included_IBTK_private_scoped_phys_bdry_op_state

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/RobinPhysBdryPatchStrategy.h>

#include <set>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief Restore the patch data indices and the homogeneous flag of a RobinPhysBdryPatchStrategy when the object goes
 * out of scope. A caller that uses an operator which others share sets the indices and the flag for its own use, and
 * this class returns them to the values that the previous user set. RobinPhysBdryPatchStrategy has no public getter
 * for the indices, so the class is its friend.
 */
class ScopedPhysBdryOpState
{
public:
    explicit ScopedPhysBdryOpState(RobinPhysBdryPatchStrategy& op)
        : d_op(op), d_patch_data_indices(op.d_patch_data_indices), d_homogeneous_bc(op.d_homogeneous_bc)
    {
    }

    ~ScopedPhysBdryOpState()
    {
        d_op.d_patch_data_indices = d_patch_data_indices;
        d_op.d_homogeneous_bc = d_homogeneous_bc;
    }

    ScopedPhysBdryOpState(const ScopedPhysBdryOpState&) = delete;
    ScopedPhysBdryOpState& operator=(const ScopedPhysBdryOpState&) = delete;

private:
    RobinPhysBdryPatchStrategy& d_op;
    std::set<int> d_patch_data_indices;
    bool d_homogeneous_bc;
};
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_scoped_phys_bdry_op_state
