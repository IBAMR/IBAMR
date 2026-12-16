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

#ifndef included_IBAMR_staggered_pressure_extension
#define included_IBAMR_staggered_pressure_extension

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
namespace detail
{
/*!
 * \brief Whether the pressure fills of the staggered Stokes operators and preconditioners extend the coarse pressure
 * linearly beyond physical boundaries: the pressure has no boundary condition where the velocity is prescribed.
 */
constexpr bool EXTEND_P_COARSE_DATA_LINEARLY = true;
} // namespace detail
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_staggered_pressure_extension
