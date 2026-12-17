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

#ifndef included_IBAMR_stokes_null_space_vectors
#define included_IBAMR_stokes_null_space_vectors

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

#include <tbox/Pointer.h>

#include <SAMRAIVectorReal.h>

#include <string>
#include <vector>

namespace IBAMR
{
namespace detail
{
/*!
 * \brief Construct the unit velocities, if \a has_velocity_null_space, and the constant pressure, if
 * \a has_pressure_null_space and \a vec has a pressure component, normalized in the inner product of \a vec.
 *
 * The caller frees the vectors with IBTK::free_vector_components().
 */
std::vector<SAMRAI::tbox::Pointer<SAMRAI::solv::SAMRAIVectorReal<NDIM, double>>>
construct_stokes_null_space_vectors(const SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& vec,
                                    const std::string& name_prefix,
                                    double time,
                                    bool has_velocity_null_space,
                                    bool has_pressure_null_space);
} // namespace detail
} // namespace IBAMR

#endif // #ifndef included_IBAMR_stokes_null_space_vectors
