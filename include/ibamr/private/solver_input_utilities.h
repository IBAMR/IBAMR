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

#ifndef included_IBAMR_private_solver_input_utilities
#define included_IBAMR_private_solver_input_utilities

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

#include <tbox/Database.h>

#include <string>
#include <vector>

/////////////////////////////// FUNCTION DECLARATIONS ////////////////////////

namespace IBAMR
{
namespace detail
{
/*!
 * Stop with an error if \p db has the solver or preconditioner database \p db_key but none of the type keys
 * \p type_keys. \p caller names the calling function in the error message.
 */
void require_type_key_for_solver_database(SAMRAI::tbox::Database& db,
                                          const std::string& db_key,
                                          const std::vector<std::string>& type_keys,
                                          const std::string& caller);
} // namespace detail
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_private_solver_input_utilities
