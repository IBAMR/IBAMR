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

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/private/solver_input_utilities.h>

#include <tbox/Utilities.h>

#include <algorithm>
#include <sstream>

#include <ibamr/app_namespaces.h>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
namespace detail
{
void
require_type_key_for_solver_database(Database& db,
                                     const std::string& db_key,
                                     const std::vector<std::string>& type_keys,
                                     const std::string& caller)
{
    if (!db.keyExists(db_key)) return;
    if (std::any_of(
            type_keys.begin(), type_keys.end(), [&db](const std::string& type_key) { return db.keyExists(type_key); }))
        return;
    std::ostringstream keys;
    for (std::size_t k = 0; k < type_keys.size(); ++k)
    {
        if (k > 0) keys << " or ";
        keys << type_keys[k];
    }
    TBOX_ERROR(caller << ":\n"
                      << "  " << db_key << " is given without " << keys.str() << "\n");
} // require_type_key_for_solver_database
} // namespace detail
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
