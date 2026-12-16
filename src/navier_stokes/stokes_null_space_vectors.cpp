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

#include <ibamr/private/stokes_null_space_vectors.h>

#include <ibtk/NormOps.h>

#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <CellData.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <SAMRAIVectorReal.h>
#include <SideData.h>

#include <string>
#include <vector>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
namespace detail
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Set the velocity stored in component 0 of vec to the unit vector in direction k.
void
set_unit_velocity(const SAMRAIVectorReal<NDIM, double>& vec, const unsigned int k)
{
    Pointer<PatchHierarchy<NDIM>> hierarchy = vec.getPatchHierarchy();
    for (int ln = vec.getCoarsestLevelNumber(); ln <= vec.getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<PatchData<NDIM>> data = patch->getPatchData(vec.getComponentDescriptorIndex(0));
            Pointer<SideData<NDIM, double>> sc_data = data;
            Pointer<CellData<NDIM, double>> cc_data = data;
            if (sc_data)
            {
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    sc_data->getArrayData(d).fillAll(d == k ? 1.0 : 0.0);
                }
            }
            else if (cc_data)
            {
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    cc_data->fill(d == k ? 1.0 : 0.0, d);
                }
            }
            else
            {
                TBOX_ERROR("set_unit_velocity():\n"
                           << "  the velocity must be side-centered or cell-centered\n");
            }
        }
    }
}
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

std::vector<Pointer<SAMRAIVectorReal<NDIM, double>>>
construct_stokes_null_space_vectors(const SAMRAIVectorReal<NDIM, double>& vec,
                                    const std::string& name_prefix,
                                    const double time,
                                    const bool has_velocity_nullspace,
                                    const bool has_pressure_nullspace)
{
    std::vector<Pointer<SAMRAIVectorReal<NDIM, double>>> nul_vecs;
    if (has_velocity_nullspace)
    {
        for (unsigned int k = 0; k < NDIM; ++k)
        {
            nul_vecs.push_back(vec.cloneVector(name_prefix + "U_" + std::to_string(k)));
            nul_vecs.back()->allocateVectorData(time);
            nul_vecs.back()->setToScalar(0.0);
            set_unit_velocity(*nul_vecs.back(), k);
        }
    }

    if (has_pressure_nullspace && vec.getNumberOfComponents() > 1)
    {
        nul_vecs.push_back(vec.cloneVector(name_prefix + "p"));
        nul_vecs.back()->allocateVectorData(time);
        nul_vecs.back()->setToScalar(0.0);
        Pointer<PatchHierarchy<NDIM>> hierarchy = vec.getPatchHierarchy();
        for (int ln = vec.getCoarsestLevelNumber(); ln <= vec.getFinestLevelNumber(); ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<CellData<NDIM, double>> P_nul_data =
                    patch->getPatchData(nul_vecs.back()->getComponentDescriptorIndex(1));
                P_nul_data->fill(1.0, patch->getBox());
            }
        }
    }

    // Normalize the basis vectors for the null space.
    for (const auto& nul_vec : nul_vecs)
    {
        const double nul_L2_norm = IBTK::NormOps::L2Norm(nul_vec.getPointer());
        if (nul_L2_norm == 0.0)
        {
            TBOX_ERROR("construct_stokes_null_space_vectors():\n"
                       << "  null space vector " << nul_vec->getName() << " has zero norm\n");
        }
        nul_vec->scale(1.0 / nul_L2_norm, nul_vec);
    }
    return nul_vecs;
} // construct_stokes_null_space_vectors

//////////////////////////////////////////////////////////////////////////////

} // namespace detail
} // namespace IBAMR
