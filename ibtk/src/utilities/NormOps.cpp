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

#include <ibtk/IBTK_MPI.h>
#include <ibtk/NormOps.h>

#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <CellData.h>
#include <CellVariable.h>
#include <EdgeData.h>
#include <EdgeVariable.h>
#include <FaceData.h>
#include <FaceVariable.h>
#include <IntVector.h>
#include <NodeData.h>
#include <NodeVariable.h>
#include <Patch.h>
#include <PatchCellDataNormOpsReal.h>
#include <PatchData.h>
#include <PatchEdgeDataNormOpsReal.h>
#include <PatchFaceDataNormOpsReal.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <PatchNodeDataNormOpsReal.h>
#include <PatchSideDataNormOpsReal.h>
#include <SAMRAIVectorReal.h>
#include <SideData.h>
#include <SideVariable.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <numeric>
#include <string>
#include <vector>

#include <ibtk/namespaces.h> // IWYU pragma: keep

namespace SAMRAI
{
namespace hier
{
template <int DIM>
class Box;
} // namespace hier
} // namespace SAMRAI

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// WARNING: This function will sort the input vector in ascending order.
inline double
accurate_sum(std::vector<double>& vec)
{
    if (vec.size() == 1) return vec[0];
    std::sort(vec.begin(), vec.end(), std::less<double>());
    return std::accumulate(vec.begin(), vec.end(), 0.0);
} // accurate_sum

// WARNING: This function will sort the input vector in ascending order.
inline double
accurate_sum_of_squares(std::vector<double>& vec)
{
    if (vec.size() == 1) return vec[0] * vec[0];
    std::sort(vec.begin(), vec.end(), std::less<double>());
    return std::inner_product(vec.begin(), vec.end(), vec.begin(), 0.0);
} // accurate_sum_of_squares

// If component comp has the variable type VariableType, call function(patch_ops, data, patch_box, cvol) on each of its
// patches, with cvol null if the component has no control volume, and return true. Otherwise return false.
template <class VariableType, class DataType, class PatchOps, class Function>
bool
for_each_patch(const SAMRAIVectorReal<NDIM, double>* const samrai_vector, const int comp, Function& function)
{
    Pointer<VariableType> comp_var = samrai_vector->getComponentVariable(comp);
    if (!comp_var)
    {
        return false;
    }
    PatchOps patch_ops;
    Pointer<PatchHierarchy<NDIM>> hierarchy = samrai_vector->getPatchHierarchy();
    const int comp_idx = samrai_vector->getComponentDescriptorIndex(comp);
    const int cvol_idx = samrai_vector->getControlVolumeIndex(comp);
    const bool has_cvol = cvol_idx >= 0;
    for (int ln = samrai_vector->getCoarsestLevelNumber(); ln <= samrai_vector->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<DataType> comp_data = patch->getPatchData(comp_idx);
            Pointer<DataType> cvol_data = has_cvol ? patch->getPatchData(cvol_idx) : Pointer<PatchData<NDIM>>(nullptr);
            function(patch_ops, comp_data, patch->getBox(), cvol_data);
        }
    }
    return true;
} // for_each_patch

// Call function(patch_ops, data, patch_box, cvol), as for for_each_patch(), on every patch of every component. Stop
// with an error that begins with caller if a component is not cell, node, side, face, or edge data.
template <class Function>
void
for_each_component_patch(const SAMRAIVectorReal<NDIM, double>* const samrai_vector,
                         const std::string& caller,
                         Function function)
{
    for (int comp = 0; comp < samrai_vector->getNumberOfComponents(); ++comp)
    {
        // SAMRAIVectorReal provides default operations only for these five data types.
        const bool found =
            for_each_patch<CellVariable<NDIM, double>, CellData<NDIM, double>, PatchCellDataNormOpsReal<NDIM, double>>(
                samrai_vector, comp, function) ||
            for_each_patch<NodeVariable<NDIM, double>, NodeData<NDIM, double>, PatchNodeDataNormOpsReal<NDIM, double>>(
                samrai_vector, comp, function) ||
            for_each_patch<SideVariable<NDIM, double>, SideData<NDIM, double>, PatchSideDataNormOpsReal<NDIM, double>>(
                samrai_vector, comp, function) ||
            for_each_patch<FaceVariable<NDIM, double>, FaceData<NDIM, double>, PatchFaceDataNormOpsReal<NDIM, double>>(
                samrai_vector, comp, function) ||
            for_each_patch<EdgeVariable<NDIM, double>, EdgeData<NDIM, double>, PatchEdgeDataNormOpsReal<NDIM, double>>(
                samrai_vector, comp, function);
        if (!found)
        {
            TBOX_ERROR(caller << ":\n  component " << comp << " (variable "
                              << samrai_vector->getComponentVariable(comp)->getName()
                              << ") is not cell, node, side, face, or edge data.\n");
        }
    }
} // for_each_component_patch
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

double
NormOps::L1Norm(const SAMRAIVectorReal<NDIM, double>* const samrai_vector, const bool local_only)
{
    const double L1_norm_local = L1Norm_local(samrai_vector);
    if (local_only) return L1_norm_local;

    const int nprocs = IBTK_MPI::getNodes();
    std::vector<double> L1_norm_proc(nprocs, 0.0);
    IBTK_MPI::allGather(L1_norm_local, &L1_norm_proc[0]);
    const double ret_val = accurate_sum(L1_norm_proc);
    return ret_val;
} // L1Norm

double
NormOps::L2Norm(const SAMRAIVectorReal<NDIM, double>* const samrai_vector, const bool local_only)
{
    const double L2_norm_local = L2Norm_local(samrai_vector);
    if (local_only) return L2_norm_local;

    const int nprocs = IBTK_MPI::getNodes();
    std::vector<double> L2_norm_proc(nprocs, 0.0);
    IBTK_MPI::allGather(L2_norm_local, &L2_norm_proc[0]);
    const double ret_val = std::sqrt(accurate_sum_of_squares(L2_norm_proc));
    return ret_val;
} // L2Norm

double
NormOps::maxNorm(const SAMRAIVectorReal<NDIM, double>* const samrai_vector, const bool local_only)
{
    return samrai_vector->maxNorm(local_only);
} // maxNorm

/////////////////////////////// PROTECTED ////////////////////////////////////

/////////////////////////////// PRIVATE //////////////////////////////////////

double
NormOps::L1Norm_local(const SAMRAIVectorReal<NDIM, double>* const samrai_vector)
{
    std::vector<double> L1_norm_local_patch;
    for_each_component_patch(samrai_vector,
                             "IBTK::NormOps::L1Norm_local()",
                             [&](const auto& patch_ops, const auto& data, const Box<NDIM>& patch_box, const auto& cvol)
                             { L1_norm_local_patch.push_back(patch_ops.L1Norm(data, patch_box, cvol)); });
    return accurate_sum(L1_norm_local_patch);
} // L1Norm_local

double
NormOps::L2Norm_local(const SAMRAIVectorReal<NDIM, double>* const samrai_vector)
{
    std::vector<double> L2_norm_local_patch;
    for_each_component_patch(samrai_vector,
                             "IBTK::NormOps::L2Norm_local()",
                             [&](const auto& patch_ops, const auto& data, const Box<NDIM>& patch_box, const auto& cvol)
                             { L2_norm_local_patch.push_back(patch_ops.L2Norm(data, patch_box, cvol)); });
    return std::sqrt(accurate_sum_of_squares(L2_norm_local_patch));
} // L2Norm_local

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
