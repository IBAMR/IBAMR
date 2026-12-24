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

#include <ibtk/private/CoarseFineGhostFillPatch.h>

#include <tbox/Array.h>
#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <BoundaryBox.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <PatchLevel.h>
#include <RefineAlgorithm.h>
#include <RefineSchedule.h>
#include <SideData.h>
#include <SideVariable.h>
#include <Variable.h>
#include <VariableContext.h>
#include <VariableDatabase.h>

#include <string>
#include <type_traits>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
constexpr int FINE_FACE_INDICATOR_GHOST_WIDTH = 1;

template <class Data>
constexpr bool IS_SIDE_DATA = std::is_same<Data, SideData<NDIM, double>>::value;
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

template <class Data>
void
compute_coarse_part_on_patch(const CoarseFineInterpolationScheme& scheme,
                             Patch<NDIM>& fine,
                             const Patch<NDIM>& coarse,
                             const std::set<int>& patch_data_indices,
                             const Array<BoundaryBox<NDIM>>& cf_bdry_codim1_boxes,
                             const IntVector<NDIM>& ratio,
                             const int layers,
                             const int fine_face_indicator_idx)
{
    if (cf_bdry_codim1_boxes.size() == 0)
    {
        return;
    }

    for (const auto& patch_data_index : patch_data_indices)
    {
        Pointer<Data> fdata = fine.getPatchData(patch_data_index);
        Pointer<Data> cdata = coarse.getPatchData(patch_data_index);
        Pointer<SideData<NDIM, int>> fine_face_indicator;
        if constexpr (IS_SIDE_DATA<Data>)
        {
            fine_face_indicator = fine.getPatchData(fine_face_indicator_idx);
        }
#if !defined(NDEBUG)
        TBOX_ASSERT(fdata);
        TBOX_ASSERT(cdata);
        TBOX_ASSERT(cdata->getDepth() == fdata->getDepth());
        if constexpr (IS_SIDE_DATA<Data>)
        {
            TBOX_ASSERT(fine_face_indicator);
            TBOX_ASSERT((fine_face_indicator->getGhostCellWidth()).max() == FINE_FACE_INDICATOR_GHOST_WIDTH);
            TBOX_ASSERT((fine_face_indicator->getGhostCellWidth()).min() == FINE_FACE_INDICATOR_GHOST_WIDTH);
        }
#endif
        const IntVector<NDIM> ghost_width_to_fill = layers;
        Pointer<CartesianPatchGeometry<NDIM>> pgeom_fine = fine.getPatchGeometry();
        const Box<NDIM>& patch_box_fine = fine.getBox();
        for (int k = 0; k < cf_bdry_codim1_boxes.size(); ++k)
        {
            const BoundaryBox<NDIM>& bdry_box = cf_bdry_codim1_boxes[k];
            const CoarseFineBoundaryFillBox boundary_fill_box = { pgeom_fine->getBoundaryFillBox(
                                                                      bdry_box, patch_box_fine, ghost_width_to_fill),
                                                                  static_cast<int>(bdry_box.getLocationIndex()),
                                                                  ratio };
            if constexpr (IS_SIDE_DATA<Data>)
            {
                scheme.coarsePart(*cdata, *fdata, *fine_face_indicator, boundary_fill_box);
            }
            else
            {
                scheme.coarsePart(*cdata, *fdata, boundary_fill_box);
            }
        }
    }
    return;
} // compute_coarse_part_on_patch

template <class Data>
void
complete_on_patch(const CoarseFineInterpolationScheme& scheme,
                  Patch<NDIM>& patch,
                  const std::set<int>& patch_data_indices,
                  const Array<BoundaryBox<NDIM>>& cf_bdry_codim1_boxes,
                  const IntVector<NDIM>& ratio,
                  const int layers,
                  const int fine_face_indicator_idx)
{
    // Check to see if there are any co-dimension 1 coarse-fine boundary boxes
    // associated with the patch; if not, there is nothing to do.
    if (cf_bdry_codim1_boxes.size() == 0)
    {
        return;
    }

    for (const int patch_data_index : patch_data_indices)
    {
        Pointer<Data> data = patch.getPatchData(patch_data_index);
#if !defined(NDEBUG)
        TBOX_ASSERT(data);
#endif
        const IntVector<NDIM> ghost_width_to_fill = layers;
        Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
        const Box<NDIM>& patch_box = patch.getBox();
        if constexpr (IS_SIDE_DATA<Data>)
        {
            // The copy gives each boundary fill box the values from before any of them was filled.
            SideData<NDIM, double> data_copy(data->getBox(), data->getDepth(), data->getGhostCellWidth());
            data_copy.copyOnBox(*data, data->getGhostBox());
            Pointer<SideData<NDIM, int>> fine_face_indicator = patch.getPatchData(fine_face_indicator_idx);
#if !defined(NDEBUG)
            TBOX_ASSERT(fine_face_indicator);
            TBOX_ASSERT((fine_face_indicator->getGhostCellWidth()).max() == FINE_FACE_INDICATOR_GHOST_WIDTH);
            TBOX_ASSERT((fine_face_indicator->getGhostCellWidth()).min() == FINE_FACE_INDICATOR_GHOST_WIDTH);
#endif
            for (int k = 0; k < cf_bdry_codim1_boxes.size(); ++k)
            {
                const BoundaryBox<NDIM>& bdry_box = cf_bdry_codim1_boxes[k];
                const CoarseFineBoundaryFillBox boundary_fill_box = { pgeom->getBoundaryFillBox(
                                                                          bdry_box, patch_box, ghost_width_to_fill),
                                                                      static_cast<int>(bdry_box.getLocationIndex()),
                                                                      ratio };
                scheme.complete(data_copy, data_copy, *data, *fine_face_indicator, boundary_fill_box);
            }
        }
        else
        {
            for (int k = 0; k < cf_bdry_codim1_boxes.size(); ++k)
            {
                const BoundaryBox<NDIM>& bdry_box = cf_bdry_codim1_boxes[k];
                const CoarseFineBoundaryFillBox boundary_fill_box = { pgeom->getBoundaryFillBox(
                                                                          bdry_box, patch_box, ghost_width_to_fill),
                                                                      static_cast<int>(bdry_box.getLocationIndex()),
                                                                      ratio };
                scheme.complete(*data, *data, *data, boundary_fill_box);
            }
        }
    }
    return;
} // complete_on_patch

template void compute_coarse_part_on_patch<CellData<NDIM, double>>(const CoarseFineInterpolationScheme&,
                                                                   Patch<NDIM>&,
                                                                   const Patch<NDIM>&,
                                                                   const std::set<int>&,
                                                                   const Array<BoundaryBox<NDIM>>&,
                                                                   const IntVector<NDIM>&,
                                                                   int,
                                                                   int);
template void compute_coarse_part_on_patch<SideData<NDIM, double>>(const CoarseFineInterpolationScheme&,
                                                                   Patch<NDIM>&,
                                                                   const Patch<NDIM>&,
                                                                   const std::set<int>&,
                                                                   const Array<BoundaryBox<NDIM>>&,
                                                                   const IntVector<NDIM>&,
                                                                   int,
                                                                   int);
template void complete_on_patch<CellData<NDIM, double>>(const CoarseFineInterpolationScheme&,
                                                        Patch<NDIM>&,
                                                        const std::set<int>&,
                                                        const Array<BoundaryBox<NDIM>>&,
                                                        const IntVector<NDIM>&,
                                                        int,
                                                        int);
template void complete_on_patch<SideData<NDIM, double>>(const CoarseFineInterpolationScheme&,
                                                        Patch<NDIM>&,
                                                        const std::set<int>&,
                                                        const Array<BoundaryBox<NDIM>>&,
                                                        const IntVector<NDIM>&,
                                                        int,
                                                        int);

void
refine_on_temporary_level(RefineOperator<NDIM>& refine_op,
                          Patch<NDIM>& fine,
                          const Patch<NDIM>& coarse,
                          const std::set<int>& patch_data_indices,
                          const Box<NDIM>& fine_box,
                          const IntVector<NDIM>& ratio)
{
    for (const int patch_data_index : patch_data_indices)
    {
        refine_op.refine(fine, coarse, patch_data_index, patch_data_index, fine_box, ratio);
    }
    return;
} // refine_on_temporary_level

int
register_fine_face_indicator()
{
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> context = var_db->getContext("CartSideDoubleQuadraticCFInterpolation::CONTEXT");
    Pointer<SideVariable<NDIM, int>> indicator_var =
        new SideVariable<NDIM, int>("CartSideDoubleQuadraticCFInterpolation::sc_indicator_var");
    if (var_db->checkVariableExists(indicator_var->getName()))
    {
        indicator_var = var_db->getVariable(indicator_var->getName());
        return var_db->mapVariableAndContextToIndex(indicator_var, context);
    }
    return var_db->registerVariableAndContext(indicator_var, context, IntVector<NDIM>(FINE_FACE_INDICATOR_GHOST_WIDTH));
} // register_fine_face_indicator

void
fill_fine_face_indicator(Pointer<PatchHierarchy<NDIM>> hierarchy, const int fine_face_indicator_idx)
{
    const int finest_level_number = hierarchy->getFinestLevelNumber();
    Pointer<RefineAlgorithm<NDIM>> refine_alg = new RefineAlgorithm<NDIM>();
    Pointer<RefineOperator<NDIM>> refine_op = nullptr;
    refine_alg->registerRefine(fine_face_indicator_idx, // destination
                               fine_face_indicator_idx, // source
                               fine_face_indicator_idx, // temporary work space
                               refine_op);
    for (int ln = 0; ln <= finest_level_number; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        if (!level->checkAllocated(fine_face_indicator_idx))
        {
            level->allocatePatchData(fine_face_indicator_idx, 0.0);
        }
        else
        {
            level->setTime(0.0, fine_face_indicator_idx);
        }
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<SideData<NDIM, int>> fine_face_indicator = patch->getPatchData(fine_face_indicator_idx);
            fine_face_indicator->fillAll(0, fine_face_indicator->getGhostBox());
            fine_face_indicator->fillAll(1, fine_face_indicator->getBox());
        }
        refine_alg->createSchedule(hierarchy->getPatchLevel(ln))->fillData(0.0);
    }
    return;
} // fill_fine_face_indicator

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
