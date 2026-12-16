// ---------------------------------------------------------------------
//
// Copyright (c) 2020 - 2026 by the IBAMR developers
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

#include <ibtk/IBTK_CHKERRQ.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/PETScVecUtilities.h>
#include <ibtk/SAMRAIGhostDataAccumulator.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <petscis.h>
#include <petscistypes.h>
#include <petsclog.h>
#include <petscvec.h>

#include <ArrayData.h>
#include <BasePatchHierarchy.h>
#include <Box.h>
#include <BoxArray.h>
#include <CellData.h>
#include <CellDataFactory.h>
#include <CellVariable.h>
#include <IntVector.h>
#include <MultiblockDataTranslator.h>
#include <Patch.h>
#include <PatchData.h>
#include <PatchLevel.h>
#include <SideData.h>
#include <SideDataFactory.h>
#include <SideGeometry.h>
#include <SideVariable.h>
#include <Variable.h>
#include <VariableContext.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <numeric>
#include <string>
#include <type_traits>
#include <vector>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////
namespace
{
static Timer* t_constructor;
static Timer* t_accumulate_ghost_data;
static Timer* t_add_or_get;

// The code leading to VecGetValues and VecSetValues is identical, so use one
// function for both. Here the last argument is true if we set and false if we
// get.
void
add_or_get(Pointer<PatchLevel<NDIM>>& level,
           const IntVector<NDIM> gcw,
           const bool cc_data,
           const int local_dof_idx,
           const int value_idx,
           Vec vec,
           const bool add)
{
    IBTK_TIMER_START(t_add_or_get);
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        TBOX_ASSERT(gcw == patch->getPatchData(value_idx)->getGhostCellWidth());
        std::vector<ArrayData<NDIM, double>*> values_ptrs;
        std::vector<ArrayData<NDIM, int>*> dofs_ptrs;
        if (cc_data) // semantics are slightly different for side-centered data
        {
            Pointer<CellData<NDIM, double>> value_data = patch->getPatchData(value_idx);
            Pointer<CellData<NDIM, int>> dof_data = patch->getPatchData(local_dof_idx);
            TBOX_ASSERT(value_data);
            TBOX_ASSERT(dof_data);

            dofs_ptrs.push_back(&dof_data->getArrayData());
            values_ptrs.push_back(&value_data->getArrayData());
        }
        else
        {
            Pointer<SideData<NDIM, double>> value_data = patch->getPatchData(value_idx);
            Pointer<SideData<NDIM, int>> dof_data = patch->getPatchData(local_dof_idx);
            TBOX_ASSERT(value_data);
            TBOX_ASSERT(dof_data);

            for (int d = 0; d < NDIM; ++d)
            {
                dofs_ptrs.push_back(&dof_data->getArrayData(d));
                values_ptrs.push_back(&value_data->getArrayData(d));
            }
        }

        static_assert(std::is_same<PetscInt, int>::value, "only implemented for 32-bit PETSc indices");
        Vec local;
        int ierr = VecGhostGetLocalForm(vec, &local);
        IBTK_CHKERRQ(ierr);
        ierr = VecSetOption(local, VEC_IGNORE_NEGATIVE_INDICES, PETSC_TRUE);
        IBTK_CHKERRQ(ierr);
        for (unsigned int d = 0; d < dofs_ptrs.size(); ++d)
        {
            const PetscInt size = dofs_ptrs[d]->getDepth() * dofs_ptrs[d]->getOffset();
            TBOX_ASSERT(size == values_ptrs[d]->getDepth() * values_ptrs[d]->getOffset());
            if (add)
                ierr = VecSetValues(local, size, dofs_ptrs[d]->getPointer(), values_ptrs[d]->getPointer(), ADD_VALUES);
            else
                ierr = VecGetValues(local, size, dofs_ptrs[d]->getPointer(), values_ptrs[d]->getPointer());

            IBTK_CHKERRQ(ierr);
        }
        ierr = VecGhostRestoreLocalForm(vec, &local);
        IBTK_CHKERRQ(ierr);
    }
    IBTK_TIMER_STOP(t_add_or_get);
}

// Stop with an error if a ghost value of a local patch of level ln lies in the physical domain, or in a periodic image
// of it, and in the data box of a patch of the level, but the numbering in dof_idx has given it no degree of freedom
// (-1), so that the accumulation would drop it. The numbering fills the ghost degrees of freedom with one ghost fill of
// the level, which does not reach, for example, a side on the outermost ghost layer whose only owner has no cell in the
// ghost cell box, or, with IBSAMRAI2 releases before IBAMR/IBSAMRAI2#113, a periodic image across a boundary that the
// patch is near but does not touch.
void
check_ghost_dofs(const Pointer<PatchLevel<NDIM>>& level, const int ln, const int dof_idx, const bool cc_data)
{
    const BoxArray<NDIM>& patch_boxes = level->getBoxes();
    const BoxArray<NDIM>& physical_domain = level->getPhysicalDomain();
    std::vector<Box<NDIM>> domain_boxes;
    for (int b = 0; b < physical_domain.getNumberOfBoxes(); ++b) domain_boxes.push_back(physical_domain[b]);
    const Box<NDIM> domain_bounding_box = physical_domain.getBoundingBox();
    const IntVector<NDIM> periodic_shift = level->getGridGeometry()->getPeriodicShift(level->getRatio());
    std::vector<Box<NDIM>> all_boxes;
    for (int b = 0; b < patch_boxes.getNumberOfBoxes(); ++b) all_boxes.push_back(patch_boxes[b]);
    const int num_components = cc_data ? 1 : NDIM;
    const auto data_box = [&](const Box<NDIM>& cell_box, const int component)
    { return cc_data ? cell_box : SideGeometry<NDIM>::toSideBox(cell_box, component); };
    const auto contains = [&](const std::vector<Box<NDIM>>& boxes, const int component, const hier::Index<NDIM>& i)
    {
        return std::any_of(
            boxes.begin(), boxes.end(), [&](const Box<NDIM>& box) { return data_box(box, component).contains(i); });
    };
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const Box<NDIM>& patch_box = patch->getBox();
        Pointer<PatchData<NDIM>> dof_data = patch->getPatchData(dof_idx);
        // The patches of the level that can own a ghost value of this patch.
        std::vector<Box<NDIM>> nearby_boxes;
        const Box<NDIM> grown_box = Box<NDIM>::grow(dof_data->getGhostBox(), 1);
        for (int b = 0; b < patch_boxes.getNumberOfBoxes(); ++b)
        {
            if (patch_boxes[b].intersects(grown_box)) nearby_boxes.push_back(patch_boxes[b]);
        }
        for (int component = 0; component < num_components; ++component)
        {
            const ArrayData<NDIM, int>& dofs = cc_data ?
                                                   Pointer<CellData<NDIM, int>>(dof_data)->getArrayData() :
                                                   Pointer<SideData<NDIM, int>>(dof_data)->getArrayData(component);
            const Box<NDIM> interior_box = data_box(patch_box, component);
            for (Box<NDIM>::Iterator it(dofs.getBox()); it; it++)
            {
                const hier::Index<NDIM>& i = it();
                if (interior_box.contains(i)) continue;
                // Along a periodic direction, use the image of i in the domain.
                hier::Index<NDIM> j = i;
                for (int d = 0; d < NDIM; ++d)
                {
                    const int period = periodic_shift(d);
                    if (period == 0) continue;
                    const int lower = domain_bounding_box.lower(d);
                    j(d) = lower + ((j(d) - lower) % period + period) % period;
                }
                const bool is_image = j != i;
                if (!contains(domain_boxes, component, j)) continue;
                if (!contains(is_image ? all_boxes : nearby_boxes, component, j)) continue;
                for (int depth = 0; depth < dofs.getDepth(); ++depth)
                {
                    if (dofs(i, depth) < 0)
                    {
                        TBOX_ERROR("SAMRAIGhostDataAccumulator::SAMRAIGhostDataAccumulator():\n"
                                   << "  the ghost value at index " << i << (cc_data ? "" : " of side axis ")
                                   << (cc_data ? std::string() : std::to_string(component)) << " of the patch "
                                   << patch_box << " on level " << ln
                                   << " belongs to a patch of the level, but the numbering does not reach it, so its "
                                      "value would be dropped\n"
                                   << "  the patch layout is not supported, for example patches one ghost width "
                                      "apart\n"
                                   << (is_image ? "  the value is a periodic image: IBSAMRAI2 releases before "
                                                  "IBAMR/IBSAMRAI2#113, which IBAMR 0.20 requires, give no periodic "
                                                  "images to a patch within the ghost width of a periodic boundary "
                                                  "that does not touch it\n" :
                                                  ""));
                    }
                }
            }
        }
    }
} // check_ghost_dofs
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////
SAMRAIGhostDataAccumulator::SAMRAIGhostDataAccumulator(Pointer<BasePatchHierarchy<NDIM>> patch_hierarchy,
                                                       Pointer<Variable<NDIM>> var,
                                                       const IntVector<NDIM> gcw,
                                                       const int coarsest_ln,
                                                       const int finest_ln)
    : d_hierarchy(patch_hierarchy), d_var(var), d_gcw(gcw), d_coarsest_ln(coarsest_ln), d_finest_ln(finest_ln)
{
    auto set_timer = [&](const char* name) { return TimerManager::getManager()->getTimer(name); };
    t_constructor = set_timer("IBTK::SAMRAIGhostDataAccumulator::SAMRAIGhostDataAccumulator()");
    t_accumulate_ghost_data = set_timer("IBTK::SAMRAIGhostDataAccumulator::accumulateGhostData()");
    t_add_or_get = set_timer("IBTK::SAMRAIGhostDataAccumulator::accumulateGhostData()[add_or_get]");

    IBTK_TIMER_START(t_constructor);
    // Determine data layout:
    Pointer<CellVariable<NDIM, double>> cc_var = var;
    Pointer<SideVariable<NDIM, double>> sc_var = var;
    const bool cc_data = cc_var;
    const bool sc_data = sc_var;
    TBOX_ASSERT(cc_data || sc_data);
    d_cc_data = cc_data;

    // Create a context into which all indexing variables are grouped for this class:
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> context = var_db->getContext("SAMRAIGhostDataAccumulator");

    // Determine depth:
    int depth = 0;
    if (d_cc_data)
    {
        Pointer<CellDataFactory<NDIM, double>> cc_data_factory = cc_var->getPatchDataFactory();
        depth = cc_data_factory->getDefaultDepth();
    }
    else
    {
        Pointer<SideDataFactory<NDIM, double>> sc_data_factory = sc_var->getPatchDataFactory();
        depth = sc_data_factory->getDefaultDepth();
    }
    TBOX_ASSERT(depth != 0);

    const std::string name = "SAMRAIGhostDataAccumulator::dof_" + var->getName();

    // Create the dof indexing variable and its data:
    d_vecs.resize(d_finest_ln + 1); // be lazy and index this array directly by level number
    Pointer<Variable<NDIM>> dof_var;
    if (var_db->checkVariableExists(name))
        dof_var = var_db->getVariable(name);
    else
        dof_var = d_cc_data ? Pointer<Variable<NDIM>>(new CellVariable<NDIM, int>(name, depth)) :
                              Pointer<Variable<NDIM>>(new SideVariable<NDIM, int>(name, depth));

    d_global_dof_idx = var_db->registerVariableAndContext(dof_var, context, d_gcw);
    d_local_dof_idx = var_db->registerClonedPatchDataIndex(dof_var, d_global_dof_idx);
    for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        level->allocatePatchData(d_global_dof_idx);
        level->allocatePatchData(d_local_dof_idx);

        std::vector<int> num_dofs_per_proc;
        PETScVecUtilities::constructPatchLevelDOFIndices(num_dofs_per_proc, d_global_dof_idx, level);
        check_ghost_dofs(level, ln, d_global_dof_idx, d_cc_data);
        const int mpi_rank = IBTK_MPI::getRank();

        // half-open range of DoFs on the current processor
        const int local_dofs_begin =
            std::accumulate(num_dofs_per_proc.begin(), num_dofs_per_proc.begin() + mpi_rank, 0);
        const int local_dofs_end = local_dofs_begin + num_dofs_per_proc[mpi_rank];

        std::vector<PetscInt> ghosts;
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            std::vector<ArrayData<NDIM, int>*> dofs_ptrs;
            if (d_cc_data)
            {
                Pointer<CellData<NDIM, int>> dof_data = patch->getPatchData(d_global_dof_idx);
                dofs_ptrs.push_back(&dof_data->getArrayData());
            }
            else
            {
                Pointer<SideData<NDIM, int>> dof_data = patch->getPatchData(d_global_dof_idx);
                // SideData stores multiple arrays (one for each dimension)
                for (int d = 0; d < NDIM; ++d) dofs_ptrs.push_back(&dof_data->getArrayData(d));
            }
            for (ArrayData<NDIM, int>* dofs : dofs_ptrs)
            {
                const int* dofs_ptr = dofs->getPointer();
                const int size = dofs->getBox().size() * dofs->getDepth();
                for (int n = 0; n < size; ++n)
                    if (dofs_ptr[n] < local_dofs_begin || local_dofs_end <= dofs_ptr[n]) ghosts.push_back(dofs_ptr[n]);
            }
        }

        // deduplicate
        std::sort(ghosts.begin(), ghosts.end());
        ghosts.erase(std::unique(ghosts.begin(), ghosts.end()), ghosts.end());
        // make sure that ghosts doesn't have any negative entries
        ghosts.erase(ghosts.begin(), std::upper_bound(ghosts.begin(), ghosts.end(), -1));
        int ierr = VecCreateGhost(PETSC_COMM_WORLD,
                                  num_dofs_per_proc[mpi_rank],
                                  PETSC_DECIDE,
                                  static_cast<PetscInt>(ghosts.size()),
                                  ghosts.data(),
                                  &d_vecs[ln]);
        IBTK_CHKERRQ(ierr);
        ierr = VecSetOption(d_vecs[ln], VEC_IGNORE_NEGATIVE_INDICES, PETSC_TRUE);
        IBTK_CHKERRQ(ierr);

        // set up local indices
        ISLocalToGlobalMapping mapping;
        ierr = VecGetLocalToGlobalMapping(d_vecs[ln], &mapping);
        IBTK_CHKERRQ(ierr);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            std::vector<ArrayData<NDIM, int>*> dofs_ptrs;
            if (d_cc_data)
            {
                Pointer<CellData<NDIM, int>> global_dofs = patch->getPatchData(d_global_dof_idx);
                Pointer<CellData<NDIM, int>> local_dofs = patch->getPatchData(d_local_dof_idx);
                ArrayData<NDIM, int>& global_dof_data = global_dofs->getArrayData();
                ArrayData<NDIM, int>& local_dof_data = local_dofs->getArrayData();
                const auto size = local_dof_data.getBox().size() * local_dof_data.getDepth();
                // since these arrays contain ghost cells outside the physical domain they will always contain -1s
                ierr = ISGlobalToLocalMappingApply(
                    mapping, IS_GTOLM_MASK, size, global_dof_data.getPointer(), nullptr, local_dof_data.getPointer());
                IBTK_CHKERRQ(ierr);
            }
            else
            {
                Pointer<SideData<NDIM, int>> global_dofs = patch->getPatchData(d_global_dof_idx);
                Pointer<SideData<NDIM, int>> local_dofs = patch->getPatchData(d_local_dof_idx);
                // SideData stores multiple arrays (one for each dimension)
                for (int d = 0; d < NDIM; ++d)
                {
                    ArrayData<NDIM, int>& global_dof_data = global_dofs->getArrayData(d);
                    ArrayData<NDIM, int>& local_dof_data = local_dofs->getArrayData(d);
                    const auto size = local_dof_data.getBox().size() * local_dof_data.getDepth();
                    // since these arrays contain ghost cells outside the physical domain they will always contain -1s
                    ierr = ISGlobalToLocalMappingApply(mapping,
                                                       IS_GTOLM_MASK,
                                                       size,
                                                       global_dof_data.getPointer(),
                                                       nullptr,
                                                       local_dof_data.getPointer());
                    IBTK_CHKERRQ(ierr);
                }
            }
        }
    } // loop over levels

    for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        level->deallocatePatchData(d_global_dof_idx);
    }
    var_db->removePatchDataIndex(d_global_dof_idx);
    d_global_dof_idx = IBTK::invalid_index;
    IBTK_TIMER_STOP(t_constructor);
}

void
SAMRAIGhostDataAccumulator::accumulateGhostData(const int idx)
{
    IBTK_TIMER_START(t_accumulate_ghost_data);
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<Variable<NDIM>> var;
    var_db->mapIndexToVariable(idx, var);
    TBOX_ASSERT(var == d_var);

    // the next part looks like PETScVecUtilities::copyToPatchLevelVec()
    // except here we include the ghost box and use ADD_VALUES since we
    // are accumulating.

    // 1. Copy data to the Vec:
    for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
    {
        // VecSet doesn't modify ghost values - use the local form instead
        Vec local;
        int ierr = VecGhostGetLocalForm(d_vecs[ln], &local);
        IBTK_CHKERRQ(ierr);
        ierr = VecSet(local, 0.0);
        IBTK_CHKERRQ(ierr);
        ierr = VecGhostRestoreLocalForm(d_vecs[ln], &local);
        IBTK_CHKERRQ(ierr);

        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        add_or_get(level, d_gcw, d_cc_data, d_local_dof_idx, idx, d_vecs[ln], true);
    }

    // 2. Accumulate:
    for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
    {
        const int ierr = VecGhostUpdateBegin(d_vecs[ln], ADD_VALUES, SCATTER_REVERSE);
        IBTK_CHKERRQ(ierr);
    }
    for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
    {
        const int ierr = VecGhostUpdateEnd(d_vecs[ln], ADD_VALUES, SCATTER_REVERSE);
        IBTK_CHKERRQ(ierr);
    }
    for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
    {
        const int ierr = VecGhostUpdateBegin(d_vecs[ln], INSERT_VALUES, SCATTER_FORWARD);
        IBTK_CHKERRQ(ierr);
    }
    for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
    {
        const int ierr = VecGhostUpdateEnd(d_vecs[ln], INSERT_VALUES, SCATTER_FORWARD);
        IBTK_CHKERRQ(ierr);
    }

    // 3. copy back:
    for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        add_or_get(level, d_gcw, d_cc_data, d_local_dof_idx, idx, d_vecs[ln], false);
    }
    IBTK_TIMER_STOP(t_accumulate_ghost_data);
}

SAMRAIGhostDataAccumulator::~SAMRAIGhostDataAccumulator()
{
    for (Vec& vec : d_vecs)
        if (vec != nullptr) VecDestroy(&vec);

    for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        level->deallocatePatchData(d_local_dof_idx);
    }
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    var_db->removePatchDataIndex(d_local_dof_idx);
}
/////////////////////////////// PRIVATE //////////////////////////////////////

////////////////////////////////////////////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
