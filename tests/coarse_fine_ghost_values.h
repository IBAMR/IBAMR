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

// Set-up and checks of the ghost values on the finest level of a hierarchy, shared by the cf_interface,
// interface_face_ghost_copy, poisson_01, sc_poisson, and stokes_fac_restriction tests.

#ifndef included_ibamr_coarse_fine_ghost_values_h
#define included_ibamr_coarse_fine_ghost_values_h

#include <ibtk/AppInitializer.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/PoissonFACPreconditionerStrategy.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <BergerRigoutsos.h>
#include <Box.h>
#include <BoxArray.h>
#include <BoxList.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <CellIndex.h>
#include <CellIterator.h>
#include <GriddingAlgorithm.h>
#include <HierarchyDataOpsManager.h>
#include <HierarchyDataOpsReal.h>
#include <IntVector.h>
#include <LoadBalancer.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <ProcessorMapping.h>
#include <SAMRAIVectorReal.h>
#include <SideData.h>
#include <SideIndex.h>
#include <SideIterator.h>
#include <StandardTagAndInitialize.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <functional>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <ibtk/app_namespaces.h>

namespace coarse_fine_ghost_values
{
// Value of the ghost cells before the fill, so that cells that nothing sets are equal on all patches.
constexpr double SENTINEL = -12345.678;

// The change of the copies of shared faces that the patch with priority does not have.
constexpr double PERTURBATION = 1.0e3;

// The fine level: the union F of its boxes, and the boxes of the physical domain, whose union need not be a box,
// in the fine index space (domain) and in that of level 0 (coarse_domain).
struct FineLevel
{
    BoxArray<NDIM> boxes;
    BoxArray<NDIM> domain;
    BoxArray<NDIM> coarse_domain;
    IntVector<NDIM> ratio;             // To level 0.
    IntVector<NDIM> ratio_to_coarser;  // To the next coarser level.
    bool coarse_data_extended = false; // Whether the fill sets the coarse data beyond the physical boundary.
    IntVector<NDIM> periodic_shift = IntVector<NDIM>(0); // Nonzero along the periodic directions.
};

// Cell data have axis -1. Side data have the faces normal to axis (axis >= 0), indexed by the cell above the face.
inline Box<NDIM>
index_box(const Box<NDIM>& cell_box, const int axis)
{
    Box<NDIM> box = cell_box;
    if (axis >= 0)
    {
        box.upper(axis) += 1;
    }
    return box;
}

// Whether one of the cell boxes contains the cell or the face i.
inline bool
in_boxes(const BoxArray<NDIM>& boxes, const int axis, const hier::Index<NDIM>& i)
{
    for (int k = 0; k < boxes.getNumberOfBoxes(); ++k)
    {
        if (index_box(boxes[k], axis).contains(i))
        {
            return true;
        }
    }
    return false;
}

inline bool
in_fine_level(const FineLevel& fine, const int axis, const hier::Index<NDIM>& i)
{
    return in_boxes(fine.boxes, axis, i);
}

// Whether the face i normal to axis lies on a physical boundary along a direction that is not periodic.
inline bool
on_physical_boundary(const FineLevel& fine, const IntVector<NDIM>& shift, const int axis, const hier::Index<NDIM>& i)
{
    if (axis < 0 || shift(axis) != 0)
    {
        return false;
    }
    hier::Index<NDIM> below = i;
    below(axis) -= 1;
    return in_boxes(fine.domain, -1, i) != in_boxes(fine.domain, -1, below);
}

// The image of the index i in the first period of the domain along each periodic direction.
inline hier::Index<NDIM>
periodic_image(const FineLevel& fine, const IntVector<NDIM>& shift, const hier::Index<NDIM>& i)
{
    hier::Index<NDIM> j = i;
    for (int d = 0; d < NDIM; ++d)
    {
        if (shift(d) == 0)
        {
            continue;
        }
        const int lo = fine.domain.getBoundingBox().lower(d);
        j(d) = lo + ((i(d) - lo) % shift(d) + shift(d)) % shift(d);
    }
    return j;
}

inline int
floor_div(const int i, const int r)
{
    return i >= 0 ? i / r : -((-i + r - 1) / r);
}

// Cells (and faces) that the test checks: all of them if the fill extends the coarse data beyond the physical
// boundary, and otherwise those whose coarse stencil is far from the boundary, where nothing sets boundary values:
// the cells of level 0 within two cells of the one that contains them lie in the domain.
inline bool
away_from_boundary(const FineLevel& fine, const hier::Index<NDIM>& i)
{
    hier::Index<NDIM> c;
    for (int d = 0; d < NDIM; ++d)
    {
        c(d) = floor_div(i(d), fine.ratio(d));
    }
    if (fine.coarse_data_extended)
    {
        // Along a periodic direction the function is not a quadratic across the boundary.
        const Box<NDIM> bounds = fine.coarse_domain.getBoundingBox();
        for (int d = 0; d < NDIM; ++d)
        {
            if (fine.periodic_shift(d) != 0 && (c(d) - 2 < bounds.lower(d) || c(d) + 2 > bounds.upper(d)))
            {
                return false;
            }
        }
        return true;
    }
    BoxList<NDIM> outside(Box<NDIM>::grow(Box<NDIM>(c, c), IntVector<NDIM>(2)));
    outside.removeIntersections(BoxList<NDIM>(fine.coarse_domain));
    return outside.isEmpty();
}

// The directions (d, s) along which a ghost cell (or face) i gets a coarse-fine value: i is not in F, the first cell
// (face) of F along the direction is at the distance k, at most max_reference_layer, and the cell (face) after it is
// also in F.
inline std::vector<std::pair<int, int>>
coarse_fine_terms(const FineLevel& fine, const int axis, const hier::Index<NDIM>& i, const int max_reference_layer)
{
    std::vector<std::pair<int, int>> terms;
    if (!in_boxes(fine.domain, axis, i) || in_fine_level(fine, axis, i))
    {
        return terms;
    }
    for (int d = 0; d < NDIM; ++d)
    {
        for (const int s : { -1, +1 })
        {
            const int limit = std::min(max_reference_layer, fine.ratio_to_coarser(d));
            for (int k = 1; k <= limit; ++k)
            {
                hier::Index<NDIM> j1 = i, j2 = i;
                j1(d) += k * s;
                j2(d) += (k + 1) * s;
                if (!in_fine_level(fine, axis, j1))
                {
                    continue;
                }
                if (in_fine_level(fine, axis, j2))
                {
                    terms.emplace_back(d, s);
                }
                break;
            }
        }
    }
    return terms;
}

// A ghost value of one patch.
struct GhostValue
{
    int axis;
    int idx[NDIM];
    int first_layer; // In the first ghost layer of this patch, within one cell of its tangential range.
    double value;
};

inline bool
less_key(const GhostValue& a, const GhostValue& b)
{
    if (a.axis != b.axis)
    {
        return a.axis < b.axis;
    }
    for (int d = NDIM - 1; d >= 0; --d)
    {
        if (a.idx[d] != b.idx[d])
        {
            return a.idx[d] < b.idx[d];
        }
    }
    return false;
}

inline bool
same_key(const GhostValue& a, const GhostValue& b)
{
    return !less_key(a, b) && !less_key(b, a);
}

inline bool
same_bits(const double a, const double b)
{
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

inline std::string
value_string(const double v)
{
    std::ostringstream os;
    os.precision(17);
    os << v;
    return os.str();
}

inline std::string
key_string(const GhostValue& v)
{
    std::string s = "axis " + std::to_string(v.axis) + " index (";
    for (int d = 0; d < NDIM; ++d)
    {
        s += (d ? "," : "") + std::to_string(v.idx[d]);
    }
    return s + ")";
}

// Whether the patch data are cell-centered (otherwise side-centered).
inline bool
is_cell_data(Pointer<Patch<NDIM>> patch, const int data_idx)
{
    Pointer<CellData<NDIM, double>> data = patch->getPatchData(data_idx);
    return !data.isNull();
}

// The depth of the cell-centered or side-centered patch data.
inline int
data_depth(Pointer<Patch<NDIM>> patch, const int data_idx)
{
    if (is_cell_data(patch, data_idx))
    {
        Pointer<CellData<NDIM, double>> data = patch->getPatchData(data_idx);
        return data->getDepth();
    }
    Pointer<SideData<NDIM, double>> data = patch->getPatchData(data_idx);
    return data->getDepth();
}

// Value of a patch datum at index i, for cell data (axis = -1) or side data.
inline double
get_value(Pointer<Patch<NDIM>> patch,
          const int data_idx,
          const int axis,
          const hier::Index<NDIM>& i,
          const int depth = 0)
{
    if (axis < 0)
    {
        Pointer<CellData<NDIM, double>> data = patch->getPatchData(data_idx);
        return (*data)(CellIndex<NDIM>(i), depth);
    }
    Pointer<SideData<NDIM, double>> data = patch->getPatchData(data_idx);
    return (*data)(SideIndex<NDIM>(i, axis, SideIndex<NDIM>::Lower), depth);
}

// Set the value of a patch datum at index i, for cell data (axis = -1) or side data.
inline void
set_value(Pointer<Patch<NDIM>> patch,
          const int data_idx,
          const int axis,
          const hier::Index<NDIM>& i,
          const int depth,
          const double value)
{
    if (axis < 0)
    {
        Pointer<CellData<NDIM, double>> data = patch->getPatchData(data_idx);
        (*data)(CellIndex<NDIM>(i), depth) = value;
    }
    else
    {
        Pointer<SideData<NDIM, double>> data = patch->getPatchData(data_idx);
        (*data)(SideIndex<NDIM>(i, axis, SideIndex<NDIM>::Lower), depth) = value;
    }
}

// Box of the cell indices (axis = -1) or the side indices in the ghost box of the patch data.
inline Box<NDIM>
ghost_index_box(Pointer<Patch<NDIM>> patch, const int data_idx, const int axis)
{
    Pointer<PatchData<NDIM>> data = patch->getPatchData(data_idx);
    return index_box(data->getGhostBox(), axis);
}

template <typename F>
inline void
for_each_index(const Box<NDIM>& box, const int axis, F f)
{
    for (BoxIterator<NDIM> bi(box); bi; bi++)
    {
        f(axis, bi());
    }
}

// The values of all processes, in the order of the ranks.
template <typename T>
std::vector<T>
gather_all(const std::vector<T>& mine)
{
    const int nbytes = static_cast<int>(mine.size() * sizeof(T));
    const int total = IBTK_MPI::sumReduction(nbytes);
    std::vector<T> all(total / sizeof(T));
    IBTK_MPI::allGather(reinterpret_cast<const char*>(mine.data()), nbytes, reinterpret_cast<char*>(all.data()), total);
    return all;
}

// The axes of the data: -1 for cell data, and 0 to NDIM - 1 for side data.
inline std::vector<int>
data_axes(const bool is_cell)
{
    std::vector<int> axes;
    if (is_cell)
    {
        axes.push_back(-1);
    }
    else
    {
        for (int d = 0; d < NDIM; ++d)
        {
            axes.push_back(d);
        }
    }
    return axes;
}

// The patch hierarchy that the input describes: the levels in the boxes with the key fine_boxes_key and with the key
// followed by _2, or the levels that the gridding algorithm makes. Register the variables first, to set the maximum
// ghost width.
inline Pointer<PatchHierarchy<NDIM>>
make_hierarchy(Pointer<AppInitializer> app_initializer,
               Pointer<CartesianGridGeometry<NDIM>> grid_geometry,
               const std::string& fine_boxes_key = "fine_boxes")
{
    Pointer<Database> input_db = app_initializer->getInputDatabase();
    Pointer<Database> test_db = input_db->getDatabase("test");
    Pointer<PatchHierarchy<NDIM>> patch_hierarchy =
        new PatchHierarchy<NDIM>("PatchHierarchy" + fine_boxes_key, grid_geometry);
    Pointer<StandardTagAndInitialize<NDIM>> error_detector =
        new StandardTagAndInitialize<NDIM>("StandardTagAndInitialize" + fine_boxes_key,
                                           nullptr,
                                           app_initializer->getComponentDatabase("StandardTagAndInitialize"));
    Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
    Pointer<LoadBalancer<NDIM>> load_balancer =
        new LoadBalancer<NDIM>("LoadBalancer" + fine_boxes_key, app_initializer->getComponentDatabase("LoadBalancer"));
    Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
        new GriddingAlgorithm<NDIM>("GriddingAlgorithm" + fine_boxes_key,
                                    app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                    error_detector,
                                    box_generator,
                                    load_balancer);
    gridding_algorithm->makeCoarsestLevel(patch_hierarchy, 0.0);
    if (test_db->keyExists(fine_boxes_key))
    {
        // The boxes of the fine levels, spread over the processes. The refinement ratios are one integer for every
        // axis or one integer for each axis.
        auto read_ratio = [&](const std::string& key)
        {
            const tbox::Array<int> values = input_db->getIntegerArray(key);
            IntVector<NDIM> ratio;
            for (int d = 0; d < NDIM; ++d)
            {
                ratio(d) = values[values.size() == 1 ? 0 : d];
            }
            return ratio;
        };
        IntVector<NDIM> ratio_to_level_0(1);
        for (int ln = 1; ln <= 2; ++ln)
        {
            const std::string suffix = ln == 1 ? "" : "_2";
            if (!test_db->keyExists(fine_boxes_key + suffix))
            {
                break;
            }
            const tbox::Array<tbox::DatabaseBox> db_boxes = test_db->getDatabaseBoxArray(fine_boxes_key + suffix);
            BoxArray<NDIM> fine_boxes(db_boxes.size());
            ProcessorMapping mapping(db_boxes.size());
            for (int k = 0; k < db_boxes.size(); ++k)
            {
                fine_boxes[k] = Box<NDIM>(db_boxes[k]);
                mapping.setProcessorAssignment(k, k % IBTK_MPI::getNodes());
            }
            ratio_to_level_0 *= read_ratio("REF_RATIO" + suffix);
            patch_hierarchy->makeNewPatchLevel(ln, ratio_to_level_0, fine_boxes, mapping);
        }
    }
    else
    {
        int tag_buffer = 1;
        int level_number = 0;
        bool done = false;
        while (!done && (gridding_algorithm->levelCanBeRefined(level_number)))
        {
            gridding_algorithm->makeFinerLevel(patch_hierarchy, 0.0, 0.0, tag_buffer);
            done = !patch_hierarchy->finerLevelExists(level_number);
            ++level_number;
        }
    }
    return patch_hierarchy;
}

// The quadratic function of the position, with cross terms between the directions that are not periodic. Along a
// periodic direction, it is a quadratic of the distance in the period, so that the faces on the two sides of a
// periodic boundary have the same value.
inline std::function<double(const VectorNd&)>
make_quadratic(Pointer<CartesianGridGeometry<NDIM>> grid_geometry)
{
    const IntVector<NDIM> periodic_shift = grid_geometry->getPeriodicShift(IntVector<NDIM>(1));
    return [=](const VectorNd& x) -> double
    {
        double val = 1.0;
        for (int d = 0; d < NDIM; ++d)
        {
            if (periodic_shift(d) != 0)
            {
                const double s = (x[d] - grid_geometry->getXLower()[d]) /
                                 (grid_geometry->getXUpper()[d] - grid_geometry->getXLower()[d]);
                val += s * (1.0 - s);
            }
            else
            {
                val += x[d] + x[d] * x[d];
                for (int e = d + 1; e < NDIM; ++e)
                {
                    if (periodic_shift(e) == 0)
                    {
                        val += x[d] * x[e];
                    }
                }
            }
        }
        return val;
    };
}

// The position of the center of the cell (axis = -1) or of the face normal to axis with index i of a patch.
inline VectorNd
position(Pointer<Patch<NDIM>> patch, const int axis, const hier::Index<NDIM>& i)
{
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
    const double* const dx = pgeom->getDx();
    const double* const xlow = pgeom->getXLower();
    const hier::Index<NDIM>& idx_low = patch->getBox().lower();
    VectorNd x;
    for (int d = 0; d < NDIM; ++d)
    {
        x[d] = xlow[d] + dx[d] * (static_cast<double>(i(d) - idx_low(d)) + (d == axis ? 0.0 : 0.5));
    }
    return x;
}

// The exact value of the quadratic function at a cell or a face of a patch.
inline double
exact_value(Pointer<Patch<NDIM>> patch,
            const int axis,
            const hier::Index<NDIM>& i,
            const std::function<double(const VectorNd&)>& Q_fcn)
{
    return Q_fcn(position(patch, axis, i));
}

// Set the interiors of the patch data to the quadratic function and the ghost values to the sentinel.
inline void
fill_quadratic(Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
               const std::vector<int>& data_idxs,
               const std::function<double(const VectorNd&)>& Q_fcn)
{
    for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            const double* const dx = pgeom->getDx();
            const double* const xlow = pgeom->getXLower();
            const hier::Index<NDIM>& idx_low = patch->getBox().lower();
            for (const int data_idx : data_idxs)
            {
                Pointer<CellData<NDIM, double>> Q_cc_data = patch->getPatchData(data_idx);
                Pointer<SideData<NDIM, double>> Q_sc_data = patch->getPatchData(data_idx);
                if (Q_cc_data)
                {
                    Q_cc_data->fillAll(SENTINEL);
                    for (CellIterator<NDIM> ci(patch->getBox()); ci; ci++)
                    {
                        const CellIndex<NDIM>& idx = ci();
                        VectorNd x;
                        for (int d = 0; d < NDIM; ++d)
                        {
                            x[d] = xlow[d] + dx[d] * (static_cast<double>(idx(d) - idx_low(d)) + 0.5);
                        }
                        (*Q_cc_data)(idx) = Q_fcn(x);
                    }
                }
                else if (Q_sc_data)
                {
                    Q_sc_data->fillAll(SENTINEL);
                    for (int axis = 0; axis < NDIM; ++axis)
                    {
                        for (SideIterator<NDIM> si(patch->getBox(), axis); si; si++)
                        {
                            const SideIndex<NDIM>& idx = si();
                            VectorNd x;
                            for (int d = 0; d < NDIM; ++d)
                            {
                                x[d] = xlow[d] +
                                       dx[d] * (static_cast<double>(idx(d) - idx_low(d)) + (d == axis ? 0.0 : 0.5));
                            }
                            (*Q_sc_data)(idx) = Q_fcn(x);
                        }
                    }
                }
            }
        }
    }
}

// Whether the face i normal to axis is on the upper side of the patch box and another patch of the level contains the
// cell above it, or the periodic image of that cell: the patch with priority under the rule of IBSAMRAI2, which
// contains the touching cell with the larger index, is the other patch, so the patch has an unprioritized copy of the
// face. The domain_box is the physical domain on the level and the periodic_shift its period.
inline bool
is_unprioritized_shared_face(const BoxArray<NDIM>& boxes,
                             const Box<NDIM>& patch_box,
                             const Box<NDIM>& domain_box,
                             const IntVector<NDIM>& periodic_shift,
                             const int axis,
                             const hier::Index<NDIM>& i)
{
    if (i(axis) != patch_box.upper(axis) + 1)
    {
        return false;
    }
    hier::Index<NDIM> cell = i;
    for (int d = 0; d < NDIM; ++d)
    {
        if (periodic_shift(d) != 0 && cell(d) > domain_box.upper(d))
        {
            cell(d) -= periodic_shift(d);
        }
    }
    return !patch_box.contains(cell) && in_boxes(boxes, -1, cell);
}

// Add PERTURBATION to the unprioritized copies of the shared faces on the finest level, in the side-centered patch
// data.
inline void
perturb_unprioritized_shared_faces(Pointer<PatchHierarchy<NDIM>> patch_hierarchy, const std::vector<int>& data_idxs)
{
    Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(patch_hierarchy->getFinestLevelNumber());
    const BoxArray<NDIM>& boxes = level->getBoxes();
    const Box<NDIM> domain_box = level->getPhysicalDomain().getBoundingBox();
    const IntVector<NDIM> periodic_shift = patch_hierarchy->getGridGeometry()->getPeriodicShift(level->getRatio());
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        for (const int data_idx : data_idxs)
        {
            Pointer<SideData<NDIM, double>> Q_data = patch->getPatchData(data_idx);
            for (int axis = 0; axis < NDIM; ++axis)
            {
                for (BoxIterator<NDIM> bi(index_box(patch->getBox(), axis)); bi; bi++)
                {
                    if (is_unprioritized_shared_face(boxes, patch->getBox(), domain_box, periodic_shift, axis, bi()))
                    {
                        (*Q_data)(SideIndex<NDIM>(bi(), axis, SideIndex<NDIM>::Lower)) += PERTURBATION;
                    }
                }
            }
        }
    }
}

// The finest level of the hierarchy as a FineLevel.
inline FineLevel
make_fine_level(Pointer<PatchHierarchy<NDIM>> patch_hierarchy, Pointer<CartesianGridGeometry<NDIM>> grid_geometry)
{
    Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(patch_hierarchy->getFinestLevelNumber());
    FineLevel fine;
    fine.boxes = level->getBoxes();
    fine.ratio = level->getRatio();
    fine.ratio_to_coarser = level->getRatioToCoarserLevel();
    fine.domain = grid_geometry->getPhysicalDomain();
    fine.domain.refine(level->getRatio());
    fine.coarse_domain = grid_geometry->getPhysicalDomain();
    fine.periodic_shift = grid_geometry->getPeriodicShift(IntVector<NDIM>(1));
    return fine;
}

// Check that every patch that contains a cell or a face of the fine level, as an interior value or as a ghost
// value, has the same value there, to the bit. A face on the boundary of a patch along a coarse-fine interface
// belongs to the fine level, so the ghost copies of it in other patches, on this or another process, must equal
// the value of the patch that contains it, also for patches that do not touch that patch. Cells and faces at
// periodic images are the same cell or face. Print the result and add a failure to failures.
inline void
check_fine_level_agreement(Pointer<PatchLevel<NDIM>> level,
                           const FineLevel& fine,
                           Pointer<CartesianGridGeometry<NDIM>> grid_geometry,
                           const int Q_idx,
                           const std::vector<int>& axes,
                           const bool is_cell,
                           std::ostringstream& failures)
{
    const IntVector<NDIM> shift = grid_geometry->getPeriodicShift(level->getRatio());
    std::vector<GhostValue> mine;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        for (const int axis : axes)
        {
            for_each_index(ghost_index_box(patch, Q_idx, axis),
                           axis,
                           [&](const int ax, const hier::Index<NDIM>& i)
                           {
                               hier::Index<NDIM> j = i;
                               for (int d = 0; d < NDIM; ++d)
                               {
                                   if (shift(d) == 0)
                                   {
                                       continue;
                                   }
                                   const int lo = fine.domain.getBoundingBox().lower(d);
                                   j(d) = lo + ((i(d) - lo) % shift(d) + shift(d)) % shift(d);
                               }
                               if (!in_fine_level(fine, ax, j))
                               {
                                   return;
                               }
                               GhostValue v;
                               v.axis = ax;
                               for (int d = 0; d < NDIM; ++d)
                               {
                                   v.idx[d] = j(d);
                               }
                               v.first_layer = index_box(patch->getBox(), ax).contains(i) ? 0 : 1;
                               v.value = get_value(patch, Q_idx, ax, i);
                               mine.push_back(v);
                           });
        }
    }
    std::vector<GhostValue> all = gather_all(mine);
    std::stable_sort(all.begin(), all.end(), less_key);

    int num_shared = 0, num_differ = 0;
    std::string examples;
    for (std::size_t first = 0; first < all.size();)
    {
        std::size_t last = first;
        while (last < all.size() && same_key(all[first], all[last]))
        {
            ++last;
        }
        if (last - first > 1)
        {
            ++num_shared;
            bool differ = false;
            for (std::size_t k = first + 1; k < last; ++k)
            {
                if (!same_bits(all[first].value, all[k].value))
                {
                    differ = true;
                }
            }
            if (differ)
            {
                if (num_differ < 40)
                {
                    examples += "    " + key_string(all[first]) + ":";
                    for (std::size_t k = first; k < last; ++k)
                    {
                        examples += " " + value_string(all[k].value) + (all[k].first_layer ? "*" : "");
                    }
                    examples += "\n";
                }
                ++num_differ;
            }
        }
        first = last;
    }
    pout << "Compared " << num_shared << (is_cell ? " cells" : " faces")
         << " of the fine level that several patches contain: " << num_differ << " differ.\n";
    if (num_differ > 0)
    {
        failures << "  patches disagree on " << num_differ << (is_cell ? " cells" : " faces")
                 << " of the fine level (* marks a ghost copy):\n"
                 << examples;
    }
}

// Check that the fill does not change the values in the interiors of the patches, including the faces of their
// boundaries, to the bit. The data with the indices perturbed_data_idxs have the perturbation of the unprioritized
// copies of shared faces; the other data have the values of the patches with priority there. Print the result and add a
// failure to failures.
inline void
check_interior_unchanged(Pointer<PatchLevel<NDIM>> level,
                         const std::vector<int>& data_idxs,
                         const std::vector<int>& axes,
                         const std::function<double(const VectorNd&)>& Q_fcn,
                         const std::vector<int>& perturbed_data_idxs,
                         std::ostringstream& failures)
{
    const BoxArray<NDIM>& boxes = level->getBoxes();
    const Box<NDIM> domain_box = level->getPhysicalDomain().getBoundingBox();
    const IntVector<NDIM> periodic_shift = level->getGridGeometry()->getPeriodicShift(level->getRatio());
    int num_compared = 0, num_changed = 0;
    std::string first_changed;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        for (const int data_idx : data_idxs)
        {
            for (const int axis : axes)
            {
                for_each_index(index_box(patch->getBox(), axis),
                               axis,
                               [&](const int ax, const hier::Index<NDIM>& i)
                               {
                                   ++num_compared;
                                   const double value = get_value(patch, data_idx, ax, i);
                                   const double expected =
                                       exact_value(patch, ax, i, Q_fcn) +
                                       (ax >= 0 &&
                                                std::find(perturbed_data_idxs.begin(),
                                                          perturbed_data_idxs.end(),
                                                          data_idx) != perturbed_data_idxs.end() &&
                                                is_unprioritized_shared_face(
                                                    boxes, patch->getBox(), domain_box, periodic_shift, ax, i) ?
                                            PERTURBATION :
                                            0.0);
                                   if (!same_bits(value, expected) && num_changed++ == 0)
                                   {
                                       std::ostringstream os;
                                       os << "axis " << ax << " index " << i << " patch data " << data_idx << " value "
                                          << value_string(value);
                                       first_changed = os.str();
                                   }
                               });
            }
        }
    }
    IBTK_MPI::sumReduction(&num_compared, 1);
    int num_changed_all = num_changed;
    IBTK_MPI::sumReduction(&num_changed_all, 1);
    pout << "Compared " << num_compared
         << " interior values of the patches with their values before the fill: " << num_changed_all << " changed.\n";
    if (num_changed_all > 0)
    {
        failures << "  " << num_changed_all
                 << " interior values changed by the fill; first on process with a change: " << first_changed << "\n";
    }
}
// A smooth function of position with integer wave numbers, so that it is periodic on the unit square or cube.
inline double
coarse_fine_ghost_test_function(const VectorNd& x, const double salt)
{
    double arg_a = 0.0;
    double arg_b = 0.0;
    for (int d = 0; d < NDIM; ++d)
    {
        arg_a += (d == 0 ? 2.0 : 1.0) * x[d];
        arg_b += (d == 1 ? -3.0 : 1.0) * x[d];
    }
    return std::sin(2.0 * M_PI * arg_a + salt) + 0.5 * std::cos(2.0 * M_PI * arg_b - salt);
} // coarse_fine_ghost_test_function

// Set the interior values of the cell-centered or side-centered data with index data_idx on all levels to the
// test function, and the ghost values to the sentinel.
inline void
set_coarse_fine_ghost_test_data(Pointer<PatchHierarchy<NDIM>> hierarchy, const int data_idx, const double salt)
{
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const int depth_count = data_depth(patch, data_idx);
            for (const int axis : data_axes(is_cell_data(patch, data_idx)))
            {
                const double axis_salt = static_cast<double>(std::max(axis, 0));
                for (int depth = 0; depth < depth_count; ++depth)
                {
                    for_each_index(ghost_index_box(patch, data_idx, axis),
                                   axis,
                                   [&](const int ax, const hier::Index<NDIM>& i)
                                   { set_value(patch, data_idx, ax, i, depth, SENTINEL); });
                    for_each_index(index_box(patch->getBox(), axis),
                                   axis,
                                   [&](const int ax, const hier::Index<NDIM>& i)
                                   {
                                       const double value = coarse_fine_ghost_test_function(
                                           position(patch, ax, i), salt + axis_salt + 0.5 * depth);
                                       set_value(patch, data_idx, ax, i, depth, value);
                                   });
                }
            }
        }
    }
} // set_coarse_fine_ghost_test_data

// The coarse-fine ghost values next to a physical boundary to visit: NONE, which skips those within two coarse cells of
// a physical boundary, for fills whose coarse data differ there; EXCEPT_NORMAL_FACES, which skips only the faces on a
// physical boundary normal to it, which side-centered Poisson smoothers mask as Dirichlet rows; or ALL.
enum class NearPhysicalBoundary
{
    NONE,
    EXCEPT_NORMAL_FACES,
    ALL
};

// Call f(patch_number, axis, index, depth, u, w), in which u and w are the values of the data with indices u_idx and
// w_idx, for the cells (faces) next to the boxes of the patches of the finest level, without corners, that the level
// does not cover and that lie in the physical domain, except those next to a physical boundary that near_boundary
// skips. The axis is -1 for cell data.
template <class F>
inline void
for_each_coarse_fine_ghost_value(Pointer<PatchHierarchy<NDIM>> hierarchy,
                                 const int u_idx,
                                 const int w_idx,
                                 F f,
                                 const NearPhysicalBoundary near_boundary = NearPhysicalBoundary::NONE)
{
    Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(hierarchy->getFinestLevelNumber());
    const FineLevel fine = make_fine_level(hierarchy, hierarchy->getGridGeometry());
    BoxList<NDIM> coarse_domain(fine.domain);
    coarse_domain.coarsen(fine.ratio_to_coarser);
    const IntVector<NDIM> shift = hierarchy->getGridGeometry()->getPeriodicShift(level->getRatio());

    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        const int depth_count = data_depth(patch, u_idx);
        for (const int axis : data_axes(is_cell_data(patch, u_idx)))
        {
            const Box<NDIM> box = index_box(patch->getBox(), axis);
            for_each_index(Box<NDIM>::grow(box, 1),
                           axis,
                           [&](const int ax, const hier::Index<NDIM>& i)
                           {
                               // Keep the entries next to the box along exactly one direction, in the domain and away
                               // from the physical boundaries along the directions that are not periodic.
                               int outside = 0;
                               for (int d = 0; d < NDIM; ++d)
                               {
                                   if (i(d) < box.lower(d) || i(d) > box.upper(d))
                                   {
                                       ++outside;
                                   }
                               }
                               if (outside != 1)
                               {
                                   return;
                               }
                               const hier::Index<NDIM> j = periodic_image(fine, shift, i);
                               hier::Index<NDIM> c;
                               IntVector<NDIM> width(2);
                               for (int d = 0; d < NDIM; ++d)
                               {
                                   c(d) = floor_div(j(d), fine.ratio_to_coarser(d));
                                   if (shift(d) != 0)
                                   {
                                       width(d) = 0;
                                   }
                               }
                               BoxList<NDIM> stencil(Box<NDIM>::grow(Box<NDIM>(c, c), width));
                               stencil.removeIntersections(coarse_domain);
                               if (!in_boxes(fine.domain, ax, j) ||
                                   (near_boundary == NearPhysicalBoundary::NONE && !stencil.isEmpty()) ||
                                   (near_boundary == NearPhysicalBoundary::EXCEPT_NORMAL_FACES &&
                                    on_physical_boundary(fine, shift, ax, j)))
                               {
                                   return;
                               }
                               if (in_fine_level(fine, ax, i) || in_fine_level(fine, ax, j))
                               {
                                   return;
                               }
                               for (int depth = 0; depth < depth_count; ++depth)
                               {
                                   f(p(),
                                     ax,
                                     i,
                                     depth,
                                     get_value(patch, u_idx, ax, i, depth),
                                     get_value(patch, w_idx, ax, i, depth));
                               }
                           });
        }
    }
} // for_each_coarse_fine_ghost_value

// Compare bit for bit the values of the data with indices u_idx and w_idx at the coarse-fine ghost cells (faces) of
// the finest level that for_each_coarse_fine_ghost_value() visits with near_boundary. Return the number of entries
// compared on all processes. Stop with an error at the first difference.
inline int
compare_coarse_fine_ghost_values(Pointer<PatchHierarchy<NDIM>> hierarchy,
                                 const int u_idx,
                                 const int w_idx,
                                 const std::string& name,
                                 const NearPhysicalBoundary near_boundary = NearPhysicalBoundary::NONE)
{
    int count = 0;
    for_each_coarse_fine_ghost_value(
        hierarchy,
        u_idx,
        w_idx,
        [&](const int patch_number,
            const int axis,
            const hier::Index<NDIM>& i,
            const int depth,
            const double u,
            const double w)
        {
            ++count;
            if (!same_bits(u, w))
            {
                std::ostringstream os;
                os << std::setprecision(17) << "index (" << i(0);
                for (int d = 1; d < NDIM; ++d)
                {
                    os << "," << i(d);
                }
                os << ") depth " << depth << " of patch " << patch_number << " has " << u << " and " << w;
                TBOX_ERROR("compare_coarse_fine_ghost_values():\n"
                           << "  " << name << ": coarse-fine ghost value of "
                           << (axis < 0 ? std::string("cell data") : "side data of axis " + std::to_string(axis))
                           << " differs at " << os.str() << "\n");
            }
        },
        near_boundary);
    return IBTK_MPI::sumReduction(count);
} // compare_coarse_fine_ghost_values

// Compare bit for bit the coarse-fine ghost values that the smoother of the FAC preconditioner strategy sets on the
// finest level with the values that the ghost cell fill of the residual sets, after a prolongation and a post-smoothing
// sweep and after a pre-smoothing sweep from zero followed by a post-smoothing sweep. The strategy has been initialized
// for a two-level hierarchy with the boundary condition objects bc_coefs, and the fill pattern is that of the residual
// fill. The data of u_vec and f_vec are overwritten.
inline void
compare_fac_coarse_fine_ghost_values(Pointer<IBTK::PoissonFACPreconditionerStrategy> fac_op,
                                     SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& u_vec,
                                     SAMRAI::solv::SAMRAIVectorReal<NDIM, double>& f_vec,
                                     const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                     Pointer<SAMRAI::xfer::VariableFillPattern<NDIM>> fill_pattern,
                                     const NearPhysicalBoundary near_boundary)
{
    Pointer<PatchHierarchy<NDIM>> hierarchy = u_vec.getPatchHierarchy();
    const int u_idx = u_vec.getComponentDescriptorIndex(0);
    const int f_idx = f_vec.getComponentDescriptorIndex(0);
    Pointer<SAMRAI::hier::Variable<NDIM>> u_var = u_vec.getComponentVariable(0);
    SAMRAI::hier::VariableDatabase<NDIM>* var_db = SAMRAI::hier::VariableDatabase<NDIM>::getDatabase();
    const int w_idx = var_db->registerClonedPatchDataIndex(u_var, u_idx);
    for (int ln = 0; ln <= 1; ++ln)
    {
        hierarchy->getPatchLevel(ln)->allocatePatchData(w_idx);
    }
    Pointer<SAMRAI::math::HierarchyDataOpsReal<NDIM, double>> ops =
        SAMRAI::math::HierarchyDataOpsManager<NDIM>::getManager()->getOperationsDouble(u_var, hierarchy, true);

    // The ghost cell fill of the residual, without coarsening.
    using InterpolationTransactionComponent = IBTK::HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
    const InterpolationTransactionComponent w_comp(
        w_idx, "NONE", /*use_cf_bdry_interpolation*/ true, "NONE", "LINEAR", false, bc_coefs, fill_pattern);
    IBTK::HierarchyGhostCellInterpolation w_fill;
    w_fill.initializeOperatorState(w_comp, hierarchy, 0, 1);
    w_fill.setHomogeneousBc(true);

    // A prolongation and a post-smoothing sweep.
    set_coarse_fine_ghost_test_data(hierarchy, u_idx, 0.0);
    set_coarse_fine_ghost_test_data(hierarchy, f_idx, 1.0);
    fac_op->prolongErrorAndCorrect(u_vec, u_vec, 1);
    ops->copyData(w_idx, u_idx, /*interior_only*/ false);
    fac_op->smoothError(u_vec, f_vec, 1, 1, /*performing_pre_sweeps*/ false, /*performing_post_sweeps*/ true);
    w_fill.fillData(0.0);
    plog << "post-smoothing compares "
         << compare_coarse_fine_ghost_values(hierarchy, u_idx, w_idx, "post-smoothing", near_boundary)
         << " coarse-fine ghost values\n";

    // Pre-smoothing from zero, a prolongation, and a post-smoothing sweep: the order of FACPreconditioner with a zero
    // coarse correction.
    u_vec.setToScalar(0.0, /*interior_only*/ false);
    set_coarse_fine_ghost_test_data(hierarchy, f_idx, 1.0);
    fac_op->smoothError(u_vec, f_vec, 1, 1, /*performing_pre_sweeps*/ true, /*performing_post_sweeps*/ false);
    fac_op->prolongErrorAndCorrect(u_vec, u_vec, 1);
    ops->copyData(w_idx, u_idx, /*interior_only*/ false);
    fac_op->smoothError(u_vec, f_vec, 1, 1, /*performing_pre_sweeps*/ false, /*performing_post_sweeps*/ true);
    w_fill.fillData(0.0);
    plog << "zero-start smoothing compares "
         << compare_coarse_fine_ghost_values(hierarchy, u_idx, w_idx, "zero-start smoothing", near_boundary)
         << " coarse-fine ghost values\n";

    w_fill.deallocateOperatorState();
    for (int ln = 0; ln <= 1; ++ln)
    {
        hierarchy->getPatchLevel(ln)->deallocatePatchData(w_idx);
    }
    var_db->removePatchDataIndex(w_idx);
} // compare_fac_coarse_fine_ghost_values
} // namespace coarse_fine_ghost_values

#endif // included_ibamr_coarse_fine_ghost_values_h
