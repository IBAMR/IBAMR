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

/////////////////////////////// INCLUDE GUARD ////////////////////////////////

#ifndef included_IBTK_IndexUtilities_inl_h
#define included_IBTK_IndexUtilities_inl_h

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/IndexUtilities.h>

#include <algorithm>
#include <cmath>
#include <limits>

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
// Whether x is on x_bdry, a bound of the domain, up to round-off: the square root of the machine epsilon times the
// cell width dx. In cell widths, the round-off in the bounds of the domain grows with the number of cells, so a small
// multiple of epsilon would be too small on fine grids.
inline bool
is_on_boundary(const double x, const double x_bdry, const double dx)
{
    const double tol = std::sqrt(std::numeric_limits<double>::epsilon());
    return std::abs(x - x_bdry) <= tol * dx;
}
} // namespace detail

/////////////////////////////// STATIC ///////////////////////////////////////

inline SAMRAI::hier::Index<NDIM>
IndexUtilities::coarsen(const SAMRAI::hier::Index<NDIM>& i_fine, const SAMRAI::hier::Index<NDIM>& ratio)
{
    SAMRAI::hier::Index<NDIM> i_coarse;
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        i_coarse(d) = i_fine(d) < 0 ? (i_fine(d) + 1) / ratio(d) - 1 : i_fine(d) / ratio(d);
    }
    return i_coarse;
} // coarsen

inline SAMRAI::hier::Index<NDIM>
IndexUtilities::refine(const SAMRAI::hier::Index<NDIM>& i_coarse, const SAMRAI::hier::Index<NDIM>& ratio)
{
    return i_coarse * ratio;
} // refine

inline double
IndexUtilities::clampToDomain(const double x, const double x_lower, const double x_upper)
{
    // If the offset is smaller than the spacing of the floating-point values near x_upper, the upper bound is the
    // largest value below x_upper.
    const double offset = std::sqrt(std::numeric_limits<double>::epsilon()) * (x_upper - x_lower);
    const double x_max = std::min(x_upper - offset, std::nextafter(x_upper, x_lower));
    return std::max(x_lower, std::min(x, x_max));
} // clampToDomain

template <class DoubleArray>
inline SAMRAI::hier::Index<NDIM>
IndexUtilities::getCellIndex(const DoubleArray& X,
                             const double* const x_lower,
                             const double* const x_upper,
                             const double* const dx,
                             const SAMRAI::hier::Index<NDIM>& ilower,
                             const SAMRAI::hier::Index<NDIM>& iupper)
{
    // NOTE: This expression guarantees consistency between neighboring patches, but it is still possible to get
    // inconsitent mappings on disjoint patches.
    SAMRAI::hier::Index<NDIM> idx;
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        double dX_lower = X[d] - x_lower[d], dX_upper = X[d] - x_upper[d];
        if (std::abs(dX_lower) <= std::abs(dX_upper))
        {
            idx(d) = ilower(d) + floor(dX_lower / dx[d]);
        }
        else
        {
            idx(d) = iupper(d) + floor(dX_upper / dx[d]) + 1;
        }
    }
    return idx;
} // getCellIndex

template <typename Vector>
inline Vector
IndexUtilities::getCellCenter(const SAMRAI::hier::Patch<NDIM>& patch, const SAMRAI::pdat::CellIndex<NDIM>& cell_idx)
{
    const SAMRAI::hier::Index<NDIM>& patch_lower = patch.getBox().lower();
    SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianPatchGeometry<NDIM>> patch_geom = patch.getPatchGeometry();
    const double* const dx = patch_geom->getDx();
    const double* const x_lower = patch_geom->getXLower();
    Vector x_c;
    for (int d = 0; d < NDIM; ++d)
    {
        x_c[d] = x_lower[d] + dx[d] * (static_cast<double>(cell_idx(d) - patch_lower(d)) + 0.5);
    }
    return x_c;
} // getCellCenter

inline VectorNd
IndexUtilities::getCellCenter(const SAMRAI::hier::Patch<NDIM>& patch, const SAMRAI::pdat::CellIndex<NDIM>& cell_idx)
{
    return getCellCenter<VectorNd>(patch, cell_idx);
} // getCellCenter

template <typename Vector>
inline Vector
IndexUtilities::getCellCenter(const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<NDIM>>& grid_geom,
                              const SAMRAI::hier::IntVector<NDIM>& ratio,
                              const SAMRAI::pdat::CellIndex<NDIM>& cell_idx)
{
    const double* const dx0 = grid_geom->getDx();
    double patch_dx[NDIM];
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        patch_dx[d] = dx0[d] / static_cast<double>(ratio(d));
    }
    const SAMRAI::hier::Box<NDIM> domain_box =
        SAMRAI::hier::Box<NDIM>::refine(grid_geom->getPhysicalDomain()[0], ratio);
    const double* const grid_x_lower = grid_geom->getXLower();
    const SAMRAI::hier::Index<NDIM>& grid_lower_idx = domain_box.lower();

    Vector x_c;
    for (int d = 0; d < NDIM; ++d)
    {
        x_c[d] = grid_x_lower[d] + patch_dx[d] * (static_cast<double>(cell_idx(d) - grid_lower_idx(d)) + 0.5);
    }
    for (int d = NDIM; d < x_c.size(); ++d)
    {
        x_c[d] = 0.0;
    }
    return x_c;
} // getCellCenter

template <typename Vector>
inline Vector
IndexUtilities::getSideCenter(const SAMRAI::hier::Patch<NDIM>& patch, const SAMRAI::pdat::SideIndex<NDIM>& side_idx)
{
    const int axis = side_idx.getAxis();
    SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianPatchGeometry<NDIM>> patch_geom = patch.getPatchGeometry();
    const double* const patch_x_lower = patch_geom->getXLower();
    const SAMRAI::hier::Box<NDIM>& patch_box = patch.getBox();
    const SAMRAI::hier::Index<NDIM>& patch_lower_idx = patch_box.lower();
    const double* const patch_dx = patch_geom->getDx();

    Vector side_coord;
    for (int d = 0; d < NDIM; ++d)
    {
        if (d == axis)
        {
            side_coord[d] = patch_x_lower[d] + patch_dx[d] * (static_cast<double>(side_idx(d) - patch_lower_idx(d)));
        }
        else
        {
            side_coord[d] =
                patch_x_lower[d] + patch_dx[d] * (static_cast<double>(side_idx(d) - patch_lower_idx(d)) + 0.5);
        }
    }
    for (int d = NDIM; d < side_coord.size(); ++d)
    {
        side_coord[d] = 0.0;
    }
    return side_coord;
} // getSideCenter

inline VectorNd
IndexUtilities::getSideCenter(const SAMRAI::hier::Patch<NDIM>& patch, const SAMRAI::pdat::SideIndex<NDIM>& side_idx)
{
    return getSideCenter<VectorNd>(patch, side_idx);
} // getSideCenter

template <typename Vector>
inline Vector
IndexUtilities::getSideCenter(const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<NDIM>>& grid_geom,
                              const SAMRAI::hier::IntVector<NDIM>& ratio,
                              const SAMRAI::pdat::SideIndex<NDIM>& side_idx)
{
    const int axis = side_idx.getAxis();
    const double* const dx0 = grid_geom->getDx();
    double patch_dx[NDIM];
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        patch_dx[d] = dx0[d] / static_cast<double>(ratio(d));
    }
    const SAMRAI::hier::Box<NDIM> domain_box =
        SAMRAI::hier::Box<NDIM>::refine(grid_geom->getPhysicalDomain()[0], ratio);
    const double* const grid_x_lower = grid_geom->getXLower();
    const SAMRAI::hier::Index<NDIM>& grid_lower_idx = domain_box.lower();

    Vector side_coord;
    for (int d = 0; d < NDIM; ++d)
    {
        if (d == axis)
        {
            side_coord[d] = grid_x_lower[d] + patch_dx[d] * (static_cast<double>(side_idx(d) - grid_lower_idx(d)));
        }
        else
        {
            side_coord[d] =
                grid_x_lower[d] + patch_dx[d] * (static_cast<double>(side_idx(d) - grid_lower_idx(d)) + 0.5);
        }
    }
    for (int d = NDIM; d < side_coord.size(); ++d)
    {
        side_coord[d] = 0.0;
    }
    return side_coord;
} // getSideCenter

inline VectorNd
IndexUtilities::getSideCenter(const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<NDIM>>& grid_geom,
                              const SAMRAI::hier::IntVector<NDIM>& ratio,
                              const SAMRAI::pdat::SideIndex<NDIM>& side_idx)
{
    return getSideCenter<VectorNd>(grid_geom, ratio, side_idx);
} // getSideCenter

template <class DoubleArray>
inline SAMRAI::hier::Index<NDIM>
IndexUtilities::getCellIndex(const DoubleArray& X,
                             const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianPatchGeometry<NDIM>>& patch_geom,
                             const SAMRAI::hier::Box<NDIM>& patch_box)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(patch_geom);
#endif
    return getCellIndex(
        X, patch_geom->getXLower(), patch_geom->getXUpper(), patch_geom->getDx(), patch_box.lower(), patch_box.upper());
} // getCellIndex

template <class DoubleArray>
inline SAMRAI::hier::Index<NDIM>
IndexUtilities::getCellIndex(const DoubleArray& X,
                             const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<NDIM>>& grid_geom,
                             const SAMRAI::hier::IntVector<NDIM>& ratio)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(grid_geom);
#endif
    const double* const dx0 = grid_geom->getDx();
    double dx[NDIM];
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        dx[d] = dx0[d] / static_cast<double>(ratio(d));
    }
    const SAMRAI::hier::Box<NDIM> domain_box =
        SAMRAI::hier::Box<NDIM>::refine(grid_geom->getPhysicalDomain()[0], ratio);
    return getCellIndex(X, grid_geom->getXLower(), grid_geom->getXUpper(), dx, domain_box.lower(), domain_box.upper());
} // getCellIndex

template <class DoubleArray>
inline SAMRAI::hier::Index<NDIM>
IndexUtilities::getAssignedCellIndex(const DoubleArray& X,
                                     const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<NDIM>>& grid_geom,
                                     const SAMRAI::hier::IntVector<NDIM>& ratio)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(grid_geom);
#endif
    const SAMRAI::hier::Index<NDIM> domain_lower =
        SAMRAI::hier::Box<NDIM>::refine(grid_geom->getPhysicalDomain()[0], ratio).lower();
    const double* const x_lower = grid_geom->getXLower();
    const double* const x_upper = grid_geom->getXUpper();
    const double* const dx0 = grid_geom->getDx();
    SAMRAI::hier::Index<NDIM> idx;
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        // Use the same expression as SAMRAI::geom::CartesianGridGeometry::setGeometryDataOnPatch(), so that the faces
        // have exactly the same coordinates as the bounds of the patches.
        auto face = [&](const int i) { return x_lower[d] + (i * dx0[d]) / ratio(d); };
        const double dx = dx0[d] / ratio(d);
        const int n_cells = static_cast<int>(std::lround((x_upper[d] - x_lower[d]) / dx));
        int i = static_cast<int>(std::floor((X[d] - x_lower[d]) / dx));
        // Round-off can move i to the other side of the nearest face.
        if (X[d] < face(i))
        {
            --i;
        }
        else if (X[d] >= face(i + 1))
        {
            ++i;
        }
        if (i < 0 && detail::is_on_boundary(X[d], face(0), dx))
        {
            i = 0;
        }
        else if (i >= n_cells && detail::is_on_boundary(X[d], face(n_cells), dx))
        {
            i = n_cells - 1;
        }
        idx(d) = domain_lower(d) + i;
    }
    return idx;
} // getAssignedCellIndex

template <class DoubleArray>
inline SAMRAI::hier::Index<NDIM>
IndexUtilities::getAssignedCellIndex(const DoubleArray& X,
                                     const SAMRAI::geom::CartesianPatchGeometry<NDIM>& patch_geom,
                                     const SAMRAI::hier::Box<NDIM>& patch_box)
{
    const double* const x_lower = patch_geom.getXLower();
    const double* const x_upper = patch_geom.getXUpper();
    const double* const dx = patch_geom.getDx();
    SAMRAI::hier::Index<NDIM> idx = getCellIndex(X, x_lower, x_upper, dx, patch_box.lower(), patch_box.upper());
    auto touches_boundary = [&](const int d, const int side)
    { return patch_geom.getTouchesRegularBoundary(d, side) || patch_geom.getTouchesPeriodicBoundary(d, side); };
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        if (idx(d) < patch_box.lower(d) && touches_boundary(d, 0) && detail::is_on_boundary(X[d], x_lower[d], dx[d]))
        {
            idx(d) = patch_box.lower(d);
        }
        else if (idx(d) > patch_box.upper(d) && touches_boundary(d, 1) &&
                 detail::is_on_boundary(X[d], x_upper[d], dx[d]))
        {
            idx(d) = patch_box.upper(d);
        }
    }
    return idx;
} // getAssignedCellIndex

inline int
IndexUtilities::mapIndexToInteger(const SAMRAI::hier::Index<NDIM>& i,
                                  const SAMRAI::hier::Index<NDIM>& domain_lower,
                                  const SAMRAI::hier::Index<NDIM>& n_cells,
                                  const int depth,
                                  const int offset,
                                  const SAMRAI::hier::IntVector<NDIM>& periodic_shift)
{
    SAMRAI::hier::Index<NDIM> idx = i;
    for (int d = 0; d < NDIM; ++d)
    {
        if (periodic_shift(d) && idx(d) >= domain_lower(d) + periodic_shift(d))
        {
            idx(d) -= periodic_shift(d);
        }

        if (periodic_shift(d) && idx(d) < domain_lower(d))
        {
            idx(d) += periodic_shift(d);
        }
    }

    for (int d = 0; d < NDIM; ++d)
    {
        if (idx(d) < domain_lower(d) || idx(d) - domain_lower(d) >= n_cells(d))
        {
            return -1;
        }
    }

#if (NDIM == 1)
    return (idx(0) - domain_lower(0) + depth * n_cells(0) + offset);
#elif (NDIM == 2)
    return (idx(0) - domain_lower(0) + (idx(1) - domain_lower(1)) * n_cells(0) + depth * n_cells(0) * n_cells(1) +
            offset);
#elif (NDIM == 3)
    return (idx(0) - domain_lower(0) + (idx(1) - domain_lower(1)) * n_cells(0) +
            (idx(2) - domain_lower(2)) * n_cells(0) * n_cells(1) + depth * n_cells(0) * n_cells(1) * n_cells(2) +
            offset);

#else
    TBOX_ASSERT(false);
    return -1;
#endif

} // mapIndexToInteger

inline SAMRAI::hier::IntVector<NDIM>
IndexUtilities::partitionPatchBox(std::vector<SAMRAI::hier::Box<NDIM>>& overlap_boxes,
                                  std::vector<SAMRAI::hier::Box<NDIM>>& nonoverlap_boxes,
                                  const SAMRAI::hier::Box<NDIM>& patch_box,
                                  const SAMRAI::hier::IntVector<NDIM>& box_size,
                                  const SAMRAI::hier::IntVector<NDIM>& overlap_size)
{
    // Compute number of nonoverlapping subdomains.
    const SAMRAI::hier::IntVector<NDIM>& patch_lower = patch_box.lower();
    const SAMRAI::hier::IntVector<NDIM>& patch_upper = patch_box.upper();
    SAMRAI::hier::IntVector<NDIM> cells = 1;
    cells += patch_upper - patch_lower;
    const SAMRAI::hier::IntVector<NDIM> subdomains = SAMRAI::hier::IntVector<NDIM>::max(cells / box_size, 1);
    const int n_subdomains = subdomains.getProduct();

    // Compute the boxes.
    nonoverlap_boxes.resize(n_subdomains);
    overlap_boxes.resize(n_subdomains);
    int counter = 0;
    SAMRAI::hier::IntVector<NDIM> I, box_lower, box_upper;
#if (NDIM == 3)
    for (I(2) = 0; I(2) < subdomains(2); ++I(2))
    {
#endif
        for (I(1) = 0; I(1) < subdomains(1); ++I(1))
        {
            for (I(0) = 0; I(0) < subdomains(0); ++I(0))
            {
                for (int d = 0; d < NDIM; ++d)
                {
                    box_lower(d) = patch_lower(d) + I(d) * box_size(d);
                    box_upper(d) = box_lower(d) + box_size(d) - 1;
                    if (I(d) + 1 == subdomains(d)) box_upper(d) += cells(d) % box_size(d);
                    box_upper(d) = std::min(box_upper(d), patch_upper(d));
                }
                nonoverlap_boxes[counter] = SAMRAI::hier::Box<NDIM>(box_lower, box_upper);
                overlap_boxes[counter] = SAMRAI::hier::Box<NDIM>::grow(nonoverlap_boxes[counter], overlap_size);
                ++counter;
            }
        }
#if (NDIM == 3)
    }
#endif
#if !defined(NDEBUG)
    TBOX_ASSERT(counter == n_subdomains);
#endif
    return subdomains;
} // partitionPatchBox

/////////////////////////////// PUBLIC ///////////////////////////////////////

/////////////////////////////// PROTECTED ////////////////////////////////////

/////////////////////////////// PRIVATE //////////////////////////////////////

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_IndexUtilities_inl_h
