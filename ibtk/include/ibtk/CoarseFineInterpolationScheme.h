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

#ifndef included_IBTK_CoarseFineInterpolationScheme
#define included_IBTK_CoarseFineInterpolationScheme

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <Box.h>
#include <CellData.h>
#include <CellVariable.h>
#include <IntVector.h>
#include <SideData.h>
#include <SideVariable.h>
#include <Variable.h>

#include <memory>
#include <utility>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
/*!
 * \brief The stencil widths of a coarse-fine interpolation scheme.
 */
struct CoarseFineStencilWidths
{
    /*!
     * The number of coarse ghost cells that the scheme reads around the coarsened fine patch.
     */
    int coarse_stencil_width = 0;

    /*!
     * The number of fine ghost layers that the scheme fills. Zero means that the scheme fills none.
     */
    int max_layers = 0;

    /*!
     * Number of layers of fine cells next to the coarse-fine interface, on the fine side, that the scheme reads (2 for
     * the quadratic scheme).
     */
    int fine_layers_read = 2;
};

/*!
 * \brief One boundary box of the coarse-fine boundary of a patch, in whose boundary fill box the scheme sets values.
 */
struct CoarseFineBoundaryFillBox
{
    /*!
     * The ghost cells to fill, which are the boundary fill box of the interface box. The box is up to
     * CoarseFineStencilWidths::max_layers layers deep, and it can extend beyond the tangential bounds of the patch.
     */
    SAMRAI::hier::Box<NDIM> box;

    /*!
     * The location index of the interface side, which is 2 * axis + upper.
     */
    int location_index;

    /*!
     * The refinement ratio between the fine level and the next coarser level.
     */
    SAMRAI::hier::IntVector<NDIM> ratio;
};

/*!
 * \brief A coarse-fine interpolation scheme sets fine ghost values at a coarse-fine interface from coarse and fine
 * data.
 *
 * A fine ghost cell or face lies across the interface from the fine patch, in the region of the coarser level. The
 * scheme computes its value in two parts. The coarse part is the part of a fine ghost value computed from coarse data
 * only. coarsePart() interpolates coarse values to the fine ghost locations along the interface. complete() then
 * combines that coarse part with fine values along the interface normal. The component that owns the patches calls both
 * once for each boundary fill box of each patch, in a fixed order. The scheme does not see patches, levels, schedules,
 * or communication.
 *
 * A scheme type S provides the following members for each centering that it supports, cell or side:
 * - <code>CoarseFineStencilWidths widths(const CellVariable<NDIM, double>&) const</code>;
 * - <code>void coarsePart(const CellData<NDIM, double>& coarse_data, CellData<NDIM, double>& ghost_data,
 *   const CoarseFineBoundaryFillBox&) const</code>;
 * - <code>void complete(const CellData<NDIM, double>& coarse_part_data, const CellData<NDIM, double>& fine_data,
 *   CellData<NDIM, double>& ghost_data, const CoarseFineBoundaryFillBox&) const</code>;
 *
 * and the corresponding members for SideData and SideVariable. The side forms of coarsePart() and complete() take a
 * fine face indicator as an argument before the boundary fill box. The indicator is a SideData<NDIM, int> that is 1
 * on the faces of each patch of the level and 0 on the ghost faces that no patch of the level contains.
 *
 * The argument coarse_data contains the values of the coarser level on the coarsened fine patch, with
 * widths().coarse_stencil_width valid ghost cells. Both functions write only inside the boundary fill box, and
 * complete() writes only where the indicator is not 1. The component passes the same data as coarse_part_data and
 * fine_data: ghost_data for cell-centered data, and a copy of ghost_data made before the first call for the patch
 * for side-centered data. A scheme may require this, and documents any further requirement on its arguments. Equal
 * arguments give equal results.
 *
 * A handle is copyable and shares an immutable model of the scheme. The transaction component of
 * HierarchyGhostCellInterpolation is a copyable value type that contains a handle, and the operations of the model
 * are const, so sharing gives the handle value semantics. A component stores a copy for its lifetime.
 */
class CoarseFineInterpolationScheme
{
public:
    /*!
     * \brief Constructor that constructs a scheme of type Scheme in place from args.
     */
    template <class Scheme, class... Args>
    explicit CoarseFineInterpolationScheme(std::in_place_type_t<Scheme>, Args&&... args);

    /*!
     * \brief Copy constructor. The copy shares the scheme.
     */
    CoarseFineInterpolationScheme(const CoarseFineInterpolationScheme& from) = default;

    /*!
     * \brief Assignment operator. The handle then shares the scheme of that.
     */
    CoarseFineInterpolationScheme& operator=(const CoarseFineInterpolationScheme& that) = default;

    /*!
     * \brief Return whether the scheme fills ghost values of the variable.
     */
    bool supports(const SAMRAI::hier::Variable<NDIM>& var) const;

    /*!
     * \brief Return the stencil widths for cell-centered data.
     */
    CoarseFineStencilWidths widths(const SAMRAI::pdat::CellVariable<NDIM, double>& var) const;

    /*!
     * \brief Return the stencil widths for side-centered data.
     */
    CoarseFineStencilWidths widths(const SAMRAI::pdat::SideVariable<NDIM, double>& var) const;

    /*!
     * \brief Compute the coarse part of the fine ghost values in one boundary fill box of cell-centered data.
     */
    void coarsePart(const SAMRAI::pdat::CellData<NDIM, double>& coarse_data,
                    SAMRAI::pdat::CellData<NDIM, double>& ghost_data,
                    const CoarseFineBoundaryFillBox& boundary_fill_box) const;

    /*!
     * \brief Compute the coarse part of the fine ghost values in one boundary fill box of side-centered data.
     */
    void coarsePart(const SAMRAI::pdat::SideData<NDIM, double>& coarse_data,
                    SAMRAI::pdat::SideData<NDIM, double>& ghost_data,
                    const SAMRAI::pdat::SideData<NDIM, int>& fine_face_indicator,
                    const CoarseFineBoundaryFillBox& boundary_fill_box) const;

    /*!
     * \brief Complete the fine ghost values in one boundary fill box of cell-centered data from the coarse part and the
     * fine values.
     */
    void complete(const SAMRAI::pdat::CellData<NDIM, double>& coarse_part_data,
                  const SAMRAI::pdat::CellData<NDIM, double>& fine_data,
                  SAMRAI::pdat::CellData<NDIM, double>& ghost_data,
                  const CoarseFineBoundaryFillBox& boundary_fill_box) const;

    /*!
     * \brief Complete the fine ghost values in one boundary fill box of side-centered data from the coarse part and the
     * fine values.
     */
    void complete(const SAMRAI::pdat::SideData<NDIM, double>& coarse_part_data,
                  const SAMRAI::pdat::SideData<NDIM, double>& fine_data,
                  SAMRAI::pdat::SideData<NDIM, double>& ghost_data,
                  const SAMRAI::pdat::SideData<NDIM, int>& fine_face_indicator,
                  const CoarseFineBoundaryFillBox& boundary_fill_box) const;

private:
    class Operations;

    template <class Scheme>
    class Model;

    std::shared_ptr<const Operations> d_operations;
};

/*!
 * \brief Return the quadratic scheme.
 *
 * The scheme interpolates coarse values tangentially, that is, along the coarse-fine interface in the directions
 * normal to the interface normal, with quadratic interpolation through three coarse values. It then interpolates along
 * the normal through the tangentially interpolated value and the two nearest fine values. The scheme reads one coarse
 * ghost cell and fills up to eight fine ghost layers, at most the refinement ratio.
 *
 * The kernels read the coarse part and the fine values from the same array. For cell-centered data, complete()
 * reads and writes only ghost_data, so the caller must pass the same data as coarse_part_data, fine_data, and
 * ghost_data. For side-centered data, complete() reads coarse_part_data and writes ghost_data, so coarse_part_data
 * must be a copy of ghost_data. The argument fine_data is not read. Other arguments give wrong values.
 */
CoarseFineInterpolationScheme make_quadratic_coarse_fine_interpolation_scheme();

/*!
 * \brief Return the scheme that fills no ghost values, so that the refine operator alone sets them.
 */
CoarseFineInterpolationScheme make_refine_operator_only_coarse_fine_interpolation_scheme();
} // namespace IBTK

#include <ibtk/private/CoarseFineInterpolationScheme-inl.h>

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_CoarseFineInterpolationScheme
