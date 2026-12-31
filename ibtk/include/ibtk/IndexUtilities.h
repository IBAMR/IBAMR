// ---------------------------------------------------------------------
//
// Copyright (c) 2011 - 2026 by the IBAMR developers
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

#ifndef included_IBTK_IndexUtilities
#define included_IBTK_IndexUtilities

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/ibtk_utilities.h>

#include <Box.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellIndex.h>
#include <Index.h>
#include <IntVector.h>
#include <Patch.h>

#include <functional>
#include <vector>

namespace SAMRAI
{
namespace pdat
{
template <int DIM>
class CellIndex;
template <int DIM>
class SideIndex;
} // namespace pdat
} // namespace SAMRAI

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
template <typename T>
struct IndexOrder
{
    inline bool operator()(const T& lhs, const T& rhs) const
    {
        return (lhs(0) < rhs(0)
#if (NDIM > 1)
                || (lhs(0) == rhs(0) && lhs(1) < rhs(1))
#if (NDIM > 2)
                || (lhs(0) == rhs(0) && lhs(1) == rhs(1) && lhs(2) < rhs(2))
#endif
#endif
        );
    }
};

using IndexFortranOrder = struct IndexOrder<SAMRAI::hier::Index<NDIM>>;
using CellIndexFortranOrder = struct IndexOrder<SAMRAI::pdat::CellIndex<NDIM>>;

/*!
 * \brief Class IndexUtilities is a utility class that defines simple functions
 * such as conversion routines between physical coordinates and Cartesian index
 * space.
 */
class IndexUtilities
{
public:
    /*
     * \return The coarsened version of a cell-centered index.
     */
    static SAMRAI::hier::Index<NDIM> coarsen(const SAMRAI::hier::Index<NDIM>& i_fine,
                                             const SAMRAI::hier::Index<NDIM>& ratio);

    /*
     * \return The refined version of a cell-centered index.
     */
    static SAMRAI::hier::Index<NDIM> refine(const SAMRAI::hier::Index<NDIM>& i_coarsen,
                                            const SAMRAI::hier::Index<NDIM>& ratio);

    /*!
     * \return The cell index corresponding to location \p X relative
     * to \p x_lower and \p x_upper for the specified Cartesian grid
     * spacings \p dx and box extents \p ilower and \p iupper.
     *
     * \note Because of round-off error in floating point, this routine
     * cannot guarantee that the same spatial location X is assigned the
     * same cell index for different patches. To find the patch to which a
     * point belongs, use getAssignedCellIndex().
     *
     * \see SAMRAI::geom::CartesianPatchGeometry
     * \see SAMRAI::geom::CartesianPatchGeometry
     */
    template <class DoubleArray>
    static SAMRAI::hier::Index<NDIM> getCellIndex(const DoubleArray& X,
                                                  const double* x_lower,
                                                  const double* x_upper,
                                                  const double* dx,
                                                  const SAMRAI::hier::Index<NDIM>& ilower,
                                                  const SAMRAI::hier::Index<NDIM>& iupper);

    /*!
     * \return The cell index corresponding to location \p X relative
     * to the extents of the supplied Cartesian grid patch geometry and
     * patch box.
     *
     * \note Because of round-off error in floating point, this routine cannot
     * guarantee that the same spatial location X is assigned the same cell
     * index for different patches. To find the patch to which a point belongs,
     * use getAssignedCellIndex().
     *
     * \see SAMRAI::geom::CartesianPatchGeometry
     */
    template <class DoubleArray>
    static SAMRAI::hier::Index<NDIM>
    getCellIndex(const DoubleArray& X,
                 const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianPatchGeometry<NDIM>>& patch_geom,
                 const SAMRAI::hier::Box<NDIM>& patch_box);

    /*!
     * \return The cell index corresponding to location \p X relative
     * to the corner of the computational domain specified by the grid
     * geometry object.
     *
     * \see SAMRAI::geom::CartesianGridGeometry
     */
    template <class DoubleArray>
    static SAMRAI::hier::Index<NDIM>
    getCellIndex(const DoubleArray& X,
                 const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<NDIM>>& grid_geom,
                 const SAMRAI::hier::IntVector<NDIM>& ratio);

    /*!
     * \return The index of the cell to which the point \p X belongs, on the
     * level with refinement ratio \p ratio to level zero.
     *
     * A point belongs to the patch whose box contains this index. Each point of
     * the domain belongs to exactly one patch of a level that covers it:
     * - A point on a face between two cells belongs to the cell above the face.
     * - A point on a boundary of the domain, lower or upper, physical or
     *   periodic, belongs to the cell inside the domain. Points that are
     *   outside the domain only by round-off count as being on the boundary.
     *
     * The faces of the cells are computed as SAMRAI computes the bounds of
     * patches, so both versions of this function assign a point to the same
     * patch. Use this function, not getCellIndex() or a comparison with the
     * bounds of a patch, to find the patch to which a point belongs.
     *
     * This function does not shift points on periodic domains. It is up to the
     * caller to correctly shift @p X with respect to periodicity before calling
     * this function.
     *
     * \see SAMRAI::geom::CartesianGridGeometry
     */
    template <class DoubleArray>
    static SAMRAI::hier::Index<NDIM>
    getAssignedCellIndex(const DoubleArray& X,
                         const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<NDIM>>& grid_geom,
                         const SAMRAI::hier::IntVector<NDIM>& ratio);

    /*!
     * \return The index of the cell to which the point \p X belongs, computed
     * from the geometry and the box of one patch. \p X belongs to this patch if
     * and only if \p patch_box contains the index.
     *
     * \note For a point next to a face inside the patch, round-off can make this
     * index differ by one from that of the other version.
     *
     * \see SAMRAI::geom::CartesianPatchGeometry
     */
    template <class DoubleArray>
    static SAMRAI::hier::Index<NDIM> getAssignedCellIndex(const DoubleArray& X,
                                                          const SAMRAI::geom::CartesianPatchGeometry<NDIM>& patch_geom,
                                                          const SAMRAI::hier::Box<NDIM>& patch_box);

    /*!
     * \return The coordinate \p x, moved if necessary so that getCellIndex()
     * gives a cell inside the domain, which extends from \p x_lower to
     * \p x_upper in one coordinate direction. getAssignedCellIndex() does not
     * need this change for points on a boundary.
     *
     * A coordinate below \p x_lower is moved to \p x_lower. Let d be the
     * square root of machine epsilon times the length of the domain. A
     * coordinate above the smaller of \p x_upper - d and the largest double
     * below \p x_upper is moved to that value.
     *
     * This function does not shift \p x on periodic domains: the caller
     * applies any periodic shift first.
     */
    static double clampToDomain(double x, double x_lower, double x_upper);

    /*!
     * \return The spatial coordinate of the given cell center.
     *
     * @param patch The patch on which the cell lives.
     *
     * @param cell_idx The CellIndex describing the current cell.
     */
    template <typename Vector>
    static Vector getCellCenter(const SAMRAI::hier::Patch<NDIM>& patch, const SAMRAI::pdat::CellIndex<NDIM>& cell_idx);

    /*!
     * \return The spatial coordinate of the given cell center.
     *
     * @param patch The patch on which the cell lives.
     *
     * @param cell_idx The CellIndex describing the current cell.
     */
    static IBTK::VectorNd getCellCenter(const SAMRAI::hier::Patch<NDIM>& patch,
                                        const SAMRAI::pdat::CellIndex<NDIM>& cell_idx);

    /*!
     * \return The spatial coordinate of the given cell center.
     *
     * @param grid_geom The grid geometry provides the extents of the computational domain.
     *
     * @param ratio Refinement ratio.
     *
     * @param cell_idx The CellIndex describing the current cell.
     */
    template <typename Vector>
    static Vector getCellCenter(const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<NDIM>>& grid_geom,
                                const SAMRAI::hier::IntVector<NDIM>& ratio,
                                const SAMRAI::pdat::CellIndex<NDIM>& cell_idx);

    /*!
     * \return The spatial coordinate of the given side center.
     *
     * @param patch The patch on which the cell lives.
     *
     * @param side_idx The SideIndex describing the current side.
     */
    template <typename Vector>
    static Vector getSideCenter(const SAMRAI::hier::Patch<NDIM>& patch, const SAMRAI::pdat::SideIndex<NDIM>& side_idx);

    /*!
     * \return The spatial coordinate of the given side center.
     *
     * @param patch The patch on which the cell lives.
     *
     * @param side_idx The SideIndex describing the current side.
     */
    static IBTK::VectorNd getSideCenter(const SAMRAI::hier::Patch<NDIM>& patch,
                                        const SAMRAI::pdat::SideIndex<NDIM>& side_idx);

    /*!
     * \return The spatial coordinate of the given side center.
     *
     * @param grid_geom The grid geometry provides the extents of the computational domain.
     *
     * @param ratio Refinement ratio.
     *
     * @param side_idx The SideIndex describing the current side.
     */
    template <typename Vector>
    static Vector getSideCenter(const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<NDIM>>& grid_geom,
                                const SAMRAI::hier::IntVector<NDIM>& ratio,
                                const SAMRAI::pdat::SideIndex<NDIM>& side_idx);

    /*!
     * \return The spatial coordinate of the given side center.
     *
     * @param grid_geom The grid geometry provides the extents of the computational domain.
     *
     * @param ratio Refinement ratio.
     *
     * @param side_idx The SideIndex describing the current side.
     */
    static IBTK::VectorNd
    getSideCenter(const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<NDIM>>& grid_geom,
                  const SAMRAI::hier::IntVector<NDIM>& ratio,
                  const SAMRAI::pdat::SideIndex<NDIM>& side_idx);

    /*!
     * \brief Map a SAMRAI variable's array index to an application-ordering
     * integer.
     *
     * \param i AMR index representing the (i,j,k) array data index for a
     * variable on particular patch level.
     *
     * \param domain_lower Lower index of the domain for that patch level,
     * assuming that the patch level covers the entire domain.
     *
     * \param num_cells Number of data array cells for a patch level, which is
     * assumed to cover the entire domain. \p num_cells is the size of the
     * rectangular array that stores the variable data on a patch level
     * covering the entire domain. For a cc-variable the number of data
     * array cells are same as patch level cells. For a sc-variable, the number
     * of cells for the normal component exceeds the patch level cells by 1 in
     * the normal direction.
     *
     * \param depth Data depth.
     *
     * \param offset Component offset. This is useful for getting unique values
     * for different components of the variable, e.g., a sc-variable. Different
     * components can have different depth.
     *
     * \param periodic_shift Periodic shift in each direction.
     *
     * \return The nonnegative linear index, or -1 if the index is outside
     * the supplied array extent after periodic adjustment.
     */
    static int
    mapIndexToInteger(const SAMRAI::hier::Index<NDIM>& i,
                      const SAMRAI::hier::Index<NDIM>& domain_lower,
                      const SAMRAI::hier::Index<NDIM>& num_cells,
                      const int depth,
                      const int offset = 0,
                      const SAMRAI::hier::IntVector<NDIM>& periodic_shift = SAMRAI::hier::IntVector<NDIM>(0));

    /*!
     * \brief Partition a patch box into subdomains of size \em box_size
     * and into equal number of overlapping subdomains whose overlap region
     * is defined by \em overlap_size.
     *
     * \return Total number of subdomains the patch box got
     * partitioned intoin various dimensions.
     *
     * \note The overlap boxes are obtained from nonoverlap_boxes by growing
     * them suitably.
     */
    static SAMRAI::hier::IntVector<NDIM> partitionPatchBox(std::vector<SAMRAI::hier::Box<NDIM>>& overlap_boxes,
                                                           std::vector<SAMRAI::hier::Box<NDIM>>& nonoverlap_boxes,
                                                           const SAMRAI::hier::Box<NDIM>& patch_box,
                                                           const SAMRAI::hier::IntVector<NDIM>& box_size,
                                                           const SAMRAI::hier::IntVector<NDIM>& overlap_size);

private:
    /*!
     * \brief Default constructor.
     *
     * \note This constructor is not implemented and should not be
     * used.
     */
    IndexUtilities() = delete;

    /*!
     * \brief Copy constructor.
     *
     * \note This constructor is not implemented and should not be
     * used.
     *
     * \param from The value to copy to this object.
     */
    IndexUtilities(const IndexUtilities& from) = delete;

    /*!
     * \brief Unimplemented destructor.
     */
    ~IndexUtilities() = delete;

    /*!
     * \brief Assignment operator.
     *
     * \note This operator is not implemented and should not be used.
     *
     * \param that The value to assign to this object.
     *
     * \return A reference to this object.
     */
    IndexUtilities& operator=(const IndexUtilities& that) = delete;
};
} // namespace IBTK

/////////////////////////////// INLINE ///////////////////////////////////////

#include <ibtk/private/IndexUtilities-inl.h> // IWYU pragma: keep

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_IndexUtilities
