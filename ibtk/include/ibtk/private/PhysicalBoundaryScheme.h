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

#ifndef included_IBTK_private_PhysicalBoundaryScheme
#define included_IBTK_private_PhysicalBoundaryScheme

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <IntVector.h>
#include <Patch.h>
#include <PatchData.h>
#include <RobinBcCoefStrategy.h>

#include <limits>
#include <memory>
#include <set>
#include <string>
#include <vector>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief The boundary conditions and settings with which a PhysicalBoundaryScheme fills one patch.
 */
struct PhysicalBoundaryConditions
{
    /*!
     * The boundary condition coefficient objects: one for each depth of cell-centered data, and NDIM, one for each
     * axis, for each depth of side-centered data.
     */
    const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs;

    /*!
     * Whether the homogeneous form of the boundary conditions is used.
     */
    bool homogeneous_bc;

    /*!
     * The time at which the boundary conditions are evaluated.
     */
    double fill_time;

    /*!
     * The largest stencil width that the scheme can use: INT_MAX on a patch of the hierarchy and, on a temporary patch
     * of a refine schedule, the refine operator stencil width of the fill, which is the number of cells beyond the
     * first that SAMRAI sets there.
     */
    int max_stencil_width;
};

/*!
 * \brief Class PhysicalBoundaryScheme is an abstract base class for the computation of the ghost values of patch data
 * at the physical boundary of a patch.
 *
 * A scheme fills all components and depths of one patch data index on one patch, from the interior values and, for a
 * scheme that uses them, the boundary condition coefficients. setGhostValuesTranspose() applies the transpose of
 * setGhostValues() as a linear operator on the values, if the coefficients are fixed: it accumulates the ghost values
 * into the interior values. The ghost values are unspecified afterwards.
 *
 * The operations are const. A scheme can be shared by several fills.
 */
class PhysicalBoundaryScheme
{
public:
    /*!
     * \brief Default constructor.
     */
    PhysicalBoundaryScheme() = default;

    /*!
     * \brief Destructor.
     */
    virtual ~PhysicalBoundaryScheme() = default;

    /*!
     * \brief Set the ghost values of the patch data at the physical boundary of the patch.
     *
     * \param patch               The patch.
     * \param data_idx            The patch data index.
     * \param conditions          The boundary conditions and settings of the fill.
     * \param ghost_width_to_fill The ghost width to fill, as SAMRAI::xfer::RefinePatchStrategy gives it.
     */
    virtual void setGhostValues(SAMRAI::hier::Patch<NDIM>& patch,
                                int data_idx,
                                const PhysicalBoundaryConditions& conditions,
                                const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) const = 0;

    /*!
     * \brief Accumulate the ghost values of the patch data at the physical boundary of the patch into the interior
     * values with the transpose of setGhostValues().
     *
     * The arguments are those of setGhostValues().
     */
    virtual void setGhostValuesTranspose(SAMRAI::hier::Patch<NDIM>& patch,
                                         int data_idx,
                                         const PhysicalBoundaryConditions& conditions,
                                         const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) const = 0;

    /*!
     * \brief Return the number of cells beyond the first that SAMRAI must set on the temporary patches of a refine
     * schedule for the scheme, for data whose smallest and largest ghost widths over all components are given.
     */
    virtual int getRefineOpStencilWidth(int smallest_ghost_width, int largest_ghost_width) const = 0;

    /*!
     * \brief Return whether the scheme uses the boundary condition coefficients.
     */
    virtual bool usesCoefficients() const = 0;

    /*!
     * \brief Return whether the scheme fills patch data of the type of \a data.
     */
    virtual bool appliesTo(const SAMRAI::hier::PatchData<NDIM>& data) const = 0;

private:
    PhysicalBoundaryScheme(const PhysicalBoundaryScheme& from) = delete;

    PhysicalBoundaryScheme& operator=(const PhysicalBoundaryScheme& that) = delete;
};

/*!
 * \brief Return the Robin scheme of interpolation type \a type, \p "LINEAR" or \p "QUADRATIC", for side-centered data
 * if \a side_centered is true and for cell-centered data otherwise.
 */
std::unique_ptr<const PhysicalBoundaryScheme> make_robin_scheme(const std::string& type, bool side_centered);

/*!
 * \brief Return the extrapolation schemes of type \a type, \p "CONSTANT", \p "LINEAR", or \p "QUADRATIC", for cell-,
 * node-, side-, edge-, and face-centered data.
 */
std::vector<std::unique_ptr<const PhysicalBoundaryScheme>> make_extrapolation_schemes(const std::string& type);

/*!
 * \brief Return the refine operator stencil width of the fill of \a patch_data_indices with \a schemes, at most \a
 * max_stencil_width.
 */
SAMRAI::hier::IntVector<NDIM>
get_physical_boundary_refine_op_stencil_width(const std::set<int>& patch_data_indices,
                                              const std::vector<std::unique_ptr<const PhysicalBoundaryScheme>>& schemes,
                                              int max_stencil_width = std::numeric_limits<int>::max());

/*!
 * \brief Set the physical boundary ghost values of each of \a patch_data_indices with the scheme that applies to its
 * data.
 *
 * The schemes evaluate the boundary condition coefficient objects \a bc_coefs, or their homogeneous form, at \a
 * fill_time. If no scheme applies and a scheme uses coefficients, stop with an error. Otherwise, skip the patch data
 * index. On a temporary patch of a refine schedule, the refine operator stencil width of the fill is at most \a
 * max_stencil_width.
 */
void set_physical_boundary_ghost_values(SAMRAI::hier::Patch<NDIM>& patch,
                                        const std::set<int>& patch_data_indices,
                                        const std::vector<std::unique_ptr<const PhysicalBoundaryScheme>>& schemes,
                                        const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                        bool homogeneous_bc,
                                        double fill_time,
                                        const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill,
                                        int max_stencil_width = std::numeric_limits<int>::max());

/*!
 * \brief Accumulate the physical boundary ghost values into the interior values with the transposes of the schemes.
 *
 * The arguments are those of set_physical_boundary_ghost_values().
 */
void
accumulate_physical_boundary_ghost_values(SAMRAI::hier::Patch<NDIM>& patch,
                                          const std::set<int>& patch_data_indices,
                                          const std::vector<std::unique_ptr<const PhysicalBoundaryScheme>>& schemes,
                                          const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                          bool homogeneous_bc,
                                          double fill_time,
                                          const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill);

/*!
 * \brief Set the boundary faces of the side-centered data data_idx on patch at which the normal component has a
 * Dirichlet condition (b = 0 in a*u + b*du/dn = g) to g/a, or to zero for homogeneous conditions. The coefficient
 * objects \a bc_coefs, one for each axis for each depth of the data, are evaluated at \a fill_time on the boundary
 * boxes trimmed to the ghost width of the data. Stops with an error if the number of coefficient objects does not match
 * the depth of the data.
 */
void set_side_data_at_dirichlet_boundaries(SAMRAI::hier::Patch<NDIM>& patch,
                                           int data_idx,
                                           const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                           bool homogeneous_bc,
                                           double fill_time);
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_PhysicalBoundaryScheme
