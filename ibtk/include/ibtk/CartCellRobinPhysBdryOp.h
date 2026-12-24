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

#ifndef included_IBTK_CartCellRobinPhysBdryOp
#define included_IBTK_CartCellRobinPhysBdryOp

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/RobinPhysBdryPatchStrategy.h>

#include <ComponentSelector.h>
#include <IntVector.h>

#include <memory>
#include <set>
#include <vector>

namespace SAMRAI
{
namespace hier
{
template <int DIM>
class Patch;
} // namespace hier
namespace solv
{
template <int DIM>
class RobinBcCoefStrategy;
} // namespace solv
} // namespace SAMRAI

namespace IBTK
{
namespace detail
{
class PhysicalBoundaryScheme;
} // namespace detail
} // namespace IBTK

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
/*!
 * \brief Class CartCellRobinPhysBdryOp is a concrete
 * SAMRAI::xfer::RefinePatchStrategy for setting Robin boundary conditions at
 * physical boundaries for cell-centered scalar- and vector-valued quantities.
 *
 * This implementation works similarly to the
 * SAMRAI::solv::CartesianRobinBcHelper class.  An important difference between
 * the two classes is that class CartCellRobinPhysBdryOp allows for the
 * specification of boundary conditions for vector-valued quantities.
 *
 * A fill to ghost width w sets the first w ghost layers normal to each boundary. With "QUADRATIC" interpolation, a
 * patch that touches both physical boundaries along an axis must have at least w + 1 cells along that axis. The
 * stencil width is the ghost width of the data for "QUADRATIC" interpolation and one less, at least one, for "LINEAR"
 * interpolation. At corners and edges, "QUADRATIC" interpolation is exact for quadratic functions and uses only the
 * ghost values at the adjacent boundaries and the two cells nearest to the corner along each boundary normal.
 */
class CartCellRobinPhysBdryOp : public RobinPhysBdryPatchStrategy
{
public:
    /*!
     * \brief Default constructor.
     *
     * \note This constructor leaves the class in an undefined state.  In
     * particular, the patch data indices requiring cell filling and the
     * boundary condition specifications must be set prior to use of method
     * setPhysicalBoundaryConditions().
     *
     * \see setPatchDataIndex
     * \see setPatchDataIndices
     * \see setPhysicalBcCoef
     * \see setPhysicalBcCoefs
     * \see setHomogeneousBc
     */
    CartCellRobinPhysBdryOp();

    /*!
     * \brief Constructor to fill boundary conditions for scalar-valued
     * quantities.
     *
     * \param patch_data_index  Patch data index requiring ghost cell filling.
     * \param bc_coef           Robin boundary conditions to use with this class.
     * \param homogeneous_bc    Whether to employ the homogeneous form of the boundary
     * conditions.
     * \param type              Type of interpolation to use. Valid options are "LINEAR"
     * or "QUADRATIC". Defaults to "LINEAR".
     */
    CartCellRobinPhysBdryOp(int patch_data_index,
                            SAMRAI::solv::RobinBcCoefStrategy<NDIM>* bc_coef,
                            bool homogeneous_bc = false,
                            std::string type = "LINEAR");

    /*!
     * \brief Constructor to fill boundary conditions for scalar-valued
     * quantities.
     *
     * \param patch_data_indices  Collection of patch data indices which require ghost cell
     * filling.
     * \param bc_coef             Robin boundary conditions to use with this class.
     * \param homogeneous_bc      Whether to employ the homogeneous form of the boundary
     * conditions.
     * \param type              Type of interpolation to use. Valid options are "LINEAR"
     * or "QUADRATIC". Defaults to "LINEAR".
     */
    CartCellRobinPhysBdryOp(const std::set<int>& patch_data_indices,
                            SAMRAI::solv::RobinBcCoefStrategy<NDIM>* bc_coef,
                            bool homogeneous_bc = false,
                            std::string type = "LINEAR");

    /*!
     * \brief Constructor to fill boundary conditions for scalar-valued
     * quantities.
     *
     * \param patch_data_indices  Collection of patch data indices which require ghost cell
     * filling.
     * \param bc_coef             Robin boundary conditions to use with this class.
     * \param homogeneous_bc      Whether to employ the homogeneous form of the boundary
     * conditions.
     * \param type              Type of interpolation to use. Valid options are "LINEAR"
     * or "QUADRATIC". Defaults to "LINEAR".
     */
    CartCellRobinPhysBdryOp(const SAMRAI::hier::ComponentSelector& patch_data_indices,
                            SAMRAI::solv::RobinBcCoefStrategy<NDIM>* bc_coef,
                            bool homogeneous_bc = false,
                            std::string type = "LINEAR");

    /*!
     * \brief Constructor to fill boundary conditions for vector-valued
     * quantities.  In this case, we require that distinct boundary condition
     * objects are provided for each data depth.
     *
     * \param patch_data_index  Patch data index requiring ghost cell filling.
     * \param bc_coefs          Robin boundary conditions to use with this class.
     * \param homogeneous_bc    Whether to employ the homogeneous form of the boundary
     * conditions.
     * \param type              Type of interpolation to use. Valid options are "LINEAR"
     * or "QUADRATIC". Defaults to "LINEAR".
     */
    CartCellRobinPhysBdryOp(int patch_data_index,
                            const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                            bool homogeneous_bc = false,
                            std::string type = "LINEAR");

    /*!
     * \brief Constructor to fill boundary conditions for vector-valued
     * quantities.
     *
     * \param patch_data_indices  Collection of patch data indices which require ghost cell
     * filling.
     * \param bc_coefs            Robin boundary conditions to use with this class.
     * \param homogeneous_bc      Whether to employ the homogeneous form of the boundary
     * conditions.
     * \param type              Type of interpolation to use. Valid options are "LINEAR"
     * or "QUADRATIC". Defaults to "LINEAR".
     */
    CartCellRobinPhysBdryOp(const std::set<int>& patch_data_indices,
                            const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                            bool homogeneous_bc = false,
                            std::string type = "LINEAR");

    /*!
     * \brief Constructor to fill boundary conditions for vector-valued
     * quantities.
     *
     * \param patch_data_indices  Collection of patch data indices which require ghost cell
     * filling.
     * \param bc_coefs            Robin boundary conditions to use with this class.
     * \param homogeneous_bc      Whether to employ the homogeneous form of the boundary
     * conditions.
     * \param type              Type of interpolation to use. Valid options are "LINEAR"
     * or "QUADRATIC". Defaults to "LINEAR".
     */
    CartCellRobinPhysBdryOp(const SAMRAI::hier::ComponentSelector& patch_data_indices,
                            const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                            bool homogeneous_bc = false,
                            std::string type = "LINEAR");

    /*!
     * \brief Destructor.
     */
    ~CartCellRobinPhysBdryOp();

    /*!
     * \name Implementation of SAMRAI::xfer::RefinePatchStrategy interface.
     */
    //\{

    /*!
     * Function to set data associated with the given list of patch data indices
     * at patch boundaries that intersect the physical domain boundary.  The
     * patch data components set in this routine correspond to the "scratch"
     * components specified in calls to the registerRefine() function in the
     * SAMRAI::xfer::RefineAlgorithm class.
     *
     * \param patch                Patch on which to fill boundary data.
     * \param fill_time            Double simulation time for boundary filling.
     * \param ghost_width_to_fill  Integer vector describing maximum ghost width to fill over
     * all registered scratch components.
     */
    void setPhysicalBoundaryConditions(SAMRAI::hier::Patch<NDIM>& patch,
                                       double fill_time,
                                       const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) override;

    /*!
     * Function to return maximum stencil width needed over user-defined data
     * interpolation operations.  This is needed to determine the correct
     * interpolation data dependencies.
     *
     * The width is the number of cells beyond the first that the interpolation uses: g for "QUADRATIC" and g - 1 for
     * "LINEAR" interpolation, and at least one, in which g is the largest ghost cell width of the data.
     */
    SAMRAI::hier::IntVector<NDIM> getRefineOpStencilWidth() const override;

    //\}

    /*!
     * Function to accumulate data near physical boundaries from values set in
     * the ghost cell region using the adjoint of the operator used to
     * extrapolate the ghost cell values.  This function can be used to
     * construct the adjoint of linear operators that use ghost cell data.
     *
     * \param patch                Patch on which to fill boundary data.
     * \param fill_time            Double simulation time for boundary filling.
     * \param ghost_width_to_fill  Integer vector describing maximum ghost width to fill over
     * all registered scratch components.
     *
     * \note Emits an error if the boundary data of a boundary condition object depend on the patch data (see
     * ExtendedRobinBcCoefStrategy::dependsOnTargetPatchData()), because the result would not be the adjoint.
     */
    void accumulateFromPhysicalBoundaryData(SAMRAI::hier::Patch<NDIM>& patch,
                                            double fill_time,
                                            const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) override;

protected:
private:
    /*!
     * \brief Copy constructor.
     *
     * \note This constructor is not implemented and should not be used.
     *
     * \param from The value to copy to this object.
     */
    CartCellRobinPhysBdryOp(const CartCellRobinPhysBdryOp& from) = delete;

    /*!
     * \brief Assignment operator.
     *
     * \note This operator is not implemented and should not be used.
     *
     * \param that The value to assign to this object.
     *
     * \return A reference to this object.
     */
    CartCellRobinPhysBdryOp& operator=(const CartCellRobinPhysBdryOp& that) = delete;

    /*
     * The Robin scheme of the interpolation type.
     */
    std::vector<std::unique_ptr<const detail::PhysicalBoundaryScheme>> d_schemes;
};
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_CartCellRobinPhysBdryOp
