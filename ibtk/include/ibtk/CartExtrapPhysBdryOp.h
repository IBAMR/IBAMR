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

#ifndef included_IBTK_CartExtrapPhysBdryOp
#define included_IBTK_CartExtrapPhysBdryOp

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <Box.h>
#include <ComponentSelector.h>
#include <IntVector.h>
#include <RefinePatchStrategy.h>

#include <limits>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace SAMRAI
{
namespace hier
{
template <int DIM>
class Patch;
} // namespace hier
} // namespace SAMRAI

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
/*!
 * \brief Class CartExtrapPhysBdryOp is a concrete
 * SAMRAI::xfer::RefinePatchStrategy for setting ghost cell values at physical
 * boundaries via constant, linear, or quadratic extrapolation from interior
 * values.
 *
 * A patch that touches both physical boundaries along an axis must have at least one, two, or three cells along that
 * axis for constant, linear, or quadratic extrapolation.
 */
class CartExtrapPhysBdryOp : public SAMRAI::xfer::RefinePatchStrategy<NDIM>
{
public:
    /*!
     * \brief Default constructor.
     *
     * \note This constructor leaves the class in an undefined state.  In
     * particular, the patch data indices requiring cell filling and
     * extrapolation type must each be set prior to use of method
     * setPhysicalBoundaryConditions().
     *
     * \see setPatchDataIndex
     * \see setPatchDataIndices
     * \see setExtrapolationType
     */
    CartExtrapPhysBdryOp() = default;

    /*!
     * \brief Constructor.
     *
     * \param patch_data_index  Patch data index requiring ghost cell filling.
     * \param extrap_type       Type of extrapolation to perform: \p "CONSTANT" specifies
     * constant extrapolation, \p "LINEAR" specifies linear extrapolation, and \p "QUADRATIC" specifies
     * quadratic extrapolation.
     */
    CartExtrapPhysBdryOp(int patch_data_index, const std::string& extrap_type = "CONSTANT");

    /*!
     * \brief Constructor.
     *
     * \param patch_data_indices  Collection of patch data indices which require ghost cell
     * filling.
     * \param extrap_type         Type of extrapolation to perform: \p "CONSTANT" specifies constant
     * extrapolation, \p "LINEAR" specifies linear extrapolation, and \p "QUADRATIC" specifies
     * quadratic extrapolation.
     */
    CartExtrapPhysBdryOp(const std::set<int>& patch_data_indices, const std::string& extrap_type = "CONSTANT");

    /*!
     * \brief Constructor.
     *
     * \param patch_data_indices  Collection of patch data indices which require ghost cell
     * filling.
     * \param extrap_type         Type of extrapolation to perform: \p "CONSTANT" specifies
     * constant extrapolation, \p "LINEAR" specifies linear extrapolation, and \p "QUADRATIC" specifies
     * quadratic extrapolation.
     */
    CartExtrapPhysBdryOp(const SAMRAI::hier::ComponentSelector& patch_data_indices,
                         const std::string& extrap_type = "CONSTANT");

    /*!
     * \brief Destructor.
     */
    ~CartExtrapPhysBdryOp() = default;

    /*!
     * \brief Reset the patch data index operated upon by this class.
     */
    void setPatchDataIndex(int patch_data_index);

    /*!
     * \brief Reset the patch data indices operated upon by this class.
     */
    void setPatchDataIndices(const std::set<int>& patch_data_indices);

    /*!
     * \brief Reset the patch data indices operated upon by this class.
     */
    void setPatchDataIndices(const SAMRAI::hier::ComponentSelector& patch_data_indices);

    /*!
     * \brief Set the extrapolation type employed by this class.
     *
     * \param extrap_type  Type of extrapolation to perform: \p "CONSTANT" specifies constant
     * extrapolation, \p "LINEAR" specifies linear extrapolation, and \p "QUADRATIC" specifies
     * quadratic extrapolation.
     */
    void setExtrapolationType(const std::string& extrap_type);

    /*!
     * \brief Limit the stencil width of the extrapolation, as returned by getRefineOpStencilWidth(), to \a
     * max_stencil_width. By default there is no limit. Call this function before creating the refine schedules that use
     * this object.
     */
    void setMaximumStencilWidth(int max_stencil_width);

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
     *
     * On a patch of the hierarchy, the operator uses the requested extrapolation type. On a temporary patch of a refine
     * schedule, whose ghost cells beyond the patch the schedule sets only to getRefineOpStencilWidth(), it uses the
     * type of that width: \p "QUADRATIC" for two, \p "LINEAR" for one, and \p "CONSTANT" for zero.
     */
    void setPhysicalBoundaryConditions(SAMRAI::hier::Patch<NDIM>& patch,
                                       double fill_time,
                                       const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) override;

    /*!
     * Function to return maximum stencil width needed over user-defined data
     * interpolation operations.  This is needed to determine the correct
     * interpolation data dependencies.
     *
     * The width is the smallest of the stencil width of the extrapolation type, zero for \p "CONSTANT", one for
     * \p "LINEAR", and two for \p "QUADRATIC", the limit set by setMaximumStencilWidth(), and the smallest ghost
     * width of the scratch components. A patch strategy that calls setPhysicalBoundaryConditions() of this object in
     * its own refine schedules must declare this width in its own getRefineOpStencilWidth().
     */
    SAMRAI::hier::IntVector<NDIM> getRefineOpStencilWidth() const override;

    /*!
     * Function to perform user-defined preprocess data refine operations.  This
     * member function is called before standard refine operations (expressed
     * using concrete subclasses of the SAMRAI::xfer::RefineOperator base
     * class).  The preprocess function must refine data from the scratch
     * components of the coarse patch into the scratch components of the fine
     * patch on the specified fine box region.  Recall that the scratch
     * components are specified in calls to the registerRefine() function in the
     * SAMRAI::xfer::RefineAlgorithm class.
     *
     * Presently, the implementation does nothing.
     *
     * \param fine      Fine patch containing destination data.
     * \param coarse    Coarse patch containing source data.
     * \param fine_box  Box region on fine patch into which data is refined.
     * \param ratio     Integer vector containing ratio relating index space between coarse and
     * fine patches.
     */
    void preprocessRefine(SAMRAI::hier::Patch<NDIM>& fine,
                          const SAMRAI::hier::Patch<NDIM>& coarse,
                          const SAMRAI::hier::Box<NDIM>& fine_box,
                          const SAMRAI::hier::IntVector<NDIM>& ratio) override;

    /*!
     * Function to perform user-defined postprocess data refine operations.
     * This member function is called after standard refine operations
     * (expressed using concrete subclasses of the SAMRAI::xfer::RefineOperator
     * base class).  The postprocess function must refine data from the scratch
     * components of the coarse patch into the scratch components of the fine
     * patch on the specified fine box region.  Recall that the scratch
     * components are specified in calls to the registerRefine() function in the
     * SAMRAI::xfer::RefineAlgorithm class.
     *
     * Presently, the implementation does nothing.
     *
     * \param fine      Fine patch containing destination data.
     * \param coarse    Coarse patch containing source data.
     * \param fine_box  Box region on fine patch into which data is refined.
     * \param ratio     Integer vector containing ratio relating index space between coarse and
     * fine patches.
     */
    void postprocessRefine(SAMRAI::hier::Patch<NDIM>& fine,
                           const SAMRAI::hier::Patch<NDIM>& coarse,
                           const SAMRAI::hier::Box<NDIM>& fine_box,
                           const SAMRAI::hier::IntVector<NDIM>& ratio) override;

    //\}

protected:
private:
    /*!
     * \brief Copy constructor.
     *
     * \note This constructor is not implemented and should not be used.
     *
     * \param from The value to copy to this object.
     */
    CartExtrapPhysBdryOp(const CartExtrapPhysBdryOp& from) = delete;

    /*!
     * \brief Assignment operator.
     *
     * \note This operator is not implemented and should not be used.
     *
     * \param that The value to assign to this object.
     *
     * \return A reference to this object.
     */
    CartExtrapPhysBdryOp& operator=(const CartExtrapPhysBdryOp& that) = delete;

    /*!
     * \brief The implementation of setPhysicalBoundaryConditions() for
     * cell-centered quantities, with the extrapolation of stencil width \a stencil_width.
     */
    void setPhysicalBoundaryConditions_cell(
        SAMRAI::hier::Patch<NDIM>& patch,
        const std::vector<std::pair<SAMRAI::hier::Box<NDIM>, std::pair<int, int>>>& bdry_fill_boxes,
        int stencil_width);

    /*!
     * \brief The implementation of setPhysicalBoundaryConditions() for
     * edge-centered quantities, with the extrapolation of stencil width \a stencil_width.
     */
    void setPhysicalBoundaryConditions_edge(
        SAMRAI::hier::Patch<NDIM>& patch,
        const std::vector<std::pair<SAMRAI::hier::Box<NDIM>, std::pair<int, int>>>& bdry_fill_boxes,
        int stencil_width);

    /*!
     * \brief The implementation of setPhysicalBoundaryConditions() for
     * face-centered quantities, with the extrapolation of stencil width \a stencil_width.
     */
    void setPhysicalBoundaryConditions_face(
        SAMRAI::hier::Patch<NDIM>& patch,
        const std::vector<std::pair<SAMRAI::hier::Box<NDIM>, std::pair<int, int>>>& bdry_fill_boxes,
        int stencil_width);

    /*!
     * \brief The implementation of setPhysicalBoundaryConditions() for
     * node-centered quantities, with the extrapolation of stencil width \a stencil_width.
     */
    void setPhysicalBoundaryConditions_node(
        SAMRAI::hier::Patch<NDIM>& patch,
        const std::vector<std::pair<SAMRAI::hier::Box<NDIM>, std::pair<int, int>>>& bdry_fill_boxes,
        int stencil_width);

    /*!
     * \brief The implementation of setPhysicalBoundaryConditions() for
     * side-centered quantities, with the extrapolation of stencil width \a stencil_width.
     */
    void setPhysicalBoundaryConditions_side(
        SAMRAI::hier::Patch<NDIM>& patch,
        const std::vector<std::pair<SAMRAI::hier::Box<NDIM>, std::pair<int, int>>>& bdry_fill_boxes,
        int stencil_width);

    /*
     * The patch data indices corresponding to the "scratch" patch data that
     * requires extrapolation of ghost cell values at physical boundaries.
     */
    std::set<int> d_patch_data_indices;

    /*
     * The type of extrapolation to perform.  Choices are presently "CONSTANT",
     * "LINEAR", or "QUADRATIC".
     */
    std::string d_extrap_type = "nullptr";

    /*
     * The stencil width of the extrapolation type.
     */
    int d_stencil_width = 0;

    /*
     * The limit of the stencil width.
     */
    int d_max_stencil_width = std::numeric_limits<int>::max();
};
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_CartExtrapPhysBdryOp
