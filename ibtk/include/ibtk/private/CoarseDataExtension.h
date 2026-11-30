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

/////////////////////////////// INCLUDE GUARD ////////////////////////////////

#ifndef included_IBTK_CoarseDataExtension
#define included_IBTK_CoarseDataExtension

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/ibtk_utilities.h>

#include <IntVector.h>
#include <Patch.h>
#include <RefinePatchStrategy.h>
#include <RobinBcCoefStrategy.h>

#include <memory>
#include <vector>

/////////////////////////////// FORWARD DECLARATIONS /////////////////////////

namespace IBTK
{
class CartExtrapPhysBdryOp;
class CartSideRobinPhysBdryOp;
class RobinPhysBdryPatchStrategy;
} // namespace IBTK

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief The operator that extends the data of one patch data index on the temporary coarse patches of a coarse-fine
 * interpolation beyond physical boundaries, within one ghost cell: linearly, or with the quadratic Robin ghost values
 * and, for side-centered data, the values at Dirichlet boundaries. The constructor chooses the physical boundary
 * operator from the centering of the data.
 */
class CoarseDataExtensionOp
{
public:
    CoarseDataExtensionOp(int data_idx,
                          const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                          bool homogeneous_bc,
                          bool extend_linearly);

    /*!
     * \brief Reset the data index, which must have the centering of the data of the constructor, the Robin
     * coefficients, and whether the conditions are homogeneous.
     */
    void
    reset(int data_idx, const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs, bool homogeneous_bc);

    /*!
     * \brief Set whether the Robin conditions are homogeneous.
     */
    void setHomogeneousBc(bool homogeneous_bc);

    /*!
     * \brief Whether the data are extended linearly.
     */
    bool extendsLinearly() const;

    /*!
     * \brief Extend the data on the temporary coarse patch \a coarse_patch.
     */
    void extend(SAMRAI::hier::Patch<NDIM>& coarse_patch, double fill_time);

private:
    int d_data_idx = IBTK::invalid_index;
    std::unique_ptr<SAMRAI::xfer::RefinePatchStrategy<NDIM>> d_op;
    // d_op as a Robin operator, as a side-centered Robin operator, or as a linear extrapolation operator; null if d_op
    // is not one.
    RobinPhysBdryPatchStrategy* d_robin_op = nullptr;
    CartSideRobinPhysBdryOp* d_side_robin_op = nullptr;
    CartExtrapPhysBdryOp* d_linear_op = nullptr;
};

/*!
 * \brief Refine patch strategy that extends the coarse data of one patch data index beyond physical boundaries with a
 * CoarseDataExtensionOp; insert it ahead of the coarse-fine interpolation in a RefinePatchStrategySet.
 * HierarchyGhostCellInterpolation::CoarseDataExtension does the same for several components and also extrapolates
 * quadratically the components without Robin coefficients.
 */
class CoarseDataExtension : public SAMRAI::xfer::RefinePatchStrategy<NDIM>
{
public:
    /*!
     * \brief Set the data index, the Robin coefficients, whether the conditions are homogeneous, the fill time, and
     * whether to extend linearly, for the next fill. Only data with a Robin coefficient are extended. The first such
     * call chooses the operator; later calls must give data of the same centering and the same \a extend_linearly.
     */
    void setExtension(int data_idx,
                      const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                      bool homogeneous_bc,
                      double fill_time,
                      bool extend_linearly);

    void setPhysicalBoundaryConditions(SAMRAI::hier::Patch<NDIM>& patch,
                                       double fill_time,
                                       const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) override;

    SAMRAI::hier::IntVector<NDIM> getRefineOpStencilWidth() const override;

    void preprocessRefine(SAMRAI::hier::Patch<NDIM>& fine,
                          const SAMRAI::hier::Patch<NDIM>& coarse,
                          const SAMRAI::hier::Box<NDIM>& fine_box,
                          const SAMRAI::hier::IntVector<NDIM>& ratio) override;

    void postprocessRefine(SAMRAI::hier::Patch<NDIM>& fine,
                           const SAMRAI::hier::Patch<NDIM>& coarse,
                           const SAMRAI::hier::Box<NDIM>& fine_box,
                           const SAMRAI::hier::IntVector<NDIM>& ratio) override;

private:
    std::unique_ptr<CoarseDataExtensionOp> d_op;
    // Whether any Robin coefficient is given; only such data are extended.
    bool d_has_robin_coefs = false;
    double d_fill_time = 0.0;
};
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_CoarseDataExtension
