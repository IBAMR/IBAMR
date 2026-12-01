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

#ifndef included_IBTK_CoarseBoundaryDataExtension
#define included_IBTK_CoarseBoundaryDataExtension

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <IntVector.h>
#include <Patch.h>
#include <RefinePatchStrategy.h>
#include <RobinBcCoefStrategy.h>

#include <vector>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief Extend the data with index \a data_idx on the temporary coarse patch \a coarse_patch of a coarse-fine
 * interpolation beyond physical boundaries, within one ghost cell: linearly if \a extend_linearly is true
 * (cell-centered data only), and otherwise with the quadratic Robin ghost values and, for side-centered data, the
 * values at Dirichlet boundaries.
 */
void extend_coarse_data(SAMRAI::hier::Patch<NDIM>& coarse_patch,
                        int data_idx,
                        const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                        bool homogeneous_bc,
                        double fill_time,
                        bool extend_linearly);

/*!
 * \brief Refine patch strategy that applies extend_coarse_data(), as HierarchyGhostCellInterpolation does; insert it
 * ahead of the coarse-fine interpolation in a RefinePatchStrategySet.
 */
class CoarseBoundaryDataExtension : public SAMRAI::xfer::RefinePatchStrategy<NDIM>
{
public:
    /*!
     * \brief Set the data index, the Robin coefficients, whether the conditions are homogeneous, the fill time, and
     * whether to extend linearly, for the next fill.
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
    int d_data_idx = -1;
    std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*> d_bc_coefs;
    bool d_homogeneous_bc = true;
    double d_fill_time = 0.0;
    bool d_extend_linearly = false;
};
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_CoarseBoundaryDataExtension
