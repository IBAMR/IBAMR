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

#ifndef included_IBAMR_INSStaggeredDivergenceFreePhysBdryOp
#define included_IBAMR_INSStaggeredDivergenceFreePhysBdryOp

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

#include <ibtk/RobinPhysBdryPatchStrategy.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/Pointer.h>

#include <IntVector.h>

#include <array>
#include <map>
#include <memory>
#include <set>
#include <utility>
#include <vector>

namespace IBAMR
{
class INSHierarchyIntegrator;
} // namespace IBAMR
namespace SAMRAI
{
namespace hier
{
template <int DIM>
class Patch;
template <int DIM>
class PatchHierarchy;
} // namespace hier
} // namespace SAMRAI

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBAMR
{
/*!
 * \brief Class INSStaggeredDivergenceFreePhysBdryOp sets side-centered velocity ghost values outside the physical
 * boundaries so that each ghost cell has zero discrete divergence, or the divergence of the adjacent interior cell if
 * the fluid solver has a velocity divergence function.
 *
 * The boundary conditions are the velocity boundary conditions that were registered with the fluid solver when the
 * operator was created, which the constructor passes to setPhysicalBcCoefs() of IBTK::RobinPhysBdryPatchStrategy. They
 * must prescribe the velocity or the traction. Create the operator after registering them. Calling setPhysicalBcCoef()
 * or setPhysicalBcCoefs() replaces them. The operator stores an extension map for each patch layout that it fills and
 * builds one only for a new layout. After each regrid, resetHierarchyConfiguration() discards the maps of the boxes
 * that are no longer local patches of the hierarchy. Ghost values that depend on a face outside the patch box grown by
 * the filled ghost width are NaN. Requirements:
 * - The domain is a single box at least as wide as the filled ghost width along each non-periodic direction.
 * - Each patch that touches a physical boundary is at least as wide as the filled ghost width normal to it.
 * - The velocity patch data have depth one.
 * - With a variable viscosity, the interpolated viscosity data that initializeOperatorState() receives have
 *   at least the filled ghost width.
 */
class INSStaggeredDivergenceFreePhysBdryOp : public IBTK::RobinPhysBdryPatchStrategy
{
public:
    /*!
     * \brief Constructor.
     *
     * \param fluid_solver    Integrator that provides the registered velocity boundary conditions, the traction
     *                        interpretation, and the velocity divergence function. The integrator must outlive this
     *                        object.
     * \param homogeneous_bc  Whether to use homogeneous boundary conditions.
     */
    INSStaggeredDivergenceFreePhysBdryOp(const INSHierarchyIntegrator* fluid_solver, bool homogeneous_bc);

    /*!
     * \brief Initialize the operator with the viscosity that the fill reads. The fluid solver registers the
     * viscosity patch data after it creates the operator, so the fluid solver calls this function once, before the
     * first fill, which stops with an error otherwise.
     *
     * \param mu_interp_idx  Patch data index of the viscosity at the nodes (2D) or edges (3D), or IBTK::invalid_index
     *                       if the viscosity is the constant of the Stokes specifications of the fluid solver.
     */
    void initializeOperatorState(int mu_interp_idx);

    /*!
     * \brief Discard the stored extension maps of the boxes that are not local patches of hierarchy. The maps of the
     * other patches stay, so a regrid rebuilds maps only for new patches. Call this function after each regrid.
     */
    void resetHierarchyConfiguration(SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> hierarchy);

    /*!
     * \name Implementation of SAMRAI::xfer::RefinePatchStrategy and
     * IBTK::RobinPhysBdryPatchStrategy interfaces.
     */
    //\{

    /*!
     * \brief Set the velocity ghost values outside the physical boundaries within ghost_width_to_fill. The fill neither
     * uses nor changes faces beyond it. The caller sets the ghost values inside the domain first.
     */
    void setPhysicalBoundaryConditions(SAMRAI::hier::Patch<NDIM>& patch,
                                       double fill_time,
                                       const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) override;

    /*!
     * \brief Return zero: the fill uses no ghost layer beyond those that it fills.
     */
    SAMRAI::hier::IntVector<NDIM> getRefineOpStencilWidth() const override;

    /*!
     * \brief Apply the transpose of the homogeneous extension: add each value outside the physical boundaries to the
     * values that it depends on, and set it to zero. Values at the faces that the extension cannot compute, the
     * outermost layer that it sets to NaN, are discarded: the extension never defines them and interpolation never
     * reads them. Contributions to ghost faces inside the domain stay in place. The caller either adds them to the
     * patches that store them, or discards them when each patch spreads every point of its ghost region.
     */
    void accumulateFromPhysicalBoundaryData(SAMRAI::hier::Patch<NDIM>& patch,
                                            double fill_time,
                                            const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) override;

    /*!
     * \brief Multiply the spread values at the boundary faces of the normal velocity with a traction or
     * pseudo-traction condition by two. With the Dirichlet condition on the pressure there, the momentum equation of
     * such a face has half the control volume of a cell, so the spread force divided by that volume is twice the
     * force divided by the cell volume. The faces include those beyond the patch box along the boundary, whose values
     * the caller may add to the patches that store them.
     */
    void scaleSpreadDataAtPhysicalBoundaries(SAMRAI::hier::Patch<NDIM>& patch,
                                             double fill_time,
                                             const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) override;

    /*!
     * \brief Return the index of the interpolated viscosity if it is not constant, which the fill reads at the physical
     * boundaries, and otherwise no index.
     */
    std::set<int> getOperatorCoefficientPatchDataIndices() const override;

    //\}

private:
    /*!
     * \brief The linear assignments that set the ghost values of one patch, built once and reused for each fill.
     */
    struct ExtensionMap;

    /*!
     * \brief Construction of an ExtensionMap.
     */
    class ExtensionMapBuilder;

    /*!
     * \brief Default constructor.
     *
     * \note This constructor is not implemented and should not be used.
     */
    INSStaggeredDivergenceFreePhysBdryOp() = delete;

    /*!
     * \brief Copy constructor.
     *
     * \note This constructor is not implemented and should not be used.
     */
    INSStaggeredDivergenceFreePhysBdryOp(const INSStaggeredDivergenceFreePhysBdryOp& from) = delete;

    /*!
     * \brief Assignment operator.
     *
     * \note This operator is not implemented and should not be used.
     */
    INSStaggeredDivergenceFreePhysBdryOp& operator=(const INSStaggeredDivergenceFreePhysBdryOp& that) = delete;

    /*!
     * \brief Return the ExtensionMap for patch and the velocity patch data patch_data_idx, building and storing it if
     * absent.
     */
    std::shared_ptr<const ExtensionMap> getExtensionMap(SAMRAI::hier::Patch<NDIM>& patch,
                                                        int patch_data_idx,
                                                        const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill,
                                                        double fill_time);

    /*!
     * The integrator that provides the traction interpretation and the velocity divergence function.
     */
    const INSHierarchyIntegrator* const d_fluid_solver;

    /*!
     * The patch data index of the viscosity at the nodes (2D) or edges (3D), or IBTK::invalid_index.
     */
    int d_mu_interp_idx = IBTK::invalid_index;

    /*!
     * Whether initializeOperatorState() has set d_mu_interp_idx.
     */
    bool d_is_initialized = false;

    /*!
     * \brief The extension map of one patch layout for the boundary condition types of the latest fill time.
     */
    struct CachedExtensionMap
    {
        double fill_time = 0.0;
        std::shared_ptr<const ExtensionMap> extension_map;
    };

    /*!
     * The extension maps, keyed by refinement ratio, patch box, and the ghost widths of the patch data and of the fill:
     * one for each key. The types of the boundary conditions are evaluated once for each fill time, and a change of
     * types replaces the stored extension map. resetHierarchyConfiguration() discards the maps of the boxes that are
     * not local patches of the hierarchy, such as those of the temporary coarse levels of refine schedules.
     */
    std::map<std::array<int, 5 * NDIM>, CachedExtensionMap> d_extension_map_cache;
};
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_INSStaggeredDivergenceFreePhysBdryOp
