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

#ifndef included_IBTK_private_CoarseFineGhostFill
#define included_IBTK_private_CoarseFineGhostFill

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/CoarseFineInterpolationScheme.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/Pointer.h>

#include <ArrayData.h>
#include <Box.h>
#include <IntVector.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <RefinePatchStrategy.h>
#include <RefineSchedule.h>

#include <memory>
#include <string>
#include <vector>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief Throw an error if a coarse-fine interpolation scheme that fills no ghost values would leave the coarse-fine
 * ghost values of a transaction component unset.
 *
 * That happens when a component uses coarse-fine boundary interpolation with a scheme that fills no ghost values and
 * its refine operator is "NONE", because then nothing fills the coarse-fine ghost values. Call this function when the
 * object that owns the components sets up its state, not when it applies. The error names the object.
 */
void check_coarse_fine_scheme_has_refine_operator(
    const std::string& object_name,
    const std::vector<HierarchyGhostCellInterpolation::InterpolationTransactionComponent>& transaction_comps);

/*!
 * \brief Class CoarseFineGhostFill fills the ghost cells (cell data) or ghost faces (side data) of a patch level at
 * coarse-fine interfaces with a CoarseFineInterpolationScheme.
 *
 * The coarse part of a ghost value is the part that the scheme computes from coarse data only. The class stores the
 * coarse parts for each local patch of each level above coarsest_ln, on the ghost cells (cell data) or ghost faces
 * (side data) that the scheme fills. They are obtained from the prolongation (prolong()), or set to zero for the
 * pre-smoothing of an error that is zero (zero()). The scheme then completes the ghost values from the coarse parts
 * and the current fine values, so computeValues() and computeLocalValues() update the ghost values without
 * communication with the coarser level. A scheme that fills no ghost values makes the object leave the ghost values
 * to the refine operator of the schedule.
 *
 * Each object serves the components that one refine schedule fills, such as the velocity and the pressure of a Stokes
 * solver. Each component is a CellVariable<double> or a SideVariable<double>. Every call takes the patch data indices
 * of the components, in the order of the constructor, because the vectors that a solver passes can change from one call
 * to the next. The patch data of each call must have a uniform ghost cell width, which may differ from that of the
 * constructor arguments and between calls, because the coarse parts are stored on the first ghost layer only. The
 * object is the RefinePatchStrategy of the schedules that fill the patch data.
 *
 * Usage in a solver that fills a level after a prolongation, and in later sweeps:
 * \code
 * CoarseFineGhostFill fill(
 *     hierarchy, coarsest_ln, finest_ln, { { U_scratch_idx, scheme }, { P_scratch_idx, scheme } });
 * // The schedule has fill as a patch strategy.
 * fill.prolong({ U_scratch_idx, P_scratch_idx }, ln, *prolongation_schedule, time);
 * ...
 * fill.zero({ U_error_idx, P_error_idx }, ln); // when smoothing an error that is zero
 * fill.computeValues({ U_error_idx, P_error_idx }, ln);
 * // The sweeps after the first one refill the ghost cells of the error on the same level.
 * fill.refill({ U_error_idx, P_error_idx }, ln, *same_level_schedule, time);
 * \endcode
 *
 * \note refill() and computeLocalValues() use the coarse parts of the most recent prolong() or zero() on the
 * level, and require that one of them has been called. computeValues() uses the coarse parts that are in the
 * ghost values of its patch data. The object is valid only for the hierarchy at its construction; construct a new
 * object after the hierarchy changes.
 */
class CoarseFineGhostFill : public SAMRAI::xfer::RefinePatchStrategy<NDIM>
{
public:
    /*!
     * \brief The settings of one component that are known at construction.
     */
    struct ComponentSettings
    {
        /*!
         * A patch data index of a CellVariable<double> or SideVariable<double> with uniform ghost cell width. The
         * index determines the data layout of the component and is not stored.
         */
        int data_idx = invalid_index;

        /*!
         * The scheme that fills the ghost values. It must support the variable of data_idx.
         */
        CoarseFineInterpolationScheme scheme;
    };

    /*!
     * \brief Constructor.
     *
     * \param hierarchy   The patch hierarchy.
     * \param coarsest_ln The coarsest level number. Levels above coarsest_ln are filled from the next coarser level.
     * \param finest_ln   The finest level number.
     * \param components  The settings of each component.
     */
    CoarseFineGhostFill(SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> hierarchy,
                        int coarsest_ln,
                        int finest_ln,
                        const std::vector<ComponentSettings>& components);

    /*!
     * \brief Destructor.
     */
    ~CoarseFineGhostFill();

    /*!
     * \brief Fill the ghost values of data_idxs on level ln from the next coarser level.
     *
     * Executes the schedule, which must have this object as a patch strategy and data_idxs as destinations, and then
     * computes the ghost values with computeValues(). The level may be coarsest_ln, where the schedule contains no
     * coarse-fine interface.
     */
    void fill(const std::vector<int>& data_idxs, int ln, SAMRAI::xfer::RefineSchedule<NDIM>& schedule, double time);

    /*!
     * \brief Execute a schedule that prolongs coarser level data into the patch data of data_idxs, and store the
     * coarse parts.
     *
     * Does not complete the ghost values.
     */
    void prolong(const std::vector<int>& data_idxs, int ln, SAMRAI::xfer::RefineSchedule<NDIM>& schedule, double time);

    /*!
     * \brief Fill the ghost values of data_idxs on level ln with a schedule that does not interpolate from the next
     * coarser level.
     *
     * Restores the stored coarse parts, executes the schedule, and then computes the ghost values with
     * computeValues().
     */
    void refill(const std::vector<int>& data_idxs, int ln, SAMRAI::xfer::RefineSchedule<NDIM>& schedule, double time);

    /*!
     * \brief Set the stored coarse parts on level ln to zero, with the depths of data_idxs.
     */
    void zero(const std::vector<int>& data_idxs, int ln);

    /*!
     * \brief Compute the ghost values of data_idxs on level ln from the coarse parts in the ghost values and
     * the fine values.
     */
    void computeValues(const std::vector<int>& data_idxs, int ln);

    /*!
     * \brief Restore the stored coarse parts into data_idxs on level ln, and compute the ghost values from them
     * and the fine values. Uses no communication.
     */
    void computeLocalValues(const std::vector<int>& data_idxs, int ln);

    /*!
     * \name SAMRAI::xfer::RefinePatchStrategy interface.
     */
    //\{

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

    //\}

private:
    CoarseFineGhostFill(const CoarseFineGhostFill& from) = delete;

    CoarseFineGhostFill& operator=(const CoarseFineGhostFill& that) = delete;

    /*!
     * \brief The coarse parts of side data, for one axis, on one boundary fill box of the coarse-fine boundary of a
     * patch.
     */
    struct StoredCoarseFineBoundaryValues
    {
        unsigned int axis;
        SAMRAI::hier::Box<NDIM> box;
        std::unique_ptr<SAMRAI::pdat::ArrayData<NDIM, double>> data;
    };

    class Backend;

    template <class Policy>
    class BackendImpl;

    /*!
     * \brief One component: the calls to the scheme for its data layout, the patch data index to which they are bound,
     * and the stored values on the boundary fill boxes of the coarse-fine boundary of each local patch of each level,
     * indexed by level number and local patch counter.
     */
    struct Component
    {
        std::unique_ptr<Backend> backend;
        int bound_idx = invalid_index;
        std::vector<std::vector<std::vector<StoredCoarseFineBoundaryValues>>> stored_cf_boundary_values;
    };

    /*!
     * \brief Make later calls for the component operate on the patch data index data_idx.
     */
    void bind(Component& comp, int data_idx);

    /*!
     * \brief Create the stored values of the component on the boundary fill boxes of the coarse-fine boundary of each
     * local patch of level ln, if they do not exist.
     */
    void buildStoredCoarseFineBoundaryValues(Component& comp, int ln);

    /*!
     * \brief Copy the ghost values of data_idx on the coarse-fine boundary of level ln into the stored coarse parts of
     * the component.
     */
    void store(Component& comp, int data_idx, int ln);

    /*!
     * \brief Copy the stored coarse parts of the component into the ghost values of data_idx on the coarse-fine
     * boundary of level ln.
     */
    void restore(Component& comp, int data_idx, int ln);

    /*!
     * \brief Set the stored coarse parts of the component on level ln to zero, with the depth of data_idx.
     */
    void zero(Component& comp, int data_idx, int ln);

    /*!
     * \brief Compute the ghost values of data_idx, a patch data index of the component, on level ln.
     */
    void computeValues(Component& comp, int data_idx, int ln);

    SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> d_hierarchy;
    int d_coarsest_ln;

    // The components, in the order of the constructor arguments.
    std::vector<Component> d_components;
};
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_CoarseFineGhostFill
