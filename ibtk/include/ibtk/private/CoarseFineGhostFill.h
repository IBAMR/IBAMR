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

#include <ibtk/ibtk_utilities.h>

#include <tbox/Pointer.h>

#include <Box.h>
#include <IntVector.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <RefinePatchStrategy.h>
#include <RefineSchedule.h>
#include <VariableFillPattern.h>

#include <memory>
#include <vector>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief Class CoarseFineGhostFill fills the ghost cells (cell data) or ghost faces (side data) of a patch level at
 * coarse-fine interfaces by quadratic interpolation, with the coarse-fine interpolation scheme of the data centering
 * (CoarseFineInterpolationSchemeQuadraticCell or CoarseFineInterpolationSchemeQuadraticSide).
 *
 * Each patch computes every value in its own ghost region, so the values do not depend on the patch layout. A ghost
 * value has one or more directions (axis and sign) in which the fine level lies within the fill ghost width and the
 * refinement ratio. Of these, the ghost keeps the equally near directions, those in which it
 * lies in the smallest layer, so that its value does not depend on the fill ghost width. Its value is the average of
 * the values of those directions. The interpolated coarse value of a direction is computed from coarse data when the
 * refine schedule runs, and the class stores it for each local patch and direction. The scheme completes the value from
 * the interpolated coarse value and the fine layers next to the ghost cell. Those layers can lie on other patches. The
 * input values of a patch are the fine values that its ghost values read on other patches. They travel in the input
 * messages of the fill, which overlap with the refine schedule that fill() executes, so the fill adds no round of
 * messages. A prolongation that is not followed by a fill leaves the ghost values that read fine values
 * of other patches, at reentrant corners and edges, with the values of the refine operator.
 *
 * The interpolated coarse values come from the prolongation (prolong()), or are zero for the pre-smoothing of an error
 * that is zero (zero()). computeValues() and computeLocalValues() then update the ghost values without communication
 * with the coarser level. The fill ghost width is the smaller of the ghost width and the width of the fill pattern. A
 * patch must be at least as wide as the number of fine layers that the scheme reads.
 *
 * Each object serves the components that one refine schedule fills, such as the velocity and the pressure of a Stokes
 * solver. Each component is a CellVariable<double> or a SideVariable<double>. Every call takes the patch data indices
 * of the components, in the order of the constructor. The object is the RefinePatchStrategy of the schedules that fill
 * the patch data.
 *
 * Usage in a solver that fills a level after a prolongation, and in later sweeps:
 * \code
 * CoarseFineGhostFill fill(
 *     hierarchy, coarsest_ln, finest_ln, { { U_scratch_idx }, { P_scratch_idx } });
 * // The schedules have fill as a patch strategy.
 * // The prolongation brings no input values. A later refill() of the level brings them.
 * fill.prolong({ U_scratch_idx, P_scratch_idx }, ln, *prolongation_schedule, time);
 * ...
 * fill.zero({ U_error_idx, P_error_idx }, ln); // when smoothing an error that is zero
 * fill.computeValues({ U_error_idx, P_error_idx }, ln);
 * // The sweeps after the first one refill the ghost cells of the error on the same level.
 * fill.refill({ U_error_idx, P_error_idx }, ln, *same_level_schedule, time);
 * \endcode
 *
 * \note refill() and computeLocalValues() use the interpolated coarse values of the most recent prolong() or zero() on
 * the level, and require that one of them has been called. The object is valid only for the hierarchy at its
 * construction, except for levels set up again with resetLevels().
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
         * index determines the data layout and the fill ghost width of the component.
         */
        int data_idx = invalid_index;

        /*!
         * The fill pattern of the schedules that fill the data, or null for the default pattern. Its width limits the
         * fill ghost width.
         */
        SAMRAI::tbox::Pointer<SAMRAI::xfer::VariableFillPattern<NDIM>> fill_pattern = nullptr;

        /*!
         * Whether the refine operator of the schedules sets the ghost values that this fill leaves unset. If it does
         * not, the fill ghost width must not exceed the number of
         * layers that the fill sets: the smaller of the refinement ratio and the maximum ghost width of the scheme.
         */
        bool has_refine_op = true;
    };

    /*!
     * \brief Constructor. Sets up the levels above coarsest_ln (level 0 has no coarse-fine interface).
     *
     * \param hierarchy    The patch hierarchy.
     * \param coarsest_ln  The coarsest level number. Levels above coarsest_ln are filled from the next coarser level.
     * \param finest_ln    The finest level number.
     * \param components   The settings of each component.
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
     *
     * input_data_idxs are the data that the input messages read for each component, which the fill does not write.
     * They are the sources of the same-level copy of the schedule. If input_data_idxs is empty, the input messages read
     * data_idxs.
     */
    void fill(const std::vector<int>& data_idxs,
              int ln,
              SAMRAI::xfer::RefineSchedule<NDIM>& schedule,
              double time,
              const std::vector<int>& input_data_idxs = {});

    /*!
     * \brief Execute a schedule that prolongs coarser level data into the patch data of data_idxs, and store the
     * interpolated coarse values.
     *
     * Does not complete the ghost values, and does not bring the input values of the fine values that lie on other
     * patches. The next computeValues() of the level computes only the ghost values that need no inputs, like
     * computeLocalValues(), and the other ghost values keep the values of the refine operator, until a fill() or
     * zero() of the level.
     */
    void prolong(const std::vector<int>& data_idxs, int ln, SAMRAI::xfer::RefineSchedule<NDIM>& schedule, double time);

    /*!
     * \brief Refresh the ghost values of data_idxs on level ln after the data changed, with a schedule that does not
     * interpolate from the next coarser level.
     *
     * The same as fill(): the interpolated coarse values that prolong() or zero() stored stay valid, so nothing else is
     * needed.
     */
    void refill(const std::vector<int>& data_idxs, int ln, SAMRAI::xfer::RefineSchedule<NDIM>& schedule, double time);

    /*!
     * \brief Set the finest level to finest_ln and set up the levels coarsest_reset_ln to finest_reset_ln again, and
     * every level whose patch level object changed. If the width of the input data changes, all levels are set up
     * again. The coarsest level, the data layouts, and the fill patterns stay the same.
     */
    void resetLevels(int finest_ln, int coarsest_reset_ln, int finest_reset_ln);

    /*!
     * \brief Set the interpolated coarse values and the input values of data_idxs on level ln to zero. computeValues()
     * then computes zero from zero fine data, as for an error that is zero on the level and on the coarser levels.
     */
    void zero(const std::vector<int>& data_idxs, int ln);

    /*!
     * \brief Compute the ghost values of data_idxs on level ln from the stored interpolated coarse values, the fine
     * values of data_idxs on the level, and the input values.
     */
    void computeValues(const std::vector<int>& data_idxs, int ln);

    /*!
     * \brief Compute the ghost values of data_idxs on level ln whose fine layers lie on the patch, without
     * communication.
     *
     * Only ghost cells (faces) that have one direction are computed. A ghost with several directions keeps its value
     * from the last computeValues(), because the other directions use fine values of other patches that only a
     * schedule brings.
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
     * \brief The fill of one component. It is defined in the source file.
     */
    class ComponentFill;

    // The components, in the order of the constructor arguments.
    std::vector<std::unique_ptr<ComponentFill>> d_components;
};
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_CoarseFineGhostFill
