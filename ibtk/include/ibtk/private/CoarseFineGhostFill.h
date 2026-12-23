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

#include <Box.h>
#include <IntVector.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <RefinePatchStrategy.h>
#include <RefineSchedule.h>
#include <RobinBcCoefStrategy.h>
#include <VariableFillPattern.h>

#include <limits>
#include <memory>
#include <string>
#include <vector>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
class PhysicalBoundaryGhostFill;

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
 * \brief How a CoarseFineGhostFill extends the coarse data beyond physical boundaries before it computes the coarse
 * parts of the ghost values.
 */
struct CoarseDataExtension
{
    enum class Kind
    {
        // The coarse data keep the ghost values that the schedule sets on its temporary coarse patches.
        NONE,
        // The ghost values of the Robin conditions with "QUADRATIC" interpolation, in ghost_layers layers. For
        // side-centered data, the values on the faces with Dirichlet conditions are set first.
        QUADRATIC_ROBIN,
        // Linear extrapolation in one layer, for cell-centered data, such as the pressure, that do not satisfy the
        // condition of their Robin coefficients.
        LINEAR_EXTRAPOLATION,
        // Quadratic extrapolation in all ghost layers, for data without Robin coefficients that have at least two ghost
        // cells.
        QUADRATIC_EXTRAPOLATION
    };

    Kind kind = Kind::NONE;

    // The number of ghost layers that QUADRATIC_ROBIN sets: one, or two where the normal stress term of TRACTION
    // conditions reads two layers.
    int ghost_layers = 1;

    bool operator==(const CoarseDataExtension& that) const
    {
        return kind == that.kind && ghost_layers == that.ghost_layers;
    }
};

/*!
 * \brief Return the stencil width that the coarse-fine ghost fill of a component reads on the temporary coarse patches
 * of its schedules: the larger of the coarse stencil width of its scheme and the width that the extension of its coarse
 * data reads.
 *
 * Quadratic extrapolation reads two cells beyond the first, the other extensions read as many cells beyond the first as
 * the layers that they set, and no extension reads none.
 */
int coarse_fine_ghost_fill_stencil_width(const CoarseFineStencilWidths& widths, const CoarseDataExtension& extension);

/*!
 * \brief Class CoarseFineGhostFill fills the ghost cells (cell data) or ghost faces (side data) of a patch level at
 * coarse-fine interfaces with a CoarseFineInterpolationScheme.
 *
 * Each patch computes every value in its own ghost region, so the values do not depend on the patch layout. A ghost
 * value has one or more directions (axis and sign) in which the fine level lies within the fill ghost width, the
 * layers needed, and the refinement ratio. The value of a ghost with several directions is the average of the values of
 * its directions. The coarse part of the value of a direction is computed from coarse data when the refine schedule
 * runs, and the class stores it for each local patch and direction. The scheme completes the value from the coarse part
 * and the fine layers next to the ghost cell. Those layers can lie on other patches. The fine values of other patches
 * travel in the input messages of the fill, which overlap with the refine schedule that fill() executes, so the fill
 * adds no round of messages. A prolongation without inputs that is not followed by a fill leaves the ghost values that
 * read fine values of other patches, at reentrant corners and edges, with the values of the refine operator.
 *
 * The coarse parts come from the prolongation (prolong()), or are zero for the pre-smoothing of an error that is zero
 * (zero()). computeValues() and computeLocalValues() then update the ghost values without communication with the
 * coarser level. A scheme that fills no ghost values makes the object leave the ghost values to the refine operator.
 * The fill ghost width is the smaller of the ghost width and the width of the fill pattern. A patch must be at least as
 * wide as the number of fine layers that the scheme reads.
 *
 * Each object serves the components that one refine schedule fills, such as the velocity and the pressure of a Stokes
 * solver. Each component is a CellVariable<double> or a SideVariable<double>. Every call takes the patch data indices
 * of the components, in the order of the constructor. The object is the RefinePatchStrategy of the schedules that fill
 * the patch data.
 *
 * Usage in a solver that fills a level after a prolongation, and in later sweeps:
 * \code
 * CoarseFineGhostFill fill(
 *     hierarchy, coarsest_ln, finest_ln, { { U_scratch_idx, scheme }, { P_scratch_idx, scheme } });
 * // The schedules have fill as a patch strategy.
 * // The prolongation of a correction that is added to the solution has no inputs, because the refill that follows it
 * // sends them. The prolongation of an error that is smoothed has them only if the caller asks for an exchange.
 * fill.prolong({ U_scratch_idx, P_scratch_idx }, ln, *prolongation_schedule, time, false);
 * ...
 * fill.zero({ U_error_idx, P_error_idx }, ln); // when smoothing an error that is zero
 * fill.computeValues({ U_error_idx, P_error_idx }, ln);
 * // The sweeps after the first one refill the ghost cells of the error on the same level.
 * fill.refill({ U_error_idx, P_error_idx }, ln, *same_level_schedule, time);
 * \endcode
 *
 * \note refill() and computeLocalValues() use the coarse parts of the most recent prolong() or zero() on the level, and
 * require that one of them has been called. The object is valid only for the hierarchy at its construction, except for
 * levels set up again with resetLevels().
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
         * The scheme that fills the ghost values. It must support the variable of data_idx.
         */
        CoarseFineInterpolationScheme scheme;

        /*!
         * The fill pattern of the schedules that fill the data, or null for the default pattern. Its width limits the
         * fill ghost width.
         */
        SAMRAI::tbox::Pointer<SAMRAI::xfer::VariableFillPattern<NDIM>> fill_pattern = nullptr;

        /*!
         * Whether the refine operator of the schedules sets the ghost values that this fill leaves unset. If it does
         * not, the smaller of the fill ghost width and coarse_fine_ghost_layers_needed must not exceed the refinement
         * ratio.
         */
        bool has_refine_op = true;

        /*!
         * Number of layers of ghost cells next to the coarse-fine interface that the user of the data reads; the fill
         * sets no more layers than this. By default, every layer of the fill ghost width.
         */
        int coarse_fine_ghost_layers_needed = std::numeric_limits<int>::max();

        /*!
         * The extension of the coarse data beyond physical boundaries before the coarse parts are computed.
         *
         * When a fill() or prolong() interpolates from the next coarser level, the data of each temporary coarse patch
         * that touches a physical boundary are extended as this says before the coarse parts of the patch are
         * computed, with the boundary conditions bc_coefs for QUADRATIC_ROBIN at the time of the call. The extension
         * adds no communication. It widens the stencil width of the object.
         */
        CoarseDataExtension coarse_data_extension = {};

        /*!
         * The boundary conditions of a QUADRATIC_ROBIN extension of the coarse data.
         */
        std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*> bc_coefs = {};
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
     * \brief Set the boundary conditions of a QUADRATIC_ROBIN extension of the coarse data of the component at
     * position \a comp of the constructor arguments.
     */
    void setPhysicalBcCoefs(unsigned int comp, const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs);

    /*!
     * \brief Set whether the QUADRATIC_ROBIN extensions of the coarse data use homogeneous boundary conditions.
     */
    void setHomogeneousBc(bool homogeneous_bc);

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
     * coarse parts.
     *
     * Does not complete the ghost values. If with_inputs, then also bring the input values of the fine values that lie
     * on other patches, after the prolongation has set the fine values. If not, the next computeValues() of the level
     * computes only the ghost values that need no inputs, like computeLocalValues(), and the other ghost values keep
     * the values of the refine operator, until a fill() or zero() of the level.
     */
    void prolong(const std::vector<int>& data_idxs,
                 int ln,
                 SAMRAI::xfer::RefineSchedule<NDIM>& schedule,
                 double time,
                 bool with_inputs);

    /*!
     * \brief Refresh the ghost values of data_idxs on level ln after the data changed, with a schedule that does not
     * interpolate from the next coarser level.
     *
     * The same as fill(): the coarse parts that prolong() or zero() stored stay valid, so nothing else is needed.
     */
    void refill(const std::vector<int>& data_idxs, int ln, SAMRAI::xfer::RefineSchedule<NDIM>& schedule, double time);

    /*!
     * \brief Set the finest level to finest_ln and set up the levels coarsest_reset_ln to finest_reset_ln again, and
     * every level whose patch level object changed. If the width of the input data changes, all levels are set up
     * again. The coarsest level, the data layouts, and the fill patterns stay the same.
     */
    void resetLevels(int finest_ln, int coarsest_reset_ln, int finest_reset_ln);

    /*!
     * \brief Set the coarse parts and the input values of data_idxs on level ln to zero. computeValues() then computes
     * zero from zero fine data, as for an error that is zero on the level and on the coarser levels.
     */
    void zero(const std::vector<int>& data_idxs, int ln);

    /*!
     * \brief Compute the ghost values of data_idxs on level ln from the stored coarse parts, the fine values of
     * data_idxs on the level, and the input values.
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

    class Backend;

    template <class Policy>
    class BackendImpl;

    /*!
     * \brief One component: the calls to the scheme for its data layout, which are bound to the data of the call that
     * is in progress, and the extension of the coarse data beyond physical boundaries and the fill that applies it,
     * which is null if the component does not extend the coarse data.
     */
    struct Component
    {
        std::unique_ptr<Backend> backend;
        CoarseDataExtension coarse_data_extension = {};
        std::unique_ptr<PhysicalBoundaryGhostFill> coarse_data_extension_fill;
    };

    /*!
     * \brief Set the extension of the coarse data of the component beyond physical boundaries, with the boundary
     * conditions bc_coefs for QUADRATIC_ROBIN.
     */
    void setCoarseDataExtension(Component& comp,
                                const CoarseDataExtension& extension,
                                const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs);

    // The components, in the order of the constructor arguments.
    std::vector<Component> d_components;
};
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_CoarseFineGhostFill
