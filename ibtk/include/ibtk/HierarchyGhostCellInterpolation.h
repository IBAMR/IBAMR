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

#ifndef included_IBTK_HierarchyGhostCellInterpolation
#define included_IBTK_HierarchyGhostCellInterpolation

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/CoarseFineInterpolationScheme.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/DescribedClass.h>
#include <tbox/Pointer.h>

#include <BoxGeometryFillPattern.h>
#include <CartesianGridGeometry.h>
#include <CoarseFineBoundary.h>
#include <CoarsenAlgorithm.h>
#include <IntVector.h>
#include <PatchHierarchy.h>
#include <RefineAlgorithm.h>
#include <VariableFillPattern.h>

#include <limits>
#include <memory>
#include <optional>
#include <ostream>
#include <string>
#include <vector>

namespace IBTK
{
class RobinPhysBdryPatchStrategy;
namespace detail
{
struct CoarseDataExtension;
class CoarseFineGhostFill;
class PhysicalBoundaryGhostFill;
} // namespace detail
} // namespace IBTK
namespace SAMRAI
{
namespace solv
{
template <int DIM>
class RobinBcCoefStrategy;
} // namespace solv
namespace xfer
{
template <int DIM>
class CoarsenPatchStrategy;
template <int DIM>
class CoarsenSchedule;
template <int DIM>
class RefinePatchStrategy;
template <int DIM>
class RefineSchedule;
} // namespace xfer
} // namespace SAMRAI

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
/*!
 * \brief Class HierarchyGhostCellInterpolation encapsulates the operations
 * required to set ghost cell values at physical and coarse-fine boundaries
 * across a range of levels of a locally refined patch hierarchy.
 *
 * \note In cases where physical boundary conditions are set via extrapolation
 * from interior values, setting ghost cell values may require both coarsening
 * and refining.
 *
 * Coarse-fine interpolation is third-order accurate within one coarse cell of
 * a physical boundary if the coarse data are extended beyond it with the
 * quadratic Robin ghost value of a component with Robin coefficients, or by
 * quadratic extrapolation if the component has none and all destination data
 * of its refine schedule have at least two ghost cells. Otherwise, as for a
 * linear extension (d_extend_coarse_data_linearly), the interpolation is
 * second-order accurate there.
 *
 * If the fill interpolates from a coarser level (the finest level of the fill is not level 0), the coarse data of
 * side-centered data with Robin coefficients are extended two layers beyond the physical boundaries when a coefficient
 * object requires two ghost layers on a physical boundary box of the levels that the fill interpolates from
 * (ExtendedRobinBcCoefStrategy::requiresTwoGhostLayers(), as for the normal stress term of TRACTION conditions with a
 * nonzero Robin coefficient b). The test runs whenever initializeOperatorState() or resetTransactionComponents() sets
 * up the schedules, and not for each fill. The destination data must then have at least two ghost cells, and those
 * functions stop with an error that names the variable otherwise. The width of the fill patterns is unchanged, so the
 * values set in the ghost cells are those of the patterns.
 */
class HierarchyGhostCellInterpolation : public SAMRAI::tbox::DescribedClass
{
public:
    /*!
     * \brief Class
     * HierarchyGhostCellInterpolation::InterpolationTransactionComponent
     * encapsulates options for filling ghost cell values via class
     * HierarchyGhostCellInterpolation.
     */
    class InterpolationTransactionComponent
    {
    public:
        friend class HierarchyGhostCellInterpolation;

        /*!
         * \brief Default constructor.
         */
        inline InterpolationTransactionComponent(
            int data_idx = invalid_index,
            const std::string& refine_op_name = "NONE",
            bool use_cf_bdry_interpolation = false,
            const std::string& coarsen_op_name = "NONE",
            const std::string& phys_bdry_extrap_type = "NONE",
            bool consistent_type_2_bdry = false,
            SAMRAI::solv::RobinBcCoefStrategy<NDIM>* robin_bc_coef = nullptr,
            SAMRAI::tbox::Pointer<SAMRAI::xfer::VariableFillPattern<NDIM>> fill_pattern = nullptr,
            const std::string& phys_bdry_type = "LINEAR")
            : d_dst_data_idx(data_idx),
              d_src_data_idx(data_idx),
              d_refine_op_name(refine_op_name),
              d_use_cf_bdry_interpolation(use_cf_bdry_interpolation),
              d_coarse_fine_interpolation_scheme(use_cf_bdry_interpolation ?
                                                     make_quadratic_coarse_fine_interpolation_scheme() :
                                                     make_refine_operator_only_coarse_fine_interpolation_scheme()),
              d_bound_ghost_values_below_by_half_reference(false),
              d_coarsen_op_name(coarsen_op_name),
              d_phys_bdry_extrap_type(phys_bdry_extrap_type),
              d_consistent_type_2_bdry(consistent_type_2_bdry),
              d_robin_bc_coefs(robin_bc_coef ? std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>(1, robin_bc_coef) :
                                               std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>()),
              d_fill_pattern(fill_pattern ? fill_pattern : new SAMRAI::xfer::BoxGeometryFillPattern<NDIM>()),
              d_phys_bdry_type(phys_bdry_type)
        {
            // intentionally blank
            return;
        } // InterpolationTransactionComponent

        /*!
         * \brief Alternate constructor.
         */
        inline InterpolationTransactionComponent(
            int data_idx,
            const std::string& refine_op_name,
            bool use_cf_bdry_interpolation,
            const std::string& coarsen_op_name,
            const std::string& phys_bdry_extrap_type,
            bool consistent_type_2_bdry,
            const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& robin_bc_coefs,
            SAMRAI::tbox::Pointer<SAMRAI::xfer::VariableFillPattern<NDIM>> fill_pattern = nullptr,
            const std::string& phys_bdry_type = "LINEAR")
            : d_dst_data_idx(data_idx),
              d_src_data_idx(data_idx),
              d_refine_op_name(refine_op_name),
              d_use_cf_bdry_interpolation(use_cf_bdry_interpolation),
              d_coarse_fine_interpolation_scheme(use_cf_bdry_interpolation ?
                                                     make_quadratic_coarse_fine_interpolation_scheme() :
                                                     make_refine_operator_only_coarse_fine_interpolation_scheme()),
              d_bound_ghost_values_below_by_half_reference(false),
              d_coarsen_op_name(coarsen_op_name),
              d_phys_bdry_extrap_type(phys_bdry_extrap_type),
              d_consistent_type_2_bdry(consistent_type_2_bdry),
              d_robin_bc_coefs(robin_bc_coefs),
              d_fill_pattern(fill_pattern ? fill_pattern : new SAMRAI::xfer::BoxGeometryFillPattern<NDIM>()),
              d_phys_bdry_type(phys_bdry_type)
        {
            // intentionally blank
            return;
        } // InterpolationTransactionComponent

        /*!
         * \brief Alternate constructor.
         */
        inline InterpolationTransactionComponent(
            int dst_data_idx,
            int src_data_idx,
            const std::string& refine_op_name,
            bool use_cf_bdry_interpolation,
            const std::string& coarsen_op_name,
            const std::string& phys_bdry_extrap_type,
            bool consistent_type_2_bdry,
            SAMRAI::solv::RobinBcCoefStrategy<NDIM>* robin_bc_coef,
            SAMRAI::tbox::Pointer<SAMRAI::xfer::VariableFillPattern<NDIM>> fill_pattern = nullptr,
            const std::string& phys_bdry_type = "LINEAR")
            : d_dst_data_idx(dst_data_idx),
              d_src_data_idx(src_data_idx),
              d_refine_op_name(refine_op_name),
              d_use_cf_bdry_interpolation(use_cf_bdry_interpolation),
              d_coarse_fine_interpolation_scheme(use_cf_bdry_interpolation ?
                                                     make_quadratic_coarse_fine_interpolation_scheme() :
                                                     make_refine_operator_only_coarse_fine_interpolation_scheme()),
              d_bound_ghost_values_below_by_half_reference(false),
              d_coarsen_op_name(coarsen_op_name),
              d_phys_bdry_extrap_type(phys_bdry_extrap_type),
              d_consistent_type_2_bdry(consistent_type_2_bdry),
              d_robin_bc_coefs(robin_bc_coef ? std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>(1, robin_bc_coef) :
                                               std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>()),
              d_fill_pattern(fill_pattern ? fill_pattern : new SAMRAI::xfer::BoxGeometryFillPattern<NDIM>()),
              d_phys_bdry_type(phys_bdry_type)
        {
            // intentionally blank
            return;
        } // InterpolationTransactionComponent

        /*!
         * \brief Alternate constructor.
         */
        inline InterpolationTransactionComponent(
            int dst_data_idx,
            int src_data_idx,
            const std::string& refine_op_name,
            bool use_cf_bdry_interpolation,
            const std::string& coarsen_op_name,
            const std::string& phys_bdry_extrap_type,
            bool consistent_type_2_bdry,
            const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& robin_bc_coefs,
            SAMRAI::tbox::Pointer<SAMRAI::xfer::VariableFillPattern<NDIM>> fill_pattern = nullptr,
            const std::string& phys_bdry_type = "LINEAR",
            RobinPhysBdryPatchStrategy* sc_phys_bdry_op = nullptr)
            : d_dst_data_idx(dst_data_idx),
              d_src_data_idx(src_data_idx),
              d_refine_op_name(refine_op_name),
              d_use_cf_bdry_interpolation(use_cf_bdry_interpolation),
              d_coarse_fine_interpolation_scheme(use_cf_bdry_interpolation ?
                                                     make_quadratic_coarse_fine_interpolation_scheme() :
                                                     make_refine_operator_only_coarse_fine_interpolation_scheme()),
              d_bound_ghost_values_below_by_half_reference(false),
              d_coarsen_op_name(coarsen_op_name),
              d_phys_bdry_extrap_type(phys_bdry_extrap_type),
              d_consistent_type_2_bdry(consistent_type_2_bdry),
              d_robin_bc_coefs(robin_bc_coefs),
              d_fill_pattern(fill_pattern ? fill_pattern : new SAMRAI::xfer::BoxGeometryFillPattern<NDIM>()),
              d_phys_bdry_type(phys_bdry_type),
              d_sc_phys_bdry_op(sc_phys_bdry_op)
        {
            // intentionally blank
            return;
        } // InterpolationTransactionComponent

        /*!
         * \brief Copy constructor.
         *
         * \param from The value to copy to this object.
         */
        inline InterpolationTransactionComponent(const InterpolationTransactionComponent& from)
            : d_dst_data_idx(from.d_dst_data_idx),
              d_src_data_idx(from.d_src_data_idx),
              d_refine_op_name(from.d_refine_op_name),
              d_use_cf_bdry_interpolation(from.d_use_cf_bdry_interpolation),
              d_coarse_fine_interpolation_scheme(from.d_coarse_fine_interpolation_scheme),
              d_coarse_fine_ghost_layers_needed(from.d_coarse_fine_ghost_layers_needed),
              d_bound_ghost_values_below_by_half_reference(from.d_bound_ghost_values_below_by_half_reference),
              d_coarsen_op_name(from.d_coarsen_op_name),
              d_phys_bdry_extrap_type(from.d_phys_bdry_extrap_type),
              d_consistent_type_2_bdry(from.d_consistent_type_2_bdry),
              d_robin_bc_coefs(from.d_robin_bc_coefs),
              d_fill_pattern(from.d_fill_pattern),
              d_phys_bdry_type(from.d_phys_bdry_type),
              d_sc_phys_bdry_op(from.d_sc_phys_bdry_op),
              d_extend_coarse_data_linearly(from.d_extend_coarse_data_linearly)
        {
            // intentionally blank
            return;
        } // InterpolationTransactionComponent

        /*!
         * \brief Assignment operator.
         *
         * \param that The value to assign to this object.
         *
         * \return A reference to this object.
         */
        inline InterpolationTransactionComponent& operator=(const InterpolationTransactionComponent& that)
        {
            if (this != &that)
            {
                d_dst_data_idx = that.d_dst_data_idx;
                d_src_data_idx = that.d_src_data_idx;
                d_refine_op_name = that.d_refine_op_name;
                d_use_cf_bdry_interpolation = that.d_use_cf_bdry_interpolation;
                d_coarse_fine_interpolation_scheme = that.d_coarse_fine_interpolation_scheme;
                d_coarse_fine_ghost_layers_needed = that.d_coarse_fine_ghost_layers_needed;
                d_bound_ghost_values_below_by_half_reference = that.d_bound_ghost_values_below_by_half_reference;
                d_coarsen_op_name = that.d_coarsen_op_name;
                d_phys_bdry_extrap_type = that.d_phys_bdry_extrap_type;
                d_consistent_type_2_bdry = that.d_consistent_type_2_bdry;
                d_robin_bc_coefs = that.d_robin_bc_coefs;
                d_fill_pattern = that.d_fill_pattern;
                d_phys_bdry_type = that.d_phys_bdry_type;
                d_sc_phys_bdry_op = that.d_sc_phys_bdry_op;
                d_extend_coarse_data_linearly = that.d_extend_coarse_data_linearly;
            }
            return *this;
        } // operator=

        /*!
         * \brief Destructor.
         */
        inline ~InterpolationTransactionComponent()
        {
            // intentionally blank
            return;
        } // ~InterpolationTransactionComponent

        // Data.
        int d_dst_data_idx, d_src_data_idx;
        std::string d_refine_op_name;
        bool d_use_cf_bdry_interpolation;
        /*!
         * Scheme that fills fine ghost values at coarse-fine interfaces of cell- and side-centered data. The
         * constructors set it from use_cf_bdry_interpolation. For these data, only the scheme is used.
         */
        CoarseFineInterpolationScheme d_coarse_fine_interpolation_scheme;
        /*!
         * Number of layers of ghost cells next to the coarse-fine interface that the user of this component reads; the
         * coarse-fine fill sets no more layers than this. The default sets every layer of the ghost width to fill.
         */
        int d_coarse_fine_ghost_layers_needed = std::numeric_limits<int>::max();
        /*!
         * Whether to raise each ghost value of cell-centered data outside a physical boundary to at least half its
         * reference value, after all fills, including the fills on the temporary coarse patches of refine schedules.
         * The reference value is the Dirichlet boundary value g/a on a Dirichlet face of a Robin fill, and otherwise
         * the value of the cell at the ghost index clamped into the patch box along the normal axes of the
         * boundary box. The ghost values are positive if the reference values are. The default is false. Assign the
         * field after construction. The bound does not apply to accumulating from the physical boundaries.
         */
        bool d_bound_ghost_values_below_by_half_reference;
        std::string d_coarsen_op_name;
        std::string d_phys_bdry_extrap_type;
        bool d_consistent_type_2_bdry;
        std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*> d_robin_bc_coefs;
        SAMRAI::tbox::Pointer<SAMRAI::xfer::VariableFillPattern<NDIM>> d_fill_pattern;
        std::string d_phys_bdry_type;

        /*!
         * Operator, owned by another object, that sets the physical boundary values of side-centered data in place of
         * the Robin fill. Only the constructor that takes sc_phys_bdry_op sets it. Null selects the Robin fill.
         */
        RobinPhysBdryPatchStrategy* d_sc_phys_bdry_op = nullptr;

        /*!
         * Whether to extend the coarse data of the coarse-fine interpolation linearly beyond physical boundaries
         * instead of with the Robin ghost value. Valid only for cell-centered data, such as the pressure, that do not
         * satisfy the condition of their Robin coefficients. No constructor sets it.
         */
        bool d_extend_coarse_data_linearly = false;
    };

    /*!
     * \brief Default constructor.
     */
    HierarchyGhostCellInterpolation();

    /*!
     * \brief Destructor.
     */
    virtual ~HierarchyGhostCellInterpolation();

    /*!
     * \brief Specify whether the boundary conditions are homogeneous.
     */
    void setHomogeneousBc(bool homogeneous_bc);

    /*!
     * \brief Setup the hierarchy ghost cell interpolation operator to perform
     * the specified interpolation transactions on the specified patch
     * hierarchy.
     */
    void initializeOperatorState(InterpolationTransactionComponent transaction_comp,
                                 SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> hierarchy,
                                 int coarsest_ln = invalid_level_number,
                                 int finest_ln = invalid_level_number);

    /*!
     * \brief Setup the hierarchy ghost cell interpolation operator to perform
     * the specified collection of interpolation transactions on the specified
     * patch hierarchy.
     */
    void initializeOperatorState(const std::vector<InterpolationTransactionComponent>& transaction_comps,
                                 SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> hierarchy,
                                 int coarsest_ln = invalid_level_number,
                                 int finest_ln = invalid_level_number);

    /*!
     * \brief Reset transaction component with the interpolation operator.
     *
     * The coarse-fine interpolation schemes that the components had at initialization stay in effect; the schemes of
     * the new components are not used.
     *
     * The component must have the same data centering, depth, and fill ghost width, the same use of coarse-fine
     * interpolation and number of coarse-fine ghost layers needed, and an equivalent fill pattern as the component
     * given to initializeOperatorState(). Otherwise call initializeOperatorState(). The reset does not check this,
     * because it runs for every fill; only a change of the use of coarse-fine interpolation, and a change that
     * requires a different grouping into refine schedules or a different stencil width of a group (that of the
     * physical boundary extrapolation included), are reported.
     */
    void resetTransactionComponent(const InterpolationTransactionComponent& transaction_comps);

    /*!
     * \brief Reset transaction components with the interpolation operator.
     *
     * The coarse-fine interpolation schemes that the components had at initialization stay in effect; the schemes of
     * the new components are not used.
     *
     * Each component must have the same data centering, depth, and fill ghost width, the same use of coarse-fine
     * interpolation and number of coarse-fine ghost layers needed, and an equivalent fill pattern as the corresponding
     * component given to initializeOperatorState(). Otherwise call initializeOperatorState(). The reset does not check
     * this, because it runs for every fill; only a change of the use of coarse-fine interpolation, and a change that
     * requires a different grouping into refine schedules or a different stencil width of a group (that of the
     * physical boundary extrapolation included), are reported.
     */
    void resetTransactionComponents(const std::vector<InterpolationTransactionComponent>& transaction_comps);

    /*!
     * \brief Reinitialize operator state following, e.g., a regridding operation.
     */
    void reinitializeOperatorState(SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> hierarchy);

    /*!
     * \brief Clear all cached data.
     */
    void deallocateOperatorState();

    /*!
     * \brief Fill coarse-fine boundary and physical boundary ghost cells on all
     * levels of the patch hierarchy.
     *
     * An out-of-place fill copies the source data to the destination and then
     * fills the destination in place: the result equals an in-place fill of a
     * copy of the source, and the source data are not modified. Such a fill
     * requires a coarsest level of 0. A destination that is not allocated on a
     * level is allocated for the duration of the fill, as SAMRAI's refine
     * schedules do for their scratch data.
     */
    void fillData(double fill_time);

protected:
private:
    /*!
     * \brief Copy constructor.
     *
     * \note This constructor is not implemented and should not be used.
     *
     * \param from The value to copy to this object.
     */
    HierarchyGhostCellInterpolation(const HierarchyGhostCellInterpolation& from) = delete;

    /*!
     * \brief Assignment operator.
     *
     * \note This operator is not implemented and should not be used.
     *
     * \param that The value to assign to this object.
     *
     * \return A reference to this object.
     */
    HierarchyGhostCellInterpolation& operator=(const HierarchyGhostCellInterpolation& that) = delete;

    /*!
     * \brief Determine d_prefill_one_level from the side-centered components
     * with Robin fills and the patch layout.
     */
    void setPrefillOneLevel();

    // Boolean indicating whether the operator is initialized.
    bool d_is_initialized = false;

    // Boolean indicating whether the operator should use homogeneous Robin
    // boundary conditions (when applicable).
    bool d_homogeneous_bc = false;

    // The component interpolation operations to perform.
    std::vector<InterpolationTransactionComponent> d_transaction_comps;

    // Hierarchy configuration.
    SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> d_hierarchy;
    SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<NDIM>> d_grid_geom;
    int d_coarsest_ln = IBTK::invalid_level_number, d_finest_ln = IBTK::invalid_level_number;

    // Cached communications algorithms and schedules.
    SAMRAI::tbox::Pointer<SAMRAI::xfer::CoarsenAlgorithm<NDIM>> d_coarsen_alg;
    std::unique_ptr<SAMRAI::xfer::CoarsenPatchStrategy<NDIM>> d_coarsen_strategy;
    std::vector<SAMRAI::tbox::Pointer<SAMRAI::xfer::CoarsenSchedule<NDIM>>> d_coarsen_scheds;

    // The refine algorithm, strategy, and schedules of a group of components, and the coarse-fine ghost fill of its
    // components whose coarse-fine interpolation scheme fills ghost values, with the positions of those components in
    // the transaction components and their destination patch data indices. All components share one group
    // unless some component requires a larger stencil width than another has ghost cells; then the components are
    // grouped by ghost width (group_components() in the source file). The coarse-fine ghost fill is declared before the
    // refine schedules, which refer to it, so that it is destroyed after them.
    struct ScheduleGroup
    {
        std::vector<unsigned int> comp_idxs;
        int stencil_width = 0; // the stencil width that the group requires at set-up
        std::unique_ptr<detail::CoarseFineGhostFill> cf_fill;
        std::vector<unsigned int> cf_comp_idxs;
        std::vector<int> cf_data_idxs;
        SAMRAI::tbox::Pointer<SAMRAI::xfer::RefineAlgorithm<NDIM>> refine_alg;
        std::unique_ptr<SAMRAI::xfer::RefinePatchStrategy<NDIM>> refine_strategy;
        std::vector<SAMRAI::tbox::Pointer<SAMRAI::xfer::RefineSchedule<NDIM>>> refine_scheds;
    };
    std::vector<ScheduleGroup> d_schedule_groups;

    // The stencil width of the coarse-fine ghost fill of each component at set-up, which is zero if the component has
    // none.
    std::vector<int> d_cf_stencil_widths;

    // The extension of the coarse data of each component beyond physical boundaries at set-up, which is empty if the
    // component has no coarse-fine ghost fill.
    std::vector<std::optional<detail::CoarseDataExtension>> d_cf_coarse_data_extensions;

    // Cached physical boundary condition handlers.
    std::vector<std::unique_ptr<detail::PhysicalBoundaryGhostFill>> d_extrap_fills;
    std::vector<std::unique_ptr<detail::PhysicalBoundaryGhostFill>> d_robin_fills;

    // Whether a fill of level 0 alone sets the side-centered data at Dirichlet boundaries first, because a patch holds
    // boundary faces in its ghost box without touching the boundary.
    bool d_prefill_one_level = false;
};
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_HierarchyGhostCellInterpolation
