// ---------------------------------------------------------------------
//
// Copyright (c) 2018 - 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/ConvectiveOperator.h>
#include <ibamr/INSStaggeredCUIConvectiveOperator.h>
#include <ibamr/StaggeredStokesPhysicalBoundaryHelper.h>
#include <ibamr/ibamr_enums.h>
#include <ibamr/ibamr_utilities.h>

#include <ibtk/HierarchyGhostCellInterpolation.h>
#include <ibtk/RobinPhysBdryPatchStrategy.h>

#include <tbox/Database.h>
#include <tbox/Pointer.h>
#include <tbox/Timer.h>
#include <tbox/TimerManager.h>
#include <tbox/Utilities.h>

#include <Box.h>
#include <CartesianPatchGeometry.h>
#include <FaceData.h>
#include <Index.h>
#include <IntVector.h>
#include <MultiblockDataTranslator.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <SAMRAIVectorReal.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <SideVariable.h>
#include <Variable.h>
#include <VariableContext.h>
#include <VariableDatabase.h>

#include <array>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include <ibamr/namespaces.h> // IWYU pragma: keep

// FORTRAN ROUTINES
#if (NDIM == 2)
#define ADVECT_DERIVATIVE_FC IBAMR_FC_FUNC_(advect_derivative2d, ADVECT_DERIVATIVE2D)
#define CONVECT_DERIVATIVE_FC IBAMR_FC_FUNC_(convect_derivative2d, CONVECT_DERIVATIVE2D)
#define VC_NAVIER_STOKES_CUI_QUANTITY_FC                                                                               \
    IBAMR_FC_FUNC_(vc_navier_stokes_cui_quantity2d, VC_NAVIER_STOKES_CUI_QUANTITY2D)
#define NAVIER_STOKES_INTERP_COMPS_FC IBAMR_FC_FUNC_(navier_stokes_interp_comps2d, NAVIER_STOKES_INTERP_COMPS2D)
#define NAVIER_STOKES_RESET_ADV_VELOCITY_FC                                                                            \
    IBAMR_FC_FUNC_(navier_stokes_reset_adv_velocity2d, NAVIER_STOKES_RESET_ADV_VELOCITY2D)
#define SKEW_SYM_DERIVATIVE_FC IBAMR_FC_FUNC_(skew_sym_derivative2d, SKEW_SYM_DERIVATIVE2D)
#endif

#if (NDIM == 3)
#define ADVECT_DERIVATIVE_FC IBAMR_FC_FUNC_(advect_derivative3d, ADVECT_DERIVATIVE3D)
#define CONVECT_DERIVATIVE_FC IBAMR_FC_FUNC_(convect_derivative3d, CONVECT_DERIVATIVE3D)
#define VC_NAVIER_STOKES_CUI_QUANTITY_FC                                                                               \
    IBAMR_FC_FUNC_(vc_navier_stokes_cui_quantity3d, VC_NAVIER_STOKES_CUI_QUANTITY3D)
#define NAVIER_STOKES_INTERP_COMPS_FC IBAMR_FC_FUNC_(navier_stokes_interp_comps3d, NAVIER_STOKES_INTERP_COMPS3D)
#define NAVIER_STOKES_RESET_ADV_VELOCITY_FC                                                                            \
    IBAMR_FC_FUNC_(navier_stokes_reset_adv_velocity3d, NAVIER_STOKES_RESET_ADV_VELOCITY3D)
#define SKEW_SYM_DERIVATIVE_FC IBAMR_FC_FUNC_(skew_sym_derivative3d, SKEW_SYM_DERIVATIVE3D)
#endif

extern "C"
{
    void ADVECT_DERIVATIVE_FC(const double*,
#if (NDIM == 2)
                              const int&,
                              const int&,
                              const int&,
                              const int&,
                              const int&,
                              const int&,
                              const int&,
                              const int&,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const int&,
                              const int&,
#endif
#if (NDIM == 3)
                              const int&,
                              const int&,
                              const int&,
                              const int&,
                              const int&,
                              const int&,
                              const int&,
                              const int&,
                              const int&,
                              const int&,
                              const int&,
                              const int&,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const double*,
                              const int&,
                              const int&,
                              const int&,
#endif
                              double*);

    void CONVECT_DERIVATIVE_FC(const double*,
#if (NDIM == 2)
                               const int&,
                               const int&,
                               const int&,
                               const int&,
                               const int&,
                               const int&,
                               const int&,
                               const int&,
                               const double*,
                               const double*,
                               const double*,
                               const double*,
                               const int&,
                               const int&,
#endif
#if (NDIM == 3)
                               const int&,
                               const int&,
                               const int&,
                               const int&,
                               const int&,
                               const int&,
                               const int&,
                               const int&,
                               const int&,
                               const int&,
                               const int&,
                               const int&,
                               const double*,
                               const double*,
                               const double*,
                               const double*,
                               const double*,
                               const double*,
                               const int&,
                               const int&,
                               const int&,
#endif
                               double*);

    void VC_NAVIER_STOKES_CUI_QUANTITY_FC(
#if (NDIM == 2)
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const double*,
        const double*,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const double*,
        const double*,
        const int&,
        const int&,
        double*,
        double*,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const double*,
        const double*,
        const int&,
        const int&,
        double*,
        double*
#endif
#if (NDIM == 3)
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const double*,
        const double*,
        const double*,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const double*,
        const double*,
        const double*,
        const int&,
        const int&,
        const int&,
        double*,
        double*,
        double*,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const double*,
        const double*,
        const double*,
        const int&,
        const int&,
        const int&,
        double*,
        double*,
        double*,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const double*,
        const double*,
        const double*,
        const int&,
        const int&,
        const int&,
        double*,
        double*,
        double*
#endif
    );

    void NAVIER_STOKES_INTERP_COMPS_FC(
#if (NDIM == 2)
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const double*,
        const double*,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        double*,
        double*,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        double*,
        double*
#endif
#if (NDIM == 3)
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const double*,
        const double*,
        const double*,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        double*,
        double*,
        double*,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        double*,
        double*,
        double*,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        double*,
        double*,
        double*
#endif
    );

    void NAVIER_STOKES_RESET_ADV_VELOCITY_FC(
#if (NDIM == 2)
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        double*,
        double*,
        const int&,
        const int&,
        const double*,
        const double*,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        double*,
        double*,
        const int&,
        const int&,
        const double*,
        const double*
#endif
#if (NDIM == 3)
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        double*,
        double*,
        double*,
        const int&,
        const int&,
        const int&,
        const double*,
        const double*,
        const double*,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        double*,
        double*,
        double*,
        const int&,
        const int&,
        const int&,
        const double*,
        const double*,
        const double*,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        const int&,
        double*,
        double*,
        double*,
        const int&,
        const int&,
        const int&,
        const double*,
        const double*,
        const double*
#endif
    );

    void SKEW_SYM_DERIVATIVE_FC(const double*,
#if (NDIM == 2)
                                const int&,
                                const int&,
                                const int&,
                                const int&,
                                const int&,
                                const int&,
                                const int&,
                                const int&,
                                const double*,
                                const double*,
                                const double*,
                                const double*,
                                const int&,
                                const int&,
#endif
#if (NDIM == 3)
                                const int&,
                                const int&,
                                const int&,
                                const int&,
                                const int&,
                                const int&,
                                const int&,
                                const int&,
                                const int&,
                                const int&,
                                const int&,
                                const int&,
                                const double*,
                                const double*,
                                const double*,
                                const double*,
                                const double*,
                                const double*,
                                const int&,
                                const int&,
                                const int&,
#endif
                                double*);
}

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// NOTE: The number of ghost cells required by the advection scheme
// These values were chosen to work with CUI (the cubic interpolation
// upwind method of Waterson and Deconinck).
static const int GADVECTG = 3;

// Timers.
static Timer* t_apply_convective_operator;
static Timer* t_apply;
static Timer* t_initialize_operator_state;
static Timer* t_deallocate_operator_state;
static RobinPhysBdryPatchStrategy*
require_phys_bdry_op(RobinPhysBdryPatchStrategy* const u_phys_bdry_op)
{
    if (!u_phys_bdry_op)
    {
        TBOX_ERROR("INSStaggeredCUIConvectiveOperator::INSStaggeredCUIConvectiveOperator():\n"
                   << "  the velocity boundary operator is null\n"
                   << "  use INSHierarchyIntegrator::getDivergenceFreeVelocityPhysBdryOp()\n");
    }
    return u_phys_bdry_op;
}
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

INSStaggeredCUIConvectiveOperator::INSStaggeredCUIConvectiveOperator(std::string object_name,
                                                                     Pointer<Database> input_db,
                                                                     const ConvectiveDifferencingType difference_form,
                                                                     RobinPhysBdryPatchStrategy* u_phys_bdry_op)
    : INSStaggeredCUIConvectiveOperator(std::move(object_name),
                                        input_db,
                                        difference_form,
                                        require_phys_bdry_op(u_phys_bdry_op),
                                        {})
{
    // intentionally blank
    return;
}

INSStaggeredCUIConvectiveOperator::INSStaggeredCUIConvectiveOperator(std::string object_name,
                                                                     Pointer<Database> input_db,
                                                                     const ConvectiveDifferencingType difference_form,
                                                                     std::vector<RobinBcCoefStrategy<NDIM>*> bc_coefs)
    : INSStaggeredCUIConvectiveOperator(std::move(object_name), input_db, difference_form, nullptr, std::move(bc_coefs))
{
    // intentionally blank
    return;
}

INSStaggeredCUIConvectiveOperator::INSStaggeredCUIConvectiveOperator(std::string object_name,
                                                                     Pointer<Database> input_db,
                                                                     const ConvectiveDifferencingType difference_form,
                                                                     RobinPhysBdryPatchStrategy* u_phys_bdry_op,
                                                                     std::vector<RobinBcCoefStrategy<NDIM>*> bc_coefs)
    : ConvectiveOperator(std::move(object_name), difference_form),
      d_u_phys_bdry_op(u_phys_bdry_op),
      d_bc_coefs(std::move(bc_coefs))
{
    if (d_difference_form != ADVECTIVE && d_difference_form != CONSERVATIVE && d_difference_form != SKEW_SYMMETRIC)
    {
        TBOX_ERROR(
            "INSStaggeredCUIConvectiveOperator::INSStaggeredCUIConvectiveOperator()"
            ":\n"
            << "  unsupported differencing form: " << enum_to_string<ConvectiveDifferencingType>(d_difference_form)
            << " \n"
            << "  valid choices are: ADVECTIVE, CONSERVATIVE, SKEW_SYMMETRIC\n");
    }

    if (input_db)
    {
        if (input_db->keyExists("bdry_extrap_type")) d_bdry_extrap_type = input_db->getString("bdry_extrap_type");
    }

    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> context = var_db->getContext("INSStaggeredCUIConvectiveOperator::CONTEXT");

    const std::string U_var_name = "INSStaggeredCUIConvectiveOperator::U";
    d_U_var = var_db->getVariable(U_var_name);
    if (d_U_var)
    {
        d_U_scratch_idx = var_db->mapVariableAndContextToIndex(d_U_var, context);
    }
    else
    {
        d_U_var = new SideVariable<NDIM, double>(U_var_name);
        d_U_scratch_idx = var_db->registerVariableAndContext(d_U_var, context, IntVector<NDIM>(GADVECTG));
    }
#if !defined(NDEBUG)
    TBOX_ASSERT(d_U_scratch_idx >= 0);
#endif

    // Setup Timers.
    IBAMR_DO_ONCE(t_apply_convective_operator = TimerManager::getManager()->getTimer(
                      "IBAMR::INSStaggeredCUIConvectiveOperator::applyConvectiveOperator("
                      ")");
                  t_apply = TimerManager::getManager()->getTimer("IBAMR::INSStaggeredCUIConvectiveOperator::apply()");
                  t_initialize_operator_state = TimerManager::getManager()->getTimer(
                      "IBAMR::INSStaggeredCUIConvectiveOperator::initializeOperatorState("
                      ")");
                  t_deallocate_operator_state = TimerManager::getManager()->getTimer(
                      "IBAMR::INSStaggeredCUIConvectiveOperator::deallocateOperatorState("
                      ")"););
    return;
} // INSStaggeredCUIConvectiveOperator

INSStaggeredCUIConvectiveOperator::~INSStaggeredCUIConvectiveOperator()
{
    deallocateOperatorState();
    return;
} // ~INSStaggeredCUIConvectiveOperator

void
INSStaggeredCUIConvectiveOperator::applyConvectiveOperator(const int U_idx, const int N_idx)
{
    IBAMR_TIMER_START(t_apply_convective_operator);
#if !defined(NDEBUG)
    if (!d_is_initialized)
    {
        TBOX_ERROR("INSStaggeredCUIConvectiveOperator::applyConvectiveOperator():\n"
                   << "  operator must be initialized prior to call to "
                      "applyConvectiveOperator\n");
    }
    TBOX_ASSERT(U_idx == d_u_idx);
#endif

    // Allocate scratch data.
    for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        level->allocatePatchData(d_U_scratch_idx);
    }

    // Fill ghost cell values for all components.
    static const bool homogeneous_bc = false;
    using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
    std::vector<InterpolationTransactionComponent> transaction_comps(1);
    transaction_comps[0] = InterpolationTransactionComponent(d_U_scratch_idx,
                                                             U_idx,
                                                             "CONSERVATIVE_LINEAR_REFINE",
                                                             false,
                                                             "CONSERVATIVE_COARSEN",
                                                             d_bdry_extrap_type,
                                                             false,
                                                             d_bc_coefs,
                                                             /*fill_pattern*/ nullptr,
                                                             "LINEAR",
                                                             d_u_phys_bdry_op);
    d_hier_bdry_fill->resetTransactionComponents(transaction_comps);
    d_hier_bdry_fill->setHomogeneousBc(homogeneous_bc);
    if (!d_u_phys_bdry_op)
    {
        StaggeredStokesPhysicalBoundaryHelper::setupBcCoefObjects(
            d_bc_coefs, nullptr, d_U_scratch_idx, -1, homogeneous_bc);
    }
    d_hier_bdry_fill->fillData(d_solution_time);
    if (!d_u_phys_bdry_op)
    {
        IBTK_DISABLE_EXTRA_WARNINGS
        d_bc_helper->enforceDivergenceFreeConditionAtBoundary(d_U_scratch_idx);
        IBTK_ENABLE_EXTRA_WARNINGS
        StaggeredStokesPhysicalBoundaryHelper::resetBcCoefObjects(d_bc_coefs, nullptr);
    }
    d_hier_bdry_fill->resetTransactionComponents(d_transaction_comps);

    // Compute the convective derivative.
    for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());

            const Pointer<CartesianPatchGeometry<NDIM>> patch_geom = patch->getPatchGeometry();
            const double* const dx = patch_geom->getDx();

            const Box<NDIM>& patch_box = patch->getBox();
            const IntVector<NDIM>& patch_lower = patch_box.lower();
            const IntVector<NDIM>& patch_upper = patch_box.upper();

            Pointer<SideData<NDIM, double>> N_data = patch->getPatchData(N_idx);
            Pointer<SideData<NDIM, double>> U_data = patch->getPatchData(d_U_scratch_idx);

            const IntVector<NDIM> ghosts = IntVector<NDIM>(1);
            std::array<Box<NDIM>, NDIM> side_boxes;
            std::array<Pointer<FaceData<NDIM, double>>, NDIM> U_adv_data;
            std::array<Pointer<FaceData<NDIM, double>>, NDIM> U_half_data;
            for (unsigned int axis = 0; axis < NDIM; ++axis)
            {
                side_boxes[axis] = SideGeometry<NDIM>::toSideBox(patch_box, axis);
                U_adv_data[axis] = new FaceData<NDIM, double>(side_boxes[axis], 1, ghosts);
                U_half_data[axis] = new FaceData<NDIM, double>(side_boxes[axis], 1, ghosts);
            }
#if (NDIM == 2)
            NAVIER_STOKES_INTERP_COMPS_FC(patch_lower(0),
                                          patch_upper(0),
                                          patch_lower(1),
                                          patch_upper(1),
                                          U_data->getGhostCellWidth()(0),
                                          U_data->getGhostCellWidth()(1),
                                          U_data->getPointer(0),
                                          U_data->getPointer(1),
                                          side_boxes[0].lower(0),
                                          side_boxes[0].upper(0),
                                          side_boxes[0].lower(1),
                                          side_boxes[0].upper(1),
                                          U_adv_data[0]->getGhostCellWidth()(0),
                                          U_adv_data[0]->getGhostCellWidth()(1),
                                          U_adv_data[0]->getPointer(0),
                                          U_adv_data[0]->getPointer(1),
                                          side_boxes[1].lower(0),
                                          side_boxes[1].upper(0),
                                          side_boxes[1].lower(1),
                                          side_boxes[1].upper(1),
                                          U_adv_data[1]->getGhostCellWidth()(0),
                                          U_adv_data[1]->getGhostCellWidth()(1),
                                          U_adv_data[1]->getPointer(0),
                                          U_adv_data[1]->getPointer(1));
#endif
#if (NDIM == 3)
            NAVIER_STOKES_INTERP_COMPS_FC(patch_lower(0),
                                          patch_upper(0),
                                          patch_lower(1),
                                          patch_upper(1),
                                          patch_lower(2),
                                          patch_upper(2),
                                          U_data->getGhostCellWidth()(0),
                                          U_data->getGhostCellWidth()(1),
                                          U_data->getGhostCellWidth()(2),
                                          U_data->getPointer(0),
                                          U_data->getPointer(1),
                                          U_data->getPointer(2),
                                          side_boxes[0].lower(0),
                                          side_boxes[0].upper(0),
                                          side_boxes[0].lower(1),
                                          side_boxes[0].upper(1),
                                          side_boxes[0].lower(2),
                                          side_boxes[0].upper(2),
                                          U_adv_data[0]->getGhostCellWidth()(0),
                                          U_adv_data[0]->getGhostCellWidth()(1),
                                          U_adv_data[0]->getGhostCellWidth()(2),
                                          U_adv_data[0]->getPointer(0),
                                          U_adv_data[0]->getPointer(1),
                                          U_adv_data[0]->getPointer(2),
                                          side_boxes[1].lower(0),
                                          side_boxes[1].upper(0),
                                          side_boxes[1].lower(1),
                                          side_boxes[1].upper(1),
                                          side_boxes[1].lower(2),
                                          side_boxes[1].upper(2),
                                          U_adv_data[1]->getGhostCellWidth()(0),
                                          U_adv_data[1]->getGhostCellWidth()(1),
                                          U_adv_data[1]->getGhostCellWidth()(2),
                                          U_adv_data[1]->getPointer(0),
                                          U_adv_data[1]->getPointer(1),
                                          U_adv_data[1]->getPointer(2),
                                          side_boxes[2].lower(0),
                                          side_boxes[2].upper(0),
                                          side_boxes[2].lower(1),
                                          side_boxes[2].upper(1),
                                          side_boxes[2].lower(2),
                                          side_boxes[2].upper(2),
                                          U_adv_data[2]->getGhostCellWidth()(0),
                                          U_adv_data[2]->getGhostCellWidth()(1),
                                          U_adv_data[2]->getGhostCellWidth()(2),
                                          U_adv_data[2]->getPointer(0),
                                          U_adv_data[2]->getPointer(1),
                                          U_adv_data[2]->getPointer(2));
#endif
            VC_NAVIER_STOKES_CUI_QUANTITY_FC(patch_lower(0),
                                             patch_upper(0),
                                             patch_lower(1),
                                             patch_upper(1),
#if (NDIM == 3)
                                             patch_lower(2),
                                             patch_upper(2),
#endif
                                             U_data->getGhostCellWidth()(0),
                                             U_data->getGhostCellWidth()(1),
#if (NDIM == 3)
                                             U_data->getGhostCellWidth()(2),
#endif
                                             U_data->getPointer(0),
                                             U_data->getPointer(1),
#if (NDIM == 3)
                                             U_data->getPointer(2),
#endif
                                             side_boxes[0].lower(0),
                                             side_boxes[0].upper(0),
                                             side_boxes[0].lower(1),
                                             side_boxes[0].upper(1),
#if (NDIM == 3)
                                             side_boxes[0].lower(2),
                                             side_boxes[0].upper(2),
#endif
                                             U_adv_data[0]->getGhostCellWidth()(0),
                                             U_adv_data[0]->getGhostCellWidth()(1),
#if (NDIM == 3)
                                             U_adv_data[0]->getGhostCellWidth()(2),
#endif
                                             U_adv_data[0]->getPointer(0),
                                             U_adv_data[0]->getPointer(1),
#if (NDIM == 3)
                                             U_adv_data[0]->getPointer(2),
#endif
                                             U_half_data[0]->getGhostCellWidth()(0),
                                             U_half_data[0]->getGhostCellWidth()(1),
#if (NDIM == 3)
                                             U_half_data[0]->getGhostCellWidth()(2),
#endif
                                             U_half_data[0]->getPointer(0),
                                             U_half_data[0]->getPointer(1),
#if (NDIM == 3)
                                             U_half_data[0]->getPointer(2),
#endif
                                             side_boxes[1].lower(0),
                                             side_boxes[1].upper(0),
                                             side_boxes[1].lower(1),
                                             side_boxes[1].upper(1),
#if (NDIM == 3)
                                             side_boxes[1].lower(2),
                                             side_boxes[1].upper(2),
#endif
                                             U_adv_data[1]->getGhostCellWidth()(0),
                                             U_adv_data[1]->getGhostCellWidth()(1),
#if (NDIM == 3)
                                             U_adv_data[1]->getGhostCellWidth()(2),
#endif
                                             U_adv_data[1]->getPointer(0),
                                             U_adv_data[1]->getPointer(1),
#if (NDIM == 3)
                                             U_adv_data[1]->getPointer(2),
#endif
                                             U_half_data[1]->getGhostCellWidth()(0),
                                             U_half_data[1]->getGhostCellWidth()(1),
#if (NDIM == 3)
                                             U_half_data[1]->getGhostCellWidth()(2),
#endif
                                             U_half_data[1]->getPointer(0),
                                             U_half_data[1]->getPointer(1)
#if (NDIM == 3)
                                                 ,
                                             U_half_data[1]->getPointer(2),
                                             side_boxes[2].lower(0),
                                             side_boxes[2].upper(0),
                                             side_boxes[2].lower(1),
                                             side_boxes[2].upper(1),
                                             side_boxes[2].lower(2),
                                             side_boxes[2].upper(2),
                                             U_adv_data[2]->getGhostCellWidth()(0),
                                             U_adv_data[2]->getGhostCellWidth()(1),
                                             U_adv_data[2]->getGhostCellWidth()(2),
                                             U_adv_data[2]->getPointer(0),
                                             U_adv_data[2]->getPointer(1),
                                             U_adv_data[2]->getPointer(2),
                                             U_half_data[2]->getGhostCellWidth()(0),
                                             U_half_data[2]->getGhostCellWidth()(1),
                                             U_half_data[2]->getGhostCellWidth()(2),
                                             U_half_data[2]->getPointer(0),
                                             U_half_data[2]->getPointer(1),
                                             U_half_data[2]->getPointer(2)
#endif
            );
#if (NDIM == 2)
            NAVIER_STOKES_RESET_ADV_VELOCITY_FC(side_boxes[0].lower(0),
                                                side_boxes[0].upper(0),
                                                side_boxes[0].lower(1),
                                                side_boxes[0].upper(1),
                                                U_adv_data[0]->getGhostCellWidth()(0),
                                                U_adv_data[0]->getGhostCellWidth()(1),
                                                U_adv_data[0]->getPointer(0),
                                                U_adv_data[0]->getPointer(1),
                                                U_half_data[0]->getGhostCellWidth()(0),
                                                U_half_data[0]->getGhostCellWidth()(1),
                                                U_half_data[0]->getPointer(0),
                                                U_half_data[0]->getPointer(1),
                                                side_boxes[1].lower(0),
                                                side_boxes[1].upper(0),
                                                side_boxes[1].lower(1),
                                                side_boxes[1].upper(1),
                                                U_adv_data[1]->getGhostCellWidth()(0),
                                                U_adv_data[1]->getGhostCellWidth()(1),
                                                U_adv_data[1]->getPointer(0),
                                                U_adv_data[1]->getPointer(1),
                                                U_half_data[1]->getGhostCellWidth()(0),
                                                U_half_data[1]->getGhostCellWidth()(1),
                                                U_half_data[1]->getPointer(0),
                                                U_half_data[1]->getPointer(1));
#endif
#if (NDIM == 3)
            NAVIER_STOKES_RESET_ADV_VELOCITY_FC(side_boxes[0].lower(0),
                                                side_boxes[0].upper(0),
                                                side_boxes[0].lower(1),
                                                side_boxes[0].upper(1),
                                                side_boxes[0].lower(2),
                                                side_boxes[0].upper(2),
                                                U_adv_data[0]->getGhostCellWidth()(0),
                                                U_adv_data[0]->getGhostCellWidth()(1),
                                                U_adv_data[0]->getGhostCellWidth()(2),
                                                U_adv_data[0]->getPointer(0),
                                                U_adv_data[0]->getPointer(1),
                                                U_adv_data[0]->getPointer(2),
                                                U_half_data[0]->getGhostCellWidth()(0),
                                                U_half_data[0]->getGhostCellWidth()(1),
                                                U_half_data[0]->getGhostCellWidth()(2),
                                                U_half_data[0]->getPointer(0),
                                                U_half_data[0]->getPointer(1),
                                                U_half_data[0]->getPointer(2),
                                                side_boxes[1].lower(0),
                                                side_boxes[1].upper(0),
                                                side_boxes[1].lower(1),
                                                side_boxes[1].upper(1),
                                                side_boxes[1].lower(2),
                                                side_boxes[1].upper(2),
                                                U_adv_data[1]->getGhostCellWidth()(0),
                                                U_adv_data[1]->getGhostCellWidth()(1),
                                                U_adv_data[1]->getGhostCellWidth()(2),
                                                U_adv_data[1]->getPointer(0),
                                                U_adv_data[1]->getPointer(1),
                                                U_adv_data[1]->getPointer(2),
                                                U_half_data[1]->getGhostCellWidth()(0),
                                                U_half_data[1]->getGhostCellWidth()(1),
                                                U_half_data[1]->getGhostCellWidth()(2),
                                                U_half_data[1]->getPointer(0),
                                                U_half_data[1]->getPointer(1),
                                                U_half_data[1]->getPointer(2),
                                                side_boxes[2].lower(0),
                                                side_boxes[2].upper(0),
                                                side_boxes[2].lower(1),
                                                side_boxes[2].upper(1),
                                                side_boxes[2].lower(2),
                                                side_boxes[2].upper(2),
                                                U_adv_data[2]->getGhostCellWidth()(0),
                                                U_adv_data[2]->getGhostCellWidth()(1),
                                                U_adv_data[2]->getGhostCellWidth()(2),
                                                U_adv_data[2]->getPointer(0),
                                                U_adv_data[2]->getPointer(1),
                                                U_adv_data[2]->getPointer(2),
                                                U_half_data[2]->getGhostCellWidth()(0),
                                                U_half_data[2]->getGhostCellWidth()(1),
                                                U_half_data[2]->getGhostCellWidth()(2),
                                                U_half_data[2]->getPointer(0),
                                                U_half_data[2]->getPointer(1),
                                                U_half_data[2]->getPointer(2));
#endif
            for (unsigned int axis = 0; axis < NDIM; ++axis)
            {
                switch (d_difference_form)
                {
                case CONSERVATIVE:
#if (NDIM == 2)
                    CONVECT_DERIVATIVE_FC(dx,
                                          side_boxes[axis].lower(0),
                                          side_boxes[axis].upper(0),
                                          side_boxes[axis].lower(1),
                                          side_boxes[axis].upper(1),
                                          U_adv_data[axis]->getGhostCellWidth()(0),
                                          U_adv_data[axis]->getGhostCellWidth()(1),
                                          U_half_data[axis]->getGhostCellWidth()(0),
                                          U_half_data[axis]->getGhostCellWidth()(1),
                                          U_adv_data[axis]->getPointer(0),
                                          U_adv_data[axis]->getPointer(1),
                                          U_half_data[axis]->getPointer(0),
                                          U_half_data[axis]->getPointer(1),
                                          N_data->getGhostCellWidth()(0),
                                          N_data->getGhostCellWidth()(1),
                                          N_data->getPointer(axis));
#endif
#if (NDIM == 3)
                    CONVECT_DERIVATIVE_FC(dx,
                                          side_boxes[axis].lower(0),
                                          side_boxes[axis].upper(0),
                                          side_boxes[axis].lower(1),
                                          side_boxes[axis].upper(1),
                                          side_boxes[axis].lower(2),
                                          side_boxes[axis].upper(2),
                                          U_adv_data[axis]->getGhostCellWidth()(0),
                                          U_adv_data[axis]->getGhostCellWidth()(1),
                                          U_adv_data[axis]->getGhostCellWidth()(2),
                                          U_half_data[axis]->getGhostCellWidth()(0),
                                          U_half_data[axis]->getGhostCellWidth()(1),
                                          U_half_data[axis]->getGhostCellWidth()(2),
                                          U_adv_data[axis]->getPointer(0),
                                          U_adv_data[axis]->getPointer(1),
                                          U_adv_data[axis]->getPointer(2),
                                          U_half_data[axis]->getPointer(0),
                                          U_half_data[axis]->getPointer(1),
                                          U_half_data[axis]->getPointer(2),
                                          N_data->getGhostCellWidth()(0),
                                          N_data->getGhostCellWidth()(1),
                                          N_data->getGhostCellWidth()(2),
                                          N_data->getPointer(axis));
#endif
                    break;
                case ADVECTIVE:
#if (NDIM == 2)
                    ADVECT_DERIVATIVE_FC(dx,
                                         side_boxes[axis].lower(0),
                                         side_boxes[axis].upper(0),
                                         side_boxes[axis].lower(1),
                                         side_boxes[axis].upper(1),
                                         U_adv_data[axis]->getGhostCellWidth()(0),
                                         U_adv_data[axis]->getGhostCellWidth()(1),
                                         U_half_data[axis]->getGhostCellWidth()(0),
                                         U_half_data[axis]->getGhostCellWidth()(1),
                                         U_adv_data[axis]->getPointer(0),
                                         U_adv_data[axis]->getPointer(1),
                                         U_half_data[axis]->getPointer(0),
                                         U_half_data[axis]->getPointer(1),
                                         N_data->getGhostCellWidth()(0),
                                         N_data->getGhostCellWidth()(1),
                                         N_data->getPointer(axis));
#endif
#if (NDIM == 3)
                    ADVECT_DERIVATIVE_FC(dx,
                                         side_boxes[axis].lower(0),
                                         side_boxes[axis].upper(0),
                                         side_boxes[axis].lower(1),
                                         side_boxes[axis].upper(1),
                                         side_boxes[axis].lower(2),
                                         side_boxes[axis].upper(2),
                                         U_adv_data[axis]->getGhostCellWidth()(0),
                                         U_adv_data[axis]->getGhostCellWidth()(1),
                                         U_adv_data[axis]->getGhostCellWidth()(2),
                                         U_half_data[axis]->getGhostCellWidth()(0),
                                         U_half_data[axis]->getGhostCellWidth()(1),
                                         U_half_data[axis]->getGhostCellWidth()(2),
                                         U_adv_data[axis]->getPointer(0),
                                         U_adv_data[axis]->getPointer(1),
                                         U_adv_data[axis]->getPointer(2),
                                         U_half_data[axis]->getPointer(0),
                                         U_half_data[axis]->getPointer(1),
                                         U_half_data[axis]->getPointer(2),
                                         N_data->getGhostCellWidth()(0),
                                         N_data->getGhostCellWidth()(1),
                                         N_data->getGhostCellWidth()(2),
                                         N_data->getPointer(axis));
#endif
                    break;
                case SKEW_SYMMETRIC:
#if (NDIM == 2)
                    SKEW_SYM_DERIVATIVE_FC(dx,
                                           side_boxes[axis].lower(0),
                                           side_boxes[axis].upper(0),
                                           side_boxes[axis].lower(1),
                                           side_boxes[axis].upper(1),
                                           U_adv_data[axis]->getGhostCellWidth()(0),
                                           U_adv_data[axis]->getGhostCellWidth()(1),
                                           U_half_data[axis]->getGhostCellWidth()(0),
                                           U_half_data[axis]->getGhostCellWidth()(1),
                                           U_adv_data[axis]->getPointer(0),
                                           U_adv_data[axis]->getPointer(1),
                                           U_half_data[axis]->getPointer(0),
                                           U_half_data[axis]->getPointer(1),
                                           N_data->getGhostCellWidth()(0),
                                           N_data->getGhostCellWidth()(1),
                                           N_data->getPointer(axis));
#endif
#if (NDIM == 3)
                    SKEW_SYM_DERIVATIVE_FC(dx,
                                           side_boxes[axis].lower(0),
                                           side_boxes[axis].upper(0),
                                           side_boxes[axis].lower(1),
                                           side_boxes[axis].upper(1),
                                           side_boxes[axis].lower(2),
                                           side_boxes[axis].upper(2),
                                           U_adv_data[axis]->getGhostCellWidth()(0),
                                           U_adv_data[axis]->getGhostCellWidth()(1),
                                           U_adv_data[axis]->getGhostCellWidth()(2),
                                           U_half_data[axis]->getGhostCellWidth()(0),
                                           U_half_data[axis]->getGhostCellWidth()(1),
                                           U_half_data[axis]->getGhostCellWidth()(2),
                                           U_adv_data[axis]->getPointer(0),
                                           U_adv_data[axis]->getPointer(1),
                                           U_adv_data[axis]->getPointer(2),
                                           U_half_data[axis]->getPointer(0),
                                           U_half_data[axis]->getPointer(1),
                                           U_half_data[axis]->getPointer(2),
                                           N_data->getGhostCellWidth()(0),
                                           N_data->getGhostCellWidth()(1),
                                           N_data->getGhostCellWidth()(2),
                                           N_data->getPointer(axis));
#endif
                    break;
                default:
                    TBOX_ERROR("INSStaggeredCUIConvectiveOperator::applyConvectiveOperator():\n"
                               << "  unsupported differencing form: "
                               << enum_to_string<ConvectiveDifferencingType>(d_difference_form) << " \n"
                               << "  valid choices are: ADVECTIVE, CONSERVATIVE, "
                                  "SKEW_SYMMETRIC\n");
                }
            }
        }
    }

    // Deallocate scratch data.
    for (int ln = d_coarsest_ln; ln <= d_finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        level->deallocatePatchData(d_U_scratch_idx);
    }

    IBAMR_TIMER_STOP(t_apply_convective_operator);
    return;
} // applyConvectiveOperator

IntVector<NDIM>
INSStaggeredCUIConvectiveOperator::getVelocityGhostWidth() const
{
    return IntVector<NDIM>(GADVECTG);
} // getVelocityGhostWidth

void
INSStaggeredCUIConvectiveOperator::initializeOperatorState(const SAMRAIVectorReal<NDIM, double>& in,
                                                           const SAMRAIVectorReal<NDIM, double>& out)
{
    IBAMR_TIMER_START(t_initialize_operator_state);

    if (d_is_initialized) deallocateOperatorState();

    // Get the hierarchy configuration.
    d_hierarchy = in.getPatchHierarchy();
    d_coarsest_ln = in.getCoarsestLevelNumber();
    d_finest_ln = in.getFinestLevelNumber();
#if !defined(NDEBUG)
    TBOX_ASSERT(d_hierarchy == out.getPatchHierarchy());
    TBOX_ASSERT(d_coarsest_ln == out.getCoarsestLevelNumber());
    TBOX_ASSERT(d_finest_ln == out.getFinestLevelNumber());
#else
    NULL_USE(out);
#endif

    // Setup the interpolation transaction information.
    using InterpolationTransactionComponent = HierarchyGhostCellInterpolation::InterpolationTransactionComponent;
    d_transaction_comps.resize(1);
    d_transaction_comps[0] = InterpolationTransactionComponent(d_U_scratch_idx,
                                                               in.getComponentDescriptorIndex(0),
                                                               "CONSERVATIVE_LINEAR_REFINE",
                                                               false,
                                                               "CONSERVATIVE_COARSEN",
                                                               d_bdry_extrap_type,
                                                               false,
                                                               d_bc_coefs,
                                                               /*fill_pattern*/ nullptr,
                                                               "LINEAR",
                                                               d_u_phys_bdry_op);

    // Initialize the interpolation operators.
    d_hier_bdry_fill = new HierarchyGhostCellInterpolation();
    d_hier_bdry_fill->initializeOperatorState(d_transaction_comps, d_hierarchy);

    // Initialize the BC helper of the Robin fill.
    if (!d_u_phys_bdry_op)
    {
        d_bc_helper = new StaggeredStokesPhysicalBoundaryHelper();
        d_bc_helper->cacheBcCoefData(d_bc_coefs, d_solution_time, d_hierarchy);
    }

    d_is_initialized = true;

    IBAMR_TIMER_STOP(t_initialize_operator_state);
    return;
} // initializeOperatorState

void
INSStaggeredCUIConvectiveOperator::deallocateOperatorState()
{
    if (!d_is_initialized) return;

    IBAMR_TIMER_START(t_deallocate_operator_state);

    // Deallocate the communications operators and BC helpers.
    d_hier_bdry_fill.setNull();
    d_bc_helper.setNull();

    d_is_initialized = false;

    IBAMR_TIMER_STOP(t_deallocate_operator_state);
    return;
} // deallocateOperatorState

/////////////////////////////// PROTECTED ////////////////////////////////////

/////////////////////////////// PRIVATE //////////////////////////////////////

//////////////////////////////////////////////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
