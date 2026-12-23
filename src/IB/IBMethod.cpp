// ---------------------------------------------------------------------
//
// Copyright (c) 2014 - 2026 by the IBAMR developers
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

#include <ibamr/IBAnchorPointSpec.h>
#include <ibamr/IBHierarchyIntegrator.h>
#include <ibamr/IBInstrumentPanel.h>
#include <ibamr/IBInstrumentationSpec.h>
#include <ibamr/IBLagrangianForceStrategy.h>
#include <ibamr/IBLagrangianSourceStrategy.h>
#include <ibamr/IBMethod.h>
#include <ibamr/IBMethodPostProcessStrategy.h>
#include <ibamr/ibamr_utilities.h>

#include <ibtk/HierarchyMathOps.h>
#include <ibtk/IBTK_CHKERRQ.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/IndexUtilities.h>
#include <ibtk/LData.h>
#include <ibtk/LDataManager.h>
#include <ibtk/LEInteractor.h>
#include <ibtk/LInitStrategy.h>
#include <ibtk/LMesh.h>
#include <ibtk/LNode.h>
#include <ibtk/LSiloDataWriter.h>
#include <ibtk/PETScMatUtilities.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/Array.h>
#include <tbox/Database.h>
#include <tbox/MathUtilities.h>
#include <tbox/PIO.h>
#include <tbox/Pointer.h>
#include <tbox/RestartManager.h>
#include <tbox/Utilities.h>

#include <petsclog.h>
#include <petscmat.h>
#include <petscsys.h>
#include <petscvec.h>

#include <BasePatchHierarchy.h>
#include <BasePatchLevel.h>
#include <Box.h>
#include <BoxArray.h>
#include <BoxList.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <GriddingAlgorithm.h>
#include <HierarchyDataOpsReal.h>
#include <Index.h>
#include <IntVector.h>
#include <LoadBalancer.h>
#include <Patch.h>
#include <PatchCellDataOpsReal.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <RefineSchedule.h>
#include <Variable.h>
#include <VariableContext.h>
#include <VariableDatabase.h>

#include <ibamr/namespaces.h> // IWYU pragma: keep

IBTK_DISABLE_EXTRA_WARNINGS
#include <boost/multi_array.hpp>
IBTK_ENABLE_EXTRA_WARNINGS

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <ostream>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace IBTK
{
class RobinPhysBdryPatchStrategy;
} // namespace IBTK

namespace SAMRAI
{
namespace xfer
{
template <int DIM>
class CoarsenSchedule;
} // namespace xfer
} // namespace SAMRAI

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
inline double
cos_kernel(const double x, const double eps)
{
    if (std::abs(x) > eps)
    {
        return 0.0;
    }
    else
    {
        return 0.5 * (1.0 + std::cos(M_PI * x / eps)) / eps;
    }
} // cos_kernel

// Version of IBMethod restart file data.
static const int IB_METHOD_VERSION = 1;
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

IBMethod::IBMethod(std::string object_name, Pointer<Database> input_db, bool register_for_restart)
    : IBMethod(std::move(object_name), input_db, register_for_restart, /*extra_ghost_width*/ 0)
{
} // IBMethod

IBMethod::IBMethod(std::string object_name,
                   Pointer<Database> input_db,
                   bool register_for_restart,
                   const int extra_ghost_width)
    : d_ghosts(std::max(LEInteractor::getMinimumGhostWidth(d_interp_kernel_fcn),
                        LEInteractor::getMinimumGhostWidth(d_spread_kernel_fcn))),
      d_object_name(std::move(object_name))
{
    // Set the object name and register it with the restart manager.
    d_registered_for_restart = false;
    if (register_for_restart)
    {
        RestartManager::getManager()->registerRestartItem(d_object_name, this);
        d_registered_for_restart = true;
    }

    // Initialize object with data read from the input and restart databases.
    bool from_restart = RestartManager::getManager()->isFromRestart();
    if (from_restart) getFromRestart();
    if (input_db) getFromInput(input_db, from_restart);

    // Check the choices for the kernel function.
    if (d_interp_kernel_fcn != d_spread_kernel_fcn)
    {
        pout << "WARNING: different kernel functions are being used for velocity "
                "interpolation and "
                "force spreading.\n"
             << "         recommended usage is to employ the same kernel functions for both "
                "interpolation and spreading.\n";
    }

    // Add the extra cells to the width that the kernel functions require. The minimum ghost cell width of the
    // Lagrangian index data is derived from it too. Without extra cells, the widths stay as they are.
    if (extra_ghost_width > 0)
    {
        d_ghosts =
            IntVector<NDIM>::max(d_ghosts,
                                 IntVector<NDIM>(std::max(LEInteractor::getMinimumGhostWidth(d_interp_kernel_fcn),
                                                          LEInteractor::getMinimumGhostWidth(d_spread_kernel_fcn)))) +
            IntVector<NDIM>(extra_ghost_width);
    }

    // Get the Lagrangian Data Manager.
    d_l_data_manager = LDataManager::getManager(d_object_name + "::LDataManager",
                                                d_interp_kernel_fcn,
                                                d_spread_kernel_fcn,
                                                d_error_if_points_leave_domain,
                                                d_ghosts,
                                                d_registered_for_restart);
    d_ghosts = d_l_data_manager->getGhostCellWidth();

    // Create the instrument panel object.
    d_instrument_panel =
        new IBInstrumentPanel(d_object_name + "::IBInstrumentPanel",
                              (input_db->isDatabase("IBInstrumentPanel") ? input_db->getDatabase("IBInstrumentPanel") :
                                                                           Pointer<Database>(nullptr)));
    return;
} // IBMethod

IBMethod::~IBMethod()
{
    if (d_registered_for_restart)
    {
        RestartManager::getManager()->unregisterRestartItem(d_object_name);
        d_registered_for_restart = false;
    }
    if (d_force_jac)
    {
        PetscErrorCode ierr;
        ierr = MatDestroy(&d_force_jac);
        IBTK_CHKERRQ(ierr);
    }
    return;
} // ~IBMethod

void
IBMethod::registerIBLagrangianForceFunction(Pointer<IBLagrangianForceStrategy> ib_force_fcn)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(ib_force_fcn);
#endif
    d_ib_force_fcn = ib_force_fcn;
    return;
} // registerIBLagrangianForceFunction

void
IBMethod::registerIBLagrangianSourceFunction(Pointer<IBLagrangianSourceStrategy> ib_source_fcn)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(ib_source_fcn);
#endif
    d_ib_source_fcn = ib_source_fcn;
    return;
} // registerIBLagrangianSourceFunction

void
IBMethod::registerLInitStrategy(Pointer<LInitStrategy> l_initializer)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(l_initializer);
#endif
    d_l_initializer = l_initializer;
    d_l_data_manager->registerLInitStrategy(d_l_initializer);
    return;
} // registerLInitStrategy

void
IBMethod::freeLInitStrategy()
{
    d_l_initializer.setNull();
    d_l_data_manager->freeLInitStrategy();
    return;
} // freeLInitStrategy

void
IBMethod::registerIBMethodPostProcessor(Pointer<IBMethodPostProcessStrategy> post_processor)
{
    d_post_processor = post_processor;
    return;
} // registerIBMethodPostProcessor

LDataManager*
IBMethod::getLDataManager() const
{
    return d_l_data_manager;
} // getLDataManager

Pointer<IBInstrumentPanel>
IBMethod::getIBInstrumentPanel() const
{
    return d_instrument_panel;
} // getIBInstrumentPanel

void
IBMethod::registerLSiloDataWriter(Pointer<LSiloDataWriter> silo_writer)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(silo_writer);
#endif
    d_silo_writer = silo_writer;
    d_l_data_manager->registerLSiloDataWriter(d_silo_writer);
    return;
} // registerLSiloDataWriter

const IntVector<NDIM>&
IBMethod::getMinimumGhostCellWidth() const
{
    return d_ghosts;
} // getMinimumGhostCellWidth

void
IBMethod::setupTagBuffer(Array<int>& tag_buffer, Pointer<GriddingAlgorithm<NDIM>> gridding_alg) const
{
    const int finest_hier_ln = gridding_alg->getMaxLevels() - 1;
    const int tsize = tag_buffer.size();
    tag_buffer.resizeArray(finest_hier_ln);
    for (int i = tsize; i < finest_hier_ln; ++i) tag_buffer[i] = 0;
    const int gcw = d_ghosts.max();
    for (int tag_ln = 0; tag_ln < finest_hier_ln; ++tag_ln)
    {
        const int data_ln = tag_ln + 1;
        const int can_be_refined = data_ln < finest_hier_ln;
        // The initializer does not process its data when the simulation is restarted. The data manager restores which
        // levels hold Lagrangian data.
        if (!d_l_initializer->getLevelHasLagrangianData(data_ln, can_be_refined) &&
            !d_l_data_manager->levelContainsLagrangianData(data_ln))
        {
            continue;
        }
        tag_buffer[tag_ln] = std::max(tag_buffer[tag_ln], gcw);
    }
    for (int ln = finest_hier_ln - 2; ln >= 0; --ln)
    {
        tag_buffer[ln] =
            std::max(tag_buffer[ln], tag_buffer[ln + 1] / gridding_alg->getRatioToCoarserLevel(ln + 1).max() + 1);
    }
    return;
} // setupTagBuffer

void
IBMethod::inactivateLagrangianStructure(int structure_number, int level_number)
{
    if (level_number == std::numeric_limits<int>::max()) level_number = d_hierarchy->getFinestLevelNumber();
    TBOX_ASSERT(d_l_data_manager);
    d_l_data_manager->inactivateLagrangianStructures({ structure_number }, level_number);
    return;
} // inactivateLagrangianStructures

void
IBMethod::activateLagrangianStructure(int structure_number, int level_number)
{
    if (level_number == std::numeric_limits<int>::max()) level_number = d_hierarchy->getFinestLevelNumber();
    TBOX_ASSERT(d_l_data_manager);
    d_l_data_manager->activateLagrangianStructures({ structure_number }, level_number);
    return;
} // activateLagrangianStructures

bool
IBMethod::getLagrangianStructureIsActivated(int structure_number, int level_number) const
{
    if (level_number == std::numeric_limits<int>::max()) level_number = d_hierarchy->getFinestLevelNumber();
    TBOX_ASSERT(d_l_data_manager);
    return d_l_data_manager->getLagrangianStructureIsActivated(structure_number, level_number);
} // activateLagrangianStructures

void
IBMethod::preprocessIntegrateData(double current_time, double new_time, int /*num_cycles*/)
{
    d_current_time = current_time;
    d_new_time = new_time;
    d_half_time = current_time + 0.5 * (new_time - current_time);

    int ierr;
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    const bool initial_time = d_ib_solver->getIntegratorStep() == 0;

    if (d_ib_force_fcn)
    {
        if (d_ib_force_fcn_needs_init)
        {
            resetLagrangianForceFunction(current_time, initial_time);
            d_ib_force_fcn_needs_init = false;
        }
        d_ib_force_fcn->setTimeInterval(current_time, new_time);
    }
    if (d_ib_source_fcn)
    {
        if (d_ib_source_fcn_needs_init)
        {
            resetLagrangianSourceFunction(current_time, initial_time);
            d_ib_source_fcn_needs_init = false;
        }
        d_ib_source_fcn->setTimeInterval(current_time, new_time);
    }

    // Look-up or allocate Lagangian data.
    d_X_current_data.resize(finest_ln + 1);
    d_X_new_data.resize(finest_ln + 1);
    d_X_half_data.resize(finest_ln + 1);
    d_X_jac_data.resize(finest_ln + 1);
    d_U_current_data.resize(finest_ln + 1);
    d_U_new_data.resize(finest_ln + 1);
    d_U_half_data.resize(finest_ln + 1);
    d_U_jac_data.resize(finest_ln + 1);
    d_F_current_data.resize(finest_ln + 1);
    d_F_new_data.resize(finest_ln + 1);
    d_F_half_data.resize(finest_ln + 1);
    d_F_jac_data.resize(finest_ln + 1);
    if (d_use_fixed_coupling_ops)
    {
        d_X_LE_new_data.resize(finest_ln + 1);
        d_X_LE_half_data.resize(finest_ln + 1);
    }
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        d_X_current_data[ln] = d_l_data_manager->getLData(LDataManager::POSN_DATA_NAME, ln);
        d_X_new_data[ln] = d_l_data_manager->createLData("X_new", ln, NDIM);
        d_X_half_data[ln] = d_l_data_manager->createLData("X_half", ln, NDIM);
        d_U_current_data[ln] = d_l_data_manager->getLData(LDataManager::VEL_DATA_NAME, ln);
        d_U_new_data[ln] = d_l_data_manager->createLData("U_new", ln, NDIM);
        d_U_half_data[ln] = d_l_data_manager->createLData("U_half", ln, NDIM);
        d_F_current_data[ln] = d_l_data_manager->getLData("F", ln);
        d_F_half_data[ln] = d_l_data_manager->createLData("F_half", ln, NDIM);
        if (d_use_fixed_coupling_ops)
        {
            d_X_LE_new_data[ln] = d_l_data_manager->createLData("X_LE_new", ln, NDIM);
            d_X_LE_half_data[ln] = d_l_data_manager->createLData("X_LE_half", ln, NDIM);
        }

        // Initialize X^{n+1} and X^{n+1/2} to equal X^{n}, and initialize U^{n+1}
        // and U^{n+1/2} to equal U^{n}.
        ierr = VecCopy(d_X_current_data[ln]->getVec(), d_X_new_data[ln]->getVec());
        IBTK_CHKERRQ(ierr);
        ierr = VecCopy(d_X_current_data[ln]->getVec(), d_X_half_data[ln]->getVec());
        IBTK_CHKERRQ(ierr);
        ierr = VecCopy(d_U_current_data[ln]->getVec(), d_U_new_data[ln]->getVec());
        IBTK_CHKERRQ(ierr);
        ierr = VecCopy(d_U_current_data[ln]->getVec(), d_U_half_data[ln]->getVec());
        IBTK_CHKERRQ(ierr);
        if (d_use_fixed_coupling_ops)
        {
            // Initialize X_LE^{n+1} and X_LE^{n+1/2} to equal X^{n}.
            ierr = VecCopy(d_X_current_data[ln]->getVec(), d_X_LE_new_data[ln]->getVec());
            IBTK_CHKERRQ(ierr);
            ierr = VecCopy(d_X_current_data[ln]->getVec(), d_X_LE_half_data[ln]->getVec());
            IBTK_CHKERRQ(ierr);
        }
    }

    // Keep track of Lagrangian data objects that need to have ghost values
    // filled, or that need to be reinitialized.
    d_X_new_needs_ghost_fill = true;
    d_X_LE_new_needs_ghost_fill = true;

    return;
} // preprocessIntegrateData

void
IBMethod::postprocessIntegrateData(double current_time, double new_time, int /*num_cycles*/)
{
    int ierr;
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    const double dt = new_time - current_time;
    const int integrator_step = d_ib_solver->getIntegratorStep();

    // Update the instrumentation data.
    updateIBInstrumentationData(integrator_step + 1, new_time);
    if (d_instrument_panel->isInstrumented())
    {
        const std::vector<std::string>& instrument_name = d_instrument_panel->getInstrumentNames();
        const std::vector<double>& flow_data = d_instrument_panel->getFlowValues();
        for (unsigned int m = 0; m < flow_data.size(); ++m)
        {
            // NOTE: Flow volume is calculated in default units.
            d_total_flow_volume[m] += flow_data[m] * dt;
            if (d_do_log)
                plog << "flow volume through " << instrument_name[m] << ":\t " << d_total_flow_volume[m] << "\n";
        }
    }

    // Reset time-dependent Lagrangian data.
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        ierr = VecSwap(d_X_current_data[ln]->getVec(), d_X_new_data[ln]->getVec());
        IBTK_CHKERRQ(ierr);
        ierr = VecSwap(d_U_current_data[ln]->getVec(), d_U_new_data[ln]->getVec());
        IBTK_CHKERRQ(ierr);
        if (d_F_new_data[ln])
        {
            ierr = VecSwap(d_F_current_data[ln]->getVec(), d_F_new_data[ln]->getVec());
            IBTK_CHKERRQ(ierr);
        }
        else if (d_F_half_data[ln])
        {
            ierr = VecSwap(d_F_current_data[ln]->getVec(), d_F_half_data[ln]->getVec());
            IBTK_CHKERRQ(ierr);
        }
    }
    d_X_current_needs_ghost_fill = true;
    d_F_current_needs_ghost_fill = true;

    // Deallocate Lagrangian scratch data.
    d_X_current_data.clear();
    d_X_new_data.clear();
    d_X_half_data.clear();
    d_X_jac_data.clear();
    d_X_LE_new_data.clear();
    d_X_LE_half_data.clear();
    d_U_current_data.clear();
    d_U_new_data.clear();
    d_U_half_data.clear();
    d_U_jac_data.clear();
    d_F_current_data.clear();
    d_F_new_data.clear();
    d_F_half_data.clear();
    d_F_jac_data.clear();

    // Reset the current time step interval.
    d_current_time = std::numeric_limits<double>::quiet_NaN();
    d_new_time = std::numeric_limits<double>::quiet_NaN();
    d_half_time = std::numeric_limits<double>::quiet_NaN();
    return;
} // postprocessIntegrateData

void
IBMethod::createSolverVecs(Vec* X_vec, Vec* F_vec)
{
    PetscErrorCode ierr;
    const int level_num = d_hierarchy->getFinestLevelNumber();
    if (X_vec != nullptr)
    {
        ierr = VecDuplicate(d_X_current_data[level_num]->getVec(), X_vec);
        IBTK_CHKERRQ(ierr);
    }
    if (F_vec != nullptr)
    {
        ierr = VecDuplicate(d_X_current_data[level_num]->getVec(), F_vec);
        IBTK_CHKERRQ(ierr);
    }
    return;
} // createSolverVecs

void
IBMethod::setupSolverVecs(Vec* X_vec, Vec* F_vec)
{
    PetscErrorCode ierr;
    const int level_num = d_hierarchy->getFinestLevelNumber();
    if (X_vec != nullptr)
    {
        ierr = VecCopy(d_X_current_data[level_num]->getVec(), *X_vec);
        IBTK_CHKERRQ(ierr);
    }
    if (F_vec != nullptr)
    {
        ierr = VecSet(*F_vec, 0.0);
        IBTK_CHKERRQ(ierr);
    }
    return;
} // setupSolverVecs

void
IBMethod::setUpdatedPosition(Vec& X_new_vec)
{
    PetscErrorCode ierr;
    const int level_num = d_hierarchy->getFinestLevelNumber();
    ierr = VecCopy(X_new_vec, d_X_new_data[level_num]->getVec());
    IBTK_CHKERRQ(ierr);
    d_X_new_needs_ghost_fill = true;

    std::vector<Pointer<LData>>* X_half_data;
    bool* X_half_needs_ghost_fill = nullptr;
    getPositionData(&X_half_data, &X_half_needs_ghost_fill, d_half_time);
    reinitMidpointData(d_X_current_data, d_X_new_data, *X_half_data);
    TBOX_ASSERT(X_half_needs_ghost_fill);
    *X_half_needs_ghost_fill = true;

    return;
} // setUpdatedPosition

void
IBMethod::setLinearizedPosition(Vec& X_vec, const double data_time)
{
    PetscErrorCode ierr;
    const int level_num = d_hierarchy->getFinestLevelNumber();
    std::vector<Pointer<LData>>* X_jac_data;
    bool* X_jac_needs_ghost_fill;
    getLinearizedPositionData(&X_jac_data, &X_jac_needs_ghost_fill);
    ierr = VecCopy(X_vec, (*X_jac_data)[level_num]->getVec());
    IBTK_CHKERRQ(ierr);
    *X_jac_needs_ghost_fill = true;

    if (d_force_jac)
    {
        ierr = MatDestroy(&d_force_jac);
        IBTK_CHKERRQ(ierr);
        d_force_jac = nullptr;
    }
    d_force_jac_data_time = data_time;
    int n_local, n_global;
    ierr = VecGetLocalSize(X_vec, &n_local);
    IBTK_CHKERRQ(ierr);
    ierr = VecGetSize(X_vec, &n_global);
    IBTK_CHKERRQ(ierr);

    if (d_force_jac_mffd)
    {
        ierr = MatCreateMFFD(PETSC_COMM_WORLD, n_local, n_local, n_global, n_global, &d_force_jac);
        IBTK_CHKERRQ(ierr);
        ierr = MatMFFDSetFunction(d_force_jac, computeForce_SAMRAI, this);
        IBTK_CHKERRQ(ierr);
        ierr = MatSetOptionsPrefix(d_force_jac, "ib_jac_");
        IBTK_CHKERRQ(ierr);
        ierr = MatSetFromOptions(d_force_jac);
        IBTK_CHKERRQ(ierr);
        ierr = MatMFFDSetBase(d_force_jac, (*X_jac_data)[level_num]->getVec(), nullptr);
        IBTK_CHKERRQ(ierr);
        ierr = MatAssemblyBegin(d_force_jac, MAT_FINAL_ASSEMBLY);
        IBTK_CHKERRQ(ierr);
        ierr = MatAssemblyEnd(d_force_jac, MAT_FINAL_ASSEMBLY);
        IBTK_CHKERRQ(ierr);
    }
    else
    {
        std::vector<int> d_nnz, o_nnz;
        d_ib_force_fcn->computeLagrangianForceJacobianNonzeroStructure(
            d_nnz, o_nnz, d_hierarchy, level_num, d_l_data_manager);
        std::vector<int> d_nnz_unblocked(NDIM * d_nnz.size()), o_nnz_unblocked(NDIM * o_nnz.size());
        for (unsigned int k = 0; k < d_nnz.size(); ++k)
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                d_nnz_unblocked[NDIM * k + d] = NDIM * d_nnz[k];
                o_nnz_unblocked[NDIM * k + d] = NDIM * o_nnz[k];
            }
        }
        ierr = MatCreateAIJ(PETSC_COMM_WORLD,
                            n_local,
                            n_local,
                            n_global,
                            n_global,
                            0,
                            n_local ? &d_nnz_unblocked[0] : nullptr,
                            0,
                            n_local ? &o_nnz_unblocked[0] : nullptr,
                            &d_force_jac);
        IBTK_CHKERRQ(ierr);
        ierr = MatSetBlockSize(d_force_jac, NDIM);
        IBTK_CHKERRQ(ierr);
        d_ib_force_fcn->computeLagrangianForceJacobian(d_force_jac,
                                                       MAT_FINAL_ASSEMBLY,
                                                       1.0,
                                                       (*X_jac_data)[level_num],
                                                       0.0,
                                                       Pointer<IBTK::LData>(nullptr),
                                                       d_hierarchy,
                                                       level_num,
                                                       data_time,
                                                       d_l_data_manager);
    }
    return;
} // setLinearizedPosition

void
IBMethod::computeResidual(Vec& R_vec)
{
    PetscErrorCode ierr;
    const int level_num = d_hierarchy->getFinestLevelNumber();
    const double dt = d_new_time - d_current_time;
    ierr = VecWAXPY(R_vec, -dt, d_U_half_data[level_num]->getVec(), d_X_new_data[level_num]->getVec());
    IBTK_CHKERRQ(ierr);
    ierr = VecAXPY(R_vec, -1.0, d_X_current_data[level_num]->getVec());
    IBTK_CHKERRQ(ierr);
    return;
} // computeResidual

void
IBMethod::computeLinearizedResidual(Vec& X_vec, Vec& R_vec)
{
    PetscErrorCode ierr;
    const int level_num = d_hierarchy->getFinestLevelNumber();
    const double dt = d_new_time - d_current_time;
    ierr = VecWAXPY(R_vec, -dt, d_U_jac_data[level_num]->getVec(), X_vec);
    IBTK_CHKERRQ(ierr);
    return;
} // computeLinearizedResidual

void
IBMethod::updateFixedLEOperators()
{
    if (!d_use_fixed_coupling_ops) return;
    int ierr;
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        ierr = VecCopy(d_X_new_data[ln]->getVec(), d_X_LE_new_data[ln]->getVec());
        IBTK_CHKERRQ(ierr);
    }
    d_X_LE_new_needs_ghost_fill = true;

    std::vector<Pointer<LData>>* X_LE_half_data;
    bool* X_LE_half_needs_ghost_fill;
    getLECouplingPositionData(&X_LE_half_data, &X_LE_half_needs_ghost_fill, d_half_time);
    reinitMidpointData(d_X_current_data, d_X_LE_new_data, *X_LE_half_data);
    *X_LE_half_needs_ghost_fill = true;

    return;
} // updateFixedLEOperators

void
IBMethod::interpolateVelocity(const int u_data_idx,
                              const std::vector<Pointer<CoarsenSchedule<NDIM>>>& u_synch_scheds,
                              const std::vector<Pointer<RefineSchedule<NDIM>>>& u_ghost_fill_scheds,
                              const double data_time)
{
    std::vector<Pointer<LData>>*U_data, *X_LE_data;
    bool* X_LE_needs_ghost_fill;
    getVelocityData(&U_data, data_time);
    getLECouplingPositionData(&X_LE_data, &X_LE_needs_ghost_fill, data_time);
    d_l_data_manager->interp(u_data_idx, *U_data, *X_LE_data, u_synch_scheds, u_ghost_fill_scheds, data_time);
    resetAnchorPointValues(*U_data,
                           /*coarsest_ln*/ 0,
                           /*finest_ln*/ d_hierarchy->getFinestLevelNumber());

    if (!IBTK::rel_equal_eps(data_time, d_half_time))
    {
        std::vector<Pointer<LData>>* U_half_data;
        getVelocityData(&U_half_data, d_half_time);
        reinitMidpointData(d_U_current_data, d_U_new_data, *U_half_data);
    }

    return;
} // interpolateVelocity

void
IBMethod::interpolateLinearizedVelocity(const int u_data_idx,
                                        const std::vector<Pointer<CoarsenSchedule<NDIM>>>& u_synch_scheds,
                                        const std::vector<Pointer<RefineSchedule<NDIM>>>& u_ghost_fill_scheds,
                                        const double data_time)
{
    std::vector<Pointer<LData>>*U_jac_data, *X_LE_data;
    bool* X_LE_needs_ghost_fill;
    getLinearizedVelocityData(&U_jac_data);
    getLECouplingPositionData(&X_LE_data, &X_LE_needs_ghost_fill, data_time);
    d_l_data_manager->interp(u_data_idx, *U_jac_data, *X_LE_data, u_synch_scheds, u_ghost_fill_scheds, data_time);
    resetAnchorPointValues(*U_jac_data,
                           /*coarsest_ln*/ 0,
                           /*finest_ln*/ d_hierarchy->getFinestLevelNumber());
    return;
} // interpolateLinearizedVelocity

void
IBMethod::forwardEulerStep(const double current_time, const double new_time)
{
    int ierr;
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    const double dt = new_time - current_time;
    std::vector<Pointer<LData>>* U_data;
    getVelocityData(&U_data, current_time);
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        ierr = VecWAXPY(d_X_new_data[ln]->getVec(), dt, (*U_data)[ln]->getVec(), d_X_current_data[ln]->getVec());
        IBTK_CHKERRQ(ierr);
    }
    d_X_new_needs_ghost_fill = true;

    std::vector<Pointer<LData>>* X_half_data = nullptr;
    bool* X_half_needs_ghost_fill = nullptr;
    getPositionData(&X_half_data, &X_half_needs_ghost_fill, d_half_time);
    TBOX_ASSERT(X_half_data);
    reinitMidpointData(d_X_current_data, d_X_new_data, *X_half_data);
    TBOX_ASSERT(X_half_needs_ghost_fill);
    *X_half_needs_ghost_fill = true;

    return;
} // forwardEulerStep

void
IBMethod::backwardEulerStep(const double current_time, const double new_time)
{
    int ierr;
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    const double dt = new_time - current_time;
    std::vector<Pointer<LData>>* U_data;
    getVelocityData(&U_data, new_time);
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        ierr = VecWAXPY(d_X_new_data[ln]->getVec(), dt, (*U_data)[ln]->getVec(), d_X_current_data[ln]->getVec());
        IBTK_CHKERRQ(ierr);
    }
    d_X_new_needs_ghost_fill = true;

    std::vector<Pointer<LData>>* X_half_data = nullptr;
    bool* X_half_needs_ghost_fill = nullptr;
    getPositionData(&X_half_data, &X_half_needs_ghost_fill, d_half_time);
    TBOX_ASSERT(X_half_data);
    reinitMidpointData(d_X_current_data, d_X_new_data, *X_half_data);
    TBOX_ASSERT(X_half_needs_ghost_fill);
    *X_half_needs_ghost_fill = true;

    return;
} // backwardEulerStep

void
IBMethod::midpointStep(const double current_time, const double new_time)
{
    int ierr;
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    const double dt = new_time - current_time;
    std::vector<Pointer<LData>>* U_data;
    getVelocityData(&U_data, current_time + 0.5 * dt);
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        ierr = VecWAXPY(d_X_new_data[ln]->getVec(), dt, (*U_data)[ln]->getVec(), d_X_current_data[ln]->getVec());
        IBTK_CHKERRQ(ierr);
    }
    d_X_new_needs_ghost_fill = true;

    std::vector<Pointer<LData>>* X_half_data = nullptr;
    bool* X_half_needs_ghost_fill = nullptr;
    getPositionData(&X_half_data, &X_half_needs_ghost_fill, d_half_time);
    TBOX_ASSERT(X_half_data);
    reinitMidpointData(d_X_current_data, d_X_new_data, *X_half_data);
    TBOX_ASSERT(X_half_needs_ghost_fill);
    *X_half_needs_ghost_fill = true;

    return;
} // midpointStep

void
IBMethod::trapezoidalStep(const double current_time, const double new_time)
{
    int ierr;
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    const double dt = new_time - current_time;
    std::vector<Pointer<LData>>*U_current_data, *U_new_data;
    getVelocityData(&U_current_data, current_time);
    getVelocityData(&U_new_data, new_time);
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        ierr = VecWAXPY(
            d_X_new_data[ln]->getVec(), 0.5 * dt, (*U_current_data)[ln]->getVec(), d_X_current_data[ln]->getVec());
        IBTK_CHKERRQ(ierr);
        ierr = VecAXPY(d_X_new_data[ln]->getVec(), 0.5 * dt, (*U_new_data)[ln]->getVec());
        IBTK_CHKERRQ(ierr);
    }
    d_X_new_needs_ghost_fill = true;

    std::vector<Pointer<LData>>* X_half_data;
    bool* X_half_needs_ghost_fill;
    getPositionData(&X_half_data, &X_half_needs_ghost_fill, d_half_time);
    reinitMidpointData(d_X_current_data, d_X_new_data, *X_half_data);
    *X_half_needs_ghost_fill = true;

    return;
} // trapezoidalStep

bool
IBMethod::hasFluidSources() const
{
    return d_ib_source_fcn;
} // hasFluidSources

void
IBMethod::computeLagrangianForce(const double data_time)
{
    int ierr;
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    std::vector<Pointer<LData>>*F_data, *X_data, *U_data;
    bool *F_needs_ghost_fill, *X_needs_ghost_fill;
    getForceData(&F_data, &F_needs_ghost_fill, data_time);
    getPositionData(&X_data, &X_needs_ghost_fill, data_time);
    getVelocityData(&U_data, data_time);
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        ierr = VecSet((*F_data)[ln]->getVec(), 0.0);
        IBTK_CHKERRQ(ierr);
        if (d_ib_force_fcn)
        {
            d_ib_force_fcn->computeLagrangianForce(
                (*F_data)[ln], (*X_data)[ln], (*U_data)[ln], d_hierarchy, ln, data_time, d_l_data_manager);
        }
    }
    *F_needs_ghost_fill = true;
    return;
} // computeLagrangianForce

void
IBMethod::computeLinearizedLagrangianForce(Vec& X_vec, const double /*data_time*/)
{
    PetscErrorCode ierr;
    const int level_num = d_hierarchy->getFinestLevelNumber();
    std::vector<Pointer<LData>>* F_jac_data;
    bool* F_jac_needs_ghost_fill;
    getLinearizedForceData(&F_jac_data, &F_jac_needs_ghost_fill);
    Vec F_vec = (*F_jac_data)[level_num]->getVec();
    ierr = MatMult(d_force_jac, X_vec, F_vec);
    IBTK_CHKERRQ(ierr);
    *F_jac_needs_ghost_fill = true;
    IBTK_CHKERRQ(ierr);
    return;
} // computeLinearizedLagrangianForce

void
IBMethod::constructLagrangianForceJacobian(Mat& A, MatType mat_type, const double data_time)
{
    const int finest_ln = d_hierarchy->getFinestLevelNumber();

    if (std::string_view(mat_type) == MATMFFD || std::string_view(mat_type) == MATSHELL)
    {
        if (!d_force_jac)
        {
            Vec X_current = d_X_current_data[finest_ln]->getVec();
            setLinearizedPosition(X_current, data_time);
        }
        A = d_force_jac;
    }
    else
    {
        int ierr;
        if (A)
        {
            ierr = MatDestroy(&A);
            IBTK_CHKERRQ(ierr);
        }

        // Get the "frozen" position for Lagrangian structure.
        std::vector<Pointer<LData>>* X_LE_data;
        bool* X_LE_needs_ghost_fill;
        getLECouplingPositionData(&X_LE_data, &X_LE_needs_ghost_fill, data_time);

        TBOX_ASSERT(d_ib_force_fcn);

        // Build the Jacobian matrix.
        const int num_local_nodes = d_l_data_manager->getNumberOfLocalNodes(finest_ln);
        std::vector<int> d_nnz, o_nnz;
        d_ib_force_fcn->computeLagrangianForceJacobianNonzeroStructure(
            d_nnz, o_nnz, d_hierarchy, finest_ln, d_l_data_manager);
        if (std::string_view(mat_type) == MATBAIJ || std::string_view(mat_type) == MATMPIBAIJ)
        {
            ierr = MatCreateBAIJ(PETSC_COMM_WORLD,
                                 NDIM,
                                 NDIM * num_local_nodes,
                                 NDIM * num_local_nodes,
                                 PETSC_DETERMINE,
                                 PETSC_DETERMINE,
                                 0,
                                 num_local_nodes ? &d_nnz[0] : nullptr,
                                 0,
                                 num_local_nodes ? &o_nnz[0] : nullptr,
                                 &A);
            IBTK_CHKERRQ(ierr);
        }
        else if (std::string_view(mat_type) == MATAIJ || std::string_view(mat_type) == MATMPIAIJ)
        {
            std::vector<int> d_nnz_unblocked(NDIM * d_nnz.size()), o_nnz_unblocked(NDIM * o_nnz.size());
            for (unsigned int k = 0; k < d_nnz.size(); ++k)
            {
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    d_nnz_unblocked[NDIM * k + d] = NDIM * d_nnz[k];
                    o_nnz_unblocked[NDIM * k + d] = NDIM * o_nnz[k];
                }
            }
            ierr = MatCreateAIJ(PETSC_COMM_WORLD,
                                NDIM * num_local_nodes,
                                NDIM * num_local_nodes,
                                PETSC_DETERMINE,
                                PETSC_DETERMINE,
                                0,
                                num_local_nodes ? &d_nnz_unblocked[0] : nullptr,
                                0,
                                num_local_nodes ? &o_nnz_unblocked[0] : nullptr,
                                &A);
            IBTK_CHKERRQ(ierr);
        }
        else
        {
            TBOX_ERROR(d_object_name + "::getLagrangianForceJacobian()."
                       << "Matrix of the type " << mat_type << " given. Supported types are " << MATSHELL << "/"
                       << MATMFFD << " , " << MATBAIJ << "/" << MATMPIBAIJ << " , " << MATAIJ << "/" << MATMPIAIJ
                       << std::endl);
        }
        ierr = MatSetBlockSize(A, NDIM);
        IBTK_CHKERRQ(ierr);
        d_ib_force_fcn->computeLagrangianForceJacobian(A,
                                                       MAT_FINAL_ASSEMBLY,
                                                       1.0,
                                                       (*X_LE_data)[finest_ln],
                                                       0.0,
                                                       Pointer<IBTK::LData>(nullptr),
                                                       d_hierarchy,
                                                       finest_ln,
                                                       data_time,
                                                       d_l_data_manager);
    }
    return;
} // getLagrangianForceJacobian

void
IBMethod::spreadForce(const int f_data_idx,
                      RobinPhysBdryPatchStrategy* f_phys_bdry_op,
                      const std::vector<Pointer<RefineSchedule<NDIM>>>& f_prolongation_scheds,
                      const double data_time)
{
    std::vector<Pointer<LData>>*F_data, *X_LE_data;
    bool *F_needs_ghost_fill, *X_LE_needs_ghost_fill;
    getForceData(&F_data, &F_needs_ghost_fill, data_time);
    getLECouplingPositionData(&X_LE_data, &X_LE_needs_ghost_fill, data_time);
    resetAnchorPointValues(*F_data,
                           /*coarsest_ln*/ 0,
                           /*finest_ln*/ d_hierarchy->getFinestLevelNumber());
    d_l_data_manager->spread(f_data_idx,
                             *F_data,
                             *X_LE_data,
                             f_phys_bdry_op,
                             f_prolongation_scheds,
                             data_time,
                             *F_needs_ghost_fill,
                             *X_LE_needs_ghost_fill);
    *F_needs_ghost_fill = false;
    *X_LE_needs_ghost_fill = false;
    return;
} // spreadForce

void
IBMethod::spreadLinearizedForce(const int f_data_idx,
                                RobinPhysBdryPatchStrategy* f_phys_bdry_op,
                                const std::vector<Pointer<RefineSchedule<NDIM>>>& f_prolongation_scheds,
                                const double data_time)
{
    std::vector<Pointer<LData>>*F_jac_data, *X_LE_data;
    bool *F_jac_needs_ghost_fill, *X_LE_needs_ghost_fill;
    getLinearizedForceData(&F_jac_data, &F_jac_needs_ghost_fill);
    getLECouplingPositionData(&X_LE_data, &X_LE_needs_ghost_fill, data_time);
    resetAnchorPointValues(*F_jac_data,
                           /*coarsest_ln*/ 0,
                           /*finest_ln*/ d_hierarchy->getFinestLevelNumber());
    d_l_data_manager->spread(f_data_idx,
                             *F_jac_data,
                             *X_LE_data,
                             f_phys_bdry_op,
                             f_prolongation_scheds,
                             data_time,
                             *F_jac_needs_ghost_fill,
                             *X_LE_needs_ghost_fill);
    *F_jac_needs_ghost_fill = false;
    *X_LE_needs_ghost_fill = false;
    return;
} // spreadLinearizedForce

void
IBMethod::constructInterpOp(Mat& J,
                            void (*spread_fnc)(const double, double*),
                            const int stencil_width,
                            const std::vector<int>& num_dofs_per_proc,
                            const int dof_index_idx,
                            const double data_time)
{
    if (J)
    {
        int ierr = MatDestroy(&J);
        IBTK_CHKERRQ(ierr);
    }

    // Get the "frozen" position for Lagrangian structure
    std::vector<Pointer<LData>>* X_LE_data;
    bool* X_LE_needs_ghost_fill;
    getLECouplingPositionData(&X_LE_data, &X_LE_needs_ghost_fill, data_time);

    // Build the Jacobian matrix.
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    Pointer<PatchLevel<NDIM>> finest_level = d_hierarchy->getPatchLevel(finest_ln);
    Vec X_vec = (*X_LE_data)[finest_ln]->getVec();
    PETScMatUtilities::constructPatchLevelSCInterpOp(
        J, spread_fnc, stencil_width, X_vec, num_dofs_per_proc, dof_index_idx, finest_level);

    return;

} // getInterpOperator

void
IBMethod::computeLagrangianFluidSource(const double data_time)
{
    if (!d_ib_source_fcn) return;
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (d_n_src[ln] == 0) continue;
        std::fill(d_Q_src[ln].begin(), d_Q_src[ln].end(), 0.0);
        d_ib_source_fcn->computeSourceStrengths(d_Q_src[ln], d_hierarchy, ln, data_time, d_l_data_manager);
    }
    return;
} // computeLagrangianFluidSource

void
IBMethod::spreadFluidSource(const int q_data_idx,
                            RobinPhysBdryPatchStrategy* /*q_phys_bdry_op*/,
                            const std::vector<Pointer<RefineSchedule<NDIM>>>& /*q_prolongation_scheds*/,
                            const double data_time)
{
    if (!d_ib_source_fcn) return;

    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();

    // Get the present source locations. Outside of a time step, use the
    // positions stored by the Lagrangian data manager.
    std::vector<Pointer<LData>> X_stored_data;
    std::vector<Pointer<LData>>* X_data = nullptr;
    bool* X_needs_ghost_fill = nullptr;
    if (std::isfinite(d_current_time))
    {
        getLECouplingPositionData(&X_data, &X_needs_ghost_fill, data_time);
    }
    else
    {
        if (!IBTK::rel_equal_eps(data_time, d_ib_solver->getIntegratorTime()))
        {
            TBOX_ERROR(d_object_name << "::spreadFluidSource():\n"
                                     << "  outside of a time step, sources can be spread only at the current time."
                                     << std::endl);
        }
        X_stored_data.resize(finest_ln + 1);
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            if (d_l_data_manager->levelContainsLagrangianData(ln))
            {
                X_stored_data[ln] = d_l_data_manager->getLData(LDataManager::POSN_DATA_NAME, ln);
            }
        }
        X_data = &X_stored_data;
    }
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (d_n_src[ln] == 0) continue;
        d_ib_source_fcn->getSourceLocations(
            d_X_src[ln], d_r_src[ln], (*X_data)[ln], d_hierarchy, ln, data_time, d_l_data_manager);
    }

    // Spread the sources/sinks onto the Cartesian grid.
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (d_n_src[ln] == 0) continue;
#if !defined(NDEBUG)
        TBOX_ASSERT(ln == d_hierarchy->getFinestLevelNumber());
#endif
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        const IntVector<NDIM>& ratio = level->getRatio();
        const Pointer<CartesianGridGeometry<NDIM>> grid_geom = level->getGridGeometry();
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            const hier::Index<NDIM>& patch_lower = patch_box.lower();
            const Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            const double* const xLower = pgeom->getXLower();
            const double* const dx = pgeom->getDx();
            const Pointer<CellData<NDIM, double>> q_data = patch->getPatchData(q_data_idx);
            for (int n = 0; n < d_n_src[ln]; ++n)
            {
                // The source radius must be an integer multiple of the grid
                // spacing.
                std::array<double, NDIM> r;
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    r[d] = std::max(std::floor(d_r_src[ln][n] / dx[d] + 0.5), 2.0) * dx[d];
                }

                // Determine the approximate source stencil box.
                const hier::Index<NDIM> i_center = IndexUtilities::getCellIndex(d_X_src[ln][n], grid_geom, ratio);
                Box<NDIM> stencil_box(i_center, i_center);
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    stencil_box.grow(d, static_cast<int>(r[d] / dx[d]) + 1);
                }

                // Spread the source strength onto the Cartesian grid.
                for (Box<NDIM>::Iterator b(patch_box * stencil_box); b; b++)
                {
                    const hier::Index<NDIM>& i = b();
                    double wgt = 1.0;
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        const double X_center = xLower[d] + dx[d] * (static_cast<double>(i(d) - patch_lower(d)) + 0.5);
                        wgt *= cos_kernel(X_center - d_X_src[ln][n][d], r[d]);
                    }
                    (*q_data)(i) += d_Q_src[ln][n] * wgt;
                }
            }
        }
    }

    // Compute the net inflow into the computational domain.
    const int wgt_idx = getHierarchyMathOps()->getCellWeightPatchDescriptorIndex();
    PatchCellDataOpsReal<NDIM, double> patch_cc_data_ops;
    // The consistency checks below are relative to the sum of the magnitudes of the source strengths.
    double Q_sum = 0.0;
    double Q_abs_sum = 0.0;
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Q_sum = std::accumulate(d_Q_src[ln].begin(), d_Q_src[ln].end(), Q_sum);
        for (const auto& Q_src : d_Q_src[ln])
        {
            Q_abs_sum += std::abs(Q_src);
        }
    }
    const double q_total = getPressureHierarchyDataOps()->integral(q_data_idx, wgt_idx);
    if (std::abs(q_total - Q_sum) > 1.0e-12 * Q_abs_sum)
    {
#if (NDIM == 2)
        TBOX_ERROR(d_object_name << "::spreadFluidSource():\n"
                                 << "  Lagrangian and Eulerian source/sink strengths are inconsistent:\n"
                                 << "    Sum_{i,j} q_{i,j} h^2     = " << q_total << "\n"
                                 << "    Sum_{l=1,...,n_src} Q_{l} = " << Q_sum << "\n");
#endif
#if (NDIM == 3)
        TBOX_ERROR(d_object_name << "::spreadFluidSource():\n"
                                 << "  Lagrangian and Eulerian source/sink strengths are inconsistent:\n"
                                 << "    Sum_{i,j,k} q_{i,j,k} h^3 = " << q_total << "\n"
                                 << "    Sum_{l=1,...,n_src} Q_{l} = " << Q_sum << "\n");
#endif
    }

    // Balance the net inflow/outflow with outflow/inflow along the upper/lower
    // boundaries of the computational domain (if needed).
    if (d_normalize_source_strength)
    {
        Pointer<CartesianGridGeometry<NDIM>> grid_geom = d_hierarchy->getGridGeometry();
        TBOX_ASSERT(grid_geom->getDomainIsSingleBox());
        const Box<NDIM> domain_box = grid_geom->getPhysicalDomain()[0];
        const double* const dx_coarsest = grid_geom->getDx();
        Box<NDIM> interior_box = domain_box;
        for (unsigned int d = 0; d < NDIM - 1; ++d)
        {
            interior_box.grow(d, -1);
        }
        BoxList<NDIM> bdry_boxes;
        bdry_boxes.removeIntersections(domain_box, interior_box);
        auto vol = static_cast<double>(bdry_boxes.getTotalSizeOfBoxes());
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            vol *= dx_coarsest[d];
        }
        const double q_norm = -q_total / vol;
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            BoxList<NDIM> level_bdry_boxes(bdry_boxes);
            level_bdry_boxes.refine(level->getRatio());
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                const Box<NDIM>& patch_box = patch->getBox();
                const Pointer<CellData<NDIM, double>> q_data = patch->getPatchData(q_data_idx);
                for (BoxList<NDIM>::Iterator blist(level_bdry_boxes); blist; blist++)
                {
                    for (Box<NDIM>::Iterator b(blist() * patch_box); b; b++)
                    {
                        (*q_data)(b()) += q_norm;
                    }
                }
            }
        }
        const double integral_q = getPressureHierarchyDataOps()->integral(q_data_idx, wgt_idx);
        if (std::abs(integral_q) > 1.0e-10 * Q_abs_sum)
        {
            TBOX_ERROR(d_object_name << "::spreadFluidSource():\n"
                                     << "  ``external' source/sink does not correctly offset net "
                                        "inflow/outflow into domain.\n"
                                     << "  integral{q} = " << integral_q << " != 0.\n");
        }
    }
    return;
} // spreadFluidSource

void
IBMethod::interpolatePressure(int p_data_idx,
                              const std::vector<Pointer<CoarsenSchedule<NDIM>>>& /*p_synch_scheds*/,
                              const std::vector<Pointer<RefineSchedule<NDIM>>>& /*p_ghost_fill_scheds*/,
                              const double data_time)
{
    if (!d_ib_source_fcn) return;

    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();

    // Get the present source locations.
    std::vector<Pointer<LData>>* X_data;
    bool* X_needs_ghost_fill;
    getLECouplingPositionData(&X_data, &X_needs_ghost_fill, data_time);

    // Compute the normalization pressure (if needed).
    double p_norm = 0.0;
    if (d_normalize_source_strength)
    {
        const int wgt_idx = getHierarchyMathOps()->getCellWeightPatchDescriptorIndex();
        Pointer<CartesianGridGeometry<NDIM>> grid_geom = d_hierarchy->getGridGeometry();
#if !defined(NDEBUG)
        TBOX_ASSERT(grid_geom->getDomainIsSingleBox());
#endif
        const Box<NDIM> domain_box = grid_geom->getPhysicalDomain()[0];
        Box<NDIM> interior_box = domain_box;
        for (unsigned int d = 0; d < NDIM - 1; ++d)
        {
            interior_box.grow(d, -1);
        }
        BoxList<NDIM> bdry_boxes;
        bdry_boxes.removeIntersections(domain_box, interior_box);
        double vol = 0.0;
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
            BoxList<NDIM> level_bdry_boxes(bdry_boxes);
            level_bdry_boxes.refine(level->getRatio());
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                const Box<NDIM>& patch_box = patch->getBox();
                const Pointer<CellData<NDIM, double>> p_data = patch->getPatchData(p_data_idx);
                const Pointer<CellData<NDIM, double>> wgt_data = patch->getPatchData(wgt_idx);
                for (BoxList<NDIM>::Iterator blist(level_bdry_boxes); blist; blist++)
                {
                    for (Box<NDIM>::Iterator b(blist() * patch_box); b; b++)
                    {
                        const hier::Index<NDIM>& i = b();
                        p_norm += (*p_data)(i) * (*wgt_data)(i);
                        vol += (*wgt_data)(i);
                    }
                }
            }
        }
        double sums[2] = { p_norm, vol };
        IBTK_MPI::sumReduction(sums, 2);
        p_norm = sums[0] / sums[1];
    }

    // Reset the values of P_src.
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        std::fill(d_P_src[ln].begin(), d_P_src[ln].end(), 0.0);
    }

    // Compute the mean pressure at the sources/sinks associated with each level
    // of the Cartesian grid.
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (d_n_src[ln] == 0) continue;
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        const IntVector<NDIM>& ratio = level->getRatio();
        const Pointer<CartesianGridGeometry<NDIM>> grid_geom = level->getGridGeometry();
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            const Box<NDIM>& patch_box = patch->getBox();
            const hier::Index<NDIM>& patch_lower = patch_box.lower();
            const Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch->getPatchGeometry();
            const double* const xLower = pgeom->getXLower();
            const double* const dx = pgeom->getDx();
            const Pointer<CellData<NDIM, double>> p_data = patch->getPatchData(p_data_idx);
            for (int n = 0; n < d_n_src[ln]; ++n)
            {
                // The source radius must be an integer multiple of the grid
                // spacing.
                std::array<double, NDIM> r;
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    r[d] = std::max(std::floor(d_r_src[ln][n] / dx[d] + 0.5), 2.0) * dx[d];
                }

                // Determine the approximate source stencil box.
                const hier::Index<NDIM> i_center = IndexUtilities::getCellIndex(d_X_src[ln][n], grid_geom, ratio);
                Box<NDIM> stencil_box(i_center, i_center);
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    stencil_box.grow(d, static_cast<int>(r[d] / dx[d]) + 1);
                }

                // Interpolate the pressure from the Cartesian grid.
                for (Box<NDIM>::Iterator b(patch_box * stencil_box); b; b++)
                {
                    const hier::Index<NDIM>& i = b();
                    double wgt = 1.0;
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        const double X_center = xLower[d] + dx[d] * (static_cast<double>(i(d) - patch_lower(d)) + 0.5);
                        wgt *= cos_kernel(X_center - d_X_src[ln][n][d], r[d]) * dx[d];
                    }
                    d_P_src[ln][n] += (*p_data)(i)*wgt;
                }
            }
        }
        IBTK_MPI::sumReduction(&d_P_src[ln][0], static_cast<int>(d_P_src[ln].size()));
        std::for_each(d_P_src[ln].begin(), d_P_src[ln].end(), [=](double& P) { P -= p_norm; });

        // Update the pressures stored by the Lagrangian source strategy.
        d_ib_source_fcn->setSourcePressures(d_P_src[ln], d_hierarchy, ln, data_time, d_l_data_manager);
    }
    return;
} // interpolatePressure

void
IBMethod::postprocessData()
{
    if (!d_post_processor) return;

    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const int u_current_idx =
        var_db->mapVariableAndContextToIndex(d_ib_solver->getVelocityVariable(), d_ib_solver->getCurrentContext());
    const int p_current_idx =
        var_db->mapVariableAndContextToIndex(d_ib_solver->getPressureVariable(), d_ib_solver->getCurrentContext());
    const int f_current_idx =
        var_db->mapVariableAndContextToIndex(d_ib_solver->getBodyForceVariable(), d_ib_solver->getCurrentContext());

    const double current_time = d_ib_solver->getIntegratorTime();
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    Pointer<CartesianGridGeometry<NDIM>> grid_geom = d_hierarchy->getGridGeometry();

    // Initialize data on each level of the patch hierarchy.
    std::vector<Pointer<LData>> X_data(finest_ln + 1);
    std::vector<Pointer<LData>> F_data(finest_ln + 1);
    std::vector<Pointer<LData>> U_data(finest_ln + 1);
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        X_data[ln] = d_l_data_manager->getLData(LDataManager::POSN_DATA_NAME, ln);
        U_data[ln] = d_l_data_manager->getLData(LDataManager::VEL_DATA_NAME, ln);
        F_data[ln] = d_l_data_manager->getLData("F", ln);
    }

    // Perform the user-defined post-processing.
    d_post_processor->postprocessData(u_current_idx,
                                      p_current_idx,
                                      f_current_idx,
                                      F_data,
                                      X_data,
                                      U_data,
                                      d_hierarchy,
                                      coarsest_ln,
                                      finest_ln,
                                      current_time,
                                      this);
    return;
} // postprocessData

void
IBMethod::initializePatchHierarchy(Pointer<PatchHierarchy<NDIM>> hierarchy,
                                   Pointer<GriddingAlgorithm<NDIM>> gridding_alg,
                                   int u_data_idx,
                                   const std::vector<Pointer<CoarsenSchedule<NDIM>>>& u_synch_scheds,
                                   const std::vector<Pointer<RefineSchedule<NDIM>>>& u_ghost_fill_scheds,
                                   int integrator_step,
                                   double init_data_time,
                                   bool initial_time)
{
    // Cache pointers to the patch hierarchy and gridding algorithm.
    d_hierarchy = hierarchy;
    d_gridding_alg = gridding_alg;

    // Lookup the range of hierarchy levels.
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();

    // Initialize various Lagrangian data objects.
    if (initial_time)
    {
        // Initialize the interpolated velocity field.
        std::vector<Pointer<LData>> X_data(finest_ln + 1);
        std::vector<Pointer<LData>> U_data(finest_ln + 1);
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
            X_data[ln] = d_l_data_manager->getLData(LDataManager::POSN_DATA_NAME, ln);
            U_data[ln] = d_l_data_manager->getLData(LDataManager::VEL_DATA_NAME, ln);
        }
        d_l_data_manager->interp(u_data_idx, U_data, X_data, u_synch_scheds, u_ghost_fill_scheds, init_data_time);
        resetAnchorPointValues(U_data, coarsest_ln, finest_ln);

        // Initialize source/sink data.
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            if (d_ib_source_fcn)
            {
                d_ib_source_fcn->initializeLevelData(d_hierarchy, ln, init_data_time, initial_time, d_l_data_manager);
                d_n_src[ln] = d_ib_source_fcn->getNumSources(d_hierarchy, ln, init_data_time, d_l_data_manager);
                d_X_src[ln].resize(d_n_src[ln], Point::Constant(std::numeric_limits<double>::quiet_NaN()));
                d_r_src[ln].resize(d_n_src[ln], std::numeric_limits<double>::quiet_NaN());
                d_P_src[ln].resize(d_n_src[ln], std::numeric_limits<double>::quiet_NaN());
                d_Q_src[ln].resize(d_n_src[ln], std::numeric_limits<double>::quiet_NaN());
                d_ib_source_fcn->getSourceLocations(
                    d_X_src[ln], d_r_src[ln], X_data[ln], d_hierarchy, ln, init_data_time, d_l_data_manager);
            }
        }
    }

    // Initialize the instrumentation data.
    d_instrument_panel->initializeHierarchyIndependentData(d_hierarchy, d_l_data_manager);
    if (d_instrument_panel->isInstrumented())
    {
        d_instrument_panel->initializeHierarchyDependentData(
            d_hierarchy, d_l_data_manager, integrator_step, init_data_time);
        if (d_total_flow_volume.empty())
        {
            d_total_flow_volume.resize(d_instrument_panel->getFlowValues().size(), 0.0);
        }
    }

    // Indicate that the force and source strategies need to be re-initialized.
    d_ib_force_fcn_needs_init = true;
    d_ib_source_fcn_needs_init = true;

    // Deallocate any previously allocated Jacobian data structures.
    if (d_force_jac)
    {
        PetscErrorCode ierr;
        ierr = MatDestroy(&d_force_jac);
        IBTK_CHKERRQ(ierr);
    }
    return;
} // initializePatchHierarchy

void
IBMethod::registerLoadBalancer(Pointer<LoadBalancer<NDIM>> load_balancer, int workload_data_idx)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(load_balancer);
#endif
    d_load_balancer = load_balancer;
    d_workload_idx = workload_data_idx;
    // Permit this function to call a deprecated function:
    IBTK_DISABLE_EXTRA_WARNINGS
    d_l_data_manager->registerLoadBalancer(load_balancer, workload_data_idx);
    IBTK_ENABLE_EXTRA_WARNINGS
    return;
} // registerLoadBalancer

void
IBMethod::addWorkloadEstimate(Pointer<PatchHierarchy<NDIM>> hierarchy, const int workload_data_idx)
{
    d_l_data_manager->addWorkloadEstimate(hierarchy, workload_data_idx);
    return;
} // addWorkloadEstimate

void
IBMethod::beginDataRedistribution(Pointer<PatchHierarchy<NDIM>> /*hierarchy*/,
                                  Pointer<GriddingAlgorithm<NDIM>> /*gridding_alg*/)
{
    d_l_data_manager->beginDataRedistribution();
    return;
} // beginDataRedistribution

void
IBMethod::endDataRedistribution(Pointer<PatchHierarchy<NDIM>> hierarchy,
                                Pointer<GriddingAlgorithm<NDIM>> /*gridding_alg*/)
{
    d_l_data_manager->endDataRedistribution();

    // Look up the re-distributed Lagrangian position data.
    std::vector<Pointer<LData>> X_data(hierarchy->getFinestLevelNumber() + 1);
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        X_data[ln] = d_l_data_manager->getLData(LDataManager::POSN_DATA_NAME, ln);
    }

    // Compute the set of local anchor points: nodes that are within a small fraction of the domain length of a
    // non-periodic physical boundary.
    static const double eps = 2.0 * std::sqrt(std::numeric_limits<double>::epsilon());
    Pointer<CartesianGridGeometry<NDIM>> grid_geom = hierarchy->getGridGeometry();
    const double* const grid_x_lower = grid_geom->getXLower();
    const double* const grid_x_upper = grid_geom->getXUpper();
    const IntVector<NDIM>& periodic_shift = grid_geom->getPeriodicShift();
    double anchor_distance[NDIM];
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        anchor_distance[d] = eps * (grid_x_upper[d] - grid_x_lower[d]);
    }
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        d_anchor_point_local_idxs[ln].clear();
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;

        const Pointer<LMesh> mesh = d_l_data_manager->getLMesh(ln);
        const std::vector<LNode*>& local_nodes = mesh->getLocalNodes();
        for (const auto& node_idx : local_nodes)
        {
            const IBAnchorPointSpec* const anchor_point_spec = node_idx->getNodeDataItem<IBAnchorPointSpec>();
            if (anchor_point_spec)
            {
                d_anchor_point_local_idxs[ln].insert(node_idx->getLocalPETScIndex());
            }
        }

        const boost::multi_array_ref<double, 2>& X_array = *(X_data[ln]->getLocalFormVecArray());
        for (int i = 0; i < static_cast<int>(X_data[ln]->getLocalNodeCount()); ++i)
        {
            for (int d = 0; d < NDIM; ++d)
            {
                if ((periodic_shift[d] == 0) && (X_array[i][d] <= grid_x_lower[d] + anchor_distance[d] ||
                                                 X_array[i][d] >= grid_x_upper[d] - anchor_distance[d]))
                {
                    d_anchor_point_local_idxs[ln].insert(i);
                    break;
                }
            }
        }
        X_data[ln]->restoreArrays();
    }

    // Indicate that the force and source strategies need to be re-initialized.
    d_ib_force_fcn_needs_init = true;
    d_ib_source_fcn_needs_init = true;
    return;
} // endDataRedistribution

void
IBMethod::initializeLevelData(Pointer<BasePatchHierarchy<NDIM>> hierarchy,
                              int level_number,
                              double init_data_time,
                              bool can_be_refined,
                              bool initial_time,
                              Pointer<BasePatchLevel<NDIM>> old_level,
                              bool allocate_data)
{
    const int finest_hier_level = hierarchy->getFinestLevelNumber();
    d_l_data_manager->setPatchHierarchy(hierarchy);
    d_l_data_manager->setPatchLevels(0, finest_hier_level);
    d_l_data_manager->initializeLevelData(
        hierarchy, level_number, init_data_time, can_be_refined, initial_time, old_level, allocate_data);
    if (initial_time && d_l_data_manager->levelContainsLagrangianData(level_number))
    {
        d_l_data_manager->createLData("F", level_number, NDIM, /*manage_data*/ true);
    }
    return;
} // initializeLevelData

void
IBMethod::resetHierarchyConfiguration(Pointer<BasePatchHierarchy<NDIM>> hierarchy, int coarsest_level, int finest_level)
{
    const int finest_hier_level = hierarchy->getFinestLevelNumber();
    d_l_data_manager->setPatchHierarchy(hierarchy);
    d_l_data_manager->setPatchLevels(0, finest_hier_level);
    d_l_data_manager->resetHierarchyConfiguration(hierarchy, coarsest_level, finest_level);

    // If we have added or removed a level, resize the anchor point vectors.
    d_anchor_point_local_idxs.clear();
    d_anchor_point_local_idxs.resize(finest_hier_level + 1);

    // If we have added or removed a level, resize the source/sink data vectors.
    d_X_src.resize(finest_hier_level + 1);
    d_r_src.resize(finest_hier_level + 1);
    d_P_src.resize(finest_hier_level + 1);
    d_Q_src.resize(finest_hier_level + 1);
    d_n_src.resize(finest_hier_level + 1, 0);
    return;
} // resetHierarchyConfiguration

void
IBMethod::applyGradientDetector(Pointer<BasePatchHierarchy<NDIM>> base_hierarchy,
                                int level_number,
                                double error_data_time,
                                int tag_index,
                                bool initial_time,
                                bool uses_richardson_extrapolation_too)
{
    Pointer<PatchHierarchy<NDIM>> hierarchy = base_hierarchy;
#if !defined(NDEBUG)
    TBOX_ASSERT(hierarchy);
    TBOX_ASSERT((level_number >= 0) && (level_number <= hierarchy->getFinestLevelNumber()));
    TBOX_ASSERT(hierarchy->getPatchLevel(level_number));
#endif
    Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(level_number);

    // Tag cells that contain Lagrangian nodes.
    d_l_data_manager->applyGradientDetector(
        hierarchy, level_number, error_data_time, tag_index, initial_time, uses_richardson_extrapolation_too);

    // Tag cells where the Cartesian source/sink strength is nonzero.
    if (d_ib_source_fcn && !initial_time && hierarchy->finerLevelExists(level_number))
    {
        Pointer<CartesianGridGeometry<NDIM>> grid_geom = hierarchy->getGridGeometry();
        if (!grid_geom->getDomainIsSingleBox()) TBOX_ERROR("physical domain must be a single box...\n");
        const double* const dx = grid_geom->getDx();

        const int finer_level_number = level_number + 1;
        Pointer<PatchLevel<NDIM>> finer_level = hierarchy->getPatchLevel(finer_level_number);
        const IntVector<NDIM>& finer_ratio = finer_level->getRatio();
        for (int n = 0; n < d_n_src[finer_level_number]; ++n)
        {
            std::array<double, NDIM> dx_finer;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                dx_finer[d] = dx[d] / static_cast<double>(finer_level->getRatio()(d));
            }

            // The source radius must be an integer multiple of the grid
            // spacing.
            std::array<double, NDIM> r;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                r[d] = std::max(std::floor(d_r_src[finer_level_number][n] / dx_finer[d] + 0.5), 2.0) * dx_finer[d];
            }

            // Determine the approximate source stencil box.
            const hier::Index<NDIM> i_center =
                IndexUtilities::getCellIndex(d_X_src[finer_level_number][n], grid_geom, finer_ratio);
            Box<NDIM> stencil_box(i_center, i_center);
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                stencil_box.grow(d, static_cast<int>(r[d] / dx_finer[d]) + 1);
            }
            const Box<NDIM> coarsened_stencil_box =
                Box<NDIM>::coarsen(stencil_box, finer_level->getRatioToCoarserLevel());
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                Pointer<CellData<NDIM, int>> tags_data = patch->getPatchData(tag_index);
                tags_data->fillAll(1, coarsened_stencil_box);
            }
        }
    }
    return;
} // applyGradientDetector

void
IBMethod::putToDatabase(Pointer<Database> db)
{
    db->putInteger("IB_METHOD_VERSION", IB_METHOD_VERSION);
    db->putString("d_interp_kernel_fcn", d_interp_kernel_fcn);
    db->putString("d_spread_kernel_fcn", d_spread_kernel_fcn);
    db->putIntegerArray("d_ghosts", d_ghosts, NDIM);
    const std::vector<std::string>& instrument_names = IBInstrumentationSpec::getInstrumentNames();
    if (!instrument_names.empty())
    {
        const int instrument_names_sz = static_cast<int>(instrument_names.size());
        db->putInteger("instrument_names_sz", instrument_names_sz);
        db->putStringArray("instrument_names", &instrument_names[0], instrument_names_sz);
    }
    const int d_total_flow_volume_sz = static_cast<int>(d_total_flow_volume.size());
    db->putInteger("d_total_flow_volume_sz", d_total_flow_volume_sz);
    if (!d_total_flow_volume.empty())
    {
        db->putDoubleArray("d_total_flow_volume", &d_total_flow_volume[0], d_total_flow_volume_sz);
    }
    const int finest_hier_level = d_hierarchy->getFinestLevelNumber();
    db->putInteger("finest_hier_level", finest_hier_level);
    db->putIntegerArray("d_n_src", &d_n_src[0], finest_hier_level + 1);
    for (int ln = 0; ln <= finest_hier_level; ++ln)
    {
        for (int n = 0; n < d_n_src[ln]; ++n)
        {
            const std::string id_string = std::to_string(ln) + "_" + std::to_string(n);
            db->putDoubleArray("d_X_src_" + id_string, &d_X_src[ln][n][0], NDIM);
            db->putDouble("d_r_src_" + id_string, d_r_src[ln][n]);
            db->putDouble("d_P_src_" + id_string, d_P_src[ln][n]);
            db->putDouble("d_Q_src_" + id_string, d_Q_src[ln][n]);
        }
    }
    db->putBool("d_normalize_source_strength", d_normalize_source_strength);
    return;
} // putToDatabase

double
IBMethod::convertTimeEnumToDouble(TimePoint time_pt)
{
    switch (time_pt)
    {
    case TimePoint::CURRENT_TIME:
        return d_current_time;
    case TimePoint::HALF_TIME:
        return d_half_time;
    case TimePoint::NEW_TIME:
        return d_new_time;
    default:
        return std::numeric_limits<double>::quiet_NaN();
    }
    return std::numeric_limits<double>::quiet_NaN();
}

void
IBMethod::getPositionData(std::vector<Pointer<LData>>** X_data, bool** X_needs_ghost_fill, TimePoint time_pt)
{
    double time = convertTimeEnumToDouble(time_pt);
    getPositionData(X_data, X_needs_ghost_fill, time);
}

void
IBMethod::getVelocityData(std::vector<Pointer<LData>>** U_data, TimePoint time_pt)
{
    double time = convertTimeEnumToDouble(time_pt);
    getVelocityData(U_data, time);
}

void
IBMethod::getForceData(std::vector<Pointer<LData>>** F_data, bool** F_needs_ghost_fill, TimePoint time_pt)
{
    double time = convertTimeEnumToDouble(time_pt);
    getForceData(F_data, F_needs_ghost_fill, time);
}

/////////////////////////////// PROTECTED ////////////////////////////////////

void
IBMethod::getPositionData(std::vector<Pointer<LData>>** X_data, bool** X_needs_ghost_fill, double data_time)
{
    if (IBTK::rel_equal_eps(data_time, d_current_time))
    {
        *X_data = &d_X_current_data;
        *X_needs_ghost_fill = &d_X_current_needs_ghost_fill;
    }
    else if (IBTK::rel_equal_eps(data_time, d_half_time))
    {
        *X_data = &d_X_half_data;
        *X_needs_ghost_fill = &d_X_half_needs_ghost_fill;
    }
    else if (IBTK::rel_equal_eps(data_time, d_new_time))
    {
        *X_data = &d_X_new_data;
        *X_needs_ghost_fill = &d_X_new_needs_ghost_fill;
    }
    return;
} // getPositionData

void
IBMethod::getLinearizedPositionData(std::vector<Pointer<LData>>** X_jac_data, bool** X_jac_needs_ghost_fill)
{
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        if (!d_X_jac_data[ln])
        {
            d_X_jac_data[ln] = d_l_data_manager->createLData("X_jac", ln, NDIM);
            d_X_jac_needs_ghost_fill = true;
        }
    }
    *X_jac_data = &d_X_jac_data;
    *X_jac_needs_ghost_fill = &d_X_jac_needs_ghost_fill;
    return;
} // getLinearizedPositionData

void
IBMethod::getLECouplingPositionData(std::vector<Pointer<LData>>** X_LE_data,
                                    bool** X_LE_needs_ghost_fill,
                                    double data_time)
{
    if (!d_use_fixed_coupling_ops)
    {
        getPositionData(X_LE_data, X_LE_needs_ghost_fill, data_time);
        return;
    }

    if (IBTK::rel_equal_eps(data_time, d_current_time))
    {
        *X_LE_data = &d_X_current_data;
        *X_LE_needs_ghost_fill = &d_X_current_needs_ghost_fill;
    }
    else if (IBTK::rel_equal_eps(data_time, d_half_time))
    {
        *X_LE_data = &d_X_LE_half_data;
        *X_LE_needs_ghost_fill = &d_X_LE_half_needs_ghost_fill;
    }
    else if (IBTK::rel_equal_eps(data_time, d_new_time))
    {
        *X_LE_data = &d_X_LE_new_data;
        *X_LE_needs_ghost_fill = &d_X_LE_new_needs_ghost_fill;
    }
    return;
} // getLECouplingPositionData

void
IBMethod::getVelocityData(std::vector<Pointer<LData>>** U_data, double data_time)
{
    if (IBTK::rel_equal_eps(data_time, d_current_time))
    {
        *U_data = &d_U_current_data;
    }
    else if (IBTK::rel_equal_eps(data_time, d_half_time))
    {
        *U_data = &d_U_half_data;
    }
    else if (IBTK::rel_equal_eps(data_time, d_new_time))
    {
        *U_data = &d_U_new_data;
    }
    return;
} // getVelocityData

void
IBMethod::getLinearizedVelocityData(std::vector<Pointer<LData>>** U_jac_data)
{
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        if (!d_U_jac_data[ln])
        {
            d_U_jac_data[ln] = d_l_data_manager->createLData("U_jac", ln, NDIM);
        }
    }
    *U_jac_data = &d_U_jac_data;
    return;
} // getLinearizedVelocityData

void
IBMethod::getForceData(std::vector<Pointer<LData>>** F_data, bool** F_needs_ghost_fill, double data_time)
{
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    if (IBTK::rel_equal_eps(data_time, d_current_time))
    {
        *F_data = &d_F_current_data;
        *F_needs_ghost_fill = &d_F_current_needs_ghost_fill;
    }
    else if (IBTK::rel_equal_eps(data_time, d_half_time))
    {
        *F_data = &d_F_half_data;
        *F_needs_ghost_fill = &d_F_half_needs_ghost_fill;
    }
    else if (IBTK::rel_equal_eps(data_time, d_new_time))
    {
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
            if (!d_F_new_data[ln]) d_F_new_data[ln] = d_l_data_manager->createLData("F_new", ln, NDIM);
        }
        *F_data = &d_F_new_data;
        *F_needs_ghost_fill = &d_F_new_needs_ghost_fill;
    }
    return;
} // getForceData

void
IBMethod::getLinearizedForceData(std::vector<Pointer<LData>>** F_jac_data, bool** F_jac_needs_ghost_fill)
{
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        if (!d_F_jac_data[ln])
        {
            d_F_jac_data[ln] = d_l_data_manager->createLData("F_jac", ln, NDIM);
            d_F_jac_needs_ghost_fill = true;
        }
    }
    *F_jac_data = &d_F_jac_data;
    *F_jac_needs_ghost_fill = &d_F_jac_needs_ghost_fill;
    return;
} // getLinearizedForceData

void
IBMethod::reinitMidpointData(const std::vector<Pointer<LData>>& current_data,
                             const std::vector<Pointer<LData>>& new_data,
                             const std::vector<Pointer<LData>>& half_data)
{
    int ierr;
    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        ierr = VecAXPBYPCZ(half_data[ln]->getVec(), 0.5, 0.5, 0.0, current_data[ln]->getVec(), new_data[ln]->getVec());
        IBTK_CHKERRQ(ierr);
    }
    return;
} // reinitMidpointData

void
IBMethod::resetAnchorPointValues(std::vector<Pointer<LData>> U_data, const int coarsest_ln, const int finest_ln)
{
    PetscErrorCode ierr;
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        const int depth = U_data[ln]->getDepth();
#if !defined(NDEBUG)
        TBOX_ASSERT(depth == NDIM);
#endif
        Vec U_vec = U_data[ln]->getVec();
        double* U_arr;
        ierr = VecGetArray(U_vec, &U_arr);
        IBTK_CHKERRQ(ierr);
        for (const auto& idx : d_anchor_point_local_idxs[ln])
        {
            for (int d = 0; d < depth; ++d)
            {
                U_arr[depth * idx + d] = 0.0;
            }
        }
        ierr = VecRestoreArray(U_vec, &U_arr);
        IBTK_CHKERRQ(ierr);
    }
    return;
} // resetAnchorPointValues

/////////////////////////////// PRIVATE //////////////////////////////////////

void
IBMethod::resetLagrangianForceFunction(const double init_data_time, const bool initial_time)
{
    if (!d_ib_force_fcn) return;
    for (int ln = 0; ln <= d_hierarchy->getFinestLevelNumber(); ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        d_ib_force_fcn->initializeLevelData(d_hierarchy, ln, init_data_time, initial_time, d_l_data_manager);
    }
    return;
} // resetLagrangianForceFunction

void
IBMethod::resetLagrangianSourceFunction(const double init_data_time, const bool initial_time)
{
    if (!d_ib_source_fcn) return;
    for (int ln = 0; ln <= d_hierarchy->getFinestLevelNumber(); ++ln)
    {
        if (!d_l_data_manager->levelContainsLagrangianData(ln)) continue;
        d_ib_source_fcn->initializeLevelData(d_hierarchy, ln, init_data_time, initial_time, d_l_data_manager);
    }
    return;
} // resetLagrangianSourceFunction

void
IBMethod::updateIBInstrumentationData(const int timestep_num, const double data_time)
{
    if (!d_instrument_panel->isInstrumented()) return;

    const int coarsest_ln = 0;
    const int finest_ln = d_hierarchy->getFinestLevelNumber();

    // Compute the positions of the flow meter nets.
    d_instrument_panel->initializeHierarchyDependentData(d_hierarchy, d_l_data_manager, timestep_num, data_time);

    // Compute the flow rates and pressures.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const int u_scratch_idx =
        var_db->mapVariableAndContextToIndex(d_ib_solver->getVelocityVariable(), d_ib_solver->getScratchContext());
    const int p_scratch_idx =
        var_db->mapVariableAndContextToIndex(d_ib_solver->getPressureVariable(), d_ib_solver->getScratchContext());

    std::vector<bool> deallocate_u_scratch_data(finest_ln + 1, false);
    std::vector<bool> deallocate_p_scratch_data(finest_ln + 1, false);
    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        if (!level->checkAllocated(u_scratch_idx))
        {
            deallocate_u_scratch_data[ln] = true;
            level->allocatePatchData(u_scratch_idx, data_time);
        }
        if (!level->checkAllocated(p_scratch_idx))
        {
            deallocate_p_scratch_data[ln] = true;
            level->allocatePatchData(p_scratch_idx, data_time);
        }
        getGhostfillRefineSchedules(d_ib_solver->getName() + "::INSTRUMENTATION_DATA_FILL")[ln]->fillData(data_time);
    }

    d_instrument_panel->readInstrumentData(
        u_scratch_idx, p_scratch_idx, d_hierarchy, d_l_data_manager, timestep_num, data_time);

    for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = d_hierarchy->getPatchLevel(ln);
        if (deallocate_u_scratch_data[ln]) level->deallocatePatchData(u_scratch_idx);
        if (deallocate_p_scratch_data[ln]) level->deallocatePatchData(p_scratch_idx);
    }
    return;
} // updateIBInstrumentationData

void
IBMethod::getFromInput(Pointer<Database> db, bool is_from_restart)
{
    if (!is_from_restart)
    {
        if (db->isString("interp_kernel_fcn") && db->isString("spread_kernel_fcn"))
        {
            d_interp_kernel_fcn = db->getString("interp_kernel_fcn");
            d_spread_kernel_fcn = db->getString("spread_kernel_fcn");
        }
        if (db->isString("interp_delta_fcn") && db->isString("spread_delta_fcn"))
        {
            d_interp_kernel_fcn = db->getString("interp_delta_fcn");
            d_spread_kernel_fcn = db->getString("spread_delta_fcn");
        }
        else if (db->keyExists("delta_fcn"))
        {
            d_interp_kernel_fcn = db->getString("delta_fcn");
            d_spread_kernel_fcn = db->getString("delta_fcn");
        }
        else if (db->keyExists("kernel_fcn"))
        {
            d_interp_kernel_fcn = db->getString("kernel_fcn");
            d_spread_kernel_fcn = db->getString("kernel_fcn");
        }
        else if (db->keyExists("IB_delta_fcn"))
        {
            d_interp_kernel_fcn = db->getString("IB_delta_fcn");
            d_spread_kernel_fcn = db->getString("IB_delta_fcn");
        }
        else if (db->keyExists("IB_kernel_fcn"))
        {
            d_interp_kernel_fcn = db->getString("IB_kernel_fcn");
            d_spread_kernel_fcn = db->getString("IB_kernel_fcn");
        }

        if (db->isInteger("min_ghost_cell_width"))
        {
            d_ghosts = db->getInteger("min_ghost_cell_width");
        }
        else if (db->isDouble("min_ghost_cell_width"))
        {
            d_ghosts = static_cast<int>(std::ceil(db->getDouble("min_ghost_cell_width")));
        }

        if (db->isBool("normalize_source_strength"))
            d_normalize_source_strength = db->getBool("normalize_source_strength");
    }
    TBOX_ASSERT(LEInteractor::isKnownKernel(d_interp_kernel_fcn));
    TBOX_ASSERT(LEInteractor::isKnownKernel(d_spread_kernel_fcn));
    if (db->keyExists("error_if_points_leave_domain"))
        d_error_if_points_leave_domain = db->getBool("error_if_points_leave_domain");
    if (db->keyExists("force_jac_mffd")) d_force_jac_mffd = db->getBool("force_jac_mffd");
    if (db->keyExists("do_log"))
        d_do_log = db->getBool("do_log");
    else if (db->keyExists("enable_logging"))
        d_do_log = db->getBool("enable_logging");
    return;
} // getFromInput

void
IBMethod::getFromRestart()
{
    Pointer<Database> restart_db = RestartManager::getManager()->getRootDatabase();
    Pointer<Database> db;
    if (restart_db->isDatabase(d_object_name))
    {
        db = restart_db->getDatabase(d_object_name);
    }
    else
    {
        TBOX_ERROR(d_object_name << ":  Restart database corresponding to " << d_object_name
                                 << " not found in restart file." << std::endl);
    }
    int ver = db->getInteger("IB_METHOD_VERSION");
    if (ver != IB_METHOD_VERSION)
    {
        TBOX_ERROR(d_object_name << ":  Restart file version different than class version." << std::endl);
    }
    if (db->keyExists("d_interp_kernel_fcn"))
        d_interp_kernel_fcn = db->getString("d_interp_kernel_fcn");
    else if (db->keyExists("d_interp_delta_fcn"))
        d_interp_kernel_fcn = db->getString("d_interp_delta_fcn");
    if (db->keyExists("d_spread_kernel_fcn"))
        d_spread_kernel_fcn = db->getString("d_spread_kernel_fcn");
    else if (db->keyExists("d_spread_delta_fcn"))
        d_spread_kernel_fcn = db->getString("d_spread_delta_fcn");
    TBOX_ASSERT(LEInteractor::isKnownKernel(d_interp_kernel_fcn));
    TBOX_ASSERT(LEInteractor::isKnownKernel(d_spread_kernel_fcn));
    db->getIntegerArray("d_ghosts", d_ghosts, NDIM);
    if (db->keyExists("instrument_names"))
    {
        const int sz = db->getInteger("instrument_names_sz");
        std::vector<std::string> instrument_names(sz);
        db->getStringArray("instrument_names", &instrument_names[0], sz);
        IBInstrumentationSpec::setInstrumentNames(instrument_names);
    }
    const int total_flow_volume_sz = db->getInteger("d_total_flow_volume_sz");
    d_total_flow_volume.resize(total_flow_volume_sz, std::numeric_limits<double>::quiet_NaN());
    if (!d_total_flow_volume.empty())
    {
        db->getDoubleArray(
            "d_total_flow_volume", &d_total_flow_volume[0], static_cast<int>(d_total_flow_volume.size()));
    }
    const int finest_hier_level = db->getInteger("finest_hier_level");
    d_X_src.resize(finest_hier_level + 1);
    d_r_src.resize(finest_hier_level + 1);
    d_P_src.resize(finest_hier_level + 1);
    d_Q_src.resize(finest_hier_level + 1);
    d_n_src.resize(finest_hier_level + 1, 0);
    db->getIntegerArray("d_n_src", &d_n_src[0], finest_hier_level + 1);
    for (int ln = 0; ln <= finest_hier_level; ++ln)
    {
        d_X_src[ln].resize(d_n_src[ln], Point::Constant(std::numeric_limits<double>::quiet_NaN()));
        d_r_src[ln].resize(d_n_src[ln], std::numeric_limits<double>::quiet_NaN());
        d_P_src[ln].resize(d_n_src[ln], std::numeric_limits<double>::quiet_NaN());
        d_Q_src[ln].resize(d_n_src[ln], std::numeric_limits<double>::quiet_NaN());
        for (int n = 0; n < d_n_src[ln]; ++n)
        {
            const std::string id_string = std::to_string(ln) + "_" + std::to_string(n);
            db->getDoubleArray("d_X_src_" + id_string, &d_X_src[ln][n][0], NDIM);
            d_r_src[ln][n] = db->getDouble("d_r_src_" + id_string);
            d_P_src[ln][n] = db->getDouble("d_P_src_" + id_string);
            d_Q_src[ln][n] = db->getDouble("d_Q_src_" + id_string);
        }
    }
    d_normalize_source_strength = db->getBool("d_normalize_source_strength");
    return;
} // getFromRestart

PetscErrorCode
IBMethod::computeForce_SAMRAI(void* ctx, Vec X, Vec F)
{
    PetscErrorCode ierr;
    auto ib_method_ops = static_cast<IBMethod*>(ctx);
    ierr = ib_method_ops->computeForce(X, F);
    CHKERRQ(ierr);
    return ierr;
} // computeForce_SAMRAI

PetscErrorCode
IBMethod::computeForce(Vec X, Vec F)
{
    PetscErrorCode ierr;
    std::vector<Pointer<LData>>*F_data, *X_data;
    bool *F_needs_ghost_fill, *X_needs_ghost_fill;
    getForceData(&F_data, &F_needs_ghost_fill, d_force_jac_data_time);
    getPositionData(&X_data, &X_needs_ghost_fill, d_force_jac_data_time);
    const int level_num = d_hierarchy->getFinestLevelNumber();
    ierr = VecSwap(X, (*X_data)[level_num]->getVec());
    CHKERRQ(ierr);
    ierr = VecSwap(F, (*F_data)[level_num]->getVec());
    CHKERRQ(ierr);
    computeLagrangianForce(d_force_jac_data_time);
    ierr = VecSwap(X, (*X_data)[level_num]->getVec());
    CHKERRQ(ierr);
    ierr = VecSwap(F, (*F_data)[level_num]->getVec());
    CHKERRQ(ierr);
    return ierr;
} // computeForce

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
