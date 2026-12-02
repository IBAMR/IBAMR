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

#include <ibamr/FEMechanicsBase.h>
#include <ibamr/ibamr_enums.h>
#include <ibamr/ibamr_utilities.h>

#include <ibtk/FEDataInterpolation.h>
#include <ibtk/FEDataManager.h>
#include <ibtk/FEMappingCache.h>
#include <ibtk/FEProjector.h>
#include <ibtk/IBTK_CHKERRQ.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/LibMeshSystemVectors.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/libmesh_utilities.h>

#include <tbox/RestartManager.h>

#include <libmesh/boundary_info.h>
#include <libmesh/compare_types.h>
#include <libmesh/dense_matrix.h>
#include <libmesh/dense_vector.h>
#include <libmesh/dof_map.h>
#include <libmesh/edge.h>
#include <libmesh/elem.h>
#include <libmesh/enum_elem_type.h>
#include <libmesh/enum_fe_family.h>
#include <libmesh/enum_order.h>
#include <libmesh/enum_parallel_type.h>
#include <libmesh/enum_quadrature_type.h>
#include <libmesh/enum_xdr_mode.h>
#include <libmesh/equation_systems.h>
#include <libmesh/explicit_system.h>
#include <libmesh/face.h>
#include <libmesh/fe_base.h>
#include <libmesh/fe_type.h>
#include <libmesh/fem_context.h>
#include <libmesh/id_types.h>
#include <libmesh/libmesh_common.h>
#include <libmesh/libmesh_config.h>
#include <libmesh/linear_implicit_system.h>
#include <libmesh/mesh_base.h>
#include <libmesh/node.h>
#include <libmesh/numeric_vector.h>
#include <libmesh/parameters.h>
#include <libmesh/petsc_vector.h>
#include <libmesh/point.h>
#include <libmesh/quadrature.h>
#include <libmesh/quadrature_gauss.h>
#include <libmesh/sparse_matrix.h>
#include <libmesh/string_to_enum.h>
#include <libmesh/system.h>
#include <libmesh/tensor_value.h>
#include <libmesh/type_tensor.h>
#include <libmesh/type_vector.h>
#include <libmesh/variant_filter_iterator.h>
#include <libmesh/vector_value.h>

#include <utility>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// Version of FEMechanicsBase restart file data.
const int FE_MECHANICS_BASE_VERSION = 2;

static Timer* t_assemble_interior_force_density_rhs;

inline boundary_id_type
get_dirichlet_bdry_ids(const std::vector<boundary_id_type>& bdry_ids)
{
    boundary_id_type dirichlet_bdry_ids = 0;
    for (const auto& bdry_id : bdry_ids)
    {
        if (bdry_id == FEDataManager::ZERO_DISPLACEMENT_X_BDRY_ID ||
            bdry_id == FEDataManager::ZERO_DISPLACEMENT_Y_BDRY_ID ||
            bdry_id == FEDataManager::ZERO_DISPLACEMENT_Z_BDRY_ID ||
            bdry_id == FEDataManager::ZERO_DISPLACEMENT_XY_BDRY_ID ||
            bdry_id == FEDataManager::ZERO_DISPLACEMENT_XZ_BDRY_ID ||
            bdry_id == FEDataManager::ZERO_DISPLACEMENT_YZ_BDRY_ID ||
            bdry_id == FEDataManager::ZERO_DISPLACEMENT_XYZ_BDRY_ID)
        {
            dirichlet_bdry_ids |= bdry_id;
        }
    }
    return dirichlet_bdry_ids;
}

inline bool
is_physical_bdry(const Elem* elem,
                 const unsigned short int side,
                 const BoundaryInfo& boundary_info,
                 const DofMap& dof_map)
{
    std::vector<boundary_id_type> bdry_ids;
    boundary_info.boundary_ids(elem, side, bdry_ids);
    bool at_physical_bdry = !elem->neighbor_ptr(side);
    for (const auto& bdry_id : bdry_ids)
    {
        if (dof_map.is_periodic_boundary(bdry_id)) at_physical_bdry = false;
    }
    return at_physical_bdry;
}

inline bool
is_dirichlet_bdry(const Elem* elem,
                  const unsigned short int side,
                  const BoundaryInfo& boundary_info,
                  const DofMap& dof_map)
{
    if (!is_physical_bdry(elem, side, boundary_info, dof_map)) return false;
    std::vector<boundary_id_type> bdry_ids;
    boundary_info.boundary_ids(elem, side, bdry_ids);
    return get_dirichlet_bdry_ids(bdry_ids) != 0;
}

inline void
get_FF(libMesh::TensorValue<double>& FF,
       const std::vector<VectorValue<double>>& grad_x_data,
       const unsigned int dim = NDIM)
{
    FF.zero();
    for (unsigned int i = 0; i < dim; ++i)
    {
        for (unsigned int j = 0; j < dim; ++j)
        {
            FF(i, j) = grad_x_data[i](j);
        }
    }
    for (unsigned int i = dim; i < LIBMESH_DIM; ++i)
    {
        FF(i, i) = 1.0;
    }
}

inline void
get_x_and_FF(libMesh::VectorValue<double>& x,
             libMesh::TensorValue<double>& FF,
             const std::vector<double>& x_data,
             const std::vector<VectorValue<double>>& grad_x_data,
             const unsigned int dim = NDIM)
{
    x.zero();
    FF.zero();
    for (unsigned int i = 0; i < dim; ++i)
    {
        x(i) = x_data[i];
        for (unsigned int j = 0; j < dim; ++j)
        {
            FF(i, j) = grad_x_data[i](j);
        }
    }
    for (unsigned int i = dim; i < LIBMESH_DIM; ++i)
    {
        FF(i, i) = 1.0;
    }
}

inline void
get_Grad_U(libMesh::TensorValue<double>& Grad_U,
           const std::vector<VectorValue<double>>& grad_U_data,
           const unsigned int dim = NDIM)
{
    Grad_U.zero();
    for (unsigned int i = 0; i < dim; ++i)
    {
        for (unsigned int j = 0; j < dim; ++j)
        {
            Grad_U(i, j) = grad_U_data[i](j);
        }
    }
}
} // namespace

#define COORDS_SYSTEM_NAME_VAL "IB coordinates system"
#define COORD_MAPPING_SYSTEM_NAME_VAL "IB coordinate mapping system"
#define FORCE_SYSTEM_NAME_VAL "IB force system"
#define PRESSURE_SYSTEM_NAME_VAL "IB pressure system"
#define VELOCITY_SYSTEM_NAME_VAL "IB velocity system"

// Suppress warnings so that we can cleanly define these deprecated variables
IBTK_DISABLE_EXTRA_WARNINGS
const std::string FEMechanicsBase::COORDS_SYSTEM_NAME = COORDS_SYSTEM_NAME_VAL;
const std::string FEMechanicsBase::COORD_MAPPING_SYSTEM_NAME = COORD_MAPPING_SYSTEM_NAME_VAL;
const std::string FEMechanicsBase::FORCE_SYSTEM_NAME = FORCE_SYSTEM_NAME_VAL;
const std::string FEMechanicsBase::PRESSURE_SYSTEM_NAME = PRESSURE_SYSTEM_NAME_VAL;
const std::string FEMechanicsBase::VELOCITY_SYSTEM_NAME = VELOCITY_SYSTEM_NAME_VAL;
IBTK_ENABLE_EXTRA_WARNINGS

/////////////////////////////// PUBLIC ///////////////////////////////////////

FEMechanicsBase::FEMechanicsBase(const std::string& object_name,
                                 const Pointer<Database>& input_db,
                                 MeshBase* mesh,
                                 bool register_for_restart,
                                 const std::string& restart_read_dirname,
                                 unsigned int restart_restore_number)
    : d_current_coordinates_system_name(COORDS_SYSTEM_NAME_VAL),
      d_displacement_system_name(COORD_MAPPING_SYSTEM_NAME_VAL),
      d_force_system_name(FORCE_SYSTEM_NAME_VAL),
      d_pressure_system_name(PRESSURE_SYSTEM_NAME_VAL),
      d_velocity_system_name(VELOCITY_SYSTEM_NAME_VAL)
{
    commonConstructor(
        object_name, input_db, { mesh }, register_for_restart, restart_read_dirname, restart_restore_number);
}

FEMechanicsBase::FEMechanicsBase(const std::string& object_name,
                                 const Pointer<Database>& input_db,
                                 const std::vector<MeshBase*>& meshes,
                                 bool register_for_restart,
                                 const std::string& restart_read_dirname,
                                 unsigned int restart_restore_number)
    : d_current_coordinates_system_name(COORDS_SYSTEM_NAME_VAL),
      d_displacement_system_name(COORD_MAPPING_SYSTEM_NAME_VAL),
      d_force_system_name(FORCE_SYSTEM_NAME_VAL),
      d_pressure_system_name(PRESSURE_SYSTEM_NAME_VAL),
      d_velocity_system_name(VELOCITY_SYSTEM_NAME_VAL)
{
    commonConstructor(
        object_name, input_db, meshes, register_for_restart, restart_read_dirname, restart_restore_number);
}

FEMechanicsBase::~FEMechanicsBase()
{
    if (d_registered_for_restart)
    {
        RestartManager::getManager()->unregisterRestartItem(d_object_name);
        d_registered_for_restart = false;
    }
}

libMesh::EquationSystems*
FEMechanicsBase::getEquationSystems(const unsigned int part) const
{
    TBOX_ASSERT(d_fe_equation_systems_initialized);
    TBOX_ASSERT(part < d_meshes.size());
    return d_equation_systems[part].get();
}

std::shared_ptr<FEData>
FEMechanicsBase::getFEData(const unsigned int part) const
{
    TBOX_ASSERT(d_fe_equation_systems_initialized);
    TBOX_ASSERT(part < d_meshes.size());
    return d_fe_data[part];
}

void
FEMechanicsBase::registerInitialCoordinateMappingFunction(const CoordinateMappingFcnData& data, const unsigned int part)
{
    TBOX_ASSERT(part < d_meshes.size());
    d_coordinate_mapping_fcn_data[part] = data;
}

FEMechanicsBase::CoordinateMappingFcnData
FEMechanicsBase::getInitialCoordinateMappingFunction(unsigned int part) const
{
    TBOX_ASSERT(part < d_meshes.size());
    return d_coordinate_mapping_fcn_data[part];
}

void
FEMechanicsBase::registerInitialVelocityFunction(const InitialVelocityFcnData& data, const unsigned int part)
{
    TBOX_ASSERT(part < d_meshes.size());
    d_initial_velocity_fcn_data[part] = data;
}

FEMechanicsBase::InitialVelocityFcnData
FEMechanicsBase::getInitialVelocityFunction(unsigned int part) const
{
    TBOX_ASSERT(part < d_meshes.size());
    return d_initial_velocity_fcn_data[part];
}

void
FEMechanicsBase::registerPK1StressFunction(const PK1StressFcnData& data, const unsigned int part)
{
    TBOX_ASSERT(part < d_meshes.size());
    const bool has_qp_fields = (data.n_qp_values > 0 || data.qp_data_fcn != nullptr ||
                                data.qp_data_update_fcn != nullptr || data.qp_data_init_fcn != nullptr);
    if (has_qp_fields)
    {
        if (d_fe_equation_systems_initialized)
        {
            TBOX_ERROR(d_object_name << "::registerPK1StressFunction():\n"
                                     << "  stateful PK1 stress functions cannot be registered after FE\n"
                                     << "  EquationSystems have been initialized.\n");
        }
        if (data.fcn != nullptr)
        {
            TBOX_ERROR(d_object_name << "::registerPK1StressFunction():\n"
                                     << "  stateless fcn and quadrature-point stateful callbacks are mutually\n"
                                     << "  exclusive.\n");
        }
        if (data.n_qp_values == 0 || data.qp_data_fcn == nullptr || data.qp_data_update_fcn == nullptr)
        {
            TBOX_ERROR(d_object_name << "::registerPK1StressFunction():\n"
                                     << "  stateful PK1 stress registration requires n_qp_values > 0,\n"
                                     << "  qp_data_fcn != nullptr, and qp_data_update_fcn != nullptr.\n");
        }
        if (data.quad_type == INVALID_Q_RULE || data.quad_order == INVALID_ORDER)
        {
            TBOX_ERROR(d_object_name << "::registerPK1StressFunction():\n"
                                     << "  stateful PK1 stress registration requires an explicit fixed\n"
                                     << "  quad_type != INVALID_Q_RULE and quad_order != INVALID_ORDER.\n");
        }
    }

    d_PK1_stress_fcn_data[part].push_back(data);
    if (data.quad_type == INVALID_Q_RULE)
    {
        d_PK1_stress_fcn_data[part].back().quad_type = d_default_quad_type_stress[part];
    }
    if (data.quad_order == INVALID_ORDER)
    {
        d_PK1_stress_fcn_data[part].back().quad_order = d_default_quad_order_stress[part];
    }
}

std::vector<FEMechanicsBase::PK1StressFcnData>
FEMechanicsBase::getPK1StressFunction(unsigned int part) const
{
    TBOX_ASSERT(part < d_meshes.size());
    return d_PK1_stress_fcn_data[part];
}

void
FEMechanicsBase::registerLagBodyForceFunction(const LagBodyForceFcnData& data, const unsigned int part)
{
    TBOX_ASSERT(part < d_meshes.size());
    d_lag_body_force_fcn_data[part] = data;
}

FEMechanicsBase::LagBodyForceFcnData
FEMechanicsBase::getLagBodyForceFunction(unsigned int part) const
{
    TBOX_ASSERT(part < d_meshes.size());
    return d_lag_body_force_fcn_data[part];
}

void
FEMechanicsBase::registerLagSurfacePressureFunction(const LagSurfacePressureFcnData& data, const unsigned int part)
{
    TBOX_ASSERT(part < d_meshes.size());
    d_lag_surface_pressure_fcn_data[part] = data;
}

FEMechanicsBase::LagSurfacePressureFcnData
FEMechanicsBase::getLagSurfacePressureFunction(unsigned int part) const
{
    TBOX_ASSERT(part < d_meshes.size());
    return d_lag_surface_pressure_fcn_data[part];
}

void
FEMechanicsBase::registerLagSurfaceForceFunction(const LagSurfaceForceFcnData& data, const unsigned int part)
{
    TBOX_ASSERT(part < d_meshes.size());
    d_lag_surface_force_fcn_data[part] = data;
}

FEMechanicsBase::LagSurfaceForceFcnData
FEMechanicsBase::getLagSurfaceForceFunction(unsigned int part) const
{
    TBOX_ASSERT(part < d_meshes.size());
    return d_lag_surface_force_fcn_data[part];
}

void
FEMechanicsBase::registerStaticPressurePart(PressureProjectionType projection_type,
                                            VolumetricEnergyDerivativeFcn dU_dJ_fcn,
                                            unsigned int part)
{
    TBOX_ASSERT(d_fe_equation_systems_initialized);
    TBOX_ASSERT(part < d_meshes.size());
    TBOX_ASSERT(!d_dynamic_pressure_part[part]);
    if (d_static_pressure_part[part]) return;
    d_has_static_pressure_parts = true;
    d_static_pressure_part[part] = true;
    auto& P_system = d_equation_systems[part]->add_system<ExplicitSystem>(getPressureSystemName());
    // This system has a single variable so we don't need to also specify diagonal coupling
    P_system.add_variable("P", d_fe_order_pressure[part], d_fe_family_pressure[part]);
    // Setup cached system vectors at restart.
    const bool from_restart = RestartManager::getManager()->isFromRestart();
    IBTK::setup_system_vectors(d_equation_systems[part].get(),
                               { getPressureSystemName() },
                               { "current", "half", "new", "tmp", "RHS Vector" },
                               from_restart);
    // Keep track of method parameters.
    d_static_pressure_proj_type[part] = projection_type;
    d_static_pressure_dU_dJ_fcn[part] = dU_dJ_fcn;
}

void
FEMechanicsBase::registerDynamicPressurePart(PressureProjectionType projection_type,
                                             VolumetricEnergyDerivativeFcn d2U_dJ2_fcn,
                                             unsigned int part)
{
    TBOX_ASSERT(d_fe_equation_systems_initialized);
    TBOX_ASSERT(part < d_meshes.size());
    TBOX_ASSERT(!d_static_pressure_part[part]);
    if (d_dynamic_pressure_part[part]) return;
    d_has_dynamic_pressure_parts = true;
    d_dynamic_pressure_part[part] = true;
    auto& P_system = d_equation_systems[part]->add_system<ExplicitSystem>(getPressureSystemName());
    // This system has a single variable so we don't need to also specify diagonal coupling
    P_system.add_variable("P", d_fe_order_pressure[part], d_fe_family_pressure[part]);
    // Setup cached system vectors at restart.
    const bool from_restart = RestartManager::getManager()->isFromRestart();
    IBTK::setup_system_vectors(d_equation_systems[part].get(),
                               { getPressureSystemName() },
                               { "current", "half", "new", "tmp", "RHS Vector" },
                               from_restart);
    // Keep track of method parameters.
    d_dynamic_pressure_proj_type[part] = projection_type;
    d_dynamic_pressure_d2U_dJ2_fcn[part] = d2U_dJ2_fcn;
}

void
FEMechanicsBase::preprocessIntegrateData(double current_time, double new_time, int /*num_cycles*/)
{
    // Keep track of the current time step interval.
    d_current_time = current_time;
    d_new_time = new_time;
    d_half_time = current_time + 0.5 * (new_time - current_time);
}

void
FEMechanicsBase::postprocessIntegrateData(double /*current_time*/, double /*new_time*/, int /*num_cycles*/)
{
    // Reset the current time step interval.
    d_current_time = std::numeric_limits<double>::quiet_NaN();
    d_new_time = std::numeric_limits<double>::quiet_NaN();
    d_half_time = std::numeric_limits<double>::quiet_NaN();

    // Update the coordinate mapping dX = X - s.
    for (unsigned part = 0; part < d_meshes.size(); ++part)
    {
        updateCoordinateMapping(part);
    }
}

void
FEMechanicsBase::initializeFEEquationSystems()
{
    if (d_fe_equation_systems_initialized) return;

    // Set up the coupling matrix that will be used by each system.
    d_diagonal_system_coupling.resize(NDIM);
    for (unsigned int i = 0; i < NDIM; ++i)
        for (unsigned int j = 0; j < NDIM; ++j) d_diagonal_system_coupling(i, j) = i == j ? 1 : 0;

    doInitializeFEEquationSystems();
    d_fe_equation_systems_initialized = true;
}

void
FEMechanicsBase::initializeFEData()
{
    if (d_fe_data_initialized) return;

    initializeFEEquationSystems();
    doInitializeFEData(RestartManager::getManager()->isFromRestart());
    d_fe_data_initialized = true;
}

void
FEMechanicsBase::reinitializeFEData()
{
    TBOX_ASSERT(d_fe_data_initialized);
    doInitializeFEData(true);
}

void
FEMechanicsBase::putToDatabase(Pointer<Database> db)
{
    db->putInteger("FE_MECHANICS_BASE_VERSION", FE_MECHANICS_BASE_VERSION);
    db->putBool("d_use_consistent_mass_matrix", d_use_consistent_mass_matrix);
    db->putString("d_libmesh_partitioner_type", enum_to_string<LibmeshPartitionerType>(d_libmesh_partitioner_type));
}

void
FEMechanicsBase::writeFEDataToRestartFile(const std::string& restart_dump_dirname, unsigned int time_step_number)
{
    for (unsigned int part = 0; part < d_meshes.size(); ++part)
    {
        const std::string file_name =
            getLibMeshRestartFileName(restart_dump_dirname, time_step_number, part, d_libmesh_restart_file_extension);
        const XdrMODE xdr_mode = (d_libmesh_restart_file_extension == "xdr" ? ENCODE : WRITE);
        const int write_mode = EquationSystems::WRITE_DATA | EquationSystems::WRITE_ADDITIONAL_DATA;
        d_equation_systems[part]->write(file_name,
                                        xdr_mode,
                                        write_mode,
                                        /*partition_agnostic*/ true);
    }
}

/////////////////////////////// PROTECTED ////////////////////////////////////

void
FEMechanicsBase::doInitializeFEEquationSystems()
{
    // Setup equation systems objects used by all subclasses.
    const bool from_restart = RestartManager::getManager()->isFromRestart();
    d_equation_systems.resize(d_meshes.size());
    d_fe_data.resize(d_meshes.size());
    d_fe_projectors.resize(d_meshes.size());

    for (unsigned int part = 0; part < d_meshes.size(); ++part)
    {
        // Create FE equation systems objects and corresponding variables.
        d_equation_systems[part] = std::make_unique<EquationSystems>(*d_meshes[part]);
        EquationSystems& equation_systems = *d_equation_systems[part];
        d_fe_data[part] = std::make_shared<FEData>(
            d_object_name + "::FEData::" + std::to_string(part), equation_systems, d_registered_for_restart);
        d_fe_projectors[part] = std::make_shared<FEProjector>(d_fe_data[part], d_fe_projector_db);
        if (from_restart)
        {
            const std::string file_name = getLibMeshRestartFileName(
                d_libmesh_restart_read_dir, d_libmesh_restart_restore_number, part, d_libmesh_restart_file_extension);
            const XdrMODE xdr_mode = (d_libmesh_restart_file_extension == "xdr" ? DECODE : READ);
            const int read_mode =
                EquationSystems::READ_HEADER | EquationSystems::READ_DATA | EquationSystems::READ_ADDITIONAL_DATA;
            equation_systems.read(file_name,
                                  xdr_mode,
                                  read_mode,
                                  /*partition_agnostic*/ true);
        }
        else
        {
            auto& X_system = equation_systems.add_system<ExplicitSystem>(getCurrentCoordinatesSystemName());
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                X_system.add_variable("X_" + std::to_string(d), d_fe_order_position[part], d_fe_family_position[part]);
            }

            auto& dX_system = equation_systems.add_system<ExplicitSystem>(getDisplacementSystemName());
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                dX_system.add_variable(
                    "dX_" + std::to_string(d), d_fe_order_position[part], d_fe_family_position[part]);
            }

            auto& U_system = equation_systems.add_system<ExplicitSystem>(getVelocitySystemName());
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                U_system.add_variable("U_" + std::to_string(d), d_fe_order_position[part], d_fe_family_position[part]);
            }

            auto& F_system = equation_systems.add_system<ExplicitSystem>(getForceSystemName());
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                F_system.add_variable("F_" + std::to_string(d), d_fe_order_force[part], d_fe_family_force[part]);
            }
        }

        const unsigned int dim = d_meshes[part]->mesh_dimension();
        const unsigned int num_pk1 = static_cast<unsigned int>(d_PK1_stress_fcn_data[part].size());
        d_PK1_qp_max_n_qp[part].assign(num_pk1, 0U);
        for (unsigned int k = 0; k < num_pk1; ++k)
        {
            const PK1StressFcnData& pk1 = d_PK1_stress_fcn_data[part][k];
            if (pk1.n_qp_values == 0) continue;

            std::unique_ptr<QBase> qrule = QBase::build(pk1.quad_type, dim, pk1.quad_order);
            qrule->allow_rules_with_negative_weights = d_allow_rules_with_negative_weights;
            unsigned int max_elem_n_qp = 0U;
            for (const auto* elem : d_meshes[part]->active_local_element_ptr_range())
            {
                qrule->init(elem->type(), elem->p_level());
                max_elem_n_qp = std::max(max_elem_n_qp, qrule->n_points());
            }
            int max_elem_n_qp_int = static_cast<int>(max_elem_n_qp);
            IBTK_MPI::maxReduction(max_elem_n_qp_int);
            max_elem_n_qp = static_cast<unsigned int>(max_elem_n_qp_int);
            if (max_elem_n_qp == 0U)
            {
                TBOX_ERROR(d_object_name << "::doInitializeFEEquationSystems():\n"
                                         << "  stateful PK1 stress function " << k << " on part " << part
                                         << " yielded max_elem_n_qp == 0.\n");
            }
            d_PK1_qp_max_n_qp[part][k] = max_elem_n_qp;
            const unsigned int n_vars = max_elem_n_qp * pk1.n_qp_values;
            const std::string sys_name = getPK1QPStateSystemName(k);
            if (from_restart)
            {
                if (!equation_systems.has_system(sys_name))
                {
                    TBOX_ERROR(d_object_name << "::doInitializeFEEquationSystems():\n"
                                             << "  restart file is missing stateful PK1 QP state system '" << sys_name
                                             << "' for part " << part << ".\n");
                }
                const auto& qp_sys = equation_systems.get_system<ExplicitSystem>(sys_name);
                if (qp_sys.n_vars() != n_vars)
                {
                    TBOX_ERROR(d_object_name << "::doInitializeFEEquationSystems():\n"
                                             << "  restarted PK1 QP state system '" << sys_name << "' has "
                                             << qp_sys.n_vars() << " variables; expected " << n_vars << ".\n");
                }
            }
            else
            {
                auto& qp_sys = equation_systems.add_system<ExplicitSystem>(sys_name);
                for (unsigned int q = 0; q < max_elem_n_qp; ++q)
                {
                    for (unsigned int v = 0; v < pk1.n_qp_values; ++v)
                    {
                        qp_sys.add_variable(
                            "qp_" + std::to_string(q) + "_val_" + std::to_string(v), CONSTANT, MONOMIAL);
                    }
                }
            }
        }
    }
}

void
FEMechanicsBase::doInitializeFESystemVectors()
{
    // intentionally blank
}

void
FEMechanicsBase::doInitializeFEData(const bool use_present_data)
{
    doInitializeFESystemVectors();

    for (unsigned int part = 0; part < d_meshes.size(); ++part)
    {
        // Initialize FE equation systems.
        EquationSystems& equation_systems = *d_equation_systems[part];
        if (use_present_data)
        {
            equation_systems.reinit();
            d_fe_data[part]->clearPatchHierarchyDependentData();
            d_fe_projectors[part]->clear();
        }
        else
        {
            equation_systems.init();
            initializeCoordinates(part);
            initializeVelocity(part);
        }
        updateCoordinateMapping(part);

        // Assemble systems.
        auto& X_system = equation_systems.get_system<System>(getCurrentCoordinatesSystemName());
        auto& dX_system = equation_systems.get_system<System>(getDisplacementSystemName());
        auto& U_system = equation_systems.get_system<System>(getVelocitySystemName());
        auto& F_system = equation_systems.get_system<System>(getForceSystemName());

        // We don't do off-diagonal coupling
        X_system.get_dof_map()._dof_coupling = &d_diagonal_system_coupling;
        dX_system.get_dof_map()._dof_coupling = &d_diagonal_system_coupling;
        U_system.get_dof_map()._dof_coupling = &d_diagonal_system_coupling;
        F_system.get_dof_map()._dof_coupling = &d_diagonal_system_coupling;

        X_system.assemble_before_solve = false;
        X_system.assemble();

        dX_system.assemble_before_solve = false;
        dX_system.assemble();

        U_system.assemble_before_solve = false;
        U_system.assemble();

        F_system.assemble_before_solve = false;
        F_system.assemble();

        initializePK1StressQPData(part, use_present_data);

        // Set up boundary conditions.  Specifically, add appropriate boundary
        // IDs to the BoundaryInfo object associated with the mesh, and add DOF
        // constraints for the nodal forces and velocities.
        MeshBase& mesh = equation_systems.get_mesh();

        DofMap& F_dof_map = F_system.get_dof_map();
        DofMap& U_dof_map = U_system.get_dof_map();
        const unsigned int F_sys_num = F_system.number();
        const unsigned int U_sys_num = U_system.number();
        auto el_it = mesh.elements_begin();
        const auto el_end = mesh.elements_end();
        for (; el_it != el_end; ++el_it)
        {
            const auto elem = *el_it;
            for (unsigned int side = 0; side < elem->n_sides(); ++side)
            {
                const bool at_mesh_bdry = !elem->neighbor_ptr(side);
                if (!at_mesh_bdry) continue;

                static const std::array<boundary_id_type, 3> dirichlet_bdry_id_set{
                    FEDataManager::ZERO_DISPLACEMENT_X_BDRY_ID,
                    FEDataManager::ZERO_DISPLACEMENT_Y_BDRY_ID,
                    FEDataManager::ZERO_DISPLACEMENT_Z_BDRY_ID
                };
                std::vector<boundary_id_type> bdry_ids;
                mesh.get_boundary_info().boundary_ids(elem, side, bdry_ids);
                const boundary_id_type dirichlet_bdry_ids = get_dirichlet_bdry_ids(bdry_ids);
                if (!dirichlet_bdry_ids) continue;

                for (unsigned int n = 0; n < elem->n_nodes(); ++n)
                {
                    if (!elem->is_node_on_side(n, side)) continue;

                    const Node* const node = elem->node_ptr(n);
                    BoundaryInfo& boundary_info = mesh.get_boundary_info();
                    boundary_info.add_node(node, dirichlet_bdry_ids);
                    for (unsigned int d = 0; d < NDIM; ++d)
                    {
                        if (!(dirichlet_bdry_ids & dirichlet_bdry_id_set[d])) continue;
                        if (node->n_dofs(F_sys_num))
                        {
                            const int F_dof_index = node->dof_number(F_sys_num, d, 0);
                            DofConstraintRow F_constraint_row;
                            // NOTE: The diagonal entry is automatically constrained.
                            F_dof_map.add_constraint_row(F_dof_index, {}, 0.0, false);
                        }
                        if (node->n_dofs(U_sys_num))
                        {
                            const int U_dof_index = node->dof_number(U_sys_num, d, 0);
                            DofConstraintRow U_constraint_row;
                            // NOTE: The diagonal entry is automatically constrained.
                            U_dof_map.add_constraint_row(U_dof_index, {}, 0.0, false);
                        }
                    }
                }
            }
        }
    }
}

void
FEMechanicsBase::computeStaticPressure(PetscVector<double>& P_vec,
                                       PetscVector<double>& X_vec,
                                       const double /*data_time*/,
                                       const unsigned int part)
{
    if (!d_static_pressure_part[part]) return;
    const PressureProjectionType& proj_type = d_static_pressure_proj_type[part];
    const VolumetricEnergyDerivativeFcn& dU_dJ_fcn = d_static_pressure_dU_dJ_fcn[part];

    // Extract the mesh.
    EquationSystems& equation_systems = *d_equation_systems[part];
    const MeshBase& mesh = equation_systems.get_mesh();
    const unsigned int dim = mesh.mesh_dimension();

    // Setup extra data needed to compute stresses/forces.

    // Extract the FE systems and DOF maps, and setup the FE objects.
    auto& P_system = equation_systems.get_system<ExplicitSystem>(getPressureSystemName());
    const DofMap& P_dof_map = P_system.get_dof_map();
    FEDataManager::SystemDofMapCache& P_dof_map_cache = *d_fe_data[part]->getDofMapCache(getPressureSystemName());
    FEType P_fe_type = P_dof_map.variable_type(0);
    std::vector<int> P_vars = { 0 };
    std::vector<int> no_vars = {};
    auto& X_system = equation_systems.get_system<ExplicitSystem>(getCurrentCoordinatesSystemName());
    std::vector<int> X_vars(NDIM);
    for (unsigned int d = 0; d < NDIM; ++d) X_vars[d] = d;

    FEDataInterpolation fe(dim, d_fe_data[part]);
    std::unique_ptr<QBase> qrule =
        QBase::build(d_default_quad_type_pressure[part], dim, d_default_quad_order_pressure[part]);
    qrule->allow_rules_with_negative_weights = d_allow_rules_with_negative_weights;
    fe.attachQuadratureRule(qrule.get());
    fe.evalQuadraturePoints();
    fe.evalQuadratureWeights();
    fe.registerSystem(P_system, P_vars, no_vars);
    const size_t X_sys_idx = fe.registerInterpolatedSystem(X_system, no_vars, X_vars, &X_vec);
    fe.init();

    const std::vector<double>& JxW = fe.getQuadratureWeights();
    const std::vector<std::vector<double>>& phi = fe.getPhi(P_fe_type);

    const std::vector<std::vector<std::vector<VectorValue<double>>>>& fe_interp_grad_var_data =
        fe.getGradVarInterpolation();

    // Setup global and elemental right-hand-side vectors.
    auto* P_rhs_vec = static_cast<PetscVector<double>*>(P_system.rhs);
    P_rhs_vec->zero();
    DenseVector<double> P_rhs_e;

    TensorValue<double> FF;
    std::vector<libMesh::dof_id_type> dof_id_scratch;
    const auto el_begin = mesh.active_local_elements_begin();
    const auto el_end = mesh.active_local_elements_end();
    for (auto el_it = el_begin; el_it != el_end; ++el_it)
    {
        const auto elem = *el_it;
        const auto& P_dof_indices = P_dof_map_cache.dof_indices(elem);
        P_rhs_e.resize(static_cast<int>(P_dof_indices[0].size()));
        fe.reinit(elem);
        fe.collectDataForInterpolation(elem);
        fe.interpolate(elem);
        const unsigned int n_qp = qrule->n_points();
        const size_t n_basis = phi.size();
        for (unsigned int qp = 0; qp < n_qp; ++qp)
        {
            const std::vector<VectorValue<double>>& grad_x_data = fe_interp_grad_var_data[qp][X_sys_idx];
            get_FF(FF, grad_x_data);
            double J = FF.det();
            const double P = (dU_dJ_fcn ? dU_dJ_fcn(J) : -d_static_pressure_kappa * std::log(J));
            for (unsigned int k = 0; k < n_basis; ++k)
            {
                P_rhs_e(k) += P * phi[k][qp] * JxW[qp];
            }
        }

        // Apply constraints (e.g., enforce periodic boundary conditions)
        // and add the elemental contributions to the global vector.
        copy_dof_ids_to_vector(/*var_num*/ 0, P_dof_indices, dof_id_scratch);
        P_dof_map.constrain_element_vector(P_rhs_e, dof_id_scratch);
        P_rhs_vec->add_vector(P_rhs_e, dof_id_scratch);
    }

    // Solve for P.
    switch (proj_type)
    {
    case CONSISTENT_PROJECTION:
        d_fe_projectors[part]->computeL2Projection(
            P_vec, *P_rhs_vec, getPressureSystemName(), /*use_consistent_mass_matrix*/ true);
        break;
    case LUMPED_PROJECTION:
        d_fe_projectors[part]->computeL2Projection(
            P_vec, *P_rhs_vec, getPressureSystemName(), /*use_consistent_mass_matrix*/ false);
        break;
    case STABILIZED_PROJECTION:
        d_fe_projectors[part]->computeStabilizedL2Projection(
            P_vec, *P_rhs_vec, getPressureSystemName(), d_static_pressure_stab_param);
        break;
    default:
        TBOX_ERROR("unsupported pressure projection type\n");
    }
}

void
FEMechanicsBase::computeDynamicPressureRateOfChange(PetscVector<double>& dP_dt_vec,
                                                    PetscVector<double>& X_vec,
                                                    PetscVector<double>& U_vec,
                                                    const double /*data_time*/,
                                                    const unsigned int part)
{
    if (!d_dynamic_pressure_part[part]) return;
    const PressureProjectionType& proj_type = d_dynamic_pressure_proj_type[part];
    const VolumetricEnergyDerivativeFcn& d2U_dJ2_fcn = d_dynamic_pressure_d2U_dJ2_fcn[part];

    // Extract the mesh.
    EquationSystems& equation_systems = *d_equation_systems[part];
    const MeshBase& mesh = equation_systems.get_mesh();
    const unsigned int dim = mesh.mesh_dimension();

    // Setup extra data needed to compute stresses/forces.

    // Extract the FE systems and DOF maps, and setup the FE objects.
    auto& P_system = equation_systems.get_system<ExplicitSystem>(getPressureSystemName());
    const DofMap& P_dof_map = P_system.get_dof_map();
    FEDataManager::SystemDofMapCache& P_dof_map_cache = *d_fe_data[part]->getDofMapCache(getPressureSystemName());
    FEType P_fe_type = P_dof_map.variable_type(0);
    std::vector<int> P_vars = { 0 };
    std::vector<int> no_vars = {};
    auto& X_system = equation_systems.get_system<ExplicitSystem>(getCurrentCoordinatesSystemName());
    std::vector<int> X_vars(NDIM);
    for (unsigned int d = 0; d < NDIM; ++d) X_vars[d] = d;
    auto& U_system = equation_systems.get_system<ExplicitSystem>(getVelocitySystemName());
    std::vector<int> U_vars(NDIM);
    for (unsigned int d = 0; d < NDIM; ++d) U_vars[d] = d;

    FEDataInterpolation fe(dim, d_fe_data[part]);
    std::unique_ptr<QBase> qrule =
        QBase::build(d_default_quad_type_pressure[part], dim, d_default_quad_order_pressure[part]);
    qrule->allow_rules_with_negative_weights = d_allow_rules_with_negative_weights;
    fe.attachQuadratureRule(qrule.get());
    fe.evalQuadraturePoints();
    fe.evalQuadratureWeights();
    fe.registerSystem(P_system, P_vars, no_vars);
    const size_t X_sys_idx = fe.registerInterpolatedSystem(X_system, no_vars, X_vars, &X_vec);
    const size_t U_sys_idx = fe.registerInterpolatedSystem(U_system, no_vars, U_vars, &U_vec);
    fe.init();

    const std::vector<double>& JxW = fe.getQuadratureWeights();
    const std::vector<std::vector<double>>& phi = fe.getPhi(P_fe_type);

    const std::vector<std::vector<std::vector<VectorValue<double>>>>& fe_interp_grad_var_data =
        fe.getGradVarInterpolation();

    // Setup global and elemental right-hand-side vectors.
    auto* dP_dt_rhs_vec = static_cast<PetscVector<double>*>(P_system.rhs);
    dP_dt_rhs_vec->zero();
    DenseVector<double> dP_dt_rhs_e;

    TensorValue<double> FF, FF_inv_trans, Grad_U;
    std::vector<libMesh::dof_id_type> dof_id_scratch;
    const auto el_begin = mesh.active_local_elements_begin();
    const auto el_end = mesh.active_local_elements_end();
    for (auto el_it = el_begin; el_it != el_end; ++el_it)
    {
        const auto elem = *el_it;
        const auto& P_dof_indices = P_dof_map_cache.dof_indices(elem);
        dP_dt_rhs_e.resize(static_cast<int>(P_dof_indices[0].size()));
        fe.reinit(elem);
        fe.collectDataForInterpolation(elem);
        fe.interpolate(elem);
        const unsigned int n_qp = qrule->n_points();
        const size_t n_basis = phi.size();
        for (unsigned int qp = 0; qp < n_qp; ++qp)
        {
            const std::vector<VectorValue<double>>& grad_x_data = fe_interp_grad_var_data[qp][X_sys_idx];
            get_FF(FF, grad_x_data);
            FF_inv_trans = tensor_inverse_transpose(FF);
            const std::vector<VectorValue<double>>& grad_U_data = fe_interp_grad_var_data[qp][U_sys_idx];
            get_Grad_U(Grad_U, grad_U_data);
            double J = FF.det();
            const double dP_dt =
                (d2U_dJ2_fcn ? J * d2U_dJ2_fcn(J) : -d_dynamic_pressure_kappa) * FF_inv_trans.contract(Grad_U);
            for (unsigned int k = 0; k < n_basis; ++k)
            {
                dP_dt_rhs_e(k) += dP_dt * phi[k][qp] * JxW[qp];
            }
        }

        // Apply constraints (e.g., enforce periodic boundary conditions)
        // and add the elemental contributions to the global vector.
        copy_dof_ids_to_vector(/*var_num*/ 0, P_dof_indices, dof_id_scratch);
        P_dof_map.constrain_element_vector(dP_dt_rhs_e, dof_id_scratch);
        dP_dt_rhs_vec->add_vector(dP_dt_rhs_e, dof_id_scratch);
    }

    // Solve for P.
    switch (proj_type)
    {
    case CONSISTENT_PROJECTION:
        d_fe_projectors[part]->computeL2Projection(
            dP_dt_vec, *dP_dt_rhs_vec, getPressureSystemName(), /*use_consistent_mass_matrix*/ true);
        break;
    case LUMPED_PROJECTION:
        d_fe_projectors[part]->computeL2Projection(
            dP_dt_vec, *dP_dt_rhs_vec, getPressureSystemName(), /*use_consistent_mass_matrix*/ false);
        break;
    case STABILIZED_PROJECTION:
        d_fe_projectors[part]->computeStabilizedL2Projection(
            dP_dt_vec, *dP_dt_rhs_vec, getPressureSystemName(), d_dynamic_pressure_stab_param);
        break;
    default:
        TBOX_ERROR("unsupported pressure projection type\n");
    }
}

void
FEMechanicsBase::assembleInteriorForceDensityRHS(PetscVector<double>& F_rhs_vec,
                                                 PetscVector<double>& X_vec,
                                                 PetscVector<double>* P_vec,
                                                 const double data_time,
                                                 const unsigned int part)
{
    IBAMR_TIMER_START(t_assemble_interior_force_density_rhs);
    const bool using_pressure = P_vec != nullptr;

    // Extract the mesh.
    EquationSystems& equation_systems = *d_equation_systems[part];
    // We need to get Elem *s for use in e.g. PK1 function pointers so use a
    // mutable reference even though we will never modify the mesh
    MeshBase& mesh = equation_systems.get_mesh();
    const BoundaryInfo& boundary_info = mesh.get_boundary_info();
    const unsigned int dim = mesh.mesh_dimension();

    // Setup global and elemental right-hand-side vectors.
    auto& F_system = equation_systems.get_system<ExplicitSystem>(getForceSystemName());
    // During assembly we sum into ghost regions - this only makes sense if we
    // have a ghosted vector.
    int ierr;
    Vec F_rhs_vec_local;
    ierr = VecGhostGetLocalForm(F_rhs_vec.vec(), &F_rhs_vec_local);
    IBTK_CHKERRQ(ierr);
    double* F_rhs_local_soln = nullptr;
    ierr = VecGetArray(F_rhs_vec_local, &F_rhs_local_soln);
    IBTK_CHKERRQ(ierr);
    std::array<DenseVector<double>, NDIM> F_rhs_e;
    std::vector<libMesh::dof_id_type> dof_id_scratch;

    // For efficiency, combine loops over PK1 functions corresponding to the
    // same quadrature rules and systems.
    struct IndexedPK1StressFcnData
    {
        unsigned int index = 0;
        PK1StressFcnData data;
    };
    const std::vector<PK1StressFcnData> all_pk1 = getPK1StressFunction(part);
    std::vector<IndexedPK1StressFcnData> remaining_pk1;
    for (unsigned int k = 0; k < all_pk1.size(); ++k)
    {
        if (all_pk1[k].fcn != nullptr || all_pk1[k].qp_data_fcn != nullptr)
        {
            remaining_pk1.push_back({ k, all_pk1[k] });
        }
    }
    while (!remaining_pk1.empty())
    {
        const IndexedPK1StressFcnData exemplar_pk1 = remaining_pk1.front();
        const bool exemplar_is_stateful = (exemplar_pk1.data.n_qp_values > 0);
        // Collect all PK1 functions that are sufficiently similar:
        const auto next_group_start =
            std::partition(remaining_pk1.begin(),
                           remaining_pk1.end(),
                           [&](const IndexedPK1StressFcnData& item)
                           {
                               return (item.data.n_qp_values > 0) == exemplar_is_stateful &&
                                      item.data.system_data == exemplar_pk1.data.system_data &&
                                      item.data.quad_type == exemplar_pk1.data.quad_type &&
                                      item.data.quad_order == exemplar_pk1.data.quad_order;
                           });
        std::vector<IndexedPK1StressFcnData> current_pk1(remaining_pk1.begin(), next_group_start);
        remaining_pk1.erase(remaining_pk1.begin(), next_group_start);

        // Extract the FE systems and DOF maps, and setup the FE object.
        const DofMap& F_dof_map = F_system.get_dof_map();
        FEDataManager::SystemDofMapCache& F_dof_map_cache = *d_fe_data[part]->getDofMapCache(getForceSystemName());
        FEType F_fe_type = F_dof_map.variable_type(0);
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            TBOX_ASSERT(F_dof_map.variable_type(d) == F_fe_type);
        }
        auto& X_system = equation_systems.get_system<ExplicitSystem>(getCurrentCoordinatesSystemName());
        std::vector<int> vars(NDIM);
        for (unsigned int d = 0; d < NDIM; ++d) vars[d] = d;

        FEDataInterpolation fe(dim, d_fe_data[part]);
        std::unique_ptr<QBase> qrule = QBase::build(exemplar_pk1.data.quad_type, dim, exemplar_pk1.data.quad_order);
        qrule->allow_rules_with_negative_weights = d_allow_rules_with_negative_weights;
        std::unique_ptr<QBase> qrule_face =
            QBase::build(exemplar_pk1.data.quad_type, dim - 1, exemplar_pk1.data.quad_order);
        qrule_face->allow_rules_with_negative_weights = d_allow_rules_with_negative_weights;
        fe.attachQuadratureRule(qrule.get());
        fe.attachQuadratureRuleFace(qrule_face.get());
        fe.evalNormalsFace();
        fe.evalQuadraturePoints();
        fe.evalQuadraturePointsFace();
        fe.evalQuadratureWeights();
        fe.evalQuadratureWeightsFace();
        fe.registerSystem(F_system, std::vector<int>(), vars); // compute dphi for the force system
        const size_t X_sys_idx = fe.registerInterpolatedSystem(X_system, vars, vars, &X_vec);
        PetscVector<double>* const X_start_vec = d_X_vecs ? &d_X_vecs->get("current", part) : &X_vec;
        const size_t X_start_sys_idx =
            exemplar_is_stateful ? fe.registerInterpolatedSystem(X_system, vars, vars, X_start_vec) : X_sys_idx;
        std::vector<size_t> PK1_fcn_system_idxs;
        fe.setupInterpolatedSystemDataIndexes(PK1_fcn_system_idxs, exemplar_pk1.data.system_data, &equation_systems);
        fe.init();

        const std::vector<libMesh::Point>& q_point = fe.getQuadraturePoints();
        const std::vector<double>& JxW = fe.getQuadratureWeights();
        const std::vector<std::vector<VectorValue<double>>>& dphi = fe.getDphi(F_fe_type);

        const std::vector<libMesh::Point>& q_point_face = fe.getQuadraturePointsFace();
        const std::vector<double>& JxW_face = fe.getQuadratureWeightsFace();
        const std::vector<libMesh::Point>& normal_face = fe.getNormalsFace();
        const std::vector<std::vector<double>>& phi_face = fe.getPhiFace(F_fe_type);

        const std::vector<std::vector<std::vector<double>>>& fe_interp_var_data = fe.getVarInterpolation();
        const std::vector<std::vector<std::vector<VectorValue<double>>>>& fe_interp_grad_var_data =
            fe.getGradVarInterpolation();

        std::vector<const std::vector<double>*> PK1_var_data;
        std::vector<const std::vector<VectorValue<double>>*> PK1_grad_var_data;

        std::vector<const ExplicitSystem*> qp_systems(current_pk1.size(), nullptr);
        unsigned int max_n_qp_values = 0;
        if (exemplar_is_stateful)
        {
            for (size_t g = 0; g < current_pk1.size(); ++g)
            {
                const std::string sys_name = getPK1QPStateSystemName(current_pk1[g].index);
                qp_systems[g] = &equation_systems.get_system<ExplicitSystem>(sys_name);
                max_n_qp_values = std::max(max_n_qp_values, current_pk1[g].data.n_qp_values);
            }
        }
        std::vector<double> qp_state_buf(max_n_qp_values, 0.0);
        std::vector<libMesh::dof_id_type> qp_dof_indices;
        const double eval_current_time = std::isnan(d_current_time) ? data_time : d_current_time;
        const double eval_new_time = std::isnan(d_new_time) ? data_time : d_new_time;

        // Loop over the elements to compute the right-hand side vector.  This
        // is computed via
        //
        //    rhs_k = -int{PP(s,t) grad phi_k(s)}ds + int{PP(s,t) N(s,t)
        //    phi_k(s)}dA(s)
        //
        // This right-hand side vector is used to solve for the nodal values of
        // the interior elastic force density.
        TensorValue<double> PP, FF, FF_start, FF_inv_trans;
        VectorValue<double> F, F_qp, n, x, x_start;
        const auto el_begin = mesh.active_local_elements_begin();
        const auto el_end = mesh.active_local_elements_end();
        for (auto el_it = el_begin; el_it != el_end; ++el_it)
        {
            auto elem = *el_it;
            const auto& F_dof_indices = F_dof_map_cache.dof_indices(elem);
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                F_rhs_e[d].resize(static_cast<int>(F_dof_indices[d].size()));
            }
            fe.reinit(elem);
            fe.collectDataForInterpolation(elem);
            fe.interpolate(elem);
            const unsigned int n_qp = qrule->n_points();
            const size_t n_basis = dphi.size();
            for (unsigned int qp = 0; qp < n_qp; ++qp)
            {
                const libMesh::Point& X = q_point[qp];
                const std::vector<double>& x_data = fe_interp_var_data[qp][X_sys_idx];
                const std::vector<VectorValue<double>>& grad_x_data = fe_interp_grad_var_data[qp][X_sys_idx];
                get_x_and_FF(x, FF, x_data, grad_x_data);
                if (exemplar_is_stateful)
                {
                    const std::vector<double>& x_start_data = fe_interp_var_data[qp][X_start_sys_idx];
                    const std::vector<VectorValue<double>>& grad_x_start_data =
                        fe_interp_grad_var_data[qp][X_start_sys_idx];
                    get_x_and_FF(x_start, FF_start, x_start_data, grad_x_start_data);
                }

                // Compute the value of the first Piola-Kirchhoff stress tensor
                // at the quadrature point and add the corresponding forces to
                // the right-hand-side vector.
                fe.setInterpolatedDataPointers(PK1_var_data, PK1_grad_var_data, PK1_fcn_system_idxs, elem, qp);
                for (size_t g = 0; g < current_pk1.size(); ++g)
                {
                    const PK1StressFcnData& pk1 = current_pk1[g].data;
                    if (pk1.n_qp_values > 0)
                    {
                        const ExplicitSystem& qp_sys = *qp_systems[g];
                        const DofMap& qp_dof_map = qp_sys.get_dof_map();
                        for (unsigned int v = 0; v < pk1.n_qp_values; ++v)
                        {
                            qp_dof_map.dof_indices(elem, qp_dof_indices, qp * pk1.n_qp_values + v);
                            TBOX_ASSERT(qp_dof_indices.size() == 1);
                            qp_state_buf[v] = (*qp_sys.current_local_solution)(qp_dof_indices[0]);
                        }
                        pk1.qp_data_fcn(PP,
                                        FF,
                                        FF_start,
                                        x,
                                        X,
                                        elem,
                                        qp,
                                        qp_state_buf.data(),
                                        PK1_var_data,
                                        PK1_grad_var_data,
                                        data_time,
                                        eval_current_time,
                                        eval_new_time,
                                        pk1.ctx);
                    }
                    else
                    {
                        pk1.fcn(PP, FF, x, X, elem, PK1_var_data, PK1_grad_var_data, data_time, pk1.ctx);
                    }
                    for (unsigned int basis_n = 0; basis_n < n_basis; ++basis_n)
                    {
                        F_qp = -PP * dphi[basis_n][qp] * JxW[qp];
                        for (unsigned int i = 0; i < NDIM; ++i)
                        {
                            F_rhs_e[i](basis_n) += F_qp(i);
                        }
                    }
                }
            }

            // Loop over the element boundaries.
            for (unsigned int side = 0; side < elem->n_sides(); ++side)
            {
                // Skip non-physical boundaries.
                if (!is_physical_bdry(elem, side, boundary_info, F_dof_map)) continue;

                // Determine if we need to integrate surface forces along this
                // part of the physical boundary; if not, skip the present side.
                const bool at_dirichlet_bdry = is_dirichlet_bdry(elem, side, boundary_info, F_dof_map);
                const bool integrate_normal_stress = (d_include_normal_stress_in_weak_form && !at_dirichlet_bdry) ||
                                                     (!d_include_normal_stress_in_weak_form && at_dirichlet_bdry);
                const bool integrate_tangential_stress =
                    (d_include_tangential_stress_in_weak_form && !at_dirichlet_bdry) ||
                    (!d_include_tangential_stress_in_weak_form && at_dirichlet_bdry);
                if (!integrate_normal_stress && !integrate_tangential_stress) continue;

                if (exemplar_is_stateful)
                {
                    TBOX_ERROR(d_object_name
                               << "::assembleInteriorForceDensityRHS():\n"
                               << "  boundary-face PK1 stress integration is not supported with\n"
                               << "  quadrature-point stateful PK1 stress functions (n_qp_values > 0).\n");
                }

                fe.reinit(elem, side);
                fe.interpolate(elem, side);
                const unsigned int n_qp_face = qrule_face->n_points();
                const size_t n_basis_face = phi_face.size();
                for (unsigned int qp = 0; qp < n_qp_face; ++qp)
                {
                    const libMesh::Point& X = q_point_face[qp];
                    const std::vector<double>& x_data = fe_interp_var_data[qp][X_sys_idx];
                    const std::vector<VectorValue<double>>& grad_x_data = fe_interp_grad_var_data[qp][X_sys_idx];
                    get_x_and_FF(x, FF, x_data, grad_x_data);
                    tensor_inverse_transpose(FF_inv_trans, FF, NDIM);

                    F.zero();

                    // Compute the value of the first Piola-Kirchhoff stress
                    // tensor at the quadrature point and add the corresponding
                    // traction force to the right-hand-side vector.
                    fe.setInterpolatedDataPointers(PK1_var_data, PK1_grad_var_data, PK1_fcn_system_idxs, elem, qp);
                    for (const IndexedPK1StressFcnData& item : current_pk1)
                    {
                        item.data.fcn(PP, FF, x, X, elem, PK1_var_data, PK1_grad_var_data, data_time, item.data.ctx);
                        F += PP * normal_face[qp];
                    }

                    n = (FF_inv_trans * normal_face[qp]).unit();

                    if (!integrate_normal_stress)
                    {
                        F -= (F * n) * n; // remove the normal component.
                    }

                    if (!integrate_tangential_stress)
                    {
                        F -= (F - (F * n) * n); // remove the tangential component.
                    }

                    // Add the boundary forces to the right-hand-side vector.
                    for (unsigned int basis_face_n = 0; basis_face_n < n_basis_face; ++basis_face_n)
                    {
                        F_qp = F * phi_face[basis_face_n][qp] * JxW_face[qp];
                        for (unsigned int i = 0; i < NDIM; ++i)
                        {
                            F_rhs_e[i](basis_face_n) += F_qp(i);
                        }
                    }
                }
            }

            // Apply constraints (e.g., enforce periodic boundary conditions)
            // and add the elemental contributions to the global vector.
            for (unsigned int var_n = 0; var_n < NDIM; ++var_n)
            {
                copy_dof_ids_to_vector(var_n, F_dof_indices, dof_id_scratch);
                F_dof_map.constrain_element_vector(F_rhs_e[var_n], dof_id_scratch);
                for (unsigned int j = 0; j < dof_id_scratch.size(); ++j)
                {
                    F_rhs_local_soln[F_rhs_vec.map_global_to_local_index(dof_id_scratch[j])] += F_rhs_e[var_n](j);
                }
            }
        }
    }

    // Now account for any additional force contributions.

    // Extract the FE systems and DOF maps, and setup the FE objects.
    const DofMap& F_dof_map = F_system.get_dof_map();
    FEDataManager::SystemDofMapCache& F_dof_map_cache = *d_fe_data[part]->getDofMapCache(getForceSystemName());
    FEType F_fe_type = F_dof_map.variable_type(0);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        TBOX_ASSERT(F_dof_map.variable_type(d) == F_fe_type);
    }
    auto& X_system = equation_systems.get_system<ExplicitSystem>(getCurrentCoordinatesSystemName());
    System* P_system = using_pressure ? &equation_systems.get_system<ExplicitSystem>(getPressureSystemName()) : nullptr;
    std::vector<int> vars(NDIM);
    for (unsigned int d = 0; d < NDIM; ++d) vars[d] = d;
    std::vector<int> P_vars(1, 0);
    std::vector<int> no_vars;

    FEDataInterpolation fe(dim, d_fe_data[part]);
    std::unique_ptr<QBase> qrule = QBase::build(d_default_quad_type_force[part], dim, d_default_quad_order_force[part]);
    qrule->allow_rules_with_negative_weights = d_allow_rules_with_negative_weights;
    std::unique_ptr<QBase> qrule_face =
        QBase::build(d_default_quad_type_force[part], dim - 1, d_default_quad_order_force[part]);
    qrule_face->allow_rules_with_negative_weights = d_allow_rules_with_negative_weights;
    fe.attachQuadratureRule(qrule.get());
    fe.attachQuadratureRuleFace(qrule_face.get());
    fe.evalNormalsFace();
    fe.evalQuadraturePoints();
    fe.evalQuadraturePointsFace();
    fe.evalQuadratureWeights();
    fe.evalQuadratureWeightsFace();
    fe.registerSystem(F_system, vars, vars); // compute phi and dphi for the force system
    const size_t X_sys_idx = fe.registerInterpolatedSystem(X_system, vars, vars, &X_vec);
    const size_t P_sys_idx = using_pressure ? fe.registerInterpolatedSystem(*P_system, P_vars, no_vars, P_vec) :
                                              std::numeric_limits<size_t>::max();
    std::vector<size_t> body_force_fcn_system_idxs;
    fe.setupInterpolatedSystemDataIndexes(
        body_force_fcn_system_idxs, d_lag_body_force_fcn_data[part].system_data, &equation_systems);
    std::vector<size_t> surface_force_fcn_system_idxs;
    fe.setupInterpolatedSystemDataIndexes(
        surface_force_fcn_system_idxs, d_lag_surface_force_fcn_data[part].system_data, &equation_systems);
    std::vector<size_t> surface_pressure_fcn_system_idxs;
    fe.setupInterpolatedSystemDataIndexes(
        surface_pressure_fcn_system_idxs, d_lag_surface_pressure_fcn_data[part].system_data, &equation_systems);
    fe.init();

    const std::vector<libMesh::Point>& q_point = fe.getQuadraturePoints();
    const std::vector<double>& JxW = fe.getQuadratureWeights();
    const std::vector<std::vector<double>>& phi = fe.getPhi(F_fe_type);
    const std::vector<std::vector<VectorValue<double>>>& dphi = fe.getDphi(F_fe_type);

    const std::vector<libMesh::Point>& q_point_face = fe.getQuadraturePointsFace();
    const std::vector<double>& JxW_face = fe.getQuadratureWeightsFace();
    const std::vector<libMesh::Point>& normal_face = fe.getNormalsFace();
    const std::vector<std::vector<double>>& phi_face = fe.getPhiFace(F_fe_type);

    const std::vector<std::vector<std::vector<double>>>& fe_interp_var_data = fe.getVarInterpolation();
    const std::vector<std::vector<std::vector<VectorValue<double>>>>& fe_interp_grad_var_data =
        fe.getGradVarInterpolation();

    std::vector<const std::vector<double>*> body_force_var_data, surface_force_var_data, surface_pressure_var_data;
    std::vector<const std::vector<VectorValue<double>>*> body_force_grad_var_data, surface_force_grad_var_data,
        surface_pressure_grad_var_data;

    // Loop over the elements to compute the right-hand side vector.
    TensorValue<double> PP, FF, FF_inv_trans;
    VectorValue<double> F, F_b, F_s, F_qp, n, x;
    boost::multi_array<double, 2> X_node;
    boost::multi_array<double, 1> P_node;
    const auto el_begin = mesh.active_local_elements_begin();
    const auto el_end = mesh.active_local_elements_end();
    for (auto el_it = el_begin; el_it != el_end; ++el_it)
    {
        auto elem = *el_it;
        const auto& F_dof_indices = F_dof_map_cache.dof_indices(elem);
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            F_rhs_e[d].resize(static_cast<int>(F_dof_indices[d].size()));
        }
        fe.reinit(elem);
        fe.collectDataForInterpolation(elem);
        fe.interpolate(elem);
        const unsigned int n_qp = qrule->n_points();
        const size_t n_basis = phi.size();
        for (unsigned int qp = 0; qp < n_qp; ++qp)
        {
            const libMesh::Point& X = q_point[qp];
            const std::vector<double>& x_data = fe_interp_var_data[qp][X_sys_idx];
            const std::vector<VectorValue<double>>& grad_x_data = fe_interp_grad_var_data[qp][X_sys_idx];
            get_x_and_FF(x, FF, x_data, grad_x_data);
            const double J = std::abs(FF.det());
            tensor_inverse_transpose(FF_inv_trans, FF, NDIM);

            if (using_pressure)
            {
                const double P = fe_interp_var_data[qp][P_sys_idx][0];

                // Compute the value of the first Piola-Kirchhoff stress tensor
                // at the quadrature point and add the corresponding forces to
                // the right-hand-side vector.
                PP = -J * P * FF_inv_trans;
                for (unsigned int k = 0; k < n_basis; ++k)
                {
                    F_qp = -PP * dphi[k][qp] * JxW[qp];
                    for (unsigned int i = 0; i < NDIM; ++i)
                    {
                        F_rhs_e[i](k) += F_qp(i);
                    }
                }
            }

            if (d_lag_body_force_fcn_data[part].fcn)
            {
                // Compute the value of the body force at the quadrature
                // point and add the corresponding forces to the
                // right-hand-side vector.
                fe.setInterpolatedDataPointers(
                    body_force_var_data, body_force_grad_var_data, body_force_fcn_system_idxs, elem, qp);
                d_lag_body_force_fcn_data[part].fcn(F_b,
                                                    FF,
                                                    x,
                                                    X,
                                                    elem,
                                                    body_force_var_data,
                                                    body_force_grad_var_data,
                                                    data_time,
                                                    d_lag_body_force_fcn_data[part].ctx);
                for (unsigned int k = 0; k < n_basis; ++k)
                {
                    F_qp = F_b * phi[k][qp] * JxW[qp];
                    for (unsigned int i = 0; i < NDIM; ++i)
                    {
                        F_rhs_e[i](k) += F_qp(i);
                    }
                }
            }
        }

        // Loop over the element boundaries.
        for (unsigned int side = 0; side < elem->n_sides(); ++side)
        {
            // Skip non-physical boundaries.
            if (!is_physical_bdry(elem, side, boundary_info, F_dof_map)) continue;

            // Determine if we need to compute surface forces along this
            // part of the physical boundary; if not, skip the present side.
            const bool at_dirichlet_bdry = is_dirichlet_bdry(elem, side, boundary_info, F_dof_map);
            const bool integrate_normal_force = d_include_normal_surface_forces_in_weak_form && !at_dirichlet_bdry;
            const bool integrate_tangential_force =
                d_include_tangential_surface_forces_in_weak_form && !at_dirichlet_bdry;
            if (!integrate_normal_force && !integrate_tangential_force) continue;

            fe.reinit(elem, side);
            fe.interpolate(elem, side);
            const unsigned int n_qp_face = qrule_face->n_points();
            const size_t n_basis_face = phi_face.size();
            for (unsigned int qp = 0; qp < n_qp_face; ++qp)
            {
                const libMesh::Point& X = q_point_face[qp];
                const std::vector<double>& x_data = fe_interp_var_data[qp][X_sys_idx];
                const std::vector<VectorValue<double>>& grad_x_data = fe_interp_grad_var_data[qp][X_sys_idx];
                get_x_and_FF(x, FF, x_data, grad_x_data);
                const double J = std::abs(FF.det());
                tensor_inverse_transpose(FF_inv_trans, FF, NDIM);
                const libMesh::VectorValue<double>& N = normal_face[qp];
                n = (FF_inv_trans * N).unit();

                F.zero();

                if (d_lag_surface_pressure_fcn_data[part].fcn)
                {
                    // Compute the value of the pressure at the quadrature
                    // point and add the corresponding force to the
                    // right-hand-side vector.
                    double P = 0;
                    fe.setInterpolatedDataPointers(surface_pressure_var_data,
                                                   surface_pressure_grad_var_data,
                                                   surface_pressure_fcn_system_idxs,
                                                   elem,
                                                   qp);
                    d_lag_surface_pressure_fcn_data[part].fcn(P,
                                                              n,
                                                              N,
                                                              FF,
                                                              x,
                                                              X,
                                                              elem,
                                                              side,
                                                              surface_pressure_var_data,
                                                              surface_pressure_grad_var_data,
                                                              data_time,
                                                              d_lag_surface_pressure_fcn_data[part].ctx);
                    F -= P * J * FF_inv_trans * normal_face[qp];
                }

                if (d_lag_surface_force_fcn_data[part].fcn)
                {
                    // Compute the value of the surface force at the
                    // quadrature point and add the corresponding force to
                    // the right-hand-side vector.
                    fe.setInterpolatedDataPointers(
                        surface_force_var_data, surface_force_grad_var_data, surface_force_fcn_system_idxs, elem, qp);
                    d_lag_surface_force_fcn_data[part].fcn(F_s,
                                                           n,
                                                           N,
                                                           FF,
                                                           x,
                                                           X,
                                                           elem,
                                                           side,
                                                           surface_force_var_data,
                                                           surface_force_grad_var_data,
                                                           data_time,
                                                           d_lag_surface_force_fcn_data[part].ctx);
                    F += F_s;
                }

                // Remote the normal component of the boundary force when needed.
                if (!integrate_normal_force) F -= (F * n) * n;

                // Remote the tangential component of the boundary force when needed.
                if (!integrate_tangential_force) F -= (F - (F * n) * n);

                // Add the boundary forces to the right-hand-side vector.
                for (unsigned int k = 0; k < n_basis_face; ++k)
                {
                    F_qp = F * phi_face[k][qp] * JxW_face[qp];
                    for (unsigned int i = 0; i < NDIM; ++i)
                    {
                        F_rhs_e[i](k) += F_qp(i);
                    }
                }
            }
        }

        // Apply constraints (e.g., enforce periodic boundary conditions)
        // and add the elemental contributions to the global vector.
        for (unsigned int var_n = 0; var_n < NDIM; ++var_n)
        {
            copy_dof_ids_to_vector(var_n, F_dof_indices, dof_id_scratch);
            F_dof_map.constrain_element_vector(F_rhs_e[var_n], dof_id_scratch);
            for (unsigned int j = 0; j < dof_id_scratch.size(); ++j)
            {
                F_rhs_local_soln[F_rhs_vec.map_global_to_local_index(dof_id_scratch[j])] += F_rhs_e[var_n](j);
            }
        }
    }

    ierr = VecRestoreArray(F_rhs_vec_local, &F_rhs_local_soln);
    IBTK_CHKERRQ(ierr);
    ierr = VecGhostRestoreLocalForm(F_rhs_vec.vec(), &F_rhs_vec_local);
    IBTK_CHKERRQ(ierr);
    IBAMR_TIMER_STOP(t_assemble_interior_force_density_rhs);
}

bool
FEMechanicsBase::partHasStatefulPK1Stress(const unsigned int part) const
{
    TBOX_ASSERT(part < d_meshes.size());
    return std::any_of(d_PK1_stress_fcn_data[part].begin(),
                       d_PK1_stress_fcn_data[part].end(),
                       [](const PK1StressFcnData& data)
                       { return data.n_qp_values > 0 || data.qp_data_fcn != nullptr; });
}

void
FEMechanicsBase::initializePK1StressQPData(const unsigned int part, const bool use_present_data)
{
    EquationSystems& equation_systems = *d_equation_systems[part];
    MeshBase& mesh = equation_systems.get_mesh();
    const unsigned int dim = mesh.mesh_dimension();
    auto& X_system = equation_systems.get_system<ExplicitSystem>(getCurrentCoordinatesSystemName());
    std::vector<int> vars(NDIM);
    for (unsigned int d = 0; d < NDIM; ++d) vars[d] = d;

    for (unsigned int k = 0; k < d_PK1_stress_fcn_data[part].size(); ++k)
    {
        const PK1StressFcnData& pk1 = d_PK1_stress_fcn_data[part][k];
        if (pk1.n_qp_values == 0) continue;

        auto& qp_sys = equation_systems.get_system<ExplicitSystem>(getPK1QPStateSystemName(k));
        qp_sys.assemble_before_solve = false;
        qp_sys.assemble();

        if (use_present_data)
        {
            qp_sys.update();
            continue;
        }

        qp_sys.solution->zero();
        if (pk1.qp_data_init_fcn != nullptr)
        {
            FEDataInterpolation fe(dim, d_fe_data[part]);
            std::unique_ptr<QBase> qrule = QBase::build(pk1.quad_type, dim, pk1.quad_order);
            qrule->allow_rules_with_negative_weights = d_allow_rules_with_negative_weights;
            fe.attachQuadratureRule(qrule.get());
            fe.evalQuadraturePoints();
            fe.registerSystem(X_system, std::vector<int>(), vars);
            const size_t X_sys_idx = fe.registerInterpolatedSystem(X_system, vars, vars);
            std::vector<size_t> PK1_fcn_system_idxs;
            fe.setupInterpolatedSystemDataIndexes(PK1_fcn_system_idxs, pk1.system_data, &equation_systems);
            fe.init();

            const std::vector<libMesh::Point>& q_point = fe.getQuadraturePoints();
            const auto& fe_interp_var_data = fe.getVarInterpolation();
            const auto& fe_interp_grad_var_data = fe.getGradVarInterpolation();
            std::vector<const std::vector<double>*> PK1_var_data;
            std::vector<const std::vector<VectorValue<double>>*> PK1_grad_var_data;
            const DofMap& qp_dof_map = qp_sys.get_dof_map();
            std::vector<libMesh::dof_id_type> qp_dof_indices;
            std::vector<double> qp_init(pk1.n_qp_values, 0.0);
            TensorValue<double> FF;
            VectorValue<double> x;

            for (auto* elem : mesh.active_local_element_ptr_range())
            {
                fe.reinit(elem);
                fe.collectDataForInterpolation(elem);
                fe.interpolate(elem);
                const unsigned int n_qp = qrule->n_points();
                for (unsigned int qp = 0; qp < n_qp; ++qp)
                {
                    const libMesh::Point& X = q_point[qp];
                    const std::vector<double>& x_data = fe_interp_var_data[qp][X_sys_idx];
                    const std::vector<VectorValue<double>>& grad_x_data = fe_interp_grad_var_data[qp][X_sys_idx];
                    get_x_and_FF(x, FF, x_data, grad_x_data);
                    fe.setInterpolatedDataPointers(PK1_var_data, PK1_grad_var_data, PK1_fcn_system_idxs, elem, qp);
                    std::fill(qp_init.begin(), qp_init.end(), 0.0);
                    pk1.qp_data_init_fcn(
                        qp_init.data(), FF, x, X, elem, qp, PK1_var_data, PK1_grad_var_data, 0.0, pk1.ctx);
                    for (unsigned int v = 0; v < pk1.n_qp_values; ++v)
                    {
                        qp_dof_map.dof_indices(elem, qp_dof_indices, qp * pk1.n_qp_values + v);
                        TBOX_ASSERT(qp_dof_indices.size() == 1);
                        qp_sys.solution->set(qp_dof_indices[0], qp_init[v]);
                    }
                }
            }
        }
        qp_sys.solution->close();
        qp_sys.update();
    }
}

void
FEMechanicsBase::updatePK1StressQPData(const double current_time, const double new_time)
{
    for (unsigned int part = 0; part < d_meshes.size(); ++part)
    {
        if (!partHasStatefulPK1Stress(part)) continue;

        TBOX_ASSERT(d_X_vecs);
        EquationSystems& equation_systems = *d_equation_systems[part];
        MeshBase& mesh = equation_systems.get_mesh();
        const unsigned int dim = mesh.mesh_dimension();
        auto& X_system = equation_systems.get_system<ExplicitSystem>(getCurrentCoordinatesSystemName());
        PetscVector<double>& X_new_vec = d_X_vecs->get("new", part);
        PetscVector<double>& X_start_vec = d_X_vecs->get("current", part);
        std::vector<int> vars(NDIM);
        for (unsigned int d = 0; d < NDIM; ++d) vars[d] = d;

        for (unsigned int k = 0; k < d_PK1_stress_fcn_data[part].size(); ++k)
        {
            const PK1StressFcnData& pk1 = d_PK1_stress_fcn_data[part][k];
            if (pk1.n_qp_values == 0) continue;

            auto& qp_sys = equation_systems.get_system<ExplicitSystem>(getPK1QPStateSystemName(k));
            FEDataInterpolation fe(dim, d_fe_data[part]);
            std::unique_ptr<QBase> qrule = QBase::build(pk1.quad_type, dim, pk1.quad_order);
            qrule->allow_rules_with_negative_weights = d_allow_rules_with_negative_weights;
            fe.attachQuadratureRule(qrule.get());
            fe.evalQuadraturePoints();
            fe.registerSystem(X_system, std::vector<int>(), vars);
            const size_t X_new_sys_idx = fe.registerInterpolatedSystem(X_system, vars, vars, &X_new_vec);
            const size_t X_start_sys_idx = fe.registerInterpolatedSystem(X_system, vars, vars, &X_start_vec);
            std::vector<size_t> PK1_fcn_system_idxs;
            fe.setupInterpolatedSystemDataIndexes(PK1_fcn_system_idxs, pk1.system_data, &equation_systems);
            fe.init();

            const std::vector<libMesh::Point>& q_point = fe.getQuadraturePoints();
            const auto& fe_interp_var_data = fe.getVarInterpolation();
            const auto& fe_interp_grad_var_data = fe.getGradVarInterpolation();
            std::vector<const std::vector<double>*> PK1_var_data;
            std::vector<const std::vector<VectorValue<double>>*> PK1_grad_var_data;
            const DofMap& qp_dof_map = qp_sys.get_dof_map();
            std::vector<libMesh::dof_id_type> qp_dof_indices;
            std::vector<double> qp_old(pk1.n_qp_values, 0.0);
            std::vector<double> qp_new(pk1.n_qp_values, 0.0);
            TensorValue<double> FF_new, FF_start;
            VectorValue<double> x_new, x_start;

            for (auto* elem : mesh.active_local_element_ptr_range())
            {
                fe.reinit(elem);
                fe.collectDataForInterpolation(elem);
                fe.interpolate(elem);
                const unsigned int n_qp = qrule->n_points();
                for (unsigned int qp = 0; qp < n_qp; ++qp)
                {
                    const libMesh::Point& X = q_point[qp];
                    const std::vector<double>& x_new_data = fe_interp_var_data[qp][X_new_sys_idx];
                    const std::vector<VectorValue<double>>& grad_x_new_data =
                        fe_interp_grad_var_data[qp][X_new_sys_idx];
                    get_x_and_FF(x_new, FF_new, x_new_data, grad_x_new_data);

                    const std::vector<double>& x_start_data = fe_interp_var_data[qp][X_start_sys_idx];
                    const std::vector<VectorValue<double>>& grad_x_start_data =
                        fe_interp_grad_var_data[qp][X_start_sys_idx];
                    get_x_and_FF(x_start, FF_start, x_start_data, grad_x_start_data);

                    fe.setInterpolatedDataPointers(PK1_var_data, PK1_grad_var_data, PK1_fcn_system_idxs, elem, qp);
                    for (unsigned int v = 0; v < pk1.n_qp_values; ++v)
                    {
                        qp_dof_map.dof_indices(elem, qp_dof_indices, qp * pk1.n_qp_values + v);
                        TBOX_ASSERT(qp_dof_indices.size() == 1);
                        qp_old[v] = (*qp_sys.current_local_solution)(qp_dof_indices[0]);
                        qp_new[v] = qp_old[v];
                    }
                    pk1.qp_data_update_fcn(qp_new.data(),
                                           qp_old.data(),
                                           FF_new,
                                           FF_start,
                                           x_new,
                                           X,
                                           elem,
                                           qp,
                                           PK1_var_data,
                                           PK1_grad_var_data,
                                           current_time,
                                           new_time,
                                           pk1.ctx);
                    for (unsigned int v = 0; v < pk1.n_qp_values; ++v)
                    {
                        qp_dof_map.dof_indices(elem, qp_dof_indices, qp * pk1.n_qp_values + v);
                        qp_sys.solution->set(qp_dof_indices[0], qp_new[v]);
                    }
                }
            }
            qp_sys.solution->close();
            qp_sys.update();
        }
    }
}

void
FEMechanicsBase::initializeCoordinates(const unsigned int part)
{
    EquationSystems& equation_systems = *d_fe_data[part]->getEquationSystems();
    MeshBase& mesh = equation_systems.get_mesh();
    auto& X_system = equation_systems.get_system<ExplicitSystem>(getCurrentCoordinatesSystemName());
    const unsigned int X_sys_num = X_system.number();
    NumericVector<double>& X_coords = *X_system.solution;
    const bool identity_mapping = !d_coordinate_mapping_fcn_data[part].fcn;
    auto it = mesh.local_nodes_begin();
    const auto end_it = mesh.local_nodes_end();
    for (; it != end_it; ++it)
    {
        Node* n = *it;
        if (n->n_vars(X_sys_num))
        {
            TBOX_ASSERT(n->n_vars(X_sys_num) == NDIM);
            const libMesh::Point& X = *n;
            libMesh::Point x = X;
            if (!identity_mapping)
            {
                d_coordinate_mapping_fcn_data[part].fcn(x, X, d_coordinate_mapping_fcn_data[part].ctx);
            }
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                const int dof_index = n->dof_number(X_sys_num, d, 0);
                X_coords.set(dof_index, x(d));
            }
        }
    }
    X_coords.close();
    X_system.get_dof_map().enforce_constraints_exactly(X_system, &X_coords);
    copy_and_synch(X_coords,
                   *X_system.current_local_solution,
                   /*close_v_in*/ false);
}

void
FEMechanicsBase::updateCoordinateMapping(const unsigned int part)
{
    EquationSystems& equation_systems = *d_fe_data[part]->getEquationSystems();
    MeshBase& mesh = equation_systems.get_mesh();
    auto& X_system = equation_systems.get_system<ExplicitSystem>(getCurrentCoordinatesSystemName());
    const unsigned int X_sys_num = X_system.number();
    NumericVector<double>& X_coords = *X_system.solution;
    auto& dX_system = equation_systems.get_system<ExplicitSystem>(getDisplacementSystemName());
    const unsigned int dX_sys_num = dX_system.number();
    NumericVector<double>& dX_coords = *dX_system.solution;
    auto it = mesh.local_nodes_begin();
    const auto end_it = mesh.local_nodes_end();
    for (; it != end_it; ++it)
    {
        Node* n = *it;
        if (n->n_vars(X_sys_num))
        {
            TBOX_ASSERT(n->n_vars(X_sys_num) == NDIM);
            TBOX_ASSERT(n->n_vars(dX_sys_num) == NDIM);
            const libMesh::Point& X = *n;
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                const int X_dof_index = n->dof_number(X_sys_num, d, 0);
                const int dX_dof_index = n->dof_number(dX_sys_num, d, 0);
                dX_coords.set(dX_dof_index, X_coords(X_dof_index) - X(d));
            }
        }
    }
    copy_and_synch(dX_coords, *dX_system.current_local_solution);
}

void
FEMechanicsBase::initializeVelocity(const unsigned int part)
{
    EquationSystems& equation_systems = *d_fe_data[part]->getEquationSystems();
    MeshBase& mesh = equation_systems.get_mesh();
    auto& U_system = equation_systems.get_system<ExplicitSystem>(getVelocitySystemName());
    const unsigned int U_sys_num = U_system.number();
    NumericVector<double>& U_vec = *U_system.solution;
    VectorValue<double> U;
    if (!d_initial_velocity_fcn_data[part].fcn)
    {
        U.zero();
    }
    else
    {
        auto it = mesh.local_nodes_begin();
        const auto end_it = mesh.local_nodes_end();
        for (; it != end_it; ++it)
        {
            Node* n = *it;
            if (n->n_vars(U_sys_num))
            {
                TBOX_ASSERT(n->n_vars(U_sys_num) == NDIM);
                const libMesh::Point& X = *n;
                d_initial_velocity_fcn_data[part].fcn(U, X, d_initial_velocity_fcn_data[part].ctx);
            }
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                const int dof_index = n->dof_number(U_sys_num, d, 0);
                U_vec.set(dof_index, U(d));
            }
        }
    }
    U_vec.close();
    U_system.get_dof_map().enforce_constraints_exactly(U_system, &U_vec);
    copy_and_synch(U_vec, *U_system.current_local_solution, /*close_v_in*/ false);
}

std::string
FEMechanicsBase::getLibMeshRestartFileName(const std::string& restart_dump_dirname,
                                           unsigned int time_step_number,
                                           unsigned int part,
                                           const std::string& extension) const
{
    std::ostringstream file_name_prefix;
    file_name_prefix << restart_dump_dirname << "/libmesh_data_" << d_object_name << "_part_" << part << "."
                     << std::setw(6) << std::setfill('0') << std::right << time_step_number << "." << extension;
    return file_name_prefix.str();
}

void
FEMechanicsBase::setup_system_vectors(EquationSystems* equation_systems,
                                      const std::vector<std::string>& system_names,
                                      const std::vector<std::string>& vector_names)
{
    IBTK::setup_system_vectors(
        equation_systems, system_names, vector_names, RestartManager::getManager()->isFromRestart());
}

void
FEMechanicsBase::setup_system_vector(System& system, const std::string& vector_name)
{
    IBTK::setup_system_vector(system, vector_name, RestartManager::getManager()->isFromRestart());
}

/////////////////////////////// PRIVATE //////////////////////////////////////

void
FEMechanicsBase::commonConstructor(const std::string& object_name,
                                   const Pointer<Database>& input_db,
                                   const std::vector<libMesh::MeshBase*>& meshes,
                                   bool register_for_restart,
                                   const std::string& restart_read_dirname,
                                   unsigned int restart_restore_number)
{
    // Set the object name and register it with the restart manager.
    d_object_name = object_name;
    d_registered_for_restart = false;
    if (register_for_restart)
    {
        RestartManager::getManager()->registerRestartItem(d_object_name, this);
        d_registered_for_restart = true;
    }
    d_libmesh_restart_read_dir = restart_read_dirname;
    d_libmesh_restart_restore_number = restart_restore_number;

    // Store the mesh pointers.
    d_meshes = meshes;
    const auto n_parts = d_meshes.size();

    // Verify that the meshes don't contain any twisted elements (see the error
    // message for an explanation). This is only checked for volumetric elements.
    for (const libMesh::MeshBase* mesh : d_meshes)
    {
        if (mesh->mesh_dimension() == NDIM)
        {
            // The Jacobian calculation already asserts that J > 0, so we have
            // to sidestep that by computing contravariants here (which do not
            // have a sign check)
            //
            // We cannot use the provide Elem::volume() functions since some
            // (tri3) are unsigned while others (tet4) are signed
            FEMappingCache<NDIM, NDIM> mapping_cache(FEUpdateFlags::update_contravariants);

            MeshBase::const_element_iterator el_it = mesh->active_local_elements_begin();
            const MeshBase::const_element_iterator el_end = mesh->active_local_elements_end();
            for (; el_it != el_end; ++el_it)
            {
                const Elem* const elem = *el_it;

                quadrature_key_type key(elem->type(), libMesh::QGAUSS, libMesh::SECOND, false);
                auto& mapping = mapping_cache[key];
                mapping.reinit(elem);
                const auto& contravariants = mapping.getContravariants();
                for (const auto& contravariant : contravariants)
                {
                    if (contravariant.determinant() <= 0.0)
                    {
                        TBOX_ERROR(
                            "IBAMR requires that the Jacobian of each element must be positive, but\n"
                            "the present element has at least one point at which the Jacobian is\n"
                            "either negative or zero. This is a stronger requirement than what\n"
                            "libMesh imposes due to some additional internal assumptions about\n"
                            "the orientation of elements inside IBAMR.\n"
                            "\n"
                            "Here's libMesh's available information on this element:\n"
                            "\n"
                            << elem->get_info()
                            << "\n"
                               "\n"
                               "To get around this error, you will need to edit the problematic mesh\n"
                               "either by hand or with a CAD program.");
                    }
                }
            }
        }
    }

    // Set some default values.
    d_fe_order_position.resize(n_parts, INVALID_ORDER);
    d_fe_order_force.resize(n_parts, INVALID_ORDER);
    d_fe_order_pressure.resize(n_parts, INVALID_ORDER);
    d_fe_family_position.resize(n_parts, INVALID_FE);
    d_fe_family_force.resize(n_parts, INVALID_FE);
    d_fe_family_pressure.resize(n_parts, INVALID_FE);
    d_default_quad_type_stress.resize(n_parts, INVALID_Q_RULE);
    d_default_quad_type_force.resize(n_parts, INVALID_Q_RULE);
    d_default_quad_type_pressure.resize(n_parts, INVALID_Q_RULE);
    d_default_quad_order_stress.resize(n_parts, INVALID_ORDER);
    d_default_quad_order_force.resize(n_parts, INVALID_ORDER);
    d_default_quad_order_pressure.resize(n_parts, INVALID_ORDER);
    d_libmesh_restart_file_extension = "xdr";
    d_libmesh_partitioner_type = LIBMESH_DEFAULT;

    // Initialize function data to nullptr.
    d_coordinate_mapping_fcn_data.resize(n_parts);
    d_initial_velocity_fcn_data.resize(n_parts);
    d_PK1_stress_fcn_data.resize(n_parts);
    d_PK1_qp_max_n_qp.resize(n_parts);
    d_lag_body_force_fcn_data.resize(n_parts);
    d_lag_surface_pressure_fcn_data.resize(n_parts);
    d_lag_surface_force_fcn_data.resize(n_parts);

    // Indicate that all of the parts do NOT use static pressures by default.
    d_static_pressure_part.resize(n_parts, false);
    d_static_pressure_proj_type.resize(n_parts, UNKNOWN_PRESSURE_TYPE);
    d_static_pressure_dU_dJ_fcn.resize(n_parts, nullptr);

    // Indicate that all of the parts do NOT use dynamic pressures by default.
    d_dynamic_pressure_part.resize(n_parts, false);
    d_dynamic_pressure_proj_type.resize(n_parts, UNKNOWN_PRESSURE_TYPE);
    d_dynamic_pressure_d2U_dJ2_fcn.resize(n_parts, nullptr);

    // Determine whether we should use first-order or second-order shape
    // functions for each part of the structure.
    for (unsigned int part = 0; part < n_parts; ++part)
    {
        const MeshBase& mesh = *meshes[part];
        bool mesh_has_first_order_elems = false;
        bool mesh_has_second_order_elems = false;
        auto el_it = mesh.elements_begin();
        const auto el_end = mesh.elements_end();
        for (; el_it != el_end; ++el_it)
        {
            const Elem* const elem = *el_it;
            mesh_has_first_order_elems = mesh_has_first_order_elems || elem->default_order() == FIRST;
            mesh_has_second_order_elems = mesh_has_second_order_elems || elem->default_order() == SECOND;
        }
        int mesh_has_elems[2] = { mesh_has_first_order_elems ? 1 : 0, mesh_has_second_order_elems ? 1 : 0 };
        IBTK_MPI::maxReduction(mesh_has_elems, 2);
        mesh_has_first_order_elems = mesh_has_elems[0] != 0;
        mesh_has_second_order_elems = mesh_has_elems[1] != 0;
        if ((mesh_has_first_order_elems && mesh_has_second_order_elems) ||
            (!mesh_has_first_order_elems && !mesh_has_second_order_elems))
        {
            TBOX_ERROR(d_object_name << "::FEMechanicsBase():\n"
                                     << "  each FE mesh part must contain only FIRST "
                                        "order elements or only SECOND order elements"
                                     << std::endl);
        }
        d_fe_family_position[part] = LAGRANGE;
        d_fe_family_force[part] = LAGRANGE;
        d_fe_family_pressure[part] = LAGRANGE;
        d_default_quad_type_stress[part] = QGAUSS;
        d_default_quad_type_force[part] = QGAUSS;
        d_default_quad_type_pressure[part] = QGAUSS;
        if (mesh_has_first_order_elems)
        {
            d_fe_order_position[part] = FIRST;
            d_fe_order_force[part] = FIRST;
            d_fe_order_pressure[part] = FIRST;
            d_default_quad_order_stress[part] = THIRD;
            d_default_quad_order_force[part] = THIRD;
            d_default_quad_order_pressure[part] = THIRD;
        }
        if (mesh_has_second_order_elems)
        {
            d_fe_order_position[part] = SECOND;
            d_fe_order_force[part] = SECOND;
            d_fe_order_pressure[part] = SECOND;
            d_default_quad_order_stress[part] = FIFTH;
            d_default_quad_order_force[part] = FIFTH;
            d_default_quad_order_pressure[part] = FIFTH;
        }
    }

    // Initialize object with data read from the input and restart databases.
    bool from_restart = RestartManager::getManager()->isFromRestart();
    if (from_restart) getFromRestart();
    if (input_db) getFromInput(input_db, from_restart);

    // Report configuration for each part.
    for (unsigned int part = 0; part < n_parts; ++part)
    {
        pout << "\n";
        pout << d_object_name << ": mesh part " << part << " is using ";
        if ((d_fe_family_position[part] == d_fe_family_force[part]) &&
            (d_fe_family_force[part] == d_fe_family_pressure[part]) &&
            (d_fe_order_position[part] == d_fe_order_force[part]) &&
            (d_fe_order_force[part] == d_fe_order_pressure[part]))
        {
            pout << Utility::enum_to_string<Order>(d_fe_order_position[part]) << " order "
                 << Utility::enum_to_string<FEFamily>(d_fe_family_position[part]) << " finite elements.\n";
        }
        else
        {
            pout << "  " << Utility::enum_to_string<Order>(d_fe_order_position[part]) << " order "
                 << Utility::enum_to_string<FEFamily>(d_fe_family_position[part]) << " elements for positions\n"
                 << "  " << Utility::enum_to_string<Order>(d_fe_order_force[part]) << " order "
                 << Utility::enum_to_string<FEFamily>(d_fe_family_pressure[part]) << " elements for forces\n"
                 << "  " << Utility::enum_to_string<Order>(d_fe_order_pressure[part]) << " order "
                 << Utility::enum_to_string<FEFamily>(d_fe_family_pressure[part]) << " elements for pressures\n";
        }
        pout << "\n";
    }

    // Setup timers.
    auto set_timer = [&](const char* name) { return TimerManager::getManager()->getTimer(name); };
    IBAMR_DO_ONCE(t_assemble_interior_force_density_rhs =
                      set_timer("IBAMR::FEMechanicsBase::assembleInteriorForceDensityRHS()"););
}

void
FEMechanicsBase::getFromInput(const Pointer<Database>& db, bool /*is_from_restart*/)
{
    // libMesh parallelization settings.
    d_libmesh_partitioner_type =
        string_to_enum<LibmeshPartitionerType>(db->getStringWithDefault("libmesh_partitioner_type", "LIBMESH_DEFAULT"));

    // Restart settings.
    if (db->isString("libmesh_restart_file_extension"))
    {
        d_libmesh_restart_file_extension = db->getString("libmesh_restart_file_extension");
    }
    else
    {
        d_libmesh_restart_file_extension = "xdr";
    }

    // FEProjector settings.
    if (db->keyExists("FEProjector"))
    {
        d_fe_projector_db = db->getDatabase("FEProjector");
    }
    else
    {
        d_fe_projector_db = new InputDatabase("FEProjector");
    }

    // Force computation settings.
    if (db->isBool("use_consistent_mass_matrix"))
        d_use_consistent_mass_matrix = db->getBool("use_consistent_mass_matrix");
    if (db->isBool("allow_rules_with_negative_weights"))
        d_allow_rules_with_negative_weights = db->getBool("allow_rules_with_negative_weights");

    // Pressure settings.
    if (db->isDouble("static_pressure_kappa")) d_static_pressure_kappa = db->getDouble("static_pressure_kappa");
    if (db->isDouble("static_pressure_stab_param"))
        d_static_pressure_stab_param = db->getDouble("static_pressure_stab_param");

    if (db->isDouble("dynamic_pressure_kappa")) d_dynamic_pressure_kappa = db->getDouble("dynamic_pressure_kappa");
    if (db->isDouble("dynamic_pressure_stab_param"))
        d_dynamic_pressure_stab_param = db->getDouble("dynamic_pressure_stab_param");

    // Restart settings.
    if (db->isString("libmesh_restart_file_extension"))
    {
        d_libmesh_restart_file_extension = db->getString("libmesh_restart_file_extension");
    }
    else
    {
        d_libmesh_restart_file_extension = "xdr";
    }
    if (db->isString("libmesh_partitioner_type"))
        d_libmesh_partitioner_type = string_to_enum<LibmeshPartitionerType>(db->getString("libmesh_partitioner_type"));

    // Other settings.
    if (db->keyExists("do_log"))
        d_do_log = db->getBool("do_log");
    else if (db->keyExists("enable_logging"))
        d_do_log = db->getBool("enable_logging");
}

void
FEMechanicsBase::getFromRestart()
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
    int ver = db->getInteger("FE_MECHANICS_BASE_VERSION");
    if (ver != FE_MECHANICS_BASE_VERSION)
    {
        TBOX_ERROR(d_object_name << ":  Restart file version different than class version." << std::endl);
    }
    d_use_consistent_mass_matrix = db->getBool("d_use_consistent_mass_matrix");
    d_libmesh_partitioner_type = string_to_enum<LibmeshPartitionerType>(db->getString("d_libmesh_partitioner_type"));
}

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
