## ---------------------------------------------------------------------
##
## Copyright (c) 2020 - 2020 by the IBAMR developers
## All rights reserved.
##
## This file is part of IBAMR.
##
## IBAMR is free software and is distributed under the 3-clause BSD
## license. The full text of the license can be found in the file
## COPYRIGHT at the top level directory of IBAMR.
##
## ---------------------------------------------------------------------

ADD_CUSTOM_TARGET(tests)

# We use the list of test directories in two ways:
# 1. each test is added to a target tests-dir so that, e.g., 'make tests-IBFE'
#    only compiles the IBFE tests.
# 2. all input and output files in these source directories are symlinked into
#    their corresponding build directories.
SET(TEST_DIRECTORIES CIB ConstraintIB IB IBFE IIM IMP IBTK adv_diff advect coarsen
  complex_fluids external fe_mechanics interpolate level_set multiphase_flow
  navier_stokes phase_change physical_boundary refine spread vc_navier_stokes wave_tank)

FOREACH(_dir ${TEST_DIRECTORIES})
  ADD_CUSTOM_TARGET("tests-${_dir}")
  ADD_DEPENDENCIES(tests "tests-${_dir}")
ENDFOREACH()

# TODO - we should clean up these macros so we don't have 3 macros that do
# basically the same thing

# Convenience macro that sets up an executable target which links against
# _target_link. For example, if the inputs are Foo, bar.cpp, and quux then we
# create a target Foo_bar in directory Foo which depends on quux.
MACRO(SETUP _dir _src _target_link)
  GET_FILENAME_COMPONENT(_out_name "${_src}" NAME_WE)
  SET(_target "tests-${_dir}_${_out_name}")
  ADD_EXECUTABLE(${_target} EXCLUDE_FROM_ALL "${_dir}/${_src}")
  SET_TARGET_PROPERTIES(${_target}
    PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY
    "${CMAKE_BINARY_DIR}/tests/${_dir}"
    OUTPUT_NAME
    ${_out_name}
    )
  TARGET_COMPILE_OPTIONS(${_target} PUBLIC -DSOURCE_DIR="${CMAKE_SOURCE_DIR}/tests/${_dir}/")
  TARGET_LINK_LIBRARIES(${_target} PRIVATE "${_target_link}")
  ADD_DEPENDENCIES("tests-${_dir}" ${_target})
ENDMACRO()

# Like the last one, but for 2d targets. For example, if the inputs are Foo and
# bar.cpp then we create a target Foo_bar_2d in directory Foo which depends on
# IBAMR2d.
MACRO(SETUP_2D _dir _src)
  GET_FILENAME_COMPONENT(_dest "${_src}" NAME_WE)
  SET(_out_name "${_dest}_2d")
  SET(_target "tests-${_dir}_${_out_name}")
  ADD_EXECUTABLE(${_target} EXCLUDE_FROM_ALL "${_dir}/${_src}")
  SET_TARGET_PROPERTIES(${_target}
    PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY
    "${CMAKE_BINARY_DIR}/tests/${_dir}"
    OUTPUT_NAME
    ${_out_name}
    )
  TARGET_COMPILE_OPTIONS(${_target} PUBLIC -DSOURCE_DIR="${CMAKE_SOURCE_DIR}/tests/${_dir}/")
  TARGET_LINK_LIBRARIES(${_target} PRIVATE IBAMR2d)
  ADD_DEPENDENCIES("tests-${_dir}" ${_target})
ENDMACRO()

# Like the last one, but for 3d targets. For example, if the inputs are Foo and
# bar.cpp then we create a target Foo_bar_3d in directory Foo which depends on
# IBAMR3d.
MACRO(SETUP_3D _dir _src)
  GET_FILENAME_COMPONENT(_dest "${_src}" NAME_WE)
  SET(_out_name "${_dest}_3d")
  SET(_target "tests-${_dir}_${_out_name}")
  ADD_EXECUTABLE(${_target} EXCLUDE_FROM_ALL "${_dir}/${_src}")
  SET_TARGET_PROPERTIES(${_target}
    PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY
    "${CMAKE_BINARY_DIR}/tests/${_dir}"
    OUTPUT_NAME
    ${_out_name}
    )
  TARGET_COMPILE_OPTIONS(${_target} PUBLIC -DSOURCE_DIR="${CMAKE_SOURCE_DIR}/tests/${_dir}/")
  TARGET_LINK_LIBRARIES(${_target} PRIVATE IBAMR3d)
  ADD_DEPENDENCIES(tests-${_dir} ${_target})
ENDMACRO()

# adv_diff:
SETUP_2D(adv_diff adv_diff_02.cpp)
SETUP_2D(adv_diff adv_diff_03.cpp)
SETUP_2D(adv_diff adv_diff_convec_opers.cpp)
SETUP_2D(adv_diff adv_diff_regridding.cpp)
SETUP_2D(adv_diff bp_adv_diff_01.cpp)
SETUP_2D(adv_diff bp_adv_diff_02.cpp)
SETUP_2D(adv_diff bp_adv_diff_zero_flux.cpp)
SETUP_2D(adv_diff bp_free_convection.cpp)

SETUP_3D(adv_diff adv_diff_01.cpp)
SETUP_3D(adv_diff adv_diff_02.cpp)
SETUP_3D(adv_diff adv_diff_convec_opers.cpp)

# advect:
SETUP_2D(advect advect_01.cpp)
SETUP_2D(advect advect_registration_order.cpp)
SETUP_3D(advect advect_01.cpp)

# coarsen:
SETUP_2D(coarsen rt0_coarsen_01.cpp)
SETUP_3D(coarsen rt0_coarsen_01.cpp)

# complex_fluids:
SETUP(complex_fluids cf_four_roll_mill.cpp IBAMR2d)
SETUP_2D(complex_fluids cf_relaxation_op_01.cpp)
SETUP_2D(complex_fluids cf_forcing_op_01.cpp)
SETUP_2D(complex_fluids cf_ucd.cpp)

SETUP_3D(complex_fluids cf_relaxation_op_01.cpp)
SETUP_3D(complex_fluids cf_forcing_op_01.cpp)
SETUP_3D(complex_fluids cf_ucd.cpp)

# external:
SETUP(external eelgenerator3d.cpp IBAMR2d)
SETUP(external array_01.cpp IBAMR2d)
SETUP(external array_02.cpp IBAMR2d)
SETUP(external array_03.cpp IBAMR2d)
SETUP(external array_04.cpp IBAMR2d)
SETUP(external message_stream_01.cpp IBAMR2d)
SETUP(external bin_pack_01.cpp IBAMR2d)
SETUP(external patch_data_types.cpp IBAMR2d)
SETUP(external parallel_buffer_01.cpp IBAMR2d)
SETUP(external binary_tree_01.cpp IBAMR2d)

# fe_mechanics:
IF(${IBAMR_HAVE_LIBMESH})
  SETUP_2D(fe_mechanics fe_mechanics_ex0.cpp)
  SETUP_3D(fe_mechanics fe_mechanics_ex0.cpp)
ENDIF()

# interpolate:
SETUP_2D(interpolate interpolate_01.cpp)
SETUP_3D(interpolate interpolate_01.cpp)

# level_set:
IF(${IBAMR_HAVE_LIBMESH})
  SETUP_2D(level_set fe_surface_distance.cpp)
  SETUP_3D(level_set fe_surface_distance.cpp)
ENDIF()
SETUP_2D(level_set relaxation_ls.cpp)
SETUP_3D(level_set relaxation_ls.cpp)
SETUP_2D(level_set heaviside_integrals.cpp)
SETUP_3D(level_set heaviside_integrals.cpp)
SETUP_2D(level_set mass_loss_correction.cpp)
SETUP_3D(level_set mass_loss_correction.cpp)

# multiphase_flow:
SETUP(multiphase_flow free_falling_cyl_cib.cpp IBAMR2d)
SETUP(multiphase_flow rotating_barge_cib.cpp IBAMR2d)
SETUP(multiphase_flow check_hydro_force.cpp IBAMR2d)
SETUP(multiphase_flow high_density_droplet.cpp IBAMR2d)
SETUP(multiphase_flow water_entry_circular_cylinder.cpp IBAMR2d)

# navier_stokes:
SETUP_2D(navier_stokes stokes_petsc_level_solver_solution.cpp)
SETUP_2D(navier_stokes stokes_petsc_level_solver_boundary.cpp)
SETUP_2D(navier_stokes stokes_petsc_level_solver_bc_objects.cpp)
SETUP_3D(navier_stokes stokes_petsc_level_solver_bc_objects.cpp)
SETUP_2D(navier_stokes navier_stokes_01.cpp)
SETUP_3D(navier_stokes navier_stokes_01.cpp)
SETUP_2D(navier_stokes poiseuille_flow.cpp)
SETUP_2D(navier_stokes stokes_operator.cpp)
SETUP_3D(navier_stokes stokes_operator.cpp)
SETUP_2D(navier_stokes stokes_operator_open_boundary.cpp)
SETUP_2D(navier_stokes stokes_level_solver_open_boundary.cpp)
SETUP_3D(navier_stokes stokes_level_solver_open_boundary.cpp)
SETUP_2D(navier_stokes traction_corner_accuracy.cpp)
SETUP_2D(navier_stokes divergence_free_phys_bdry_op.cpp)
SETUP_3D(navier_stokes divergence_free_phys_bdry_op.cpp)
SETUP_2D(navier_stokes partition_independence.cpp)
SETUP_3D(navier_stokes partition_independence.cpp)
SETUP_2D(navier_stokes stokes_fac_restriction.cpp)
SETUP_2D(navier_stokes stokes_fac_sweep_ghost_values.cpp)
SETUP_2D(navier_stokes stokes_fac_default_bcs.cpp)
SETUP_2D(navier_stokes stokes_fac_open_boundary.cpp)
SETUP_3D(navier_stokes stokes_fac_open_boundary.cpp)

# phase_change:
SETUP_2D(phase_change phase_change_01.cpp)

# physical_boundary:
SETUP(physical_boundary extrapolation_01.cpp IBAMR2d)
SETUP_3D(physical_boundary extrapolation_01.cpp)
SETUP_2D(physical_boundary 01.cpp)
SETUP_3D(physical_boundary 01.cpp)
SETUP_2D(physical_boundary staggered_helper.cpp)
SETUP_3D(physical_boundary staggered_helper.cpp)

# refine:
SETUP_2D(refine cell_no_corners_fill_pattern.cpp)
SETUP_3D(refine cell_no_corners_fill_pattern.cpp)
SETUP_2D(refine gridding_patch_layout.cpp)
SETUP_3D(refine gridding_patch_layout.cpp)
SETUP_3D(refine large_box_01.cpp)
SETUP_3D(refine large_box_02.cpp)
SETUP_2D(refine ghost_fill_near_physical_boundary.cpp)
SETUP_2D(refine in_place_fill.cpp)
SETUP_3D(refine in_place_fill.cpp)
SETUP_2D(refine equivalence_classes.cpp)
SETUP_3D(refine equivalence_classes.cpp)
SETUP_2D(refine outer_data_sources.cpp)
SETUP_3D(refine outer_data_sources.cpp)
SETUP_2D(refine overlap.cpp)
SETUP_3D(refine overlap.cpp)
SETUP_3D(refine regular_boundary_sides_01.cpp)
SETUP_2D(refine reset_fill_pattern.cpp)
SETUP_2D(refine reset_source_scratch.cpp)
SETUP_2D(refine rt0_refine_01.cpp)
SETUP_3D(refine rt0_refine_01.cpp)
SETUP_2D(refine side_no_corners_fill_pattern.cpp)
SETUP_3D(refine side_no_corners_fill_pattern.cpp)
SETUP_2D(refine variable_fill_pattern.cpp)
SETUP_3D(refine variable_fill_pattern.cpp)
SETUP_2D(refine fill_string_copy.cpp)
SETUP_3D(refine fill_string_copy.cpp)
SETUP_2D(refine tag_buffer_layout.cpp)
SETUP_3D(refine tag_buffer_layout.cpp)

# spread:
IF(${IBAMR_HAVE_LIBMESH})
  SETUP_2D(spread spread_01.cpp)
  SETUP_3D(spread spread_01.cpp)
  SETUP_2D(spread spread_02.cpp)
  SETUP_3D(spread spread_02.cpp)
  SETUP_2D(spread spread_03.cpp)
ENDIF()

# vc_navier_stokes:
SETUP_2D(vc_navier_stokes vc_navier_stokes_01.cpp)
SETUP_3D(vc_navier_stokes vc_navier_stokes_01.cpp)
SETUP_2D(vc_navier_stokes vc_traction_velocity_bc.cpp)
SETUP_2D(vc_navier_stokes vc_traction_velocity_regrid.cpp)
SETUP_2D(vc_navier_stokes vc_traction_velocity_transpose.cpp)
SETUP_2D(vc_navier_stokes vc_mu_ghost.cpp)
SETUP_3D(vc_navier_stokes vc_mu_ghost.cpp)

# wave_tank:
IF(${IBAMR_HAVE_LIBMESH})
  SETUP(wave_tank nwt_cylinder.cpp IBAMR2d)
  SETUP(wave_tank nwt.cpp IBAMR2d)
ENDIF()

# CIB:
SETUP(CIB cib_plate.cpp IBAMR2d)
SETUP(CIB cib_coupling_adjoint.cpp IBAMR2d)
SETUP(CIB cib_double_shell.cpp IBAMR3d)

# ConstraintIB:
SETUP(ConstraintIB oscillating_rigid_cylinder.cpp IBAMR2d)

# IB:
SETUP(IB explicit_ex0.cpp IBAMR2d)
SETUP(IB explicit_ex1.cpp IBAMR2d)
SETUP(IB ib_body_force.cpp IBAMR2d)
SETUP(IB ib_body_force_kirchhoff.cpp IBAMR3d)
SETUP_2D(IB interpolation_spreading_adjoint.cpp)
SETUP_2D(IB interpolated_velocity_divergence.cpp)
SETUP_3D(IB interpolated_velocity_divergence.cpp)

# IBFE:
IF(${IBAMR_HAVE_LIBMESH})
  SETUP(IBFE interpolate_velocity_02.cpp IBAMR2d)

  SETUP_2D(IBFE explicit_ex0.cpp)
  SETUP_2D(IBFE explicit_ex1.cpp)
  SETUP_2D(IBFE explicit_ex4.cpp)
  SETUP_2D(IBFE explicit_ex5.cpp)
  SETUP_2D(IBFE explicit_ex5_strategy_set.cpp)
  SETUP_2D(IBFE explicit_ex8.cpp)
  SETUP_2D(IBFE interpolate_velocity_01.cpp)
  SETUP_2D(IBFE ib_partitioning_01.cpp)
  SETUP_2D(IBFE ib_partitioning_02.cpp)
  SETUP_2D(IBFE zero_exterior_values.cpp)

  SETUP_3D(IBFE explicit_ex2.cpp)
  SETUP_3D(IBFE explicit_ex4.cpp)
  SETUP_3D(IBFE explicit_ex5.cpp)
  SETUP_3D(IBFE ib_partitioning_01.cpp)
  SETUP_3D(IBFE ib_partitioning_02.cpp)
  SETUP_3D(IBFE instrument_panel_01.cpp)
  SETUP_3D(IBFE interpolate_velocity_01.cpp)
  SETUP_3D(IBFE zero_exterior_values.cpp)
ENDIF()

# IMP:
IF(${IBAMR_HAVE_LIBMESH})
  SETUP_2D(IMP explicit_ex0.cpp)
  SETUP_2D(IMP traction_seam_layouts.cpp)
ENDIF()

# IIM:
IF(${IBAMR_HAVE_LIBMESH})

  SETUP(IIM poiseuille_flow.cpp IBAMR2d)
  SETUP(IIM taylor_couette_2d.cpp IBAMR2d)
  SETUP(IIM flow_past_cylinder.cpp IBAMR2d)

  SETUP(IIM hagen_poiseuille_flow.cpp IBAMR3d)
  SETUP(IIM taylor_couette_3d.cpp IBAMR3d)
  SETUP(IIM flow_past_sphere.cpp IBAMR3d)
ENDIF()

# IBTK:
SETUP(IBTK equal_eps.cpp IBAMR2d)
SETUP(IBTK hierarchy_callbacks.cpp IBAMR2d)
SETUP(IBTK ibtk_init.cpp IBAMR2d)
SETUP(IBTK ibtk_mpi.cpp IBAMR2d)
SETUP(IBTK ldata_01.cpp IBAMR2d)
SETUP(IBTK mpi_type_wrappers.cpp IBAMR2d)
SETUP(IBTK petsc_options_file.cpp IBAMR2d)
SETUP(IBTK petsc_mffd_jacobian_operator_01.cpp IBAMR2d)
SETUP(IBTK child_integrators.cpp IBAMR2d)
SETUP(IBTK version_macros.cpp IBAMR2d)
SETUP(IBTK restart_cleaner_interface_test.cpp IBAMR2d)
SETUP(IBTK restart_cleaner_function_test.cpp IBAMR2d)
SETUP(IBTK string_utilities.cpp IBAMR2d)

IF(${IBAMR_HAVE_LIBMESH})
  SETUP(IBTK elem_hmax_01.cpp IBAMR2d)
  SETUP(IBTK elem_hmax_02.cpp IBAMR3d)
  SETUP(IBTK fe_values_01.cpp IBAMR2d)
  SETUP(IBTK fe_values_02.cpp IBAMR2d)
  SETUP(IBTK fischer_guess_01.cpp IBAMR2d)
  SETUP(IBTK jacobian_calc_01.cpp IBAMR2d)
  SETUP(IBTK mapping_01.cpp IBAMR2d)
  SETUP(IBTK subdomain_level_translation_01.cpp IBAMR2d)

  SETUP_2D(IBTK active_patch_elem_order_01.cpp)
  SETUP_2D(IBTK bounding_boxes_01.cpp)
  SETUP_2D(IBTK multilevel_fe_01.cpp)
ENDIF()
SETUP_2D(IBTK boundary_boxes_01.cpp)
SETUP_2D(IBTK box_utilities_01.cpp)
SETUP_2D(IBTK cc_poisson_hypre_cf_boundary.cpp)
SETUP_2D(IBTK curl_01.cpp)
SETUP_2D(IBTK data_synchronization.cpp)
SETUP_2D(IBTK snapshot_cache_01.cpp)
SETUP_2D(IBTK ghost_accumulation_01.cpp)
SETUP_2D(IBTK ghost_accumulation_02.cpp)
SETUP_2D(IBTK ghost_indices_01.cpp)
SETUP_2D(IBTK hierarchy_avg_data_01.cpp)
SETUP_2D(IBTK hierarchy_avg_data_02.cpp)
SETUP_2D(IBTK hypre_copy.cpp)
SETUP_2D(IBTK interpolation_utilities.cpp)
SETUP_2D(IBTK filename_utilities.cpp)
SETUP_2D(IBTK laplace_01.cpp)
SETUP_2D(IBTK laplace_02.cpp)
SETUP_2D(IBTK laplace_03.cpp)
SETUP_2D(IBTK laplace_grad_01.cpp)
SETUP_2D(IBTK petsc_level_solver_solution.cpp)
SETUP_2D(IBTK nodal_interpolation_01.cpp)
SETUP_2D(IBTK patch_boundary_values.cpp)
SETUP_2D(IBTK phys_boundary_ops.cpp)
SETUP_2D(IBTK physical_domain_geometry.cpp)
SETUP_2D(IBTK poisson_01.cpp)
SETUP_2D(IBTK sc_poisson.cpp)
SETUP_2D(IBTK prolongation_mat.cpp)
SETUP_2D(IBTK samraidatacache_01.cpp)
SETUP_2D(IBTK sc_poisson_hypre_cf_boundary.cpp)
SETUP_2D(IBTK secondary_hierarchy_01.cpp)
SETUP_2D(IBTK side_operator_directions.cpp)
SETUP_2D(IBTK vc_viscous_solver.cpp)
SETUP_2D(IBTK helmholtz.cpp)
SETUP_2D(IBTK index_utilities.cpp)
SETUP_2D(IBTK pointwise_function.cpp)
SETUP_2D(IBTK pointwise_function_symmetry.cpp)
SETUP_2D(IBTK marker_points_01.cpp)
SETUP_2D(IBTK marker_points_02.cpp)
SETUP_2D(IBTK l_data_manager_redistribution_01.cpp)
SETUP_2D(IBTK l_data_manager_move_structures_01.cpp)
SETUP_2D(IBTK l_data_manager_periodic_images.cpp)
SETUP_2D(IBTK l_data_manager_periodic_spread.cpp)
SETUP_2D(IBTK l_data_manager_two_levels.cpp)
SETUP_2D(IBTK lagrangian_patch_faces.cpp)
SETUP_2D(IBTK le_interactor_paths.cpp)
SETUP_2D(IBTK l_data_manager_periodic_ghost_shift_01.cpp)
SETUP_2D(IBTK cf_interface.cpp)
SETUP_2D(IBTK refine_physical_extrapolation.cpp)
SETUP_2D(IBTK interface_face_ghost_copy.cpp)
SETUP_2D(IBTK transfer_operator_registration.cpp)
SETUP_2D(IBTK fac_coarse_fine_ghost_values.cpp)
SETUP_2D(IBTK fac_sweep_ghost_values.cpp)
SETUP_2D(IBTK ghost_cell_reset.cpp)
SETUP_2D(IBTK sc_poisson_cf_boundary.cpp)
SETUP_2D(IBTK vc_viscous_level_solver_boundary.cpp)

IF(${IBAMR_HAVE_LIBMESH})
  SETUP_3D(IBTK bounding_boxes_01.cpp)
  SETUP_3D(IBTK multilevel_fe_01.cpp)
ENDIF()
SETUP_3D(IBTK boundary_boxes_01.cpp)
SETUP_3D(IBTK box_utilities_01.cpp)
SETUP_3D(IBTK curl_01.cpp)
SETUP_3D(IBTK data_synchronization.cpp)
SETUP_3D(IBTK edge_spread_01.cpp)
SETUP_3D(IBTK ghost_accumulation_01.cpp)
SETUP_3D(IBTK ghost_indices_01.cpp)
SETUP_3D(IBTK interpolation_utilities.cpp)
SETUP_3D(IBTK laplace_01.cpp)
SETUP_3D(IBTK laplace_02.cpp)
SETUP_3D(IBTK laplace_03.cpp)
SETUP_3D(IBTK laplace_grad_01.cpp)
SETUP_3D(IBTK nodal_interpolation_01.cpp)
SETUP_3D(IBTK petsc_vector_norms.cpp)
SETUP_3D(IBTK phys_boundary_ops.cpp)
SETUP_3D(IBTK poisson_01.cpp)
SETUP_3D(IBTK prolongation_mat.cpp)
SETUP_3D(IBTK samraidatacache_01.cpp)
SETUP_3D(IBTK sc_poisson_hypre_cf_boundary.cpp)
SETUP_3D(IBTK side_operator_directions.cpp)
SETUP_3D(IBTK vc_viscous_solver.cpp)
SETUP_3D(IBTK helmholtz.cpp)
SETUP_3D(IBTK index_utilities.cpp)
SETUP_3D(IBTK pointwise_function.cpp)
SETUP_3D(IBTK cf_interface.cpp)
SETUP_3D(IBTK interface_face_ghost_copy.cpp)
SETUP_3D(IBTK transfer_operator_registration.cpp)
SETUP_3D(IBTK fac_coarse_fine_ghost_values.cpp)
SETUP_3D(IBTK sc_poisson_cf_boundary.cpp)
SETUP_3D(IBTK vc_viscous_level_solver_boundary.cpp)
SETUP_3D(IBTK l_data_manager_periodic_images.cpp)
SETUP_3D(IBTK l_data_manager_periodic_spread.cpp)
SETUP_3D(IBTK lagrangian_patch_faces.cpp)
SETUP_3D(IBTK le_interactor_paths.cpp)

ADD_CUSTOM_COMMAND(TARGET tests
  POST_BUILD
  COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_SOURCE_DIR}/attest ${CMAKE_BINARY_DIR}/attest)

# Set up the input, output, and PETSc options files. Since these files aren't
# used by the build system we use a shell script to find them every time
# 'make test' is run rather than evaluating the glob when cmake generates the
# build system.
FOREACH(_dir ${TEST_DIRECTORIES})
  ADD_CUSTOM_COMMAND(TARGET "tests-${_dir}"
    POST_BUILD
    COMMAND bash ${CMAKE_SOURCE_DIR}/tests/link-test-files.sh
    ${CMAKE_SOURCE_DIR}/tests/${_dir} ${CMAKE_BINARY_DIR}/tests/${_dir}
    VERBATIM)
ENDFOREACH()

# Find numdiff, if possible (we only need it for tests so its not essential that
# we find it now)
FIND_PROGRAM(NUMDIFF_EXECUTABLE NAMES numdiff HINTS ${NUMDIFF_ROOT} PATH_SUFFIXES bin)

IF ("${NUMDIFF_EXECUTABLE}" STREQUAL "NUMDIFF_EXECUTABLE-NOTFOUND")
  MESSAGE(WARNING "\
The configuration script was not able to locate numdiff. If you want to run \
the test suite you will need to either edit attest.conf, specify the path to \
numdiff to attest, or rerun CMake with the argument NUMDIFF_ROOT specifying \
numdiff's root installation directory.")
  # clear the value so that attest.conf doesn't contain an invalid path
  SET(NUMDIFF_EXECUTABLE "")
ENDIF()

# Set up the default attest configuration file:
CONFIGURE_FILE(${CMAKE_SOURCE_DIR}/tests/attest.conf.in
  ${CMAKE_BINARY_DIR}/attest.conf)

# For the time being, run `attest` as if it were a single test.
SET(disabled_tests)
LIST(APPEND disabled_tests "mpirun=[3-9]")
LIST(APPEND disabled_tests "explicit_ex2_3d.nodal_quadrature.input")
LIST(APPEND disabled_tests "explicit_ex5_3d.mpirun=2.input")
LIST(APPEND disabled_tests "explicit_ex8_2d.input")
LIST(APPEND disabled_tests "explicit_ex8_2d.scratch_hier.input")
LIST(APPEND disabled_tests "nwt_cylinder")
# the LU CIB test is fine, the others are much slower
LIST(APPEND disabled_tests "cib_double_shell.input")
LIST(APPEND disabled_tests "cib_double_shell.cholesky.input")
LIST(JOIN disabled_tests "|" disabled_test_regex)
ADD_TEST(
  NAME autotests
  # GitHub's Linux testers only have two cores
  COMMAND "${CMAKE_SOURCE_DIR}/attest"
    "-j2"
    "--verbose"
    "--test-timeout=120"
     -E
     "${disabled_test_regex}"
  WORKING_DIRECTORY ${CMAKE_BINARY_DIR})
set_tests_properties(autotests
  PROPERTIES
    ENVIRONMENT "PYTHONUNBUFFERED=yes"
    TIMEOUT 1800
)
