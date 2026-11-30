cmake_minimum_required (VERSION 3.20.1)

project(test-simulator)

if(NOT ${PHARE_PROJECT_DIR} STREQUAL ${CMAKE_BINARY_DIR})
  file(GLOB PYFILES "*.py")
  file(COPY ${PYFILES} DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
  file(COPY "utilities" DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
endif()

phare_python3_exec(9 validation           test_validation.py      ${CMAKE_CURRENT_BINARY_DIR})
phare_python3_exec(9 data-wrangler        data_wrangler.py        ${CMAKE_CURRENT_BINARY_DIR})
phare_python3_exec(9 adaptive_stable_dt test_adaptive_stable_dt.py ${CMAKE_CURRENT_BINARY_DIR})
if(testMPI)
  phare_mpi_python3_exec(9 3 adaptive_stable_dt test_adaptive_stable_dt.py ${CMAKE_CURRENT_BINARY_DIR})
endif()
add_no_mpi_python3_test(periodicity test_init_periodicity.py ${CMAKE_CURRENT_BINARY_DIR})
add_no_mpi_python3_test(mhd_only_api test_mhd_only_api.py ${CMAKE_CURRENT_BINARY_DIR})
add_no_mpi_python3_test(time_step test_time_step.py ${CMAKE_CURRENT_BINARY_DIR})
add_no_mpi_python3_test(patch_overlap test_patch_overlap.py ${CMAKE_CURRENT_BINARY_DIR})
add_no_mpi_python3_test(multi_species_momentum test_multi_species_momentum.py ${CMAKE_CURRENT_BINARY_DIR})
add_no_mpi_python3_test(level_ghost_moments test_level_ghost_moments.py ${CMAKE_CURRENT_BINARY_DIR})

if (useExceptionsInsteadOfMPIAbort)
  add_no_mpi_python3_test(exceptions test_exceptions.py ${CMAKE_CURRENT_BINARY_DIR})
  phare_python3_exec(9 adaptive_dt_guard test_adaptive_dt_guard.py ${CMAKE_CURRENT_BINARY_DIR})
  if(testMPI)
    phare_mpi_python3_exec(9 3 adaptive_dt_guard test_adaptive_dt_guard.py ${CMAKE_CURRENT_BINARY_DIR})
  endif()
  phare_python3_exec(9 adaptive_dt_level_ratio_guard test_adaptive_dt_level_ratio_guard.py ${CMAKE_CURRENT_BINARY_DIR})
  if(testMPI)
    phare_mpi_python3_exec(9 3 adaptive_dt_level_ratio_guard test_adaptive_dt_level_ratio_guard.py ${CMAKE_CURRENT_BINARY_DIR})
  endif()
  phare_python3_exec(9 adaptive_dt_level0_shrink_guard test_adaptive_dt_level0_shrink_guard.py ${CMAKE_CURRENT_BINARY_DIR})
  if(testMPI)
    phare_mpi_python3_exec(9 3 adaptive_dt_level0_shrink_guard test_adaptive_dt_level0_shrink_guard.py ${CMAKE_CURRENT_BINARY_DIR})
  endif()
endif()

if(HighFive)
  ## These test use dump diagnostics so require HighFive!
  phare_python3_exec(9       diagnostics test_diagnostics.py  ${CMAKE_CURRENT_BINARY_DIR}) # serial or n = 2
  phare_python3_exec(9       restarts    test_restarts.py     ${CMAKE_CURRENT_BINARY_DIR}) # serial or n = 2
  phare_python3_exec(9       restart_time test_restart_time.py ${CMAKE_CURRENT_BINARY_DIR}) # serial or n = 2
  if (useExceptionsInsteadOfMPIAbort)
    phare_python3_exec(9     advance_past_final_time test_advance_past_final_time.py ${CMAKE_CURRENT_BINARY_DIR})
    phare_python3_exec(9     start_time_mismatch test_start_time_mismatch.py ${CMAKE_CURRENT_BINARY_DIR})
  endif()
  add_no_mpi_python3_test(restart_missing_data test_restart_missing_data.py ${CMAKE_CURRENT_BINARY_DIR})
  add_no_mpi_python3_test(lazy_outputs test_lazy_outputs.py ${CMAKE_CURRENT_BINARY_DIR})
  phare_python3_exec(9       run         test_run.py          ${CMAKE_CURRENT_BINARY_DIR}) # serial or n = 2
  phare_python3_exec(9       simulator_lifecycle test_simulator_lifecycle.py ${CMAKE_CURRENT_BINARY_DIR}) # serial or n = 2
  phare_python3_exec(9       moment_deposit test_moment_deposit.py ${CMAKE_CURRENT_BINARY_DIR}) # serial or n = 2
  phare_python3_exec(9       collisions  test_collisions.py   ${CMAKE_CURRENT_BINARY_DIR}) # serial or n = 2
  phare_test_labels(collisions nightly) # ~8 min in debug
  phare_python3_exec(9       vtk_diagnostics test_vtk_diagnostics.py  ${CMAKE_CURRENT_BINARY_DIR}) # serial or n = 2
  phare_python3_exec(9       seed_tiling test_seed_tiling.py  ${CMAKE_CURRENT_BINARY_DIR}) # serial or n = 2
  phare_python3_exec(9       mhd_shared_faces test_mhd_shared_faces.py ${CMAKE_CURRENT_BINARY_DIR})
  phare_python3_exec(9       isothermal_no_spurious_b test_isothermal_no_spurious_b.py  ${CMAKE_CURRENT_BINARY_DIR})
  phare_python3_exec(9       patch_layout_independence test_patch_layout_independence.py  ${CMAKE_CURRENT_BINARY_DIR}) # serial or n = 2
  phare_python3_exec(9       hybrid_shared_fields test_hybrid_shared_fields.py  ${CMAKE_CURRENT_BINARY_DIR}) # serial or n = 2
  phare_python3_exec(9       external_field  test_external_field.py   ${CMAKE_CURRENT_BINARY_DIR}) # serial or n = 2
  phare_python3_exec(9       fromsim         test_fromsim.py          ${CMAKE_CURRENT_BINARY_DIR}) # serial or n = 2
  phare_python3_exec(9       hall_null_mode test_hall_null_mode.py ${CMAKE_CURRENT_BINARY_DIR})
  phare_test_labels(hall_null_mode physics)
  # phare_python3_exec(9       tagging     test_tagging.py      ${CMAKE_CURRENT_BINARY_DIR}) # serial or n = 2
  add_no_mpi_python3_test(tagging_quantities test_tagging_quantities.py ${CMAKE_CURRENT_BINARY_DIR})
  add_no_mpi_python3_test(regrid_cadence test_regrid_cadence.py ${CMAKE_CURRENT_BINARY_DIR})

  if(testMPI)
    phare_mpi_python3_exec(9 3 diagnostics test_diagnostics.py  ${CMAKE_CURRENT_BINARY_DIR})
    phare_mpi_python3_exec(9 4 diagnostics test_diagnostics.py  ${CMAKE_CURRENT_BINARY_DIR})
    phare_mpi_python3_exec(9 3 moment_deposit test_moment_deposit.py ${CMAKE_CURRENT_BINARY_DIR})
    phare_mpi_python3_exec(9 3 collisions test_collisions.py ${CMAKE_CURRENT_BINARY_DIR})
    if(TEST py3_collisions_mpi_n_3) # phare_test_labels does not know n = 3
      set_property(TEST py3_collisions_mpi_n_3 APPEND PROPERTY LABELS nightly)
    endif()

    # doesn't make sense in serial
    phare_mpi_python3_exec(9 3 load_balancing test_load_balancing.py ${CMAKE_CURRENT_BINARY_DIR})

    phare_mpi_python3_exec(9 4 vtk_diagnostics test_vtk_diagnostics.py ${CMAKE_CURRENT_BINARY_DIR})
    phare_mpi_python3_exec(9 3 seed_tiling test_seed_tiling.py ${CMAKE_CURRENT_BINARY_DIR})
    phare_mpi_python3_exec(9 4 mhd_shared_faces test_mhd_shared_faces.py ${CMAKE_CURRENT_BINARY_DIR})

  else() # serial only
    phare_python3_exec(9 test_diagnostic_timestamps test_diagnostic_timestamps.py ${CMAKE_CURRENT_BINARY_DIR})
  endif(testMPI)


endif()

configure_file(${CMAKE_CURRENT_SOURCE_DIR}/config.py ${CMAKE_CURRENT_BINARY_DIR}/config.py @ONLY)

add_subdirectory(initialize)
add_subdirectory(refinement)
add_subdirectory(advance)
add_subdirectory(amr_convergence)

