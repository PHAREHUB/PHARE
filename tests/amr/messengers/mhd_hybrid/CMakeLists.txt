cmake_minimum_required (VERSION 3.20.1)

project(test-mhd-hybrid-messenger)

set(SOURCES_CPP
  test_mhd_hybrid.cpp
   )

add_executable(${PROJECT_NAME} ${SOURCES_CPP})

add_dependencies(${PROJECT_NAME} cpp_etc)

target_include_directories(${PROJECT_NAME} PRIVATE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
  ${GTEST_INCLUDE_DIRS}
  )

target_link_libraries(${PROJECT_NAME} PRIVATE
  phare_simulator
  pybind11::embed
  ${GTEST_LIBS}
)


add_no_mpi_phare_test(${PROJECT_NAME} ${CMAKE_CURRENT_BINARY_DIR})

configure_file(${CMAKE_CURRENT_SOURCE_DIR}/job.py ${CMAKE_CURRENT_BINARY_DIR}/job.py @ONLY)


# MHD on level 0, hybrid on levels 1 and 2, one test per interpolation order
foreach(interp 1 2 3)
  set(name test-mhd-hybrid-three-levels-interp${interp})
  add_executable(${name} test_mhd_hybrid_three_levels.cpp)
  add_dependencies(${name} cpp_etc)
  target_compile_definitions(${name} PRIVATE PHARE_TEST_INTERP=${interp}
                                             PHARE_TEST_JOB="job_three_levels_interp${interp}")
  target_include_directories(${name} PRIVATE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
    ${GTEST_INCLUDE_DIRS}
    )
  target_link_libraries(${name} PRIVATE phare_simulator pybind11::embed ${GTEST_LIBS})
  add_no_mpi_phare_test(${name} ${CMAKE_CURRENT_BINARY_DIR})
  set(INTERP ${interp})
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/job_three_levels.py.in
                 ${CMAKE_CURRENT_BINARY_DIR}/job_three_levels_interp${interp}.py @ONLY)

  # the tests of the three levels that hold with two
  set(name test-mhd-hybrid-two-levels-interp${interp})
  add_executable(${name} test_mhd_hybrid_three_levels.cpp)
  add_dependencies(${name} cpp_etc)
  target_compile_definitions(${name} PRIVATE PHARE_TEST_INTERP=${interp} PHARE_TEST_TWO_LEVELS
                                             PHARE_TEST_JOB="job_two_levels_interp${interp}")
  target_include_directories(${name} PRIVATE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
    ${GTEST_INCLUDE_DIRS}
    )
  target_link_libraries(${name} PRIVATE phare_simulator pybind11::embed ${GTEST_LIBS})
  add_no_mpi_phare_test(${name} ${CMAKE_CURRENT_BINARY_DIR})
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/job_two_levels.py.in
                 ${CMAKE_CURRENT_BINARY_DIR}/job_two_levels_interp${interp}.py @ONLY)
endforeach()


# what the hybrid level hands back to the MHD level: one job per test, the Python job being
# read once per process
foreach(name fluxes reflux)
  if(name STREQUAL "fluxes")
    set(job job_return_uniform)
  else()
    set(job job_return_steps)
  endif()
  set(target test-mhd-hybrid-${name})
  add_executable(${target} test_mhd_hybrid_${name}.cpp)
  add_dependencies(${target} cpp_etc)
  target_compile_definitions(${target} PRIVATE PHARE_TEST_JOB="${job}")
  target_include_directories(${target} PRIVATE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
    ${GTEST_INCLUDE_DIRS}
    )
  target_link_libraries(${target} PRIVATE phare_simulator pybind11::embed ${GTEST_LIBS})
  add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/${job}.py ${CMAKE_CURRENT_BINARY_DIR}/${job}.py @ONLY)
endforeach()


# the fluxes handed back from the particles crossing the border of level 1: the composite mass
# for each interpolation order, with two and three levels, one test per case of the job
# (PHARE_TEST_CASE); the crossing fluxes of a drifting Maxwellian
foreach(interp 1 2 3)
  foreach(levels 2 3)
    set(name test-mhd-hybrid-crossings-interp${interp}-levels${levels})
    set(job job_crossings_interp${interp}_levels${levels})
    add_executable(${name} test_mhd_hybrid_crossings.cpp)
    add_dependencies(${name} cpp_etc)
    target_compile_definitions(${name} PRIVATE PHARE_TEST_INTERP=${interp} PHARE_TEST_JOB="${job}")
    target_include_directories(${name} PRIVATE
      $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
      $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
      ${GTEST_INCLUDE_DIRS}
      )
    target_link_libraries(${name} PRIVATE phare_simulator pybind11::embed ${GTEST_LIBS})
    set(INTERP ${interp})
    set(LEVELS ${levels})
    configure_file(${CMAKE_CURRENT_SOURCE_DIR}/job_crossings.py.in
                   ${CMAKE_CURRENT_BINARY_DIR}/${job}.py @ONLY)
    if(${PHARE_EXEC_LEVEL_MIN} GREATER ${PHARE_UNLEVELED_TEST_LEVEL}
       OR (testMPI AND NOT forceSerialTests))
      skip_building(${name})
      continue()
    endif()
    add_phare_test_build_flags_(${name})
    foreach(case drift jump converge)
      add_test(NAME ${name}-${case}
               COMMAND sh ${PHARE_PROJECT_DIR}/res/cmake/gtest_output.sh ./${name}
               WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
      set_exe_paths_(${name}-${case})
      set_property(TEST ${name}-${case} APPEND PROPERTY ENVIRONMENT PHARE_TEST_CASE=${case})
      # one gtest report per binary: its cases one after the other
      set_property(TEST ${name}-${case} PROPERTY RESOURCE_LOCK ${name})
    endforeach()
  endforeach()
endforeach()

set(name test-mhd-hybrid-crossings-fluxes)
add_executable(${name} test_mhd_hybrid_crossings.cpp)
add_dependencies(${name} cpp_etc)
target_compile_definitions(${name} PRIVATE PHARE_TEST_FLUXES PHARE_TEST_JOB="job_crossings_drift")
target_include_directories(${name} PRIVATE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
  ${GTEST_INCLUDE_DIRS}
  )
target_link_libraries(${name} PRIVATE phare_simulator pybind11::embed ${GTEST_LIBS})
add_no_mpi_phare_test(${name} ${CMAKE_CURRENT_BINARY_DIR})
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/job_crossings_drift.py
               ${CMAKE_CURRENT_BINARY_DIR}/job_crossings_drift.py @ONLY)
