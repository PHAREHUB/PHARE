cmake_minimum_required (VERSION 3.20.1)

project(test-level-release)

# one binary per model: the test input is read once per process (tests/simulator/per_test.hpp)
function(_add_level_release_test model mhd)
  set(name ${PROJECT_NAME}-${model})

  add_executable(${name} test_level_release.cpp)
  target_compile_definitions(${name} PRIVATE PHARE_TEST_MHD=${mhd})

  add_dependencies(${name} cpp_etc)

  target_include_directories(${name} PRIVATE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
    ${GTEST_INCLUDE_DIRS}
    )

  target_link_libraries(${name} PRIVATE
    phare_simulator
    pybind11::embed
    ${GTEST_LIBS}
  )

  add_no_mpi_phare_test(${name} ${CMAKE_CURRENT_BINARY_DIR})

  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/job_${model}.py ${CMAKE_CURRENT_BINARY_DIR}/job_${model}.py @ONLY)
endfunction()

_add_level_release_test(hybrid 0)
_add_level_release_test(mhd 1)
