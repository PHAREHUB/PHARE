cmake_minimum_required(VERSION 3.20.1)

set(HALL_COMMON_INCLUDES
  $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}/src>
  $<BUILD_INTERFACE:${SAMRAI_INCLUDE_DIRS}>
  ${GTEST_INCLUDE_DIRS}
)

set(HALL_COMMON_LIBS
  phare_amr
  phare_initializer
  phare_core
  ${SAMRAI_LIBRARIES}
  ${GTEST_LIBS}
)


# no Hall case: fourth-order MHD does not support the Hall term yet
add_executable(test-ideal-compute-flux-convergence test_ideal_compute_flux_convergence.cpp)
target_include_directories(test-ideal-compute-flux-convergence PRIVATE ${HALL_COMMON_INCLUDES})
target_link_libraries(test-ideal-compute-flux-convergence PRIVATE ${HALL_COMMON_LIBS})
add_no_mpi_phare_test(test-ideal-compute-flux-convergence ${CMAKE_CURRENT_BINARY_DIR})
