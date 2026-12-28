cmake_minimum_required (VERSION 3.20.1)

project(test-mhd-kernels)

foreach(kernel reconstruction conversion riemann fluxes update)
  set(target ${PROJECT_NAME}-${kernel})

  add_executable(${target} test_${kernel}.cpp main.cpp)

  target_include_directories(${target} PRIVATE
    ${GTEST_INCLUDE_DIRS}
    )

  target_link_libraries(${target} PRIVATE
    phare_core
    ${GTEST_LIBS})

  add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})
endforeach()
