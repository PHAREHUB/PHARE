cmake_minimum_required (VERSION 3.20.1)

project(test-ohm)

set(SOURCES test_main.cpp)

add_executable(${PROJECT_NAME} ${SOURCES})

target_include_directories(${PROJECT_NAME} PRIVATE
  ${GTEST_INCLUDE_DIRS}
  )

target_link_libraries(${PROJECT_NAME} PRIVATE
  phare_core
  phare_initializer
  ${GTEST_LIBS})

add_custom_command(TARGET test-ohm
                   PRE_BUILD
                   COMMAND "PYTHONPATH=${PHARE_PYTHONPATH}" ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_ohm.py ${CMAKE_CURRENT_BINARY_DIR})

add_no_mpi_phare_test(${PROJECT_NAME} ${CMAKE_CURRENT_BINARY_DIR})


# links the AMR library for the refinement operator of E (CompositeFieldRefiner)
add_executable(test-ohm-from-fluid test_ohm_from_fluid.cpp)

target_include_directories(test-ohm-from-fluid PRIVATE
  ${GTEST_INCLUDE_DIRS}
  $<BUILD_INTERFACE:${SAMRAI_INCLUDE_DIRS}>
  )

target_link_libraries(test-ohm-from-fluid PRIVATE
  phare_amr
  phare_initializer
  ${SAMRAI_LIBRARIES}
  ${GTEST_LIBS})

add_no_mpi_phare_test(test-ohm-from-fluid ${CMAKE_CURRENT_BINARY_DIR})
