cmake_minimum_required (VERSION 3.20.1)

project(test-tagging)



set(SOURCES_CPP
  test_tagging.cpp
   )

add_executable(${PROJECT_NAME} ${SOURCES_INC} ${SOURCES_CPP})


target_include_directories(${PROJECT_NAME} PRIVATE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
  ${GTEST_INCLUDE_DIRS}
  )

target_compile_definitions(${PROJECT_NAME} PRIVATE PHARE_FORCE_LOG_LINE)

target_link_libraries(${PROJECT_NAME} PRIVATE
  phare_amr
  phare_diagnostic
  phare_initializer
  ${GTEST_LIBS})


add_no_mpi_phare_test(${PROJECT_NAME} ${CMAKE_CURRENT_BINARY_DIR})




add_executable(test-tag-filter test_tag_filter.cpp)

target_include_directories(test-tag-filter PRIVATE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  ${GTEST_INCLUDE_DIRS}
  )

target_link_libraries(test-tag-filter PRIVATE
  phare_amr
  ${GTEST_LIBS})

add_no_mpi_phare_test(test-tag-filter ${CMAKE_CURRENT_BINARY_DIR})




add_executable(test-concrete-tagger test_concrete_tagger.cpp)

target_include_directories(test-concrete-tagger PRIVATE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  ${GTEST_INCLUDE_DIRS}
  )

target_link_libraries(test-concrete-tagger PRIVATE
  phare_amr
  ${GTEST_LIBS})

add_no_mpi_phare_test(test-concrete-tagger ${CMAKE_CURRENT_BINARY_DIR})
