cmake_minimum_required (VERSION 3.20.1)

project(test-simulator-refinement)

if(NOT ${PHARE_PROJECT_DIR} STREQUAL ${CMAKE_BINARY_DIR})
  file(GLOB PYFILES "*.py")
  file(COPY ${PYFILES} DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
endif()

if(HighFive)
  ## These test use dump diagnostics so require HighFive!
  if(testMPI)

    # disabled due to https://github.com/PHAREHUB/PHARE/issues/853
    # phare_mpi_python3_exec(11 10 complex_2d_refinement test_2d_10_core.py  ${CMAKE_CURRENT_BINARY_DIR})

    ## more ranks split the refined level over more patches, so the shared faces the divB
    ## touch-up has to agree on are spread over more patch boundaries
    phare_mpi_python3_exec(9 4 divb_refinement test_divb_refinement.py ${CMAKE_CURRENT_BINARY_DIR})

  endif(testMPI)

  phare_python3_exec(9 simple_2d_refinement test_2d_2_core.py  ${CMAKE_CURRENT_BINARY_DIR})
  phare_python3_exec(9 regridding test_regridding.py  ${CMAKE_CURRENT_BINARY_DIR})
  phare_python3_exec(9 divb_refinement test_divb_refinement.py  ${CMAKE_CURRENT_BINARY_DIR})
  phare_python3_exec(9 hybrid_refinement_limiters test_hybrid_refinement_limiters.py  ${CMAKE_CURRENT_BINARY_DIR})
  phare_python3_exec(9 mhd_refinement_limiters test_mhd_refinement_limiters.py  ${CMAKE_CURRENT_BINARY_DIR})

endif()
