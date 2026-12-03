cmake_minimum_required (VERSION 3.20.1)

project(phare_python3)

if(NOT PHARE_PERMUTATIONS)
  set(PHARE_PERMUTATIONS "${PHARE_PROJECT_DIR}/res/sim/all.txt")
endif()

file(STRINGS ${PHARE_PERMUTATIONS} THIS_FILE)

while(THIS_FILE)
    list(POP_FRONT THIS_FILE LINE)

    # Skip empty lines and comments
    string(STRIP "${LINE}" LINE)
    if("${LINE}" STREQUAL "" OR "${LINE}" MATCHES "^#" OR NOT "${LINE}" MATCHES "^[0-9]")
        continue()
    endif()

    string(REPLACE "," ";" LINE_LIST ${LINE})
    list(LENGTH LINE_LIST LINE_LENGTH)
    list(GET LINE_LIST -1 LAST_FIELD)
    string(TOUPPER "${LAST_FIELD}" LAST_FIELD_UPPER)

    if(LAST_FIELD_UPPER MATCHES "^(RUSANOV|HLL|HLLD)$")
        message(FATAL_ERROR "PHARE permutation line '${LINE}' ends with a Riemann solver: the Riemann solver is a runtime option now (Simulation(riemann=...)), remove the last field")
    elseif(LINE_LENGTH EQUAL 3 AND LAST_FIELD MATCHES "^[0-9]+$")
        message(FATAL_ERROR "PHARE permutation line '${LINE}' has 3 fields ending with a number: the refined particle number is a runtime option now (Simulation(refined_particle_nbr=...)), remove the last field")
    elseif(LINE_LENGTH EQUAL 3)
        # MHD-only shape: dim,recon,slope
        # normalize to the 4-field SimOpts aggregate order: dim,0,...
        list(INSERT LINE_LIST 1 "0")
        list(LENGTH LINE_LIST LINE_LENGTH)
    elseif(NOT LINE_LENGTH EQUAL 2 AND NOT LINE_LENGTH EQUAL 4)
        message(FATAL_ERROR "PHARE permutation line has unsupported arity (${LINE_LENGTH}): ${LINE}")
    endif()

    SET(_OFFSET 2)
    SET(_PREFIXES "ReconstructionType;SlopeLimiterType")
    foreach(PREFIX IN LISTS _PREFIXES)
      if(LINE_LENGTH GREATER ${_OFFSET})
          list(TRANSFORM LINE_LIST PREPEND "${PREFIX}::" AT ${_OFFSET})
      endif()
      MATH(EXPR _OFFSET "${_OFFSET}+1")
    endforeach()

    string(REPLACE "," "_" OUT ${LINE})
    SET(MOD_STR "cpp_${OUT}")
    list(JOIN LINE_LIST "," LINE) # semicolon separated list to csv

    pybind11_add_module(${MOD_STR} cpp_simulator.cpp)
    target_link_libraries(${MOD_STR} PUBLIC phare_simulator)
    target_compile_options(${MOD_STR} PRIVATE
        ${PHARE_WERROR_FLAGS}
        -DPHARE_HAS_HIGHFIVE=${PHARE_HAS_HIGHFIVE}
        -DPHARE_SIM_ID=${OUT}
        "-DPHARE_SIM_STR=${LINE}"
    )
    set_target_properties(${MOD_STR}
        PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/pybindlibs"
    )
    # this is on by default "pybind11_add_module" but can interfere with coverage so we disable it if coverage is enabled
    set_property(TARGET ${MOD_STR} PROPERTY INTERPROCEDURAL_OPTIMIZATION ${PHARE_INTERPROCEDURAL_OPTIMIZATION})
    set_property(TARGET ${MOD_STR} APPEND_STRING PROPERTY LINK_FLAGS " ${PHARE_LINK_FLAGS}")
endwhile()

# cpp_etc == everything not simulator related!
pybind11_add_module(cpp_etc cpp_etc.cpp)
target_compile_options(cpp_etc PRIVATE ${PHARE_WERROR_FLAGS} -DPHARE_HAS_HIGHFIVE=${PHARE_HAS_HIGHFIVE})
target_link_libraries(cpp_etc PUBLIC phare_amr phare_diagnostic)
set_target_properties(cpp_etc
    PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/pybindlibs"
)
# this is on by default "pybind11_add_module" but can interfere with coverage so we disable it if coverage is enabled
set_property(TARGET cpp_etc PROPERTY INTERPROCEDURAL_OPTIMIZATION ${PHARE_INTERPROCEDURAL_OPTIMIZATION})
set_property(TARGET cpp_etc APPEND_STRING PROPERTY LINK_FLAGS " ${PHARE_LINK_FLAGS}")
