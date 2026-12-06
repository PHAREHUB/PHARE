cmake_minimum_required (VERSION 3.20.1)

project(phare_python3)

if(NOT PHARE_PERMUTATIONS)
  set(PHARE_PERMUTATIONS "${PHARE_PROJECT_DIR}/res/sim/all.txt")
endif()

file(STRINGS ${PHARE_PERMUTATIONS} THIS_FILE)

set(PHARE_MHD_GHOSTS_2 PHARE::MHDGhosts::two)
set(PHARE_MHD_GHOSTS_4 PHARE::MHDGhosts::four)

# a module is cut into units at its virtual interfaces: cpp_simulator.cpp holds the Simulator,
# each file below holds the explicit instantiation of one factory for the module's options
set(PHARE_HYBRID_UNITS
    cpp_hybrid_solver.cpp
    cpp_hybrid_messenger.cpp
    cpp_hybrid_level_setup.cpp
    cpp_hybrid_bindings.cpp
)
set(PHARE_MHD_UNITS
    cpp_mhd_solver.cpp
    cpp_mhd_messenger.cpp
    cpp_mhd_level_setup.cpp
)
if(PHARE_HAS_HIGHFIVE)
    list(APPEND PHARE_HYBRID_UNITS cpp_hybrid_diagnostics.cpp)
    list(APPEND PHARE_MHD_UNITS cpp_mhd_diagnostics.cpp)
endif()
set(PHARE_COUPLED_UNITS
    cpp_mhd_hybrid_messenger.cpp
)

set(PHARE_PYBIND_MODULES cpp_etc)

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
    string(TOUPPER "${LINE}" LINE_UPPER)

    if(LAST_FIELD_UPPER MATCHES "^(RUSANOV|HLL|HLLD)$")
        message(FATAL_ERROR "PHARE permutation line '${LINE}' ends with a Riemann solver: the Riemann solver is a runtime option now (Simulation(riemann=...)), remove the last field")
    elseif(LINE_UPPER MATCHES "(^|,)(CONSTANT|LINEAR|WENO3|WENOZ|MP5|NONE|VANLEER|MINMOD)(,|$)")
        message(FATAL_ERROR "PHARE permutation line '${LINE}' names a reconstruction or a limiter: they are runtime options now (Simulation(reconstruction=..., limiter=...)), the line gives the MHD ghost width instead, dim,mhd2 (Constant, Linear, WENO3) or dim,mhd4 (WENOZ, MP5), dim,interp,mhd<g> for a coupled build")
    elseif(LINE_LENGTH EQUAL 3 AND LAST_FIELD MATCHES "^[0-9]+$")
        message(FATAL_ERROR "PHARE permutation line '${LINE}' has 3 fields ending with a number: the refined particle number is a runtime option now (Simulation(refined_particle_nbr=...)), remove the last field")
    elseif(LAST_FIELD MATCHES "^mhd[0-9]+$" AND NOT LAST_FIELD MATCHES "^mhd(2|4)$")
        message(FATAL_ERROR "PHARE permutation line '${LINE}': the MHD ghost width must be 2 or 4 (mhd2 or mhd4)")
    elseif(LINE_LENGTH EQUAL 2 AND LAST_FIELD MATCHES "^mhd(2|4)$")
        # MHD-only shape: dim,mhd<g>
        # normalize to the SimOpts aggregate order: dim,0,PHARE::MHDGhosts::<g>
        list(GET LINE_LIST 0 _DIM)
        string(SUBSTRING "${LAST_FIELD}" 3 -1 _GHOSTS)
        set(LINE_LIST "${_DIM};0;${PHARE_MHD_GHOSTS_${_GHOSTS}}")
    elseif(LINE_LENGTH EQUAL 3 AND LINE MATCHES "^[1-3],[1-3],mhd(2|4)$")
        # coupled shape: dim,interp,mhd<g> -> dim,interp,PHARE::MHDGhosts::<g>
        list(POP_BACK LINE_LIST)
        string(SUBSTRING "${LAST_FIELD}" 3 -1 _GHOSTS)
        list(APPEND LINE_LIST "${PHARE_MHD_GHOSTS_${_GHOSTS}}")
    elseif(NOT LINE_LENGTH EQUAL 2 OR NOT LAST_FIELD MATCHES "^[0-9]+$")
        message(FATAL_ERROR "PHARE permutation line '${LINE}' is not dim,interp (hybrid), dim,mhd<g> (MHD) or dim,interp,mhd<g> (coupled)")
    endif()

    list(LENGTH LINE_LIST _FIELDS)
    list(GET LINE_LIST 1 _INTERP)
    set(_HAS_MHD FALSE)
    if(_FIELDS EQUAL 3)
        set(_HAS_MHD TRUE)
    endif()
    set(_HAS_HYBRID TRUE)
    if(_INTERP STREQUAL "0")
        set(_HAS_HYBRID FALSE)
    endif()

    string(REPLACE "," "_" OUT ${LINE})
    SET(MOD_STR "cpp_${OUT}")
    list(APPEND PHARE_PYBIND_MODULES ${MOD_STR})
    list(JOIN LINE_LIST "," LINE) # semicolon separated list to csv

    pybind11_add_module(${MOD_STR} cpp_simulator.cpp)
    if(_HAS_HYBRID)
        target_sources(${MOD_STR} PRIVATE ${PHARE_HYBRID_UNITS})
    endif()
    if(_HAS_MHD)
        target_sources(${MOD_STR} PRIVATE ${PHARE_MHD_UNITS})
    endif()
    if(_HAS_HYBRID AND _HAS_MHD)
        target_sources(${MOD_STR} PRIVATE ${PHARE_COUPLED_UNITS})
    endif()
    if(unityModules)
        set_target_properties(${MOD_STR} PROPERTIES UNITY_BUILD ON UNITY_BUILD_BATCH_SIZE 0)
    endif()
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

list(JOIN PHARE_PYBIND_MODULES "\n" PHARE_PYBIND_MODULES_TXT)
file(WRITE "${CMAKE_BINARY_DIR}/pybindlibs/configured_modules.txt" "${PHARE_PYBIND_MODULES_TXT}\n")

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
