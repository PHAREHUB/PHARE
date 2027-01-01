cmake_minimum_required (VERSION 3.20.1)

project(test-pharein)


add_python3_test(test-pharein-simulation simulation_test.py ${PROJECT_SOURCE_DIR})
add_python3_test(test-pharein-boundary boundary_test.py ${PROJECT_SOURCE_DIR})
add_python3_test(test-pharein-external-field external_field_test.py ${PROJECT_SOURCE_DIR})
add_python3_test(test-pharein-electron-model electron_model_test.py ${PROJECT_SOURCE_DIR})


