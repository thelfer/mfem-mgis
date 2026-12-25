# the python bindings are built with pybind11

find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)

# pybind11 is looked for in the python installation. Pip installed pybind11
# packages provide a cmake directory that can be obtained by querying the
# python interpreter.
if(NOT pybind11_DIR)
  execute_process(
    COMMAND "${Python_EXECUTABLE}" -m pybind11 --cmakedir
    OUTPUT_VARIABLE pybind11_CMakedir
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET)
  if(pybind11_CMakedir)
    set(pybind11_DIR "${pybind11_CMakedir}")
  endif()
endif()
find_package(pybind11 CONFIG REQUIRED)

message(STATUS "python interpreter   ${Python_EXECUTABLE}")
message(STATUS "python version       ${Python_VERSION}")
message(STATUS "pybind11 location    ${pybind11_DIR}")

# the python modules are shared objects: the static MFEMMGIS library must be
# position independent
set_target_properties(MFEMMGIS PROPERTIES POSITION_INDEPENDENT_CODE ON)

pybind11_add_module(_core
  src/PythonBindings.cxx
  src/ParameterCasters.cxx
  src/Context.cxx
  src/ExitStatus.cxx
  src/VerbosityLevel.cxx
  src/Material.cxx
  src/BoundaryConditions.cxx
  src/NonLinearEvolutionProblem.cxx
  src/Core.cxx)

target_link_libraries(_core PRIVATE MFEMMGIS)

# the bindings headers live in include/MFEMMGIS
target_include_directories(_core PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)

# in the build tree, the python modules must be placed next to the
# __init__.py script of their package, which imports them. Multi-configuration
# generators append the name of the configuration to the output directory,
# unless it holds a generator expression.
set(MFEM_MGIS_PYTHON_MODULES_BUILD_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/mfem_mgis")
set_target_properties(_core PROPERTIES
  LIBRARY_OUTPUT_DIRECTORY "$<1:${MFEM_MGIS_PYTHON_MODULES_BUILD_DIR}>"
  CXX_VISIBILITY_PRESET hidden)

# in the build tree, the package directory where the modules are placed needs
# the __init__.py script so that the package can be imported
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/mfem_mgis/__init__.py
               ${MFEM_MGIS_PYTHON_MODULES_BUILD_DIR}/__init__.py
               COPYONLY)

# the installed modules must find the shared libraries of MGIS and MFEM
set_target_properties(_core PROPERTIES INSTALL_RPATH_USE_LINK_PATH ON)

# installation
if(NOT DEFINED MFEM_MGIS_PYTHON_MODULES_INSTALL_DIRECTORY)
  if(WIN32)
    set(MFEM_MGIS_PYTHON_MODULES_INSTALL_DIRECTORY
        "bin/python${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}/site-packages/mfem_mgis")
  else()
    set(MFEM_MGIS_PYTHON_MODULES_INSTALL_DIRECTORY
        "lib/python${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}/site-packages/mfem_mgis")
  endif()
endif()
set(MFEM_MGIS_PYTHON_MODULES_INSTALL_DIRECTORY
    "${MFEM_MGIS_PYTHON_MODULES_INSTALL_DIRECTORY}"
    CACHE STRING "Relative installation directory of the python modules")

install(TARGETS _core
  LIBRARY DESTINATION "${MFEM_MGIS_PYTHON_MODULES_INSTALL_DIRECTORY}")
install(FILES ${CMAKE_CURRENT_SOURCE_DIR}/mfem_mgis/__init__.py
  DESTINATION "${MFEM_MGIS_PYTHON_MODULES_INSTALL_DIRECTORY}")

# tests
add_test(NAME python_core
  COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_core.py")
set_tests_properties(python_core PROPERTIES
  ENVIRONMENT "PYTHONPATH=${CMAKE_CURRENT_BINARY_DIR};PYTHONDONTWRITEBYTECODE=1")

add_test(NAME python_non_linear_evolution_problem
  COMMAND "${Python_EXECUTABLE}"
          "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_non_linear_evolution_problem.py")
set_tests_properties(python_non_linear_evolution_problem PROPERTIES
  ENVIRONMENT "PYTHONPATH=${CMAKE_CURRENT_BINARY_DIR};PYTHONDONTWRITEBYTECODE=1")

add_test(NAME python_extended_api
  COMMAND "${Python_EXECUTABLE}"
          "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_extended_api.py")
set_tests_properties(python_extended_api PROPERTIES
  ENVIRONMENT "PYTHONPATH=${CMAKE_CURRENT_BINARY_DIR};PYTHONDONTWRITEBYTECODE=1")

# the python modules must be built before running the test suite
add_dependencies(build-tests _core)