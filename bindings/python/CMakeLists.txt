# the python bindings are built with pybind11

find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)

# pybind11 must be the one used to build the python bindings of the MGIS
# library: python types are only interoperable across modules built with the
# same pybind11 major version. The MGIS package records the pybind11 directory
# it used, which is preferred by default. Otherwise, pybind11 is looked for in
# the python installation: pip installed pybind11 packages provide a cmake
# directory that can be obtained by querying the python interpreter.
if(NOT pybind11_DIR)
  if(MGIS_PYTHON_BINDINGS AND MGIS_PYBIND11_DIR)
    set(pybind11_DIR "${MGIS_PYBIND11_DIR}")
  else()
    execute_process(
      COMMAND "${Python_EXECUTABLE}" -m pybind11 --cmakedir
      OUTPUT_VARIABLE pybind11_CMakedir
      OUTPUT_STRIP_TRAILING_WHITESPACE
      ERROR_QUIET)
    if(pybind11_CMakedir)
      set(pybind11_DIR "${pybind11_CMakedir}")
    endif()
  endif()
endif()
find_package(pybind11 CONFIG REQUIRED)

message(STATUS "python interpreter   ${Python_EXECUTABLE}")
message(STATUS "python version       ${Python_VERSION}")
message(STATUS "pybind11 location    ${pybind11_DIR}")

# the python modules are shared objects: the static MFEMMGIS library must be
# position independent
set_target_properties(MFEMMGIS PROPERTIES POSITION_INDEPENDENT_CODE ON)

pybind11_add_module(_mfem_mgis
  src/PythonBindings.cxx
  src/ParameterCasters.cxx
  src/AbstractBehaviourIntegrator.cxx
  src/Coupling.cxx
  src/DOFFunction.cxx
  src/DofCoordinates.cxx
  src/ExitStatus.cxx
  src/TimeStepStage.cxx
  src/MechanicalPostProcessings.cxx
  src/NonLinearEvolutionProblem.cxx
  src/PartialQuadratureFunction.cxx
  src/PeriodicNonLinearEvolutionProblem.cxx
  src/Reduce.cxx
  src/Simulation.cxx
  src/UnknownsFunction.cxx
  src/_mfem_mgis.cxx)

target_link_libraries(_mfem_mgis PRIVATE MFEMMGIS)

# the bindings headers live in include/MFEMMGIS
target_include_directories(_mfem_mgis PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)

# in the build tree, the python modules must be placed next to the
# __init__.py script of their package, which imports them. Multi-configuration
# generators append the name of the configuration to the output directory,
# unless it holds a generator expression.
set(MFEM_MGIS_PYTHON_MODULES_BUILD_DIR
    "${CMAKE_CURRENT_BINARY_DIR}/mfem_mgis")
set_target_properties(_mfem_mgis PROPERTIES
  LIBRARY_OUTPUT_DIRECTORY "$<1:${MFEM_MGIS_PYTHON_MODULES_BUILD_DIR}>"
  CXX_VISIBILITY_PRESET hidden)

# in the build tree, the package directory where the modules are placed needs
# the __init__.py script so that the package can be imported
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/mfem_mgis/__init__.py
               ${MFEM_MGIS_PYTHON_MODULES_BUILD_DIR}/__init__.py
               COPYONLY)

# the installed modules must find the shared libraries of MGIS and MFEM
set_target_properties(_mfem_mgis PROPERTIES INSTALL_RPATH_USE_LINK_PATH ON)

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

install(TARGETS _mfem_mgis
  LIBRARY DESTINATION "${MFEM_MGIS_PYTHON_MODULES_INSTALL_DIRECTORY}")
install(FILES ${CMAKE_CURRENT_SOURCE_DIR}/mfem_mgis/__init__.py
  DESTINATION "${MFEM_MGIS_PYTHON_MODULES_INSTALL_DIRECTORY}")

# tests

# The `mfem_mgis` package imports the `mgis` module, which is installed in the
# site-packages directory of the MGIS installation. This directory is derived
# from the directory containing the MGIS cmake configuration and added to the
# PYTHONPATH of the tests so that `import mgis` succeeds.
set(_mgis_python_path "")
if(MFrontGenericInterface_DIR)
  get_filename_component(_mgis_prefix "${MFrontGenericInterface_DIR}" DIRECTORY)
  get_filename_component(_mgis_prefix "${_mgis_prefix}" DIRECTORY)
  get_filename_component(_mgis_prefix "${_mgis_prefix}" DIRECTORY)
  set(_mgis_site_packages
      "${_mgis_prefix}/lib/python${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}/site-packages")
  if(IS_DIRECTORY "${_mgis_site_packages}/mgis")
    set(_mgis_python_path "${_mgis_site_packages}")
  else()
    message(WARNING "the python module of MGIS was not found in '${_mgis_site_packages}': the python tests might not be able to import it")
  endif()
endif()

set(_tests_pythonpath "${CMAKE_CURRENT_BINARY_DIR}")
if(_mgis_python_path)
  string(APPEND _tests_pythonpath ":${_mgis_python_path}")
endif()

# Some tests import numpy. When it is not installed in the site-packages
# directory of the interpreter, e.g. in an isolated installation such as the
# one provided by Spack, its directory is looked for with the interpreter and
# added to the PYTHONPATH of the tests.
set(_numpy_python_path "")
execute_process(
  COMMAND "${Python_EXECUTABLE}" -c
          "import numpy, os; print(os.path.dirname(os.path.dirname(numpy.__file__)))"
  OUTPUT_VARIABLE _numpy_python_path
  OUTPUT_STRIP_TRAILING_WHITESPACE
  ERROR_QUIET
  RESULT_VARIABLE _numpy_import_status)
if(_numpy_import_status EQUAL 0 AND _numpy_python_path)
  string(APPEND _tests_pythonpath ":${_numpy_python_path}")
else()
  message(WARNING "the numpy module was not found by '${Python_EXECUTABLE}': some python tests might not be able to import it")
  set(_numpy_python_path "")
endif()

add_test(NAME python_mfem_mgis
  COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mfem_mgis.py")
set_tests_properties(python_mfem_mgis PROPERTIES
  ENVIRONMENT "PYTHONPATH=${_tests_pythonpath};PYTHONDONTWRITEBYTECODE=1")

add_test(NAME python_non_linear_evolution_problem
  COMMAND "${Python_EXECUTABLE}"
          "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_non_linear_evolution_problem.py")
set_tests_properties(python_non_linear_evolution_problem PROPERTIES
  ENVIRONMENT "PYTHONPATH=${_tests_pythonpath};PYTHONDONTWRITEBYTECODE=1")

add_test(NAME python_simulation
  COMMAND "${Python_EXECUTABLE}"
          "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_simulation.py")
set_tests_properties(python_simulation PROPERTIES
  ENVIRONMENT "PYTHONPATH=${_tests_pythonpath};PYTHONDONTWRITEBYTECODE=1")

add_test(NAME python_coupling
  COMMAND "${Python_EXECUTABLE}"
          "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_coupling.py")
set_tests_properties(python_coupling PROPERTIES
  ENVIRONMENT "PYTHONPATH=${_tests_pythonpath};PYTHONDONTWRITEBYTECODE=1")
# the lifetime test of the L2 projection model requires a real behaviour
# library: it is skipped when the library is not available
if(TARGET BehaviourTest)
  set_property(TEST python_coupling APPEND PROPERTY
    ENVIRONMENT "BEHAVIOUR_LIBRARY=$<TARGET_FILE:BehaviourTest>")
endif()

# those tests require a real behaviour library, built by the BehaviourTest target
# of the C++ test suite, which is only defined if TFEL is available
if(TARGET BehaviourTest)
  foreach(_test uniaxial_tensile partial_quadrature_functions periodic contact)
    add_test(NAME python_${_test}
      COMMAND "${Python_EXECUTABLE}"
              "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_${_test}.py")
    set_tests_properties(python_${_test} PROPERTIES
      ENVIRONMENT "PYTHONPATH=${_tests_pythonpath};PYTHONDONTWRITEBYTECODE=1;BEHAVIOUR_LIBRARY=$<TARGET_FILE:BehaviourTest>;MESHES_DIRECTORY=${PROJECT_SOURCE_DIR}/tests")
  endforeach()
endif()

# the python modules must be built before running the test suite
add_dependencies(build-tests _mfem_mgis)
