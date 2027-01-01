# The test sources are sorted in theme subdirectories, following the
# classification of docs/source/commented_examples/basic_tests/index.rst and
# of tests/README.md: mechanics, multi_point_constraints, heat_transfer,
# micromorphic_damage, point_wise_models and unit_tests.
set(MFEM_MGIS_TEST_THEMES
    mechanics
    multi_point_constraints
    heat_transfer
    micromorphic_damage
    point_wise_models
    unit_tests)

# Root of the test tree: the test sources live in the theme subdirectories
# declared in MFEM_MGIS_TEST_THEMES and the shared data files (meshes,
# references) and test headers are looked up from here, independently of
# the directory a test is registered in.
set(MFEM_MGIS_TESTS_DIR ${CMAKE_CURRENT_SOURCE_DIR})

# Helper function to create a test executable and add it to build-tests. The
# source file of the test is looked up in the theme subdirectories declared
# in MFEM_MGIS_TEST_THEMES.
function(add_test_executable_base name libs)
  set(test_source "")
  foreach(theme IN LISTS MFEM_MGIS_TEST_THEMES)
    if(EXISTS "${MFEM_MGIS_TESTS_DIR}/${theme}/${name}.cxx")
      set(test_source "${MFEM_MGIS_TESTS_DIR}/${theme}/${name}.cxx")
      break()
    endif()
  endforeach()
  if(NOT test_source)
    message(FATAL_ERROR "no source file found for the test ${name}, expected "
                        "it in one of the theme subdirectories of ${MFEM_MGIS_TESTS_DIR}")
  endif()
  add_executable(${name} EXCLUDE_FROM_ALL "${test_source}")
  # the shared test headers live in include/MFEMMGIS/UnitTesting
  target_include_directories(${name} PRIVATE ${MFEM_MGIS_TESTS_DIR}/include)
  target_link_libraries(${name} PRIVATE "${libs}")
  add_dependencies(build-tests ${name})
endfunction()

function(add_test_executable name)
  add_test_executable_base("${name}" "mfem-mgis::MFEMMGIS")
endfunction()

function(add_tfel_test_executable name)
  if(MFEM_MGIS_ENABLE_TFEL_TESTS)
    add_test_executable_base("${name}" "mfem-mgis::MFEMMGIS;tfel::TFELTests")
  endif(MFEM_MGIS_ENABLE_TFEL_TESTS)
endfunction()

# Wrapper around add_test: records the test name in the MFEM_MGIS_COV_CANDIDATES
# directory property of the directory the test is registered in, so that a theme
# can label all (or a subset of) its tests after the fact. Both the
# add_test(NAME <name> ...) and add_test(<name> ...) forms are supported.
function(mfem_mgis_add_test)
  if("${ARGV0}" STREQUAL "NAME")
    set(_mfem_mgis_test_name "${ARGV1}")
  else()
    set(_mfem_mgis_test_name "${ARGV0}")
  endif()
  set_property(DIRECTORY APPEND PROPERTY MFEM_MGIS_COV_CANDIDATES
               "${_mfem_mgis_test_name}")
  add_test(${ARGN})
endfunction()

# Helper function to add a simple test case (serial only)
function(add_simple_test name)
  add_test_executable(${name})
  mfem_mgis_add_test(NAME ${name} COMMAND ${name})
endfunction()

# Helper function to add a simple test case based on TFEL::tests (serial only)
function(add_simple_tfel_test name)
  if(MFEM_MGIS_ENABLE_TFEL_TESTS)
    add_tfel_test_executable(${name})
    mfem_mgis_add_test(NAME ${name} COMMAND ${name})
  endif(MFEM_MGIS_ENABLE_TFEL_TESTS)
endfunction()

# Helper function to add a test case with MPI support Usage: add_mpi_test(name
# parameters [NO_PARALLEL])
function(add_mpi_test name parameters)
  if(MFEM_USE_MPI)
    add_test_executable(${name})
    mfem_mgis_add_test(NAME ${name} COMMAND ${name} ${${parameters}} "--parallel" "0")
    mfem_mgis_add_test(NAME ${name}P COMMAND mpirun -n 2 ./${name} ${${parameters}}
                                        "--parallel" "1")
  endif(MFEM_USE_MPI)
endfunction()

# Open MPI 5 counts the processor cores to allocate the slots: the
# continuous integration runners have two processor cores and four
# hardware threads, hence two slots only, whereas some tests require
# three processes. MPIRUN_OVERSUBSCRIBE tells mpirun to ignore the
# number of available slots: the runners have enough hardware threads
# to run the three processes concurrently.
set(MPIRUN_OVERSUBSCRIBE --oversubscribe)

if(MFEM_MGIS_HAVE_TFEL)
  # Compile MFront behaviours library. The behaviours live in the mfront
  # subdirectory: the generated sources are named after the behaviours.
  mfront_behaviours_check_library(
    BehaviourTest
    mfront/IsotropicLinearElasticity
    mfront/OrthotropicElasticity
    mfront/IsotropicLinearHardeningPlasticity
    mfront/NeoHookeanElasticity
    mfront/Mazars
    mfront/SaintVenantKirchhoffElasticity
    mfront/SaintVenantKirchhoffElasticityV2
    mfront/SSNP155SheetPlasticity
    mfront/MiehePhaseFieldDamage
    mfront/MicromorphicDamageI_SpectralSplit
    mfront/MicromorphicDamageII
    mfront/StationaryNonLinearHeatTransfer
    mfront/UO2Shrinkage_RAPHAEL2008)
  # the behaviour library is consumed by the C++ tests and by the python
  # tests: it must be built with the test executables
  add_dependencies(build-tests BehaviourTest)
endif(MFEM_MGIS_HAVE_TFEL)

# Each theme registers its own tests in its subdirectory.
add_subdirectory(mechanics)
add_subdirectory(multi_point_constraints)
add_subdirectory(heat_transfer)
add_subdirectory(micromorphic_damage)
add_subdirectory(point_wise_models)
add_subdirectory(unit_tests)

# Install the example 1, based on UniaxialTensileTest

set(EX1_DIR "share/mfem-mgis/examples/ex1")
install(FILES mechanics/UniaxialTensileTest.cxx
              mfront/IsotropicLinearHardeningPlasticity.mfront
              mesh/cube.mesh references/IsotropicLinearHardeningPlasticity.ref
        DESTINATION ${EX1_DIR})

install(
  FILES examples/ex1CMakeLists.txt
  DESTINATION ${EX1_DIR}
  RENAME CMakeLists.txt)

set(EX3_DIR "share/mfem-mgis/examples/ex3")
install(FILES unit_tests/TwoLayerCube.cxx
              mfront/IsotropicLinearElasticity.mfront
              unit_tests/cube_2mat_per.mesh unit_tests/Box.med unit_tests/Box.per
        DESTINATION ${EX3_DIR})

install(
  FILES examples/ex3CMakeLists.txt
  DESTINATION ${EX3_DIR}
  RENAME CMakeLists.txt)
