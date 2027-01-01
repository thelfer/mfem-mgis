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

# Helper function to create a test executable and add it to build-tests. The
# source file of the test is looked up in the theme subdirectories declared
# in MFEM_MGIS_TEST_THEMES.
function(add_test_executable_base name libs)
  set(test_source "")
  foreach(theme IN LISTS MFEM_MGIS_TEST_THEMES)
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${theme}/${name}.cxx")
      set(test_source "${CMAKE_CURRENT_SOURCE_DIR}/${theme}/${name}.cxx")
      break()
    endif()
  endforeach()
  if(NOT test_source)
    message(FATAL_ERROR "no source file found for the test ${name}, expected "
                        "it in one of the theme subdirectories of ${CMAKE_CURRENT_SOURCE_DIR}")
  endif()
  add_executable(${name} EXCLUDE_FROM_ALL "${test_source}")
  # the shared test headers live in include/MFEMMGIS/UnitTesting
  target_include_directories(${name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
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

# Helper function to add a simple test case (serial only)
function(add_simple_test name)
  add_test_executable(${name})
  add_test(NAME ${name} COMMAND ${name})
endfunction()

# Helper function to add a simple test case based on TFEL::tests (serial only)
function(add_simple_tfel_test name)
  if(MFEM_MGIS_ENABLE_TFEL_TESTS)
    add_tfel_test_executable(${name})
    add_test(NAME ${name} COMMAND ${name})
  endif(MFEM_MGIS_ENABLE_TFEL_TESTS)
endfunction()

# Helper function to add a test case with MPI support Usage: add_mpi_test(name
# parameters [NO_PARALLEL])
function(add_mpi_test name parameters)
  if(MFEM_USE_MPI)
    add_test_executable(${name})
    add_test(NAME ${name} COMMAND ${name} ${${parameters}} "--parallel" "0")
    add_test(NAME ${name}P COMMAND mpirun -n 2 ./${name} ${${parameters}}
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

# Simple test case (no TFEL dependency)
add_simple_test(UnitTestParameters)
add_simple_tfel_test(ParametersValidatorTest)
add_simple_tfel_test(TimeDiscretizationTest)
# InteriorPointFrictionTest: the friction-only interior point resolution of
# the Coulomb friction law (issue #599): the
# barrier law, the schedule and the fraction-to-the-boundary rule of the
# component, validated on the manufactured problems with known solutions
add_simple_tfel_test(InteriorPointFrictionTest)
# InteriorPointContactTest: the Mehrotra interior point driver of the full
# contact-friction SOCCP (issue #599): the
# Jordan primitives, the cone step-length rule and the driver, validated on
# the manufactured problems with known solutions, the brute-force state
# enumeration reference and the mu rescaling mapping
add_simple_tfel_test(InteriorPointContactTest)
# InteriorPointContactRowsTest: the rescaled contact rows assembly of the
# interior point contact resolution (issue #599, phase 2): the normal
# rows (unit contact normal) and the mu-scaled
# tangential rows, validated on synthetic geometry
add_simple_tfel_test(InteriorPointContactRowsTest)
# InteriorPointContactResolutionTest: the resolution of the contact-friction
# SOCCP at a Newton iterate (issue #599, phase 2): the composition of the
# rescaled rows and of the Mehrotra driver,
# and the mapping back to the contact forces and the displacement correction,
# validated on the hand-computed stick, slip and take-off states
add_simple_tfel_test(InteriorPointContactResolutionTest)
# InteriorPointContactExtendedTest: the extended sparse route of the
# contact-friction SOCCP resolution (issue #599, stage 2): the reduced and
# extended linear models of
# the Mehrotra iteration, driven on the same manufactured problem, converge
# to the same solution and the displacement correction of the extended route
# is the free equilibrium correction at the reactions
add_simple_tfel_test(InteriorPointContactExtendedTest)
# InteriorPointContactParallelTest: the parallel extended route of the
# contact-friction SOCCP resolution (issue #599, stage 2): on two processes,
# the coupled system
# assembled from the processor-local data (interleaved ordering and column
# map) drives the Mehrotra iteration to the same solution as the sequential
# extended route on the global problem. The test is run with mpirun -n 2 only
if(MFEM_USE_MPI AND MFEM_MGIS_ENABLE_TFEL_TESTS)
  add_tfel_test_executable(InteriorPointContactParallelTest)
  add_test(NAME InteriorPointContactParallelTestP
           COMMAND mpirun -n 2 ./InteriorPointContactParallelTest)
endif()
# RigidBodyUnilateralContactInteriorPointContactTest: validation of the
# interior point resolution of the contact-friction SOCCP (issue #599, scope
# 2): a block pressed and sheared on a rigid
# plane, resolved by the reduced SOCCP path following and by the augmented
# Lagrangian law of the same problem, the two runs agreeing on the unknowns
# and on the contact forces. The test is registered for the sequential
# computations: the parallel route is covered by
# Cast3MCoulomb3DTestIPMContactP
add_test_executable(RigidBodyUnilateralContactInteriorPointContactTest)
set(RigidBodyUnilateralContactInteriorPointContactTestParameters
    "--library" "$<TARGET_FILE:BehaviourTest>" "--behaviour"
    IsotropicLinearElasticity)
add_test(NAME RigidBodyUnilateralContactInteriorPointContactTest
         COMMAND ./RigidBodyUnilateralContactInteriorPointContactTest
                 ${RigidBodyUnilateralContactInteriorPointContactTestParameters}
                 "--parallel" "0" "--linearsolver" "2")
set_property(TEST RigidBodyUnilateralContactInteriorPointContactTest
             PROPERTY DEPENDS BehaviourTest)
# RigidBodyUnilateralContactInteriorPointContactTestMortar: the same comparison
# of the interior point resolution of the contact-friction SOCCP with the
# augmented Lagrangian law, with the mortar discretization of the contact
# constraint (issue #637): the reduced SOCCP is resolved on the mortar rows,
# the normal block reading the weighted gap int Phi_i g_n dA and the
# tangential blocks reading the weighted slip int Phi_i s dA. The contact patch
# is flat: the biorthogonality condition collapses the mortar rows to the
# nodal rows of the node-to-segment discretization
add_test(NAME RigidBodyUnilateralContactInteriorPointContactTestMortar
         COMMAND ./RigidBodyUnilateralContactInteriorPointContactTest
                 ${RigidBodyUnilateralContactInteriorPointContactTestParameters}
                 "--parallel" "0" "--linearsolver" "2"
                 "--contact-discretization" "Mortar")
set_property(TEST RigidBodyUnilateralContactInteriorPointContactTestMortar
             PROPERTY DEPENDS BehaviourTest)
# InteriorPointContactComparisonTest: comparison of the interior point
# resolution of the contact with friction to the augmented Lagrangian method
add_test_executable(InteriorPointContactComparisonTest)
set(InteriorPointContactComparisonTestParameters
    "--library" "$<TARGET_FILE:BehaviourTest>" "--behaviour"
    IsotropicLinearElasticity)
add_test(NAME InteriorPointContactComparisonTest
         COMMAND ./InteriorPointContactComparisonTest
                 ${InteriorPointContactComparisonTestParameters}
                 "--parallel" "0" "--linearsolver" "2")
set_property(TEST InteriorPointContactComparisonTest
             PROPERTY DEPENDS BehaviourTest)
if(MFEM_USE_MUMPS)
  add_test(NAME InteriorPointContactComparisonTestP
           COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                   ./InteriorPointContactComparisonTest
                   ${InteriorPointContactComparisonTestParameters}
                   "--parallel" "1" "--linearsolver" "6")
  set_property(TEST InteriorPointContactComparisonTestP
               PROPERTY DEPENDS BehaviourTest)
endif()
add_tfel_test_executable(MaximumNumberOfTimeStepsTest)
add_test(NAME MaximumNumberOfTimeStepsTest COMMAND ./MaximumNumberOfTimeStepsTest
         "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube2d.msh")
add_tfel_test_executable(PerTimeStepPostProcessingTest)
add_test(NAME PerTimeStepPostProcessingTest
         COMMAND ./PerTimeStepPostProcessingTest
                 "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube2d.msh")
# processes of a parallel computation must take the same decisions in the
# coupling schemes
add_tfel_test_executable(CouplingSchemesSynchronizationTest)
if(MFEM_USE_MPI)
  add_test(NAME CouplingSchemesSynchronizationTestP
           COMMAND mpirun -n 2 ./CouplingSchemesSynchronizationTest
                   "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube2d.msh")
endif(MFEM_USE_MPI)
add_tfel_test_executable(UnreliableResultsTest)
add_test(NAME UnreliableResultsTest COMMAND ./UnreliableResultsTest
         "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube2d.msh")
add_tfel_test_executable(SubSteppingMessageTest)
add_test(NAME SubSteppingMessageTest COMMAND ./SubSteppingMessageTest
         "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube2d.msh")
# TimeStepValidatorSubSteppingTest executable: regression test for the M5
# audit finding. A time step rejected by an external validator without a
# recommended increment is halved instead of aborting the simulation.
add_tfel_test_executable(TimeStepValidatorSubSteppingTest)
add_test(NAME TimeStepValidatorSubSteppingTest
         COMMAND ./TimeStepValidatorSubSteppingTest
                 "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube2d.msh")
add_simple_tfel_test(QPEvaluatorTest)
add_simple_tfel_test(LoadingEvolutionTest)
add_simple_tfel_test(LoadingEvolutionBoundaryConditionsTest)
add_simple_tfel_test(BoundaryConditionFactoryTest)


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

  # TwoLayerCube executable
  add_test_executable(TwoLayerCube)

  # Helper function for TwoLayerCube cases
  function(add_two_layer_cube_test ncase solver)
    set(test "TwoLayerCube-${ncase}-${solver}")
    set(TwoLayerCubeParameters
        "--mesh"
        "${CMAKE_CURRENT_SOURCE_DIR}/unit_tests/cube_2mat_per.mesh"
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--test-case"
        "${ncase}"
        "--linearsolver"
        "${solver}")
    if(solver STREQUAL "CGSolver" OR solver STREQUAL "GMRESSolver")
      add_test(NAME ${test} COMMAND ./TwoLayerCube ${TwoLayerCubeParameters}
                                    "--no-parallel")
      set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    endif()
    if(MFEM_USE_MPI)
      # In parallel, the GMRESSolver option is exercised through HypreGMRES:
      # MFEM's native GMRESSolver is not robust on this ill-conditioned
      # periodic problem (it grinds up to the iteration cap, and preconditioning
      # it makes it converge prematurely), whereas the Hypre-native GMRES handles
      # preconditioners correctly. The test name reflects the solver that is
      # actually run. Note this is distinct from the HypreGMRES solver case,
      # which runs HypreGMRES without a preconditioner.
      if(solver STREQUAL "GMRESSolver")
        set(ptest "TwoLayerCube-${ncase}-HypreGMRES-ILU-P")
      else()
        set(ptest "${test}P")
      endif()
      add_test(NAME ${ptest}
               COMMAND mpirun -n 2 ./TwoLayerCube ${TwoLayerCubeParameters}
                       "--parallel" "--refinement" "1")
      set_property(TEST ${ptest} PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  # Generate all TwoLayerCube cases. The hypre solvers and MUMPS are only
  # tested in parallel.
  set(TwoLayerCubeSolvers CGSolver GMRESSolver HypreFGMRES HyprePCG HypreGMRES)
  if(MFEM_USE_MUMPS)
    list(APPEND TwoLayerCubeSolvers MUMPSSolver)
  endif(MFEM_USE_MUMPS)
  foreach(ncase RANGE 0 5)
    foreach(solver IN LISTS TwoLayerCubeSolvers)
      add_two_layer_cube_test(${ncase} ${solver})
    endforeach()
  endforeach()

  # UniaxialTensileTest executable
  add_test_executable(UniaxialTensileTest)

  # Helper function for UniaxialTensileTest cases
  function(add_uniaxial_tensile_test behaviour internal_state_variable)
    set(test "UniaxialTensileTest-${behaviour}")
    set(UniaxialTensileTestParameters
        "--mesh"
        "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh"
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "${behaviour}"
        "--reference-file"
        "${CMAKE_CURRENT_SOURCE_DIR}/references/${behaviour}.ref"
        "--internal-state-variable"
        "${internal_state_variable}")
    add_test(NAME ${test}
             COMMAND ./UniaxialTensileTest ${UniaxialTensileTestParameters}
                     "--no-parallel")
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./UniaxialTensileTest
                       ${UniaxialTensileTestParameters} "--parallel")
    endif(MFEM_USE_MPI)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
  endfunction()

  # UniaxialTensileTest cases
  add_uniaxial_tensile_test(OrthotropicElasticity EquivalentStrain)
  add_uniaxial_tensile_test(IsotropicLinearHardeningPlasticity
                            EquivalentPlasticStrain)
  add_uniaxial_tensile_test(Mazars Damage)
  add_uniaxial_tensile_test(SaintVenantKirchhoffElasticity EquivalentStrain)

  # ImposedPressureTest executable
  add_test_executable(ImposedPressureTest)

  # Helper function for ImposedPressureTest cases
  function(add_imposed_pressure_test behaviour)
    set(test "ImposedPressureTest-${behaviour}")
    set(ImposedPressureTestParameters
        "--mesh"
        "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh"
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "${behaviour}"
        "--reference-file"
        "${CMAKE_CURRENT_SOURCE_DIR}/references/${behaviour}.ref")
    add_test(NAME ${test}
             COMMAND ./ImposedPressureTest ${ImposedPressureTestParameters}
                     "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./ImposedPressureTest
                       ${ImposedPressureTestParameters} "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_imposed_pressure_test(IsotropicLinearElasticity)

  # ImposedPressureTest2 executable
  add_test_executable(ImposedPressureTest2)

  # Helper function for ImposedPressureTest2 cases
  function(add_imposed_pressure_test2 behaviour)
    set(test "ImposedPressureTest2-${behaviour}")
    set(ImposedPressureTestParameters
        "--mesh"
        "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh"
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "${behaviour}"
        "--reference-file"
        "${CMAKE_CURRENT_SOURCE_DIR}/references/${behaviour}.ref")
    add_test(NAME ${test}
             COMMAND ./ImposedPressureTest2 ${ImposedPressureTestParameters}
                     "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./ImposedPressureTest2
                       ${ImposedPressureTestParameters} "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_imposed_pressure_test2(IsotropicLinearElasticity)

  # ImposedPressureFiniteStrainTest executable
  add_tfel_test_executable(ImposedPressureFiniteStrainTest)
  set(ImposedPressureFiniteStrainTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      "SaintVenantKirchhoffElasticityV2")
  add_test(NAME ImposedPressureFiniteStrainTest
           COMMAND ./ImposedPressureFiniteStrainTest
                   ${ImposedPressureFiniteStrainTestParameters} "--parallel"
                   "0")
  set_property(TEST ImposedPressureFiniteStrainTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME ImposedPressureFiniteStrainTestP
             COMMAND mpirun -n 2 ./ImposedPressureFiniteStrainTest
                     ${ImposedPressureFiniteStrainTestParameters} "--parallel"
                     "1")
    set_property(TEST ImposedPressureFiniteStrainTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # FiniteElementSpaceOrderingTest executable
  add_test_executable(FiniteElementSpaceOrderingTest)
  set(FiniteElementSpaceOrderingTestParameters
      "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh"
      "--library" "$<TARGET_FILE:BehaviourTest>")
  add_test(NAME FiniteElementSpaceOrderingTest
           COMMAND ./FiniteElementSpaceOrderingTest
                   ${FiniteElementSpaceOrderingTestParameters} "--parallel" "0")
  set_property(TEST FiniteElementSpaceOrderingTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME FiniteElementSpaceOrderingTestP
             COMMAND mpirun -n 2 ./FiniteElementSpaceOrderingTest
                     ${FiniteElementSpaceOrderingTestParameters} "--parallel" "1")
    set_property(TEST FiniteElementSpaceOrderingTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # PartialQuadratureSpaceTest executable
  add_tfel_test_executable(PartialQuadratureSpaceTest)

  # Helper function for PartialQuadratureSpaceTest cases
  function(add_partial_quadrature_space_test behaviour internal_state_variable)
    set(test "PartialQuadratureSpaceTest-${behaviour}")
    set(params
        "--mesh"
        "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh"
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "${behaviour}"
        "--reference-file"
        "${CMAKE_CURRENT_SOURCE_DIR}/references/${behaviour}.ref"
        "--internal-state-variable"
        "${internal_state_variable}")
    add_test(NAME ${test} COMMAND ./PartialQuadratureSpaceTest ${params}
                                  "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 ./PartialQuadratureSpaceTest
                                     ${params} "--parallel" 1)
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_partial_quadrature_space_test(OrthotropicElasticity EquivalentStrain)

  # PartialQuadratureSpaceTest2 executable
  add_tfel_test_executable(PartialQuadratureSpaceTest2)

  # Helper function for PartialQuadratureSpaceTest2 cases
  function(add_partial_quadrature_space_test2)
    set(test "PartialQuadratureSpaceTest2")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh")
    add_test(NAME ${test}
             COMMAND ./PartialQuadratureSpaceTest2 ${params} "--parallel" 0)
    if(MFEM_USE_MPI)
      add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./PartialQuadratureSpaceTest2 ${params} "--parallel" 1)
    endif(MFEM_USE_MPI)
  endfunction()

  add_partial_quadrature_space_test2()

  # NonLinearEvolutionProblemPostProcessingsTest executable
  add_tfel_test_executable(NonLinearEvolutionProblemPostProcessingsTest)

  # Helper function for NonLinearEvolutionProblemPostProcessingsTest cases
  function(add_nonlinear_evolution_problem_post_processings_test)
    set(test "NonLinearEvolutionProblemPostProcessingsTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh")
    add_test(NAME ${test}
             COMMAND ./NonLinearEvolutionProblemPostProcessingsTest ${params} "--parallel" 0)
    if(MFEM_USE_MPI)
      add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./NonLinearEvolutionProblemPostProcessingsTest ${params} "--parallel" 1)
    endif(MFEM_USE_MPI)
  endfunction()

  add_nonlinear_evolution_problem_post_processings_test()

  # UseMultiMaterialNonLinearIntegratorTest executable
  add_tfel_test_executable(UseMultiMaterialNonLinearIntegratorTest)

  # Helper function for UseMultiMaterialNonLinearIntegratorTest cases
  function(add_use_multi_material_non_linear_integrator_test)
    set(test "UseMultiMaterialNonLinearIntegratorTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh")
    add_test(NAME ${test}
             COMMAND ./UseMultiMaterialNonLinearIntegratorTest ${params} "--parallel" 0)
    if(MFEM_USE_MPI)
      add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./UseMultiMaterialNonLinearIntegratorTest ${params} "--parallel" 1)
    endif(MFEM_USE_MPI)
  endfunction()

  add_use_multi_material_non_linear_integrator_test()

  # AddBehaviourIntegratorTest executable
  add_tfel_test_executable(AddBehaviourIntegratorTest)

  # Helper function for AddBehaviourIntegratorTest cases
  function(add_add_behaviour_integrator_test)
    set(test "AddBehaviourIntegratorTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh"
             "--library" "$<TARGET_FILE:BehaviourTest>"
             "--behaviour" "IsotropicLinearElasticity")
    add_test(NAME ${test}
             COMMAND ./AddBehaviourIntegratorTest ${params} "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./AddBehaviourIntegratorTest ${params} "--parallel" 1)
      set_property(TEST Parallel${test} PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_add_behaviour_integrator_test()

  # MaterialQuantityProviderSearchTest executable
  add_tfel_test_executable(MaterialQuantityProviderSearchTest)

  # Helper function for MaterialQuantityProviderSearchTest cases
  function(add_material_quantity_provider_search_test)
    set(test "MaterialQuantityProviderSearchTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh"
               "--library" "$<TARGET_FILE:BehaviourTest>")
    add_test(NAME ${test}
             COMMAND ./MaterialQuantityProviderSearchTest ${params} "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./MaterialQuantityProviderSearchTest ${params} "--parallel" 1)
      set_property(TEST Parallel${test} PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_material_quantity_provider_search_test()

  # ParaviewExportSubMeshTest executable
  add_tfel_test_executable(ParaviewExportSubMeshTest)

  # Helper function for ParaviewExportSubMeshTest cases
  function(add_paraview_export_submesh_test)
    set(test "ParaviewExportSubMeshTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/unit_tests/cube_2mat_per.mesh"
               "--library" "$<TARGET_FILE:BehaviourTest>")
    add_test(NAME ${test}
             COMMAND ./ParaviewExportSubMeshTest ${params} "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./ParaviewExportSubMeshTest ${params}
                       "--parallel" 1)
      set_property(TEST Parallel${test} PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_paraview_export_submesh_test()

  # ParaviewExportL2ProjectionTest executable
  add_tfel_test_executable(ParaviewExportL2ProjectionTest)

  # Helper function for ParaviewExportL2ProjectionTest cases
  function(add_paraview_export_l2_projection_test)
    set(test "ParaviewExportL2ProjectionTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh"
               "--library" "$<TARGET_FILE:BehaviourTest>")
    add_test(NAME ${test}
             COMMAND ./ParaviewExportL2ProjectionTest ${params} "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./ParaviewExportL2ProjectionTest ${params}
                       "--parallel" 1)
      set_property(TEST Parallel${test} PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_paraview_export_l2_projection_test()

  # BehaviourIntegratorBaseTest executable
  add_tfel_test_executable(BehaviourIntegratorBaseTest)

  # Helper function for BehaviourIntegratorBaseTest cases
  function(add_behaviour_integrator_base_test)
    set(test "BehaviourIntegratorBaseTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh"
               "--library" "$<TARGET_FILE:BehaviourTest>")
    add_test(NAME ${test}
             COMMAND ./BehaviourIntegratorBaseTest ${params} "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./BehaviourIntegratorBaseTest ${params} "--parallel" 1)
      set_property(TEST Parallel${test} PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_behaviour_integrator_base_test()

  # AxisymmetricalCalculationsTest executable
  add_tfel_test_executable(AxisymmetricalCalculationsTest)

  # Helper function for AxisymmetricalCalculationsTest cases
  function(add_axisymmetrical_calculations_test)
    set(test "AxisymmetricalCalculationsTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/annulus2d.msh"
               "--library" "$<TARGET_FILE:BehaviourTest>")
    add_test(NAME ${test}
             COMMAND ./AxisymmetricalCalculationsTest ${params} "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./AxisymmetricalCalculationsTest ${params} "--parallel" 1)
      set_property(TEST Parallel${test} PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_axisymmetrical_calculations_test()

  # BehaviourIntegratorCRTPBaseTest executable
  add_tfel_test_executable(BehaviourIntegratorCRTPBaseTest)

  # Helper function for BehaviourIntegratorCRTPBaseTest cases
  function(add_behaviour_integrator_crtp_base_test)
    set(test "BehaviourIntegratorCRTPBaseTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/annulus2d.msh"
               "--library" "$<TARGET_FILE:BehaviourTest>")
    add_test(NAME ${test}
             COMMAND ./BehaviourIntegratorCRTPBaseTest ${params})
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
  endfunction()

  add_behaviour_integrator_crtp_base_test()

  # BehaviourIntegratorsSelectionTest executable
  add_test_executable(BehaviourIntegratorsSelectionTest)

  # Helper function for BehaviourIntegratorsSelectionTest
  function(add_behaviour_integrators_selection_test)
    set(test "BehaviourIntegratorsSelectionTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/unit_tests/beam-tet.mesh"
               "--library" "$<TARGET_FILE:BehaviourTest>"
               "--behaviour" "SaintVenantKirchhoffElasticityV2")
    add_test(NAME ${test} COMMAND ./BehaviourIntegratorsSelectionTest ${params}
                                  "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./BehaviourIntegratorsSelectionTest ${params}
                       "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_behaviour_integrators_selection_test()

  # MissingLinearSolverTest executable
  add_test_executable(MissingLinearSolverTest)

  # Helper function for MissingLinearSolverTest
  function(add_missing_linear_solver_test)
    set(test "MissingLinearSolverTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh"
               "--library" "$<TARGET_FILE:BehaviourTest>"
               "--behaviour" "OrthotropicElasticity")
    add_test(NAME ${test} COMMAND ./MissingLinearSolverTest ${params}
                       "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./MissingLinearSolverTest ${params}
                       "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_missing_linear_solver_test()

  # ElementaryResidualConvergenceCriterionTest executable
  add_tfel_test_executable(ElementaryResidualConvergenceCriterionTest)

  # Helper function for ElementaryResidualConvergenceCriterionTest
  function(add_elementary_residual_convergence_criterion_test)
    set(test "ElementaryResidualConvergenceCriterionTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/unit_tests/beam-tet.mesh"
               "--library" "$<TARGET_FILE:BehaviourTest>"
               "--behaviour" "SaintVenantKirchhoffElasticityV2")
    add_test(NAME ${test} COMMAND ./ElementaryResidualConvergenceCriterionTest
                                  ${params} "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./ElementaryResidualConvergenceCriterionTest
                       ${params} "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_elementary_residual_convergence_criterion_test()

  # AdditionalConvergenceCriterionTest executable
  add_tfel_test_executable(AdditionalConvergenceCriterionTest)

  # Helper function for AdditionalConvergenceCriterionTest
  function(add_additional_convergence_criterion_test)
    set(test "AdditionalConvergenceCriterionTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/unit_tests/beam-tet.mesh"
               "--library" "$<TARGET_FILE:BehaviourTest>"
               "--behaviour" "SaintVenantKirchhoffElasticityV2")
    add_test(NAME ${test} COMMAND ./AdditionalConvergenceCriterionTest
                                  ${params} "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./AdditionalConvergenceCriterionTest
                       ${params} "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_additional_convergence_criterion_test()

  # ConvergenceCriteriaTest executable
  add_tfel_test_executable(ConvergenceCriteriaTest)

  # Helper function for ConvergenceCriteriaTest
  function(add_convergence_criteria_test)
    set(test "ConvergenceCriteriaTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/unit_tests/beam-tet.mesh"
               "--library" "$<TARGET_FILE:BehaviourTest>"
               "--behaviour" "SaintVenantKirchhoffElasticityV2")
    add_test(NAME ${test} COMMAND ./ConvergenceCriteriaTest
                                  ${params} "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./ConvergenceCriteriaTest
                       ${params} "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_convergence_criteria_test()

  # ReferenceThermodynamicForceAmplitudeTest executable
  add_tfel_test_executable(ReferenceThermodynamicForceAmplitudeTest)

  # Helper function for ReferenceThermodynamicForceAmplitudeTest
  function(add_reference_thermodynamic_force_amplitude_test)
    set(test "ReferenceThermodynamicForceAmplitudeTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/bar.msh"
               "--library" "$<TARGET_FILE:BehaviourTest>"
               "--behaviour" "MicromorphicDamageII")
    add_test(NAME ${test} COMMAND ./ReferenceThermodynamicForceAmplitudeTest
                                  ${params} "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./ReferenceThermodynamicForceAmplitudeTest
                       ${params} "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_reference_thermodynamic_force_amplitude_test()

  # StateManagerTest executable
  add_tfel_test_executable(StateManagerTest)

  # Helper function for StateManager cases
  function(add_state_manager_test)
    set(test "StateManagerTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh")
    add_test(NAME ${test}
             COMMAND ./StateManagerTest ${params} "--parallel" 0)
    if(MFEM_USE_MPI)
      add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./StateManagerTest ${params} "--parallel" 1)
    endif(MFEM_USE_MPI)
  endfunction()

  add_state_manager_test()

  # MeshDiscretizationTest executable
  add_tfel_test_executable(MeshDiscretizationTest)

  # Helper function for MeshDiscretizationTest cases
  function(add_mesh_discretization_test)
    set(test "MeshDiscretizationTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/unit_tests/beam-tet.mesh")
    add_test(NAME ${test} COMMAND ./MeshDiscretizationTest ${params} "--parallel" "0")
    if(MFEM_USE_MPI)
      add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./MeshDiscretizationTest ${params} "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_mesh_discretization_test()

  # FiniteElementDiscretizationTest executable
  add_tfel_test_executable(FiniteElementDiscretizationTest)

  # Helper function for FiniteElementDiscretizationTest cases
  function(add_finite_element_discretization_test)
    set(test "FiniteElementDiscretizationTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/unit_tests/beam-tet.mesh")
    add_test(NAME ${test} COMMAND ./FiniteElementDiscretizationTest ${params} "--parallel" "0")
    if(MFEM_USE_MPI)
      add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./FiniteElementDiscretizationTest ${params} "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_finite_element_discretization_test()

  # PartialQuadratureFunctionTest executable
  add_tfel_test_executable(PartialQuadratureFunctionTest)

  # Helper function for PartialQuadratureFunctionTest cases. This test checks
  # the structure of the partial quadrature functions, not their values: the
  # numerical comparison against a reference file is made by
  # UniaxialTensileTest
  function(add_partial_quadrature_function_test behaviour
           internal_state_variable)
    set(test "PartialQuadratureFunctionTest-${behaviour}")
    set(params
        "--mesh"
        "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh"
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "${behaviour}"
        "--internal-state-variable"
        "${internal_state_variable}")
    add_test(NAME ${test} COMMAND ./PartialQuadratureFunctionTest ${params}
                                  "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./PartialQuadratureFunctionTest ${params}
                       "--parallel" 1)
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_partial_quadrature_function_test(OrthotropicElasticity EquivalentStrain)

  # StationaryNonLinearHeatTransferTest executable
  add_test_executable(StationaryNonLinearHeatTransferTest)

  # Helper function for StationaryNonLinearHeatTransferTest cases
  function(add_stationary_non_linear_heat_transfer_test nsolver)
    set(test "StationaryNonLinearHeatTransferTest-${nsolver}")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh"
        "--library" "$<TARGET_FILE:BehaviourTest>"
        "--behaviour" "StationaryNonLinearHeatTransfer"
        "--linearsolver" "${nsolver}")
    add_test(NAME ${test} COMMAND ./StationaryNonLinearHeatTransferTest
                                  ${params} "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./StationaryNonLinearHeatTransferTest
                       ${params} "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  # StationaryNonLinearHeatTransferTest cases
  add_stationary_non_linear_heat_transfer_test(1)
  if(MFEM_USE_SUITESPARSE)
    add_stationary_non_linear_heat_transfer_test(2)
  endif()

  # PointWiseModelTest executable
  add_test_executable(PointWiseModelTest)

  # Helper function for PointWiseModelTest
  function(add_point_wise_model_test)
    set(test "PointWiseModelTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/bar.msh")
    add_test(NAME ${test} COMMAND ./PointWiseModelTest ${params} "--parallel"
                                  "0")
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 ./PointWiseModelTest ${params}
                                     "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_point_wise_model_test()

  # PointWiseModelTest-2 executable
  add_test_executable(PointWiseModelTest-2)

  # Helper function for PointWiseModelTest-2
  function(add_point_wise_model_test_2)
    set(test "PointWiseModelTest-2")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/bar.msh")
    add_test(NAME ${test} COMMAND ./PointWiseModelTest-2 ${params} "--parallel"
                                  "0")
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 ./PointWiseModelTest-2
                                     ${params} "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_point_wise_model_test_2()

  # L2ProjectionTest executable
  add_test_executable(L2ProjectionTest)

  # Helper function for L2ProjectionTest cases
  function(add_l2_projection_test nsolver)
    set(test "L2ProjectionTest-${nsolver}")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/bar.msh" "--linearsolver"
               "${nsolver}")
    add_test(NAME ${test} COMMAND ./L2ProjectionTest ${params} "--parallel" "0")
    if(MFEM_USE_MPI)
      add_test(NAME Parallel${test} COMMAND mpirun -n 2 ./L2ProjectionTest ${params}
                                     "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_l2_projection_test(0)

  # PointsSetCurveTest executable
  add_tfel_test_executable(PointsSetCurveTest)

  # Helper function for PointsSetCurveTest cases
  function(add_points_set_curve_test nsolver)
    set(test "PointsSetCurveTest-${nsolver}")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/bar.msh" "--linearsolver"
               "${nsolver}")
    add_test(NAME ${test} COMMAND ./PointsSetCurveTest ${params} "--parallel" "0")
    if(MFEM_USE_MPI)
      add_test(NAME Parallel${test} COMMAND mpirun -n 2 ./PointsSetCurveTest ${params}
                                     "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_points_set_curve_test(0)

  # GridFunctionTest executable
  add_test_executable(GridFunctionTest)

  # Helper function for GridFunctionTest
  function(add_grid_function_test)
    set(test "GridFunctionTest")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/bar.msh")
    add_test(NAME ${test} COMMAND ./GridFunctionTest ${params} "--parallel" "0")
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 ./GridFunctionTest ${params}
                                     "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_grid_function_test()

  # GridFunctionOnSubMeshTest executable
  add_tfel_test_executable(GridFunctionOnSubMeshTest)

  # Helper function for GridFunctionOnSubMeshTest
  function(add_grid_function_on_submesh_test test mesh)
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/${mesh}")
    add_test(NAME ${test} COMMAND ./GridFunctionOnSubMeshTest ${params}
                                  "--parallel" "0")
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 ./GridFunctionOnSubMeshTest
                                     ${params} "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_grid_function_on_submesh_test(GridFunctionOnSubMeshTest unit_tests/beam-tet.mesh)
  add_grid_function_on_submesh_test(GridFunctionOnSubMeshTest2D
                                    unit_tests/quad-2-materials.mesh)

  # AssignValuesTest executable
  add_tfel_test_executable(AssignValuesTest)

  # Helper function for AssignValuesTest
  function(add_assign_values_test test mesh)
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/${mesh}")
    add_test(NAME ${test} COMMAND ./AssignValuesTest ${params} "--parallel"
                                  "0")
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 ./AssignValuesTest ${params}
                                     "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_assign_values_test(AssignValuesTest unit_tests/beam-tet.mesh)
  add_assign_values_test(AssignValuesTest2D unit_tests/quad-2-materials.mesh)

  # GetCoordinatesTest executable
  add_tfel_test_executable(GetCoordinatesTest)

  # Helper function for GetCoordinatesTest cases
  function(add_get_coordinates_test test mesh order)
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/${mesh}" "--order"
               "${order}")
    add_test(NAME ${test} COMMAND ./GetCoordinatesTest ${params} "--parallel"
                                  "0")
  endfunction()

  add_get_coordinates_test(GetCoordinatesTest mesh/cube2d.msh 1)
  add_get_coordinates_test(GetCoordinatesTest2 mesh/cube2d.msh 2)

  # ImplicitGradientRegularizationTest executable
  add_test_executable(ImplicitGradientRegularizationTest)

  # Helper function for ImplicitGradientRegularizationTest cases
  function(add_implicit_gradient_regularization_test nsolver)
    set(test "ImplicitGradientRegularizationTest-${nsolver}")
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/bar.msh" "--linearsolver"
               "${nsolver}")
    add_test(NAME ${test} COMMAND ./ImplicitGradientRegularizationTest
                                  ${params} "--parallel" "0")
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./ImplicitGradientRegularizationTest
                       ${params} "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_implicit_gradient_regularization_test(0)

  # MicromorphicDamage2DTest executable
  add_test_executable(MicromorphicDamage2DTest)

  # Helper function for MicromorphicDamage2DTest cases
  function(add_micromorphic_damage_2d_test nsolver)
    set(test "MicromorphicDamage2DTest-${nsolver}")
    set(params
        "--mesh"
        "${CMAKE_CURRENT_SOURCE_DIR}/mesh/bar.msh"
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "MiehePhaseFieldDamage"
        "--linearsolver"
        "${nsolver}")
    add_test(NAME ${test} COMMAND ./MicromorphicDamage2DTest ${params}
                                  "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 ./MicromorphicDamage2DTest
                                     ${params} "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  # MicromorphicDamage2DTest2 executable
  add_test_executable(MicromorphicDamage2DTest2)

  # Helper function for MicromorphicDamage2DTest2 cases
  function(add_micromorphic_damage_2d_test2 nsolver)
    set(test "MicromorphicDamage2DTest2-${nsolver}")
    set(params
        "--mesh"
        "${CMAKE_CURRENT_SOURCE_DIR}/mesh/bar.msh"
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "MicromorphicDamageII"
        "--linearsolver"
        "${nsolver}")
    add_test(NAME ${test} COMMAND ./MicromorphicDamage2DTest2 ${params}
                                  "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 ./MicromorphicDamage2DTest2
                                     ${params} "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  # MicromorphicDamage3DTest executable
  add_test_executable(MicromorphicDamage3DTest)

  # Helper function for MicromorphicDamage3DTest cases
  function(add_micromorphic_damage_3d_test nsolver)
    set(test "MicromorphicDamage3DTest-${nsolver}")
    set(params
        "--mesh"
        "${CMAKE_CURRENT_SOURCE_DIR}/micromorphic_damage/bar-with-defect-3D.msh"
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "MicromorphicDamageII"
        "--linearsolver"
        "${nsolver}")
    add_test(NAME ${test} COMMAND ./MicromorphicDamage3DTest ${params}
                                  "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 ./MicromorphicDamage3DTest
                                     ${params} "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  # Micromorphic damage tests
  add_micromorphic_damage_2d_test2(0)
  add_micromorphic_damage_2d_test(0)
  add_micromorphic_damage_3d_test(0)

  # Helper function for PredictionTest cases
  function(add_prediction_test test)
    add_test_executable(${test})
    set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh" "--library"
               "$<TARGET_FILE:BehaviourTest>")
    add_test(NAME ${test} COMMAND "./${test}" ${params} "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      add_test(NAME ${test}P COMMAND mpirun -n 2 "./${test}" ${params}
                                     "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  # PredictionTest cases
  add_prediction_test(PredictionTest)
  add_prediction_test(PredictionTest2)

  if(MGIS_HAVE_TFEL)
    add_tfel_test_executable(GeometryTest)
    add_test(NAME GeometryTest COMMAND ./GeometryTest)
  endif(MGIS_HAVE_TFEL)

  if(MFEM_USE_GSLIB AND MGIS_HAVE_TFEL)
    # GridFunctionInterpolatorTest executable
    add_tfel_test_executable(GridFunctionInterpolatorTest)
    
    # Helper function for GridFunctionInterpolatorTest
    function(add_grid_function_interpolator_test)
      set(test "GridFunctionInterpolatorTest")
      set(params "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/bar.msh")
      add_test(NAME ${test} COMMAND ./GridFunctionInterpolatorTest ${params} "--serial")
      if(MFEM_USE_MPI)
        add_test(NAME ${test}P
                 COMMAND mpirun -n 2 ./GridFunctionInterpolatorTest ${params} "--parallel")
      endif(MFEM_USE_MPI)
    endfunction()
    
    add_grid_function_interpolator_test()
  endif(MFEM_USE_GSLIB AND MGIS_HAVE_TFEL)

  # ParallelReadMode executable (MPI only)
  if(MFEM_USE_MPI)
    add_test_executable(ParallelReadMode)
    set_target_properties(ParallelReadMode PROPERTIES COMPILE_FLAGS
                                                      "-DDO_USE_MPI")
    # Commented out test - can be enabled if needed add_test(NAME
    # Restart_Parallel_Read_Mode_MPI_2 COMMAND mpirun -n 2 ./ParallelReadMode
    # --mesh ${CMAKE_CURRENT_SOURCE_DIR}/mesh-test. --library
    # "$<TARGET_FILE:BehaviourTest>" --read-mesh-mode Restart)
  endif()

  # PostProSubMesh executable (MPI only)
  if(MFEM_USE_MPI)
    add_test_executable(PostProSubMesh)
    add_test(
      NAME PostProSubMeshPar
      COMMAND
        mpirun -n 2 ./PostProSubMesh --mesh
        ${CMAKE_CURRENT_SOURCE_DIR}/unit_tests/beam-tet.mesh --library
        "$<TARGET_FILE:BehaviourTest>")
  endif()

  # HypreBoomerAMGTest executable
  if(MFEM_USE_MPI)
    add_test_executable(HypreBoomerAMGTest)
    add_test(NAME HypreBoomerAMGTestP COMMAND mpirun -n 2 ./HypreBoomerAMGTest)
  endif(MFEM_USE_MPI)

  # NormalConstraintsTest executable: checks the multi-point constraints built
  # from the normals of the boundaries. With three processes, some nodes of the
  # boundaries belong to a process which has no element of these boundaries.
  add_test_executable(NormalConstraintsTest)
  set(NormalConstraintsTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  add_test(NAME NormalConstraintsTest
           COMMAND ./NormalConstraintsTest ${NormalConstraintsTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST NormalConstraintsTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    # --oversubscribe: the continuous integration runners have two processor
    # cores and Open MPI 5 counts them by default, hence two slots only,
    # whereas the test requires three processes. The runners have four
    # hardware threads, so the three processes do run concurrently.
    add_test(NAME NormalConstraintsTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3 ./NormalConstraintsTest
                     ${NormalConstraintsTestParameters} "--parallel" "1"
                     "--linearsolver" "3")
    set_tests_properties(NormalConstraintsTestP PROPERTIES DEPENDS BehaviourTest
                                                           TIMEOUT 300)
  endif(MFEM_USE_MPI)

  # ConstrainedSlidingTest executable: reproduces MFEM Example 28 with
  # multi-point constraints. Direct solvers are used, so that the linear
  # systems arising at each Newton iteration are solved exactly.
  add_test_executable(ConstrainedSlidingTest)
  set(ConstrainedSlidingTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/multi_point_constraints/trapezoid.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity
      "--reference-file"
      "${CMAKE_CURRENT_SOURCE_DIR}/references/ConstrainedSlidingTest.ref")
  add_test(NAME ConstrainedSlidingTest
           COMMAND ./ConstrainedSlidingTest ${ConstrainedSlidingTestParameters}
                   "--reference-lambda-file"
                   "${CMAKE_CURRENT_SOURCE_DIR}/references/ConstrainedSlidingTest-lambda.ref"
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST ConstrainedSlidingTest PROPERTY DEPENDS BehaviourTest)
  # ConstrainedSlidingTestLM: same problem as ConstrainedSlidingTest, with
  # the multi-point constraints enforced by Lagrange multipliers. The coupled
  # KKT system is indefinite, hence the direct UMFPack solver is used.
  add_test(NAME ConstrainedSlidingTestLM
           COMMAND ./ConstrainedSlidingTest ${ConstrainedSlidingTestParameters}
                   "--reference-lambda-file"
                   "${CMAKE_CURRENT_SOURCE_DIR}/references/ConstrainedSlidingTest-lambda.ref"
                   "--parallel" "0" "--linearsolver" "2" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST ConstrainedSlidingTestLM PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME ConstrainedSlidingTestP
             COMMAND mpirun -n 2 ./ConstrainedSlidingTest
                     ${ConstrainedSlidingTestParameters} "--parallel" "1"
                     "--linearsolver" "3")
    set_property(TEST ConstrainedSlidingTestP PROPERTY DEPENDS BehaviourTest)
    # ConstrainedSlidingTestLMP: parallel variant of ConstrainedSlidingTestLM,
    # with the multi-point constraints enforced by Lagrange multipliers. The
    # reference-lambda-file is omitted: in parallel computations the multipliers
    # are processor-local and cannot be compared against the sequential
    # reference; multiplier accuracy is checked by the sequential test.
    add_test(NAME ConstrainedSlidingTestLMP
             COMMAND mpirun -n 2 ./ConstrainedSlidingTest
                     ${ConstrainedSlidingTestParameters} "--parallel" "1"
                     "--linearsolver" "3" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                     "LagrangeMultipliers")
    set_property(TEST ConstrainedSlidingTestLMP PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # ImposedNormalDisplacementTest executable: reproduces MFEM Example 28
  # with a non linear (finite strain) resolution. Direct solvers are used, so
  # that the linear systems arising at each Newton iteration are solved
  # exactly.
  add_test_executable(ImposedNormalDisplacementTest)
  set(ImposedNormalDisplacementTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/multi_point_constraints/trapezoid.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      SaintVenantKirchhoffElasticityV2
      "--reference-file"
      "${CMAKE_CURRENT_SOURCE_DIR}/references/ConstrainedSlidingTest.ref")
  add_test(NAME ImposedNormalDisplacementTest
           COMMAND ./ImposedNormalDisplacementTest
                   ${ImposedNormalDisplacementTestParameters} "--parallel"
                   "0" "--linearsolver" "2")
  set_property(TEST ImposedNormalDisplacementTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME ImposedNormalDisplacementTestP
             COMMAND mpirun -n 2 ./ImposedNormalDisplacementTest
                     ${ImposedNormalDisplacementTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST ImposedNormalDisplacementTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # ImposedNormalDisplacementEvolutionTest executable: checks that an evolving
  # normal displacement imposed through a multi-point constraint is correctly
  # enforced, by comparing the solution with the analytical solution of the
  # associated linear elasticity problem.
  add_test_executable(ImposedNormalDisplacementEvolutionTest)
  add_test(NAME ImposedNormalDisplacementEvolutionTest
           COMMAND ./ImposedNormalDisplacementEvolutionTest "--mesh"
                   "${CMAKE_CURRENT_SOURCE_DIR}/mesh/rectangle.msh" "--library"
                   "$<TARGET_FILE:BehaviourTest>" "--behaviour"
                   IsotropicLinearElasticity "--parallel" "0" "--linearsolver"
                   "2")
  set_property(TEST ImposedNormalDisplacementEvolutionTest
               PROPERTY DEPENDS BehaviourTest)
  # ImposedNormalDisplacementEvolutionTestLM: same test as
  # ImposedNormalDisplacementEvolutionTest, with the multi-point constraints
  # enforced by Lagrange multipliers.
  add_test(NAME ImposedNormalDisplacementEvolutionTestLM
           COMMAND ./ImposedNormalDisplacementEvolutionTest "--mesh"
                   "${CMAKE_CURRENT_SOURCE_DIR}/mesh/rectangle.msh" "--library"
                   "$<TARGET_FILE:BehaviourTest>" "--behaviour"
                   IsotropicLinearElasticity "--parallel" "0" "--linearsolver"
                   "2" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST ImposedNormalDisplacementEvolutionTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    # ImposedNormalDisplacementEvolutionTestLMP: parallel variant of
    # ImposedNormalDisplacementEvolutionTestLM, with the multi-point constraints
    # enforced by Lagrange multipliers.
    add_test(NAME ImposedNormalDisplacementEvolutionTestLMP
             COMMAND mpirun -n 2 ./ImposedNormalDisplacementEvolutionTest
                     "--mesh" "${CMAKE_CURRENT_SOURCE_DIR}/mesh/rectangle.msh"
                     "--library" "$<TARGET_FILE:BehaviourTest>" "--behaviour"
                     IsotropicLinearElasticity "--parallel" "1" "--linearsolver"
                     "3" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                     "LagrangeMultipliers")
    set_property(TEST ImposedNormalDisplacementEvolutionTestLMP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # ImposedNormalDisplacement3DTest executable: checks the multi-point
  # constraints in three dimensions against the analytical solution of the
  # associated linear elasticity problem. Parallel computations are not
  # supported for the moment, hence no MPI variant of this test.
  add_test_executable(ImposedNormalDisplacement3DTest)
  add_test(NAME ImposedNormalDisplacement3DTest
           COMMAND ./ImposedNormalDisplacement3DTest "--mesh"
                   "${CMAKE_CURRENT_SOURCE_DIR}/multi_point_constraints/cube3d.msh" "--library"
                   "$<TARGET_FILE:BehaviourTest>" "--behaviour"
                   IsotropicLinearElasticity "--parallel" "0" "--linearsolver"
                   "2")
  set_property(TEST ImposedNormalDisplacement3DTest
               PROPERTY DEPENDS BehaviourTest)

  # ImposedNormalDisplacementUniaxialTensile2DTest executable: reproduces a
  # cyclic uniaxial tensile test on a unit square in the hypothesis of plane
  # strain, with all the boundary conditions imposed through multi-point
  # constraints. The solution is compared with the analytical solution of the
  # associated linear elasticity problem. Parallel computations are not
  # supported for the moment, hence no MPI variant of this test.
  add_test_executable(ImposedNormalDisplacementUniaxialTensile2DTest)
  add_test(NAME ImposedNormalDisplacementUniaxialTensile2DTest
           COMMAND ./ImposedNormalDisplacementUniaxialTensile2DTest "--mesh"
                   "${CMAKE_CURRENT_SOURCE_DIR}/multi_point_constraints/uniaxial2d.msh" "--library"
                   "$<TARGET_FILE:BehaviourTest>" "--behaviour"
                   IsotropicLinearElasticity "--parallel" "0" "--linearsolver"
                   "2")
  set_property(TEST ImposedNormalDisplacementUniaxialTensile2DTest
               PROPERTY DEPENDS BehaviourTest)

  # ImposedNormalDisplacementUniaxialTensile3DTest executable: reproduces a
  # cyclic uniaxial tensile test on a unit cube, with all the boundary
  # conditions imposed through multi-point constraints. The solution is
  # compared with the analytical solution of the associated linear elasticity
  # problem. Parallel computations are not supported for the moment, hence no
  # MPI variant of this test.
  add_test_executable(ImposedNormalDisplacementUniaxialTensile3DTest)
  add_test(NAME ImposedNormalDisplacementUniaxialTensile3DTest
           COMMAND ./ImposedNormalDisplacementUniaxialTensile3DTest "--mesh"
                   "${CMAKE_CURRENT_SOURCE_DIR}/multi_point_constraints/uniaxial3d.msh" "--library"
                   "$<TARGET_FILE:BehaviourTest>" "--behaviour"
                   IsotropicLinearElasticity "--parallel" "0" "--linearsolver"
                   "2")
  set_property(TEST ImposedNormalDisplacementUniaxialTensile3DTest
               PROPERTY DEPENDS BehaviourTest)

  # UniformNormalDisplacementTest executable: checks the uniform normal
  # displacement constraint, whose common value results from the solution of the
  # problem, against the analytical solution of the associated plane strain
  # linear elasticity problem.
  add_test_executable(UniformNormalDisplacementTest)
  set(UniformNormalDisplacementTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/multi_point_constraints/uniform2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME UniformNormalDisplacementTest
           COMMAND ./UniformNormalDisplacementTest
                   ${UniformNormalDisplacementTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST UniformNormalDisplacementTest
               PROPERTY DEPENDS BehaviourTest)
  # UniformNormalDisplacementTestLM: same test as
  # UniformNormalDisplacementTest, with the multi-point constraints enforced
  # by Lagrange multipliers.
  add_test(NAME UniformNormalDisplacementTestLM
           COMMAND ./UniformNormalDisplacementTest
                   ${UniformNormalDisplacementTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST UniformNormalDisplacementTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME UniformNormalDisplacementTestP
             COMMAND mpirun -n 2 ./UniformNormalDisplacementTest
                     ${UniformNormalDisplacementTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST UniformNormalDisplacementTestP
                 PROPERTY DEPENDS BehaviourTest)
    # UniformNormalDisplacementTestLMP: the uniform normal displacement ties
    # degrees of freedom of both processes: the tie is enforced by a tie row
    # with global columns, assembled as an off-diagonal entry of the coupled
    # KKT system, see issue #572
    add_test(NAME UniformNormalDisplacementTestLMP
             COMMAND mpirun -n 2 ./UniformNormalDisplacementTest
                     ${UniformNormalDisplacementTestParameters} "--parallel"
                     "1" "--linearsolver" "3" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                     "LagrangeMultipliers")
    set_property(TEST UniformNormalDisplacementTestLMP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # GlobalRowsTest executable: checks the global rows of the constraints
  # enforced by Lagrange multipliers, see issue #572. The test constraint ties
  # the horizontal displacement of two nodes through a single global row whose
  # columns span the two processes: the row is split into its local and remote
  # parts, the remote part being assembled as an off-diagonal entry of the
  # coupled KKT system. In the first load case the right-hand side of the
  # global row is the value taken by the tied quantity by the analytical
  # solution, hence the constraint is passive and the solution is compared
  # with the analytical one; in the second load case the constraint changes
  # the solution and its enforcement is checked directly.
  add_test_executable(GlobalRowsTest)
  set(GlobalRowsTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/multi_point_constraints/uniform2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME GlobalRowsTest
           COMMAND ./GlobalRowsTest ${GlobalRowsTestParameters} "--parallel"
                   "0" "--linearsolver" "2" "--nonlinear-solver"
                   "ConstrainedNewton")
  set_property(TEST GlobalRowsTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    # GlobalRowsTestP: same test as GlobalRowsTest on two processes: the
    # global row spans the two processes and its remote part is carried by
    # the parallel multiplier matrix
    add_test(NAME GlobalRowsTestP
             COMMAND mpirun -n 2 ./GlobalRowsTest ${GlobalRowsTestParameters}
                     "--parallel" "1" "--linearsolver" "3" "--nonlinear-solver"
                     "ConstrainedNewton")
    set_property(TEST GlobalRowsTestP PROPERTY DEPENDS BehaviourTest)
    # GlobalRowsTestP3 and GlobalRowsTestP4: the same test on three and four
    # processes, see issue #572. The oversubscription is required because the
    # continuous integration runners provide only two slots, see
    # MPIRUN_OVERSUBSCRIBE
    add_test(NAME GlobalRowsTestP3
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3 ./GlobalRowsTest
                     ${GlobalRowsTestParameters} "--parallel" "1" "--linearsolver"
                     "3" "--nonlinear-solver" "ConstrainedNewton")
    set_property(TEST GlobalRowsTestP3 PROPERTY DEPENDS BehaviourTest)
    add_test(NAME GlobalRowsTestP4
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 4 ./GlobalRowsTest
                     ${GlobalRowsTestParameters} "--parallel" "1" "--linearsolver"
                     "3" "--nonlinear-solver" "ConstrainedNewton")
    set_property(TEST GlobalRowsTestP4 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # ConstraintLocalityTest executable: checks the guard ensuring that the rows
  # of the constraints enforced by Lagrange multipliers are processor-local in
  # parallel computations, see issue #572. The guard reports the offending
  # constraint, row and column. The guard fires in parallel computations only,
  # hence the negative cases run under mpirun -n 2.
  add_test_executable(ConstraintLocalityTest)
  set(ConstraintLocalityTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/multi_point_constraints/uniform2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  if(MFEM_USE_MPI)
    add_test(NAME ConstraintLocalityTestP
             COMMAND mpirun -n 2 ./ConstraintLocalityTest
                     ${ConstraintLocalityTestParameters} "--parallel" "1"
                     "--linearsolver" "3" "--nonlinear-solver"
                     "ConstrainedNewton")
    set_property(TEST ConstraintLocalityTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # GlobalRowsGuardsTest executable: checks the guards of the global rows of
  # the constraints enforced by Lagrange multipliers, see issue #572: a column
  # outside the global true dof range, a degenerate row, a right-hand side
  # whose size does not match the number of global rows and a local column
  # acting on a Dirichlet degree of freedom are rejected. These guards fire in
  # sequential and parallel computations alike, hence the test runs sequentially.
  add_test_executable(GlobalRowsGuardsTest)
  set(GlobalRowsGuardsTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/multi_point_constraints/uniform2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME GlobalRowsGuardsTest
           COMMAND ./GlobalRowsGuardsTest ${GlobalRowsGuardsTestParameters}
                   "--parallel" "0" "--linearsolver" "2" "--nonlinear-solver"
                   "ConstrainedNewton")
  set_property(TEST GlobalRowsGuardsTest PROPERTY DEPENDS BehaviourTest)

  # UniformNormalDisplacement3DTest executable: three dimensional check of the
  # uniform normal displacement constraint.
  add_test_executable(UniformNormalDisplacement3DTest)
  set(UniformNormalDisplacement3DTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/multi_point_constraints/uniform3d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME UniformNormalDisplacement3DTest
           COMMAND ./UniformNormalDisplacement3DTest
                   ${UniformNormalDisplacement3DTestParameters} "--parallel"
                   "0" "--linearsolver" "2")
  set_property(TEST UniformNormalDisplacement3DTest
               PROPERTY DEPENDS BehaviourTest)
  # UniformNormalDisplacement3DTestLM: same test as
  # UniformNormalDisplacement3DTest, with the multi-point constraints enforced
  # by Lagrange multipliers.
  add_test(NAME UniformNormalDisplacement3DTestLM
           COMMAND ./UniformNormalDisplacement3DTest
                   ${UniformNormalDisplacement3DTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST UniformNormalDisplacement3DTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME UniformNormalDisplacement3DTestP
             COMMAND mpirun -n 2 ./UniformNormalDisplacement3DTest
                     ${UniformNormalDisplacement3DTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST UniformNormalDisplacement3DTestP
                 PROPERTY DEPENDS BehaviourTest)
    # UniformNormalDisplacement3DTestLMP: the uniform normal displacement ties
    # degrees of freedom of both processes: the tie is enforced by a tie row
    # with global columns, assembled as an off-diagonal entry of the coupled
    # KKT system, see issue #572
    add_test(NAME UniformNormalDisplacement3DTestLMP
             COMMAND mpirun -n 2 ./UniformNormalDisplacement3DTest
                     ${UniformNormalDisplacement3DTestParameters} "--parallel"
                     "1" "--linearsolver" "3" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                     "LagrangeMultipliers")
    set_property(TEST UniformNormalDisplacement3DTestLMP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # FractureSurfaceTest executable: checks the fracture surface constraint, i.e.
  # the unilateral constraint n . u <= 0 handled by an active-set method,
  # against the analytical solutions of the associated linear elasticity
  # problems. The prediction for the state at the beginning of the time step is
  # enabled: it takes the multi-point constraints into account, with the
  # strategies of the constraints. In the first load case the active set is
  # empty and stable and the problem is linear, hence the prediction is exact
  # and the test checks that the Newton iterations converge at the first
  # iteration. The first load case checks that the constraint is inactive when
  # the gap is negative everywhere, the second one checks that the constraint
  # becomes active when the Poisson effect pushes the constrained boundary
  # outward and that the recovered Lagrange multipliers are the positive contact
  # pressures.
  add_test_executable(FractureSurfaceTest)
  set(FractureSurfaceTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/fracture2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME FractureSurfaceTest
           COMMAND ./FractureSurfaceTest
                   ${FractureSurfaceTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST FractureSurfaceTest
               PROPERTY DEPENDS BehaviourTest)
  # FractureSurfaceTestLM: same test as FractureSurfaceTest, with the
  # multi-point constraints enforced by Lagrange multipliers. The unilateral
  # constraints are handled by the same active-set method.
  add_test(NAME FractureSurfaceTestLM
           COMMAND ./FractureSurfaceTest ${FractureSurfaceTestParameters}
                   "--parallel" "0" "--linearsolver" "2" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST FractureSurfaceTestLM PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME FractureSurfaceTestP
             COMMAND mpirun -n 2 ./FractureSurfaceTest
                     ${FractureSurfaceTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST FractureSurfaceTestP
                 PROPERTY DEPENDS BehaviourTest)
    # FractureSurfaceTestLMP: parallel variant of FractureSurfaceTestLM, with
    # the multi-point constraints enforced by Lagrange multipliers.
    add_test(NAME FractureSurfaceTestLMP
             COMMAND mpirun -n 2 ./FractureSurfaceTest
                     ${FractureSurfaceTestParameters} "--parallel"
                     "1" "--linearsolver" "3" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                     "LagrangeMultipliers")
    set_property(TEST FractureSurfaceTestLMP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # RigidBodyUnilateralContactActiveSetTest executable: checks that the
  # nodes are released when the rigid body moves away, with partial contacts and
  # with a node which belongs to two boundaries.
  add_test_executable(RigidBodyUnilateralContactActiveSetTest)
  set(RigidBodyUnilateralContactActiveSetTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  add_test(NAME RigidBodyUnilateralContactActiveSetTest
           COMMAND ./RigidBodyUnilateralContactActiveSetTest
                   ${RigidBodyUnilateralContactActiveSetTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST RigidBodyUnilateralContactActiveSetTest
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactActiveSetTestLM: same test, with the contact
  # enforced by Lagrange multipliers.
  add_test(NAME RigidBodyUnilateralContactActiveSetTestLM
           COMMAND ./RigidBodyUnilateralContactActiveSetTest
                   ${RigidBodyUnilateralContactActiveSetTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "LagrangeMultipliers")
  set_property(TEST RigidBodyUnilateralContactActiveSetTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME RigidBodyUnilateralContactActiveSetTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3 ./RigidBodyUnilateralContactActiveSetTest
                     ${RigidBodyUnilateralContactActiveSetTestParameters}
                     "--parallel" "1" "--linearsolver" "3")
    set_tests_properties(RigidBodyUnilateralContactActiveSetTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    # RigidBodyUnilateralContactActiveSetTestLMP: parallel variant of
    # RigidBodyUnilateralContactActiveSetTestLM.
    add_test(NAME RigidBodyUnilateralContactActiveSetTestLMP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyUnilateralContactActiveSetTest
                     ${RigidBodyUnilateralContactActiveSetTestParameters}
                     "--parallel" "1" "--linearsolver" "3"
                     "--constraint-strategy" "LagrangeMultipliers")
    set_tests_properties(RigidBodyUnilateralContactActiveSetTestLMP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
  endif(MFEM_USE_MPI)

  # RigidBodyUnilateralContactSphereTest executable: checks the positions of
  # the nodes, the directions of the forces and the number of Newton iterations
  # of the contact of a cube on a sphere, at an indentation which is not small.
  add_test_executable(RigidBodyUnilateralContactSphereTest)
  set(RigidBodyUnilateralContactSphereTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  add_test(NAME RigidBodyUnilateralContactSphereTest
           COMMAND ./RigidBodyUnilateralContactSphereTest
                   ${RigidBodyUnilateralContactSphereTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "LagrangeMultipliers")
  set_property(TEST RigidBodyUnilateralContactSphereTest
               PROPERTY DEPENDS BehaviourTest)
  add_test(NAME RigidBodyUnilateralContactSphereTestElimination
           COMMAND ./RigidBodyUnilateralContactSphereTest
                   ${RigidBodyUnilateralContactSphereTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "Elimination")
  set_property(TEST RigidBodyUnilateralContactSphereTestElimination
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME RigidBodyUnilateralContactSphereTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyUnilateralContactSphereTest
                     ${RigidBodyUnilateralContactSphereTestParameters}
                     "--parallel" "1" "--linearsolver" "6"
                     "--constraint-strategy" "LagrangeMultipliers")
    set_tests_properties(RigidBodyUnilateralContactSphereTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    add_test(NAME RigidBodyUnilateralContactSphereTestEliminationP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyUnilateralContactSphereTest
                     ${RigidBodyUnilateralContactSphereTestParameters}
                     "--parallel" "1" "--linearsolver" "7"
                     "--constraint-strategy" "Elimination")
    set_tests_properties(RigidBodyUnilateralContactSphereTestEliminationP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
  endif(MFEM_USE_MPI)

  # RigidBodyUnilateralContactNonRegressionTest executable: checks a deep
  # indentation, with and without prediction, the contact of nodes whose
  # displacement is imposed, a concave die and the contact reaction in 3D.
  add_test_executable(RigidBodyUnilateralContactNonRegressionTest)
  set(RigidBodyUnilateralContactNonRegressionTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  add_test(NAME RigidBodyUnilateralContactNonRegressionTest
           COMMAND ./RigidBodyUnilateralContactNonRegressionTest
                   ${RigidBodyUnilateralContactNonRegressionTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST RigidBodyUnilateralContactNonRegressionTest
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactNonRegressionTestLM: same test, with the contact
  # enforced by Lagrange multipliers.
  add_test(NAME RigidBodyUnilateralContactNonRegressionTestLM
           COMMAND ./RigidBodyUnilateralContactNonRegressionTest
                   ${RigidBodyUnilateralContactNonRegressionTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "LagrangeMultipliers")
  set_property(TEST RigidBodyUnilateralContactNonRegressionTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME RigidBodyUnilateralContactNonRegressionTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyUnilateralContactNonRegressionTest
                     ${RigidBodyUnilateralContactNonRegressionTestParameters}
                     "--parallel" "1" "--linearsolver" "3")
    set_tests_properties(RigidBodyUnilateralContactNonRegressionTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    # RigidBodyUnilateralContactNonRegressionTestLMP: parallel variant of
    # RigidBodyUnilateralContactNonRegressionTestLM.
    add_test(NAME RigidBodyUnilateralContactNonRegressionTestLMP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyUnilateralContactNonRegressionTest
                     ${RigidBodyUnilateralContactNonRegressionTestParameters}
                     "--parallel" "1" "--linearsolver" "3"
                     "--constraint-strategy" "LagrangeMultipliers")
    set_tests_properties(RigidBodyUnilateralContactNonRegressionTestLMP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
  endif(MFEM_USE_MPI)

  # RigidBodyFrictionNonRegressionTest executable: checks the reaction of the
  # slipping nodes on a curved rigid body and the sticking nodes of a plane of
  # symmetry, in 3D. The coupled system of the friction is not symmetric, hence
  # the unsymmetric MUMPS solver in parallel computations.
  add_test_executable(RigidBodyFrictionNonRegressionTest)
  set(RigidBodyFrictionNonRegressionTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  add_test(NAME RigidBodyFrictionNonRegressionTest
           COMMAND ./RigidBodyFrictionNonRegressionTest
                   ${RigidBodyFrictionNonRegressionTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST RigidBodyFrictionNonRegressionTest
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyFrictionNonRegressionTestLM: same test, with the contact enforced
  # by Lagrange multipliers.
  add_test(NAME RigidBodyFrictionNonRegressionTestLM
           COMMAND ./RigidBodyFrictionNonRegressionTest
                   ${RigidBodyFrictionNonRegressionTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "LagrangeMultipliers")
  set_property(TEST RigidBodyFrictionNonRegressionTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    # RigidBodyFrictionNonRegressionTestP: parallel variant of
    # RigidBodyFrictionNonRegressionTest.
    add_test(NAME RigidBodyFrictionNonRegressionTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyFrictionNonRegressionTest
                     ${RigidBodyFrictionNonRegressionTestParameters}
                     "--parallel" "1" "--linearsolver" "6")
    set_tests_properties(RigidBodyFrictionNonRegressionTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    # RigidBodyFrictionNonRegressionTestLMP: parallel variant of
    # RigidBodyFrictionNonRegressionTestLM.
    add_test(NAME RigidBodyFrictionNonRegressionTestLMP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyFrictionNonRegressionTest
                     ${RigidBodyFrictionNonRegressionTestParameters}
                     "--parallel" "1" "--linearsolver" "6"
                     "--constraint-strategy" "LagrangeMultipliers")
    set_tests_properties(RigidBodyFrictionNonRegressionTestLMP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
  endif(MFEM_USE_MPI)

  # FractureSurfaceActiveSetTest executable: checks that the nodes of the
  # fracture surface are released when the surface opens, and that the results
  # do not depend on the previous time steps.
  add_test_executable(FractureSurfaceActiveSetTest)
  set(FractureSurfaceActiveSetTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  add_test(NAME FractureSurfaceActiveSetTest
           COMMAND ./FractureSurfaceActiveSetTest
                   ${FractureSurfaceActiveSetTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST FractureSurfaceActiveSetTest
               PROPERTY DEPENDS BehaviourTest)
  # FractureSurfaceActiveSetTestLM: same test, with the multi-point
  # constraints enforced by Lagrange multipliers.
  add_test(NAME FractureSurfaceActiveSetTestLM
           COMMAND ./FractureSurfaceActiveSetTest
                   ${FractureSurfaceActiveSetTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST FractureSurfaceActiveSetTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME FractureSurfaceActiveSetTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3 ./FractureSurfaceActiveSetTest
                     ${FractureSurfaceActiveSetTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_tests_properties(FractureSurfaceActiveSetTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    # FractureSurfaceActiveSetTestLMP: parallel variant of
    # FractureSurfaceActiveSetTestLM.
    add_test(NAME FractureSurfaceActiveSetTestLMP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./FractureSurfaceActiveSetTest
                     ${FractureSurfaceActiveSetTestParameters}
                     "--parallel" "1" "--linearsolver" "3"
                     "--constraint-strategy" "LagrangeMultipliers")
    set_tests_properties(FractureSurfaceActiveSetTestLMP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
  endif(MFEM_USE_MPI)

  # RigidBodyUnilateralContactTest executable: checks the unilateral contact of
  # the top boundary of a unit square on a flat rigid punch descending with a
  # constant speed, against the analytical solutions of the associated linear
  # elasticity problems. Before the contact the constraint is inactive and the
  # solution vanishes; once the contact is active the normal displacement on the
  # top boundary is equal to the gap and the recovered Lagrange multipliers are
  # the positive contact pressures.
  add_test_executable(RigidBodyUnilateralContactTest)
  set(RigidBodyUnilateralContactTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/fracture2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME RigidBodyUnilateralContactTest
           COMMAND ./RigidBodyUnilateralContactTest
                   ${RigidBodyUnilateralContactTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST RigidBodyUnilateralContactTest
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactTestLM: same test as
  # RigidBodyUnilateralContactTest, with the multi-point constraints enforced
  # by Lagrange multipliers.
  add_test(NAME RigidBodyUnilateralContactTestLM
           COMMAND ./RigidBodyUnilateralContactTest
                   ${RigidBodyUnilateralContactTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST RigidBodyUnilateralContactTestLM
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactMortarTest executable: checks the mortar
  # discretization of the unilateral contact constraint (issue #553) on the
  # same flat punch case as RigidBodyUnilateralContactTest: the contact
  # pressure is uniform on the contact patch, the mortar and the
  # node-to-segment discretizations share the same analytical solution, and
  # the recovered Lagrange multipliers are the positive weights conjugate to
  # the integrated rows. The mortar discretization does not support parallel
  # computations yet: none of the mortar tests below has a parallel variant
  add_test_executable(RigidBodyUnilateralContactMortarTest)
  set(RigidBodyUnilateralContactMortarTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/fracture2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME RigidBodyUnilateralContactMortarTest
           COMMAND ./RigidBodyUnilateralContactMortarTest
                   ${RigidBodyUnilateralContactMortarTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST RigidBodyUnilateralContactMortarTest
               PROPERTY DEPENDS BehaviourTest)
  add_test(NAME RigidBodyUnilateralContactMortarTestLM
           COMMAND ./RigidBodyUnilateralContactMortarTest
                   ${RigidBodyUnilateralContactMortarTestParameters}
                   "--parallel" "0" "--linearsolver" "2" "--nonlinear-solver"
                   "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST RigidBodyUnilateralContactMortarTestLM
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactMortarTestP: parallel variant of the flat punch
  # test (issue #553): the contact boundary is split over the two processes,
  # so that the mortar rows of the nodes close to the partition carry columns
  # owned by the other process and are emitted as global rows, see
  # AbstractConstraint::getGlobalRows. The Lagrange multiplier strategy is
  # required, and the coupled KKT system is solved by the MUMPS direct solver,
  # the hypre Krylov solvers being unusable with multiplier constraints, see
  # issue #592
  add_test(NAME RigidBodyUnilateralContactMortarTestP
           COMMAND mpirun -n 2 ./RigidBodyUnilateralContactMortarTest
                   ${RigidBodyUnilateralContactMortarTestParameters}
                   "--parallel" "1" "--linearsolver" "3" "--nonlinear-solver"
                   "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST RigidBodyUnilateralContactMortarTestP
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactMortarTestEliminationP: parallel variant of the
  # flat punch test under the elimination strategy (issue #641): the contact
  # boundary is split over the two processes and the biorthogonality
  # condition collapses the mortar rows of the flat punch to the degrees of
  # freedom of their own node, so that the rows remain processor-local and
  # the elimination projection is local, see rebuildExposedData. The reduced
  # system is symmetric positive definite: it is solved by the hypre PCG
  # solver preconditioned by BoomerAMG, as in
  # RigidBodyCoulombFrictionTestEliminationP. The rows whose columns span
  # several processes would be global rows, which are rejected under the
  # elimination strategy, see ConstraintEnforcement::build: the curved patch
  # test is left to the Lagrange multiplier strategy
  add_test(NAME RigidBodyUnilateralContactMortarTestEliminationP
           COMMAND mpirun -n 2 ./RigidBodyUnilateralContactMortarTest
                   ${RigidBodyUnilateralContactMortarTestParameters}
                   "--parallel" "1" "--linearsolver" "7" "--constraint-strategy"
                   "Elimination")
  set_property(TEST RigidBodyUnilateralContactMortarTestEliminationP
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactMortarSecondOrderTest: second-order variant of
  # RigidBodyUnilateralContactMortarTest: the dual basis is quadratic on the
  # contact elements, as described in Popp et al., SIAM J. Sci. Comput., 2012.
  # The analytical solution is linear, hence exact for any order
  add_test(NAME RigidBodyUnilateralContactMortarSecondOrderTest
           COMMAND ./RigidBodyUnilateralContactMortarTest
                   ${RigidBodyUnilateralContactMortarTestParameters}
                   "--parallel" "0" "--linearsolver" "2" "--order" "2")
  set_property(TEST RigidBodyUnilateralContactMortarSecondOrderTest
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactMortarHertzTest executable: checks the mortar
  # discretization of the unilateral contact constraint on a curved rigid
  # body (issue #553): the circular indenter of the Hertz test presses on the
  # top boundary of an elastic block. The contact normal varies across the
  # contact patch, hence the mortar rows are genuinely coupled: the test
  # checks that the constrained resolution converges, that the contact patch
  # emerges around the indenter axis and that the contact multipliers are
  # non negative. The mesh is the mesh of the Hertz test
  add_test_executable(RigidBodyUnilateralContactMortarHertzTest)
  set(RigidBodyUnilateralContactMortarHertzTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mechanics/hertz2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME RigidBodyUnilateralContactMortarHertzTest
           COMMAND ./RigidBodyUnilateralContactMortarHertzTest
                   ${RigidBodyUnilateralContactMortarHertzTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST RigidBodyUnilateralContactMortarHertzTest
               PROPERTY DEPENDS BehaviourTest)
  add_test(NAME RigidBodyUnilateralContactMortarHertzTestLM
           COMMAND ./RigidBodyUnilateralContactMortarHertzTest
                   ${RigidBodyUnilateralContactMortarHertzTestParameters}
                   "--parallel" "0" "--linearsolver" "2" "--nonlinear-solver"
                   "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST RigidBodyUnilateralContactMortarHertzTestLM
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactMortarHertzTestP: parallel variant of the curved
  # patch test (issue #553): the contact patch and the symmetry cut are split
  # over the two processes, so that the mortar rows are genuinely coupled
  # across the processes and the row acting partially on the symmetry cut is
  # folded into its right-hand side, the essential degrees of freedom being
  # gathered from the process owning them. The Lagrange multiplier strategy is
  # required and the coupled KKT system is solved by MUMPS, see issue #592
  add_test(NAME RigidBodyUnilateralContactMortarHertzTestP
           COMMAND mpirun -n 2 ./RigidBodyUnilateralContactMortarHertzTest
                   ${RigidBodyUnilateralContactMortarHertzTestParameters}
                   "--parallel" "1" "--linearsolver" "3" "--nonlinear-solver"
                   "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST RigidBodyUnilateralContactMortarHertzTestP
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactMortarFrictionTest executable: checks the
  # friction of the mortar discretization of the unilateral contact constraint
  # (issue #553): the case of RigidBodyCoulombFrictionTest in two dimensions,
  # an elastic block pressed on a flat rigid plane and sheared until it slips.
  # For the flat plane and the linear elements, the contact normal is constant
  # over each contact element: the biorthogonality condition collapses the
  # mortar rows to the nodal rows of the node-to-segment discretization, and
  # the two discretizations solve the same problem. The test compares the
  # displacements and the contact reactions of the node-to-segment reference
  # and of the mortar runs, with the augmented Lagrangian friction, the
  # interior point friction and the elimination strategy, and checks that the
  # friction is engaged and the normal multipliers are non negative. The test
  # builds its own 8 x 8 mesh: the mesh parameter only satisfies the test
  # command line. The interior point run is sequential only: the parallel
  # friction is the augmented Lagrangian one, see issue #640
  add_test_executable(RigidBodyUnilateralContactMortarFrictionTest)
  set(RigidBodyUnilateralContactMortarFrictionTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/fracture2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME RigidBodyUnilateralContactMortarFrictionTest
           COMMAND ./RigidBodyUnilateralContactMortarFrictionTest
                   ${RigidBodyUnilateralContactMortarFrictionTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST RigidBodyUnilateralContactMortarFrictionTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    # RigidBodyUnilateralContactMortarFrictionTestP: parallel variant of the
    # mortar friction test (issue #640): the elements of the 8 x 8 mesh are
    # distributed in a cyclic way over the two processes, so that the contact
    # boundary is split over the processes and the tangential rows of the
    # nodes close to the partition integrate contact elements owned by the
    # other process: their reference state is gathered, and for the flat
    # plane the tangential rows remain processor-local, see issue #640. The
    # Lagrange multiplier strategy is required and the coupled KKT system is
    # solved by the unsymmetric MUMPS solver, the friction coupling making
    # the system unsymmetric, as in RigidBodyCoulombFrictionTestP. The
    # interior point run is left out of this variant, see issue #640, and
    # the elimination run exercises the parallel elimination of the mortar
    # rows on the flat patch, see issue #641
    add_test(NAME RigidBodyUnilateralContactMortarFrictionTestP
             COMMAND mpirun -n 2
                     ./RigidBodyUnilateralContactMortarFrictionTest
                     ${RigidBodyUnilateralContactMortarFrictionTestParameters}
                     "--parallel" "1" "--linearsolver" "6")
    set_property(TEST RigidBodyUnilateralContactMortarFrictionTestP
                 PROPERTY DEPENDS BehaviourTest)
    add_test(NAME RigidBodyUnilateralContactTestP
             COMMAND mpirun -n 2 ./RigidBodyUnilateralContactTest
                     ${RigidBodyUnilateralContactTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST RigidBodyUnilateralContactTestP
                 PROPERTY DEPENDS BehaviourTest)
    # RigidBodyUnilateralContactTestLMP: parallel variant of
    # RigidBodyUnilateralContactTestLM, with the constraints enforced by
    # Lagrange multipliers.
    add_test(NAME RigidBodyUnilateralContactTestLMP
             COMMAND mpirun -n 2 ./RigidBodyUnilateralContactTest
                     ${RigidBodyUnilateralContactTestParameters} "--parallel"
                     "1" "--linearsolver" "3" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                     "LagrangeMultipliers")
    set_property(TEST RigidBodyUnilateralContactTestLMP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # RigidBodyFrictionModelTest executable: checks the FrictionModel parameter
  # of the RigidBodyUnilateralContact constraint: the accepted and the
  # rejected forms of the parameter, the Coulomb model, the friction
  # coefficient, the friction resolution method and the augmentation
  # parameter of the augmented Lagrangian law, see issue #547
  add_test_executable(RigidBodyFrictionModelTest)
  set(RigidBodyFrictionModelTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/fracture2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME RigidBodyFrictionModelTest
           COMMAND ./RigidBodyFrictionModelTest
                   ${RigidBodyFrictionModelTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST RigidBodyFrictionModelTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME RigidBodyFrictionModelTestP
             COMMAND mpirun -n 2 ./RigidBodyFrictionModelTest
                     ${RigidBodyFrictionModelTestParameters} "--parallel" "1"
                     "--linearsolver" "3")
    set_property(TEST RigidBodyFrictionModelTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # RigidBodyCoulombFrictionTest executable: checks the contact and friction
  # laws at each node, in 2D and 3D, of the augmented Lagrangian Coulomb
  # friction of the RigidBodyUnilateralContact constraint, and the forces
  # given by an independent solver, see issue #547. The friction is resolved
  # by the monolithic augmented Lagrangian method of Code_Aster R5.03.52
  # reproduced on this branch: the deep shear load
  # case, which sits exactly at the Coulomb saturation bound and used to
  # cycle the contact active set, is resolved: the history of the
  # reproduction records the diagnosis of the orbit.
  add_test_executable(RigidBodyCoulombFrictionTest)
  set(RigidBodyCoulombFrictionTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  add_test(NAME RigidBodyCoulombFrictionTest
           COMMAND ./RigidBodyCoulombFrictionTest
                   ${RigidBodyCoulombFrictionTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST RigidBodyCoulombFrictionTest
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyCoulombFrictionTestP: the parallel friction runs with the
  # unsymmetric MUMPS (--linearsolver 6): the coupled KKT system carries the
  # J_uc^f friction coupling in the parallel assembly too (issue #585), the
  # friction front converges quadratically as in the sequential runs and the
  # 10-iteration acceptance cap is met. (The spin deadlock which used to
  # freeze the parallel runs at the first asymmetric friction state was
  # fixed: the extra-jacobian reduction in getJacobian is collective and
  # its decision is now OR-reduced over the processes.)
  if(MFEM_USE_MPI)
    add_test(NAME RigidBodyCoulombFrictionTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyCoulombFrictionTest
                     ${RigidBodyCoulombFrictionTestParameters} "--parallel" "1"
                     "--linearsolver" "6" "--constraint-strategy"
                     "LagrangeMultipliers")
    set_property(TEST RigidBodyCoulombFrictionTestP
                 PROPERTY DEPENDS BehaviourTest)
    set_property(TEST RigidBodyCoulombFrictionTestP PROPERTY TIMEOUT 1800)
    # 33.6 s on the reference machine: standard category
    set_property(TEST RigidBodyCoulombFrictionTestP PROPERTY LABELS standard)
  endif(MFEM_USE_MPI)

  # RigidBodyCoulombFrictionTestElimination (+P): the same cases under the
  # Elimination strategy, the symmetric multiplier-free route of the
  # friction (issue #588): no multiplier unknown, the reduced system is
  # symmetric positive definite, the friction bound reads the NewtonStep
  # back-computed multiplier estimates, which requires the tighter 1e-8
  # Newton tolerance of the route. The parallel variant is the HPC-friendly
  # target configuration: HyprePCG
  # (hypre CG) preconditioned by BoomerAMG (--linearsolver 7), two ranks.
  set(RigidBodyCoulombFrictionTestEliminationParameters
      ${RigidBodyCoulombFrictionTestParameters} "--constraint-strategy"
      "Elimination")
  add_test(NAME RigidBodyCoulombFrictionTestElimination
           COMMAND ./RigidBodyCoulombFrictionTest
                   ${RigidBodyCoulombFrictionTestEliminationParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST RigidBodyCoulombFrictionTestElimination
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME RigidBodyCoulombFrictionTestEliminationP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 2
                     ./RigidBodyCoulombFrictionTest
                     ${RigidBodyCoulombFrictionTestEliminationParameters}
                     "--parallel" "1" "--linearsolver" "7")
    set_property(TEST RigidBodyCoulombFrictionTestEliminationP
                 PROPERTY DEPENDS BehaviourTest)
    set_property(TEST RigidBodyCoulombFrictionTestEliminationP
                 PROPERTY TIMEOUT 1800)
  endif(MFEM_USE_MPI)

  # RigidBodyFrictionReferenceTest executable: compares the forces of a block
  # pressed and sheared on a rigid plane, in 2D and 3D, with the ones of an
  # independent resolution of the same discrete problem, for each acceleration
  # of the friction and when the block or the plane moves.
  add_test_executable(RigidBodyFrictionReferenceTest)
  set(RigidBodyFrictionReferenceTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  add_test(NAME RigidBodyFrictionReferenceTest
           COMMAND ./RigidBodyFrictionReferenceTest
                   ${RigidBodyFrictionReferenceTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "LagrangeMultipliers")
  set_property(TEST RigidBodyFrictionReferenceTest
               PROPERTY DEPENDS BehaviourTest)
  add_test(NAME RigidBodyFrictionReferenceTestElimination
           COMMAND ./RigidBodyFrictionReferenceTest
                   ${RigidBodyFrictionReferenceTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "Elimination")
  set_property(TEST RigidBodyFrictionReferenceTestElimination
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME RigidBodyFrictionReferenceTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyFrictionReferenceTest
                     ${RigidBodyFrictionReferenceTestParameters}
                     "--parallel" "1" "--linearsolver" "6"
                     "--constraint-strategy" "LagrangeMultipliers")
    set_tests_properties(RigidBodyFrictionReferenceTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    add_test(NAME RigidBodyFrictionReferenceTestEliminationP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyFrictionReferenceTest
                     ${RigidBodyFrictionReferenceTestParameters}
                     "--parallel" "1" "--linearsolver" "7"
                     "--constraint-strategy" "Elimination")
    set_tests_properties(RigidBodyFrictionReferenceTestEliminationP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
  endif(MFEM_USE_MPI)

  # Cast3MCoulomb3DTest executable: reproduces the Cast3M test case
  # Coulomb3D, a three dimensional block in unilateral contact with Coulomb
  # friction on a rigid floor, pressed onto the floor and then sheared, and
  # checks the contact conditions, the Coulomb law and the reactions
  # recorded from Cast3M, as the Cast3M test case does. The contact is
  # enforced by Lagrange multipliers, resolved by the monolithic augmented
  # Lagrangian method of Code_Aster R5.03.52 reproduced on this branch.
  add_test_executable(Cast3MCoulomb3DTest)
  set(Cast3MCoulomb3DTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mechanics/coulomb3d-block.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME Cast3MCoulomb3DTest
           COMMAND ./Cast3MCoulomb3DTest
                   ${Cast3MCoulomb3DTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--constraint-strategy"
                   "LagrangeMultipliers")
  # one property per set_property(TEST ...) call: the multi-property form
  # swallows the values of the following properties into the first one, see
  # the CTestTestfile.cmake it generates
  set_property(TEST Cast3MCoulomb3DTest PROPERTY DEPENDS BehaviourTest)
  set_property(TEST Cast3MCoulomb3DTest PROPERTY TIMEOUT 5400)
  set_property(TEST Cast3MCoulomb3DTest PROPERTY LABELS "stress;heavy")
  # Cast3MCoulomb3DTestMortar: the same benchmark with the mortar
  # discretization of the contact constraint (issue #639): the floor is a
  # plane, the contact normal is constant over the contact elements and the
  # biorthogonality condition collapses the mortar rows to the nodal rows of
  # the node-to-segment discretization. The reactions recorded from Cast3M
  # must be reproduced
  add_test(NAME Cast3MCoulomb3DTestMortar
           COMMAND ./Cast3MCoulomb3DTest
                   ${Cast3MCoulomb3DTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--constraint-strategy"
                   "LagrangeMultipliers" "--contact-discretization" "Mortar")
  set_property(TEST Cast3MCoulomb3DTestMortar PROPERTY DEPENDS BehaviourTest)
  set_property(TEST Cast3MCoulomb3DTestMortar PROPERTY TIMEOUT 5400)
  set_property(TEST Cast3MCoulomb3DTestMortar PROPERTY LABELS "stress;heavy")
  # Cast3MCoulomb3DTestIPM: the Cast3M Coulomb3D benchmark in the interior
  # point resolution of the Coulomb friction law (issue #599): the friction
  # forces are the unknowns of
  # the extended coupled system, resolved by the log-barrier homotopy of
  # the ball section of the cone. The same reference reactions are
  # checked; the method is selected by the environment variable, the
  # Lagrange multipliers route (the two-process variant is registered below)
  add_test(NAME Cast3MCoulomb3DTestIPM
           COMMAND ./Cast3MCoulomb3DTest
                   ${Cast3MCoulomb3DTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST Cast3MCoulomb3DTestIPM PROPERTY DEPENDS BehaviourTest)
  set_property(TEST Cast3MCoulomb3DTestIPM PROPERTY TIMEOUT 5400)
  set_property(TEST Cast3MCoulomb3DTestIPM PROPERTY LABELS "stress;heavy")
  set_property(TEST Cast3MCoulomb3DTestIPM
               PROPERTY ENVIRONMENT "MFEM_MGIS_IPM_FRICTION=1")
  # Cast3MCoulomb3DTestIPMP: the same benchmark on two processes, the
  # friction unknowns following the multiplier rows of each process in the
  # interleaved ordering of the parallel coupled system (issue #599, scope
  # 1). The linear solver is MUMPS (identifier 6), for the reason documented
  # on Cast3MCoulomb3DTestIPMContactP
  if(MFEM_USE_MPI)
    add_test(NAME Cast3MCoulomb3DTestIPMP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 2 ./Cast3MCoulomb3DTest
                     ${Cast3MCoulomb3DTestParameters} "--parallel" "1"
                     "--linearsolver" "6" "--constraint-strategy"
                     "LagrangeMultipliers")
    set_property(TEST Cast3MCoulomb3DTestIPMP PROPERTY DEPENDS BehaviourTest)
    set_property(TEST Cast3MCoulomb3DTestIPMP PROPERTY TIMEOUT 5400)
    set_property(TEST Cast3MCoulomb3DTestIPMP PROPERTY LABELS "stress;heavy")
    set_property(TEST Cast3MCoulomb3DTestIPMP
                 PROPERTY ENVIRONMENT "MFEM_MGIS_IPM_FRICTION=1")
  endif()
  # Cast3MCoulomb3DTestIPMContact: the full contact-friction interior point
  # resolution (issue #599, scope 2): the
  # reduced SOCCP path following resolves the contact membership and the
  # friction state together, the reactions checked against the same Cast3M
  # reference values as the augmented Lagrangian runs. Lagrange multipliers
  # route, stress tier; the two-process variant is registered below
  # The condensation of the structure on the contact nodes needs MUMPS: without
  # it, the tests of this resolution last minutes
  if(MFEM_USE_MUMPS)
    set(InteriorPointContactBenchmarksLabels "stress")
  else()
    set(InteriorPointContactBenchmarksLabels "stress;heavy")
  endif()
  add_test(NAME Cast3MCoulomb3DTestIPMContact
           COMMAND ./Cast3MCoulomb3DTest
                   ${Cast3MCoulomb3DTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST Cast3MCoulomb3DTestIPMContact PROPERTY DEPENDS
               BehaviourTest)
  set_property(TEST Cast3MCoulomb3DTestIPMContact PROPERTY TIMEOUT 5400)
  set_property(TEST Cast3MCoulomb3DTestIPMContact
               PROPERTY LABELS ${InteriorPointContactBenchmarksLabels})
  set_property(TEST Cast3MCoulomb3DTestIPMContact
               PROPERTY ENVIRONMENT "MFEM_MGIS_IPM_CONTACT=1")
  # Cast3MCoulomb3DTestIPMContactP: the same benchmark on two processes,
  # the interior point contact resolution of the parallel extended route
  # (issue #599, stage 2). The linear
  # solver is MUMPS (identifier 6) and not the identifier 2 of the
  # sequential registration: in parallel computations the identifier 2 is
  # HypreFGMRES, which stagnates on the indefinite coupled system (and
  # corrupts the heap, a pre-existing defect reproduced on the augmented
  # Lagrangian route alone), whereas the identifier 2 of the sequential
  # computations is the direct UMFPack solver
  if(MFEM_USE_MPI)
    add_test(NAME Cast3MCoulomb3DTestIPMContactP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 2 ./Cast3MCoulomb3DTest
                     ${Cast3MCoulomb3DTestParameters} "--parallel" "1"
                     "--linearsolver" "6" "--constraint-strategy"
                     "LagrangeMultipliers")
    set_property(TEST Cast3MCoulomb3DTestIPMContactP PROPERTY DEPENDS
                 BehaviourTest)
    set_property(TEST Cast3MCoulomb3DTestIPMContactP PROPERTY TIMEOUT 5400)
    set_property(TEST Cast3MCoulomb3DTestIPMContactP
                 PROPERTY LABELS ${InteriorPointContactBenchmarksLabels})
    set_property(TEST Cast3MCoulomb3DTestIPMContactP
                 PROPERTY ENVIRONMENT "MFEM_MGIS_IPM_CONTACT=1")
  endif()
  if(MFEM_USE_MPI)
    add_test(NAME Cast3MCoulomb3DTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 2 ./Cast3MCoulomb3DTest
                     ${Cast3MCoulomb3DTestParameters} "--parallel" "1"
                     "--linearsolver" "6" "--constraint-strategy"
                     "LagrangeMultipliers")
    set_property(TEST Cast3MCoulomb3DTestP PROPERTY DEPENDS BehaviourTest)
    set_property(TEST Cast3MCoulomb3DTestP PROPERTY TIMEOUT 3600)
    set_property(TEST Cast3MCoulomb3DTestP PROPERTY LABELS "stress;heavy")
    # the symmetric multiplier-free route of the friction (issue #588):
    # Elimination strategy, NewtonStep estimates, 1e-8 Newton tolerance,
    # HyprePCG preconditioned by BoomerAMG (--linearsolver 7), two ranks.
    # Validated: the reactions are identical to the LagrangeMultipliers runs
    # (FX = -10.5383, FZ = +52.6979), ~30 minutes on two cores
    add_test(NAME Cast3MCoulomb3DTestEliminationP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 2 ./Cast3MCoulomb3DTest
                     ${Cast3MCoulomb3DTestParameters} "--parallel" "1"
                     "--linearsolver" "7" "--constraint-strategy"
                     "Elimination")
    set_property(TEST Cast3MCoulomb3DTestEliminationP
                 PROPERTY DEPENDS BehaviourTest)
    set_property(TEST Cast3MCoulomb3DTestEliminationP PROPERTY TIMEOUT 3600)
    set_property(TEST Cast3MCoulomb3DTestEliminationP PROPERTY LABELS "stress;heavy")
  endif(MFEM_USE_MPI)

  # Cast3MCoulomb3DMeshFloorTest executable: the Cast3M test case Coulomb3D
  # with a rigid floor built from the boundary of a mesh (issue #587): the
  # analytic floor defined by the implicit surface f(x, y, z, t) = z is
  # replaced by the thin slab [-6, 6] x [-1, 11] x [-0.1, 0] whose top face
  # reads z = 0 with the upward normal (0, 0, 1). The floor being planar,
  # the contact geometry is the one of Cast3MCoulomb3DTest and the reactions
  # must match the ones recorded from Cast3M within the same tolerances.
  add_test_executable(Cast3MCoulomb3DMeshFloorTest)
  set(Cast3MCoulomb3DMeshFloorTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mechanics/coulomb3d-block.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME Cast3MCoulomb3DMeshFloorTest
           COMMAND ./Cast3MCoulomb3DMeshFloorTest
                   ${Cast3MCoulomb3DMeshFloorTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST Cast3MCoulomb3DMeshFloorTest
               PROPERTY DEPENDS BehaviourTest)
  set_property(TEST Cast3MCoulomb3DMeshFloorTest PROPERTY TIMEOUT 5400)
  set_property(TEST Cast3MCoulomb3DMeshFloorTest PROPERTY LABELS "stress;heavy")

  # Cast3MCoulomb3DMeshFloorSecondOrderTest: the same test case with the rigid
  # floor built from a second-order mesh (issue #604): the midside nodes sit
  # at the edge midpoints, hence the top face of the slab reads z = 0 as a
  # biquadratic patch and the parabolic degeneracy to the straight line keeps
  # the contact geometry, and therefore the reactions, of issue #587
  add_test(NAME Cast3MCoulomb3DMeshFloorSecondOrderTest
           COMMAND ./Cast3MCoulomb3DMeshFloorTest
                   ${Cast3MCoulomb3DMeshFloorTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--constraint-strategy"
                   "LagrangeMultipliers" "--second-order")
  set_property(TEST Cast3MCoulomb3DMeshFloorSecondOrderTest
               PROPERTY DEPENDS BehaviourTest)
  set_property(TEST Cast3MCoulomb3DMeshFloorSecondOrderTest PROPERTY TIMEOUT
               5400)
  set_property(TEST Cast3MCoulomb3DMeshFloorSecondOrderTest PROPERTY LABELS
               "stress;heavy")

  # SSNP157RollerOnRubberTest executable: NAFEMS contact benchmark 5, test case
  # SSNP157 of Code_Aster, a rigid roller which drags a rubber belt by friction.
  # The displacement of the belt is compared to the reference, -175 mm. The
  # standard tier uses a coarse mesh, the stress tier the mesh of the benchmark
  add_test_executable(SSNP157RollerOnRubberTest)
  set(SSNP157RollerOnRubberTestParameters
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      NeoHookeanElasticity
      "--parallel"
      "0"
      "--linearsolver"
      "2"
      "--constraint-strategy"
      "LagrangeMultipliers")
  # the same parameters without the sequential linear choices: the parallel
  # interior point variants provide their own --parallel and --linearsolver
  # (passing --parallel twice makes the test refuse the option)
  set(SSNP157RollerOnRubberTestParallelParameters
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      NeoHookeanElasticity
      "--constraint-strategy"
      "LagrangeMultipliers")
  add_test(NAME SSNP157RollerOnRubberTest
           COMMAND ./SSNP157RollerOnRubberTest
                   "--length-elements" "60" "--height-elements" "5"
                   ${SSNP157RollerOnRubberTestParameters})
  set_property(TEST SSNP157RollerOnRubberTest PROPERTY DEPENDS BehaviourTest)
  # SSNP157RollerOnRubberTestMortar: the same benchmark with the mortar
  # discretization of the contact constraint (issue #639): the contact patch
  # is curved, the roller being a circle, and the friction state converges
  # on it in sequential computations, see issue #553. The NAFEMS reference
  # must be reproduced within the coarse-mesh tolerance
  add_test(NAME SSNP157RollerOnRubberTestMortar
           COMMAND ./SSNP157RollerOnRubberTest
                   "--length-elements" "60" "--height-elements" "5"
                   ${SSNP157RollerOnRubberTestParameters}
                   "--contact-discretization" "Mortar")
  set_property(TEST SSNP157RollerOnRubberTestMortar
               PROPERTY DEPENDS BehaviourTest)
  add_test(NAME SSNP157RollerOnRubberTestFine
           COMMAND ./SSNP157RollerOnRubberTest
                   "--length-elements" "120" "--height-elements" "10"
                   ${SSNP157RollerOnRubberTestParameters})
  set_property(TEST SSNP157RollerOnRubberTestFine PROPERTY DEPENDS BehaviourTest)
  set_property(TEST SSNP157RollerOnRubberTestFine PROPERTY TIMEOUT 1800)
  set_property(TEST SSNP157RollerOnRubberTestFine PROPERTY LABELS
               "stress;heavy")
  # the same benchmark with the interior point resolution of the contact and of
  # the friction. The tangent of the compressed rubber, computed without the
  # contact, is not positive definite, and it is singular during the rolling
  # stage
  add_test(NAME SSNP157RollerOnRubberTestIPMContact
           COMMAND ./SSNP157RollerOnRubberTest
                   "--length-elements" "60" "--height-elements" "5"
                   ${SSNP157RollerOnRubberTestParameters})
  add_test(NAME SSNP157RollerOnRubberTestFineIPMContact
           COMMAND ./SSNP157RollerOnRubberTest
                   "--length-elements" "120" "--height-elements" "10"
                   ${SSNP157RollerOnRubberTestParameters})
  set(SSNP157RollerOnRubberTestsIPMContact
      SSNP157RollerOnRubberTestIPMContact
      SSNP157RollerOnRubberTestFineIPMContact)
  if(MFEM_USE_MUMPS)
    add_test(NAME SSNP157RollerOnRubberTestIPMContactP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 2
                     ./SSNP157RollerOnRubberTest
                     "--length-elements" "60" "--height-elements" "5"
                     "--library" "$<TARGET_FILE:BehaviourTest>"
                     "--behaviour" NeoHookeanElasticity
                     "--parallel" "1" "--linearsolver" "6"
                     "--constraint-strategy" "LagrangeMultipliers")
    list(APPEND SSNP157RollerOnRubberTestsIPMContact
         SSNP157RollerOnRubberTestIPMContactP)
  endif()
  set_tests_properties(
    ${SSNP157RollerOnRubberTestsIPMContact}
    PROPERTIES DEPENDS BehaviourTest TIMEOUT 5400
               LABELS "${InteriorPointContactBenchmarksLabels}"
               ENVIRONMENT "MFEM_MGIS_IPM_CONTACT=1")
  set_property(TEST SSNP157RollerOnRubberTestFineIPMContact
               PROPERTY LABELS "stress;heavy")
  # SSNP157RollerOnRubberTestIPM: the coarse mesh in the friction-only interior
  # point resolution. The friction is the only restraint of the belt during the
  # rolling stage: the resolution must not remove it, even at the beginning of a
  # time step
  add_test(NAME SSNP157RollerOnRubberTestIPM
           COMMAND ./SSNP157RollerOnRubberTest
                   "--length-elements" "60" "--height-elements" "5"
                   ${SSNP157RollerOnRubberTestParameters})
  set_tests_properties(
    SSNP157RollerOnRubberTestIPM
    PROPERTIES DEPENDS BehaviourTest TIMEOUT 5400 LABELS "stress;standard"
               ENVIRONMENT "MFEM_MGIS_IPM_FRICTION=1")
  # SSNP157RollerOnRubberTestFineIPM: the benchmark mesh in the friction-only
  # interior point resolution of the Coulomb friction law (issue #599): the
  # friction forces are the unknowns of the
  # extended coupled system, resolved by the log-barrier homotopy of the ball
  # section of the cone. The method is selected by the environment variable
  # and the reference displacement of the belt is checked as in the augmented
  # Lagrangian runs (the two-process variant is registered below)
  add_test(NAME SSNP157RollerOnRubberTestFineIPM
           COMMAND ./SSNP157RollerOnRubberTest
                   "--length-elements" "120" "--height-elements" "10"
                   ${SSNP157RollerOnRubberTestParameters})
  set_property(TEST SSNP157RollerOnRubberTestFineIPM
               PROPERTY DEPENDS BehaviourTest)
  set_property(TEST SSNP157RollerOnRubberTestFineIPM PROPERTY TIMEOUT 5400)
  set_property(TEST SSNP157RollerOnRubberTestFineIPM
               PROPERTY LABELS "stress;heavy")
  set_property(TEST SSNP157RollerOnRubberTestFineIPM
               PROPERTY ENVIRONMENT "MFEM_MGIS_IPM_FRICTION=1")
  # SSNP157RollerOnRubberTestFineIPMP: the same run on two processes, the
  # friction unknowns following the multiplier rows of each process in the
  # interleaved ordering of the parallel coupled system (issue #599, scope
  # 1). The linear solver is MUMPS (identifier 6), for the reason documented
  # on Cast3MCoulomb3DTestIPMContactP
  if(MFEM_USE_MPI)
    add_test(NAME SSNP157RollerOnRubberTestFineIPMP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 2
                     ./SSNP157RollerOnRubberTest
                     "--length-elements" "120" "--height-elements" "10"
                     ${SSNP157RollerOnRubberTestParallelParameters} "--parallel" "1"
                     "--linearsolver" "6")
    set_property(TEST SSNP157RollerOnRubberTestFineIPMP
                 PROPERTY DEPENDS BehaviourTest)
    set_property(TEST SSNP157RollerOnRubberTestFineIPMP PROPERTY TIMEOUT 5400)
    set_property(TEST SSNP157RollerOnRubberTestFineIPMP
                 PROPERTY LABELS "stress;heavy")
    set_property(TEST SSNP157RollerOnRubberTestFineIPMP
                 PROPERTY ENVIRONMENT "MFEM_MGIS_IPM_FRICTION=1")
  endif()
  # SSNP157RollerOnRubberTestFineIPMContactP: the same run on two processes,
  # the scope-2 resolution of the parallel extended route (issue #599,
  # stage 2). The linear solver is MUMPS
  # (identifier 6) and not the identifier 2 of the sequential registrations:
  # in parallel computations the identifier 2 is HypreFGMRES, which
  # stagnates on the indefinite coupled system (issue #610)
  if(MFEM_USE_MPI)
    add_test(NAME SSNP157RollerOnRubberTestFineIPMContactP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 2
                     ./SSNP157RollerOnRubberTest
                     "--length-elements" "120" "--height-elements" "10"
                     ${SSNP157RollerOnRubberTestParallelParameters} "--parallel" "1"
                     "--linearsolver" "6")
    set_property(TEST SSNP157RollerOnRubberTestFineIPMContactP
                 PROPERTY DEPENDS BehaviourTest)
    set_property(TEST SSNP157RollerOnRubberTestFineIPMContactP
                 PROPERTY TIMEOUT 5400)
    set_property(TEST SSNP157RollerOnRubberTestFineIPMContactP
                 PROPERTY LABELS "stress;heavy")
    set_property(TEST SSNP157RollerOnRubberTestFineIPMContactP
                 PROPERTY ENVIRONMENT "MFEM_MGIS_IPM_CONTACT=1")
  endif()

  # NonZeroDirichletWithConstraintTest executable: checks that the constrained
  # Newton solver preserves the values of non zero Dirichlet boundary conditions
  # in presence of multi-point constraints, by comparing the displacement field
  # of a plate pulled vertically on its top edge, whose bottom edge is
  # constrained by a Lagrange multiplier constraint, with the analytical
  # solution of the associated uniaxial stress state.
  add_test_executable(NonZeroDirichletWithConstraintTest)
  set(NonZeroDirichletWithConstraintTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/multi_point_constraints/dirichlet-plate.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME NonZeroDirichletWithConstraintTest
           COMMAND ./NonZeroDirichletWithConstraintTest
                   ${NonZeroDirichletWithConstraintTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST NonZeroDirichletWithConstraintTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    # NonZeroDirichletWithConstraintTestP: parallel variant.
    add_test(NAME NonZeroDirichletWithConstraintTestP
             COMMAND mpirun -n 2 ./NonZeroDirichletWithConstraintTest
                     ${NonZeroDirichletWithConstraintTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST NonZeroDirichletWithConstraintTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # HybridConstraintStrategyTest executable: checks the mixed enforcement
  # strategies of the multi-point constraints in the
  # ConstrainedNewtonSolver nonlinear solver: the constraints whose strategy
  # is Elimination are enforced by elimination and the constraints whose
  # strategy is LagrangeMultipliers are enforced by Lagrange multipliers, in
  # a single Newton solve. The solutions are compared with the analytical
  # solutions of the associated linear elasticity problems and the contact
  # pressures of the active fracture surface case are recovered, in sequential
  # and in parallel computations.
  add_test_executable(HybridConstraintStrategyTest)
  add_test(NAME HybridConstraintStrategyTest
           COMMAND ./HybridConstraintStrategyTest "--mesh"
                   "${CMAKE_CURRENT_SOURCE_DIR}/mesh/fracture2d.msh" "--library"
                   "$<TARGET_FILE:BehaviourTest>" "--behaviour"
                   IsotropicLinearElasticity "--parallel" "0" "--linearsolver"
                   "2")
  set_property(TEST HybridConstraintStrategyTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    # HybridConstraintStrategyTestP: parallel variant. The enforcement
    # strategies are hardcoded in the test, hence no --constraint-strategy
    # option is passed.
    add_test(NAME HybridConstraintStrategyTestP
             COMMAND mpirun -n 2 ./HybridConstraintStrategyTest "--mesh"
                     "${CMAKE_CURRENT_SOURCE_DIR}/mesh/fracture2d.msh" "--library"
                     "$<TARGET_FILE:BehaviourTest>" "--behaviour"
                     IsotropicLinearElasticity "--parallel" "1" "--linearsolver"
                     "3")
    set_property(TEST HybridConstraintStrategyTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # StrategyParameterTest executable: checks the Strategy parameter of the
  # multi-point constraints, which reads either the name of the strategy or
  # a dictionary whose single key is the name of the strategy and whose
  # value is a dictionary of the method parameters of the strategy, and the
  # rejection by the enforcement machinery of the methods which are not
  # implemented yet, see issue #543
  add_test_executable(StrategyParameterTest)
  set(StrategyParameterTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/rectangle.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME StrategyParameterTest
           COMMAND ./StrategyParameterTest
                   ${StrategyParameterTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST StrategyParameterTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME StrategyParameterTestP
             COMMAND mpirun -n 2 ./StrategyParameterTest
                     ${StrategyParameterTestParameters} "--parallel" "1"
                     "--linearsolver" "3")
    set_property(TEST StrategyParameterTestP PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # BoundaryConditionDisjointnessTest executable: checks the guard ensuring
  # that a degree of freedom involved in a multi-point constraint is not handled
  # by another multi-point constraint or by an essential boundary condition
  add_test_executable(BoundaryConditionDisjointnessTest)
  set(BoundaryConditionDisjointnessTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/rectangle.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME BoundaryConditionDisjointnessTest
           COMMAND ./BoundaryConditionDisjointnessTest
                   ${BoundaryConditionDisjointnessTestParameters} "--parallel"
                   "0" "--linearsolver" "2")
  set_property(TEST BoundaryConditionDisjointnessTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME BoundaryConditionDisjointnessTestP
             COMMAND mpirun -n 2 ./BoundaryConditionDisjointnessTest
                     ${BoundaryConditionDisjointnessTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST BoundaryConditionDisjointnessTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # SetupConsistencyTest executable: checks the consistency of the nonlinear
  # solver, of the multi-point constraints and of the linear solvers, which
  # is verified by the nonlinear solver at setup, see issue #601. The linear
  # solvers are set by the test itself, hence no --linearsolver option is
  # passed
  add_tfel_test_executable(SetupConsistencyTest)
  set(SetupConsistencyTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/rectangle.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME SetupConsistencyTest
           COMMAND ./SetupConsistencyTest
                   ${SetupConsistencyTestParameters} "--parallel" "0")
  set_property(TEST SetupConsistencyTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME SetupConsistencyTestP
             COMMAND mpirun -n 2 ./SetupConsistencyTest
                     ${SetupConsistencyTestParameters} "--parallel" "1")
    set_property(TEST SetupConsistencyTestP PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # NewtonSolverFacadeTest executable: checks that the NewtonSolver facade,
  # selected by the Newton name of the nonlinear solver factory and by the
  # default solver of the problems, dispatches to the unconstrained or the
  # constrained Newton solver depending on the problem, and that the explicit
  # names of the inner solvers reject the mismatching cases
  add_test_executable(NewtonSolverFacadeTest)
  set(NewtonSolverFacadeTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/rectangle.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME NewtonSolverFacadeTest
           COMMAND ./NewtonSolverFacadeTest
                   ${NewtonSolverFacadeTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST NewtonSolverFacadeTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME NewtonSolverFacadeTestP
             COMMAND mpirun -n 2 ./NewtonSolverFacadeTest
                     ${NewtonSolverFacadeTestParameters} "--parallel" "1"
                     "--linearsolver" "3")
    set_property(TEST NewtonSolverFacadeTestP PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # LagrangeMultipliersStrategyTest executable: checks the constraints
  # enforced by Lagrange multipliers with an iterative linear solver, with a
  # loose tolerance for a contact which moves slightly at each time step, and
  # with stiffnesses which are very different or which change between two time
  # steps.
  add_test_executable(LagrangeMultipliersStrategyTest)
  add_test(NAME LagrangeMultipliersStrategyTest
           COMMAND ./LagrangeMultipliersStrategyTest "--library"
                   "$<TARGET_FILE:BehaviourTest>" "--behaviour"
                   IsotropicLinearElasticity "--parallel" "0")
  set_property(TEST LagrangeMultipliersStrategyTest
               PROPERTY DEPENDS BehaviourTest)

  # SmallMeshConstraintTest executable: regression test for the degeneracy
  # check of the constraint rows, see the review of PR 546: the entries of the
  # rows are proportional to the area of the faces, hence they are compared to
  # the norm of the row. A cube whose side is one micrometre, with four
  # elements per side, is accepted by both strategies, and a unit cube whose
  # corner elements are a million times smaller than the others is accepted by
  # the Lagrange multipliers strategy.
  add_test_executable(SmallMeshConstraintTest)
  add_test(NAME SmallMeshConstraintTest
           COMMAND ./SmallMeshConstraintTest "--library"
                   "$<TARGET_FILE:BehaviourTest>" "--behaviour"
                   IsotropicLinearElasticity "--parallel" "0")
  set_property(TEST SmallMeshConstraintTest PROPERTY DEPENDS BehaviourTest)

  # RigidBodyUnilateralContactMotionTest executable: checks the unilateral
  # contact with a rigid body carrying a prescribed motion. The kinematics of
  # the moving bodies is checked against hand-made values; a flat punch
  # modelled by a LineRigidBody2D descending on the top boundary of the
  # square is checked against the analytical solution, and a circle modelled
  # by a CircleRigidBody2D checks that the nodes do not penetrate the body at
  # their deformed position, which is guaranteed by default, where the gap is
  # measured at the deformed position of the nodes, and that the small strain
  # hypothesis changes the solution when the body is curved.
  add_test_executable(RigidBodyUnilateralContactMotionTest)
  set(RigidBodyUnilateralContactMotionTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/fracture2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME RigidBodyUnilateralContactMotionTest
           COMMAND ./RigidBodyUnilateralContactMotionTest
                   ${RigidBodyUnilateralContactMotionTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST RigidBodyUnilateralContactMotionTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME RigidBodyUnilateralContactMotionTestP
             COMMAND mpirun -n 2 ./RigidBodyUnilateralContactMotionTest
                     ${RigidBodyUnilateralContactMotionTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST RigidBodyUnilateralContactMotionTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # RigidBodyUnilateralContactConsistentLinearizationTest executable:
  # verifies the consistent linearization of the unilateral contact constraint
  # with an analytic rigid body (issue #582). A circular indenter descends on
  # the top boundary of the square under the finite strain hypothesis: the
  # indentation is computed with a fine and a coarse time discretization and
  # the two solutions must agree, which only holds when the contact normal is
  # evaluated at the deformed position of the nodes and refreshed at each
  # active-set iteration. The parallel variant is omitted: the check compares
  # the whole solution field, which is already covered in parallel by the
  # MotionTest and HertzTest variants.
  add_test_executable(RigidBodyUnilateralContactConsistentLinearizationTest)
  set(RigidBodyUnilateralContactConsistentLinearizationTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/fracture2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME
           RigidBodyUnilateralContactConsistentLinearizationTest
           COMMAND
           ./RigidBodyUnilateralContactConsistentLinearizationTest
           ${RigidBodyUnilateralContactConsistentLinearizationTestParameters}
           "--parallel" "0" "--linearsolver" "2")
  set_property(TEST RigidBodyUnilateralContactConsistentLinearizationTest
               PROPERTY DEPENDS BehaviourTest)

  # RigidBodyUnilateralContactLargeRotationTest executable: verifies the
  # consistent linearization of the unilateral contact constraint under a
  # large rotation of the indenter (issue #582, phase 3). An elliptical
  # indenter rotates about its centre while descending on the top boundary of
  # the square under the finite strain hypothesis: the contact rows must be
  # aligned with the normal at the deformed position of the nodes, with a
  # guard on the rotation of the body configuration, and the coarse and fine
  # time discretizations must agree. The parallel variant is omitted: the
  # check compares the whole solution field, which is already covered in
  # parallel by the MotionTest and HertzTest variants.
  add_test_executable(RigidBodyUnilateralContactLargeRotationTest)
  set(RigidBodyUnilateralContactLargeRotationTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/fracture2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME
           RigidBodyUnilateralContactLargeRotationTest
           COMMAND
           ./RigidBodyUnilateralContactLargeRotationTest
           ${RigidBodyUnilateralContactLargeRotationTestParameters}
           "--parallel" "0" "--linearsolver" "2")
  set_property(TEST RigidBodyUnilateralContactLargeRotationTest
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactLargeRotationTestLM: same test, with the contact
  # enforced by Lagrange multipliers: the curvature term of the ellipse is
  # assembled into the coupled KKT system.
  add_test(NAME
           RigidBodyUnilateralContactLargeRotationTestLM
           COMMAND
           ./RigidBodyUnilateralContactLargeRotationTest
           ${RigidBodyUnilateralContactLargeRotationTestParameters}
           "--parallel" "0" "--linearsolver" "2" "--constraint-strategy"
           "LagrangeMultipliers")
  set_property(TEST RigidBodyUnilateralContactLargeRotationTestLM
               PROPERTY DEPENDS BehaviourTest)

  # RigidBodyUnilateralContactDeepIndentationTest executable: penetration
  # larger than the radius of the indenter, both enforcement strategies, with
  # and without prediction, issue #595
  add_test_executable(RigidBodyUnilateralContactDeepIndentationTest)
  add_test(NAME
           RigidBodyUnilateralContactDeepIndentationTest
           COMMAND
           ./RigidBodyUnilateralContactDeepIndentationTest
           "$<TARGET_FILE:BehaviourTest>")
  set_property(TEST RigidBodyUnilateralContactDeepIndentationTest
               PROPERTY DEPENDS BehaviourTest)

  # RigidBodyUnilateralContactSlenderBeamTest executable: the solution must be in
  # balance with respect to the contact force, and not only with respect to the
  # first residual, which is larger by orders of magnitude for a slender beam
  add_test_executable(RigidBodyUnilateralContactSlenderBeamTest)
  add_test(NAME
           RigidBodyUnilateralContactSlenderBeamTest
           COMMAND
           ./RigidBodyUnilateralContactSlenderBeamTest
           "$<TARGET_FILE:BehaviourTest>")
  set_property(TEST RigidBodyUnilateralContactSlenderBeamTest
               PROPERTY DEPENDS BehaviourTest)

  # SSNP155SheetFormingTest executable: Code_Aster test SSNP155 (NAFEMS contact
  # benchmark 3), a rigid punch bending a plastic sheet into a rigid die,
  # without friction. The complete case (end of the stroke and removal of the
  # punch) is in the stress tier
  add_test_executable(SSNP155SheetFormingTest)
  add_test(NAME SSNP155SheetFormingTest
           COMMAND ./SSNP155SheetFormingTest "--library"
                   "$<TARGET_FILE:BehaviourTest>")
  set_property(TEST SSNP155SheetFormingTest PROPERTY DEPENDS BehaviourTest)
  # 55.6 s on the reference machine: standard category
  set_property(TEST SSNP155SheetFormingTest PROPERTY LABELS standard)
  add_test(NAME SSNP155SheetFormingTestComplete
           COMMAND ./SSNP155SheetFormingTest "--library"
                   "$<TARGET_FILE:BehaviourTest>" "--complete")
  set_property(TEST SSNP155SheetFormingTestComplete
               PROPERTY DEPENDS BehaviourTest)
  set_property(TEST SSNP155SheetFormingTestComplete PROPERTY TIMEOUT 5400)
  set_property(TEST SSNP155SheetFormingTestComplete PROPERTY LABELS "stress;heavy")
  # SSNP155SheetFormingTestMortar: the same benchmark with the mortar
  # discretization of the contact constraints (issue #639): the mortar rows
  # are integrated over the contact elements of the sheet, against the
  # analytic punch and die, and the NAFEMS reference is reproduced
  add_test(NAME SSNP155SheetFormingTestMortar
           COMMAND ./SSNP155SheetFormingTest "--library"
                   "$<TARGET_FILE:BehaviourTest>" "--contact-discretization"
                   "Mortar")
  set_property(TEST SSNP155SheetFormingTestMortar
               PROPERTY DEPENDS BehaviourTest)
  # comparable to the node-to-segment benchmark: standard category
  set_property(TEST SSNP155SheetFormingTestMortar PROPERTY LABELS standard)

  # RigidBodyUnilateralContactCurvatureTest executable: verifies the curvature
  # term of the KKT tangent of the unilateral contact constraint with an
  # analytic rigid body (issue #582): the hook accumulateCurvatureHessian is
  # checked against a finite difference Hessian of the normal of the indenter,
  # the weights passed by the enforcement are checked against the converged
  # multipliers under the Lagrange multipliers strategy, and the assembled
  # term must leave the coarse and fine indentation solutions in agreement.
  # The parallel variant compares the local unknowns: the partitioning is the
  # same in the two resolutions.
  add_test_executable(RigidBodyUnilateralContactCurvatureTest)
  set(RigidBodyUnilateralContactCurvatureTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/fracture2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME
           RigidBodyUnilateralContactCurvatureTest
           COMMAND
           ./RigidBodyUnilateralContactCurvatureTest
           ${RigidBodyUnilateralContactCurvatureTestParameters}
           "--parallel" "0" "--linearsolver" "2")
  set_property(TEST RigidBodyUnilateralContactCurvatureTest
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactCurvatureTestLM: same test, with the contact
  # enforced by Lagrange multipliers: the curvature term is assembled into the
  # coupled KKT system. The coupled system is indefinite, hence the direct
  # UMFPack solver is used.
  add_test(NAME
           RigidBodyUnilateralContactCurvatureTestLM
           COMMAND
           ./RigidBodyUnilateralContactCurvatureTest
           ${RigidBodyUnilateralContactCurvatureTestParameters}
           "--parallel" "0" "--linearsolver" "2" "--constraint-strategy"
           "LagrangeMultipliers")
  set_property(TEST RigidBodyUnilateralContactCurvatureTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    # RigidBodyUnilateralContactCurvatureTestP: parallel variant of
    # RigidBodyUnilateralContactCurvatureTest.
    add_test(NAME
             RigidBodyUnilateralContactCurvatureTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 2
                     ./RigidBodyUnilateralContactCurvatureTest
                     ${RigidBodyUnilateralContactCurvatureTestParameters}
                     "--parallel" "1" "--linearsolver" "3")
    set_tests_properties(RigidBodyUnilateralContactCurvatureTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    # RigidBodyUnilateralContactCurvatureTestLMP: parallel variant of
    # RigidBodyUnilateralContactCurvatureTestLM.
    add_test(NAME
             RigidBodyUnilateralContactCurvatureTestLMP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 2
                     ./RigidBodyUnilateralContactCurvatureTest
                     ${RigidBodyUnilateralContactCurvatureTestParameters}
                     "--parallel" "1" "--linearsolver" "3"
                     "--constraint-strategy" "LagrangeMultipliers")
    set_tests_properties(RigidBodyUnilateralContactCurvatureTestLMP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
  endif(MFEM_USE_MPI)

  # RigidBodyFactoryTest executable: checks the rigid body factory and the
  # Parameters constructors of the bodies, the motion of the rigid bodies
  # built by an implicit surface, the definition of the rigid bodies at the
  # mesh discretization level (MeshDiscretization::addRigidBody and
  # MeshDiscretization::getRigidBody) and the definition of the rigid body
  # unilateral contact constraint through parameters. The flat punch problem
  # is checked against the analytical solution, as in
  # RigidBodyUnilateralContactMotionTest. In parallel computations, the
  # per-node comparison is skipped.
  add_test_executable(RigidBodyFactoryTest)
  set(RigidBodyFactoryTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/fracture2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME RigidBodyFactoryTest
           COMMAND ./RigidBodyFactoryTest
                   ${RigidBodyFactoryTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST RigidBodyFactoryTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME RigidBodyFactoryTestP
             COMMAND mpirun -n 2 ./RigidBodyFactoryTest
                     ${RigidBodyFactoryTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST RigidBodyFactoryTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # MeshRigidBodyTest executable: checks the mesh-based rigid bodies of
  # issue #587: the two- and three-dimensional bodies built from the boundary
  # facets of a mesh reproduce the analytic bodies (LineRigidBody2D and
  # PlaneRigidBody3D), the Hessian of the signed distance vanishes within a
  # facet and is not available at the edges and at the corners, the motion is
  # composed with the facet queries, the facets extracted from a mesh file
  # follow the orientation of the mesh and the bodies are built by the
  # RigidBodyFactory and registered in the mesh discretization.
  add_test_executable(MeshRigidBodyTest)
  set(MeshRigidBodyTestParameters
      "--mesh2d"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube2d.msh"
      "--mesh3d"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/cube.mesh")
  add_test(NAME MeshRigidBodyTest
           COMMAND ./MeshRigidBodyTest ${MeshRigidBodyTestParameters})

  # MeshRigidBodyContactTest executable: checks the unilateral contact of the
  # top boundary of a unit square on a flat rigid punch built from the
  # boundary of a mesh (issue #587), against the analytical solutions of
  # RigidBodyUnilateralContactTest: the analytic flat punch of the implicit
  # surface is replaced by the bottom face of a rectangular mesh carrying the
  # downward rigid-body motion. The body is provided to the constraint with
  # both the mesh overload and the unique pointer overload of
  # defineRigidBody.
  add_test_executable(MeshRigidBodyContactTest)
  set(MeshRigidBodyContactTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/fracture2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME MeshRigidBodyContactTest
           COMMAND ./MeshRigidBodyContactTest
                   ${MeshRigidBodyContactTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST MeshRigidBodyContactTest
               PROPERTY DEPENDS BehaviourTest)
  # MeshRigidBodyContactTestLM: same test, with the multi-point constraints
  # enforced by Lagrange multipliers.
  add_test(NAME MeshRigidBodyContactTestLM
           COMMAND ./MeshRigidBodyContactTest
                   ${MeshRigidBodyContactTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--nonlinear-solver" "ConstrainedNewton"
                   "--constraint-strategy" "LagrangeMultipliers")
  set_property(TEST MeshRigidBodyContactTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME MeshRigidBodyContactTestP
             COMMAND mpirun -n 2 ./MeshRigidBodyContactTest
                     ${MeshRigidBodyContactTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST MeshRigidBodyContactTestP
                 PROPERTY DEPENDS BehaviourTest)
    add_test(NAME MeshRigidBodyContactTestLMP
             COMMAND mpirun -n 2 ./MeshRigidBodyContactTest
                     ${MeshRigidBodyContactTestParameters} "--parallel"
                     "1" "--linearsolver" "3" "--nonlinear-solver"
                     "ConstrainedNewton" "--constraint-strategy"
                     "LagrangeMultipliers")
    set_property(TEST MeshRigidBodyContactTestLMP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # RigidBodySignedDistanceTest executable: checks the signed distance, the
  # normal and the Hessian of the rigid bodies against exact values: ellipses and
  # ellipsoids of any size, edges and corners of the bodies described by a mesh,
  # extraction of the facets and smoothing of the normals.
  add_test_executable(RigidBodySignedDistanceTest)
  add_test(NAME RigidBodySignedDistanceTest
           COMMAND ./RigidBodySignedDistanceTest)

  # MeshRigidBodyCurvedFacetsTest executable: checks the distance, the normal and
  # the Hessian of the bodies described by a mesh of second order, in several units
  # and for several representations of the nodes.
  add_test_executable(MeshRigidBodyCurvedFacetsTest)
  add_test(NAME MeshRigidBodyCurvedFacetsTest
           COMMAND ./MeshRigidBodyCurvedFacetsTest)

  # MeshRigidBodyActiveSetTest executable: checks the convergence of the
  # unilateral contact on bodies described by a mesh whose edges and corners
  # matter: wedge, punch aligned with nodes, cylindrical die made of facets.
  add_test_executable(MeshRigidBodyActiveSetTest)
  set(MeshRigidBodyActiveSetTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  add_test(NAME MeshRigidBodyActiveSetTest
           COMMAND ./MeshRigidBodyActiveSetTest
                   ${MeshRigidBodyActiveSetTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST MeshRigidBodyActiveSetTest
               PROPERTY DEPENDS BehaviourTest)
  # MeshRigidBodyActiveSetTestLM: same test, with the contact enforced by
  # Lagrange multipliers.
  add_test(NAME MeshRigidBodyActiveSetTestLM
           COMMAND ./MeshRigidBodyActiveSetTest
                   ${MeshRigidBodyActiveSetTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "LagrangeMultipliers")
  set_property(TEST MeshRigidBodyActiveSetTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME MeshRigidBodyActiveSetTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./MeshRigidBodyActiveSetTest
                     ${MeshRigidBodyActiveSetTestParameters}
                     "--parallel" "1" "--linearsolver" "3")
    set_tests_properties(MeshRigidBodyActiveSetTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    # MeshRigidBodyActiveSetTestLMP: parallel variant of
    # MeshRigidBodyActiveSetTestLM.
    add_test(NAME MeshRigidBodyActiveSetTestLMP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./MeshRigidBodyActiveSetTest
                     ${MeshRigidBodyActiveSetTestParameters}
                     "--parallel" "1" "--linearsolver" "3"
                     "--constraint-strategy" "LagrangeMultipliers")
    set_tests_properties(MeshRigidBodyActiveSetTestLMP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
  endif(MFEM_USE_MPI)

  # Timeout of the Hertz tests, the slowest tests of the suite: the
  # elimination of the contact constraints ill-conditions the linear systems,
  # hence the iterative linear solvers need hundreds of iterations. The
  # coverage instrumentation divides the speed by about 15 with respect to
  # the Release build, and the continuous integration runners can be several
  # times slower than the reference runner: the timeout is thus relaxed in
  # the Coverage build.
  if(CMAKE_BUILD_TYPE STREQUAL "Coverage")
    set(HertzTestTimeout 3600)
  else()
    set(HertzTestTimeout 600)
  endif()

  # RigidBodyUnilateralContactHertzTest executable: checks the unilateral
  # contact of a rigid circular indenter against the top boundary of an
  # elastic block in the hypothesis of plane strain, against the analytical
  # Hertz solutions. Exploiting the mirror symmetry about the indenter axis,
  # only the half-domain is modelled. The indentation is prescribed through
  # the motion of the indenter; the contact half-width is fitted from the
  # squared nodal contact forces and the total contact force (doubled to
  # account for the symmetry) and the vertical displacement of the contacted
  # nodes are compared with the analytical relations, with a 5% tolerance. In
  # parallel computations, the displacement check is skipped and the force
  # based checks are run on the sums reduced over the processes.
  add_test_executable(RigidBodyUnilateralContactHertzTest)
  set(RigidBodyUnilateralContactHertzTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mechanics/hertz2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME RigidBodyUnilateralContactHertzTest
           COMMAND ./RigidBodyUnilateralContactHertzTest
                   ${RigidBodyUnilateralContactHertzTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_tests_properties(RigidBodyUnilateralContactHertzTest
                       PROPERTIES DEPENDS BehaviourTest
                                  TIMEOUT ${HertzTestTimeout})
  if(MFEM_USE_MPI)
    add_test(NAME RigidBodyUnilateralContactHertzTestP
             COMMAND mpirun -n 2 ./RigidBodyUnilateralContactHertzTest
                     ${RigidBodyUnilateralContactHertzTestParameters}
                     "--parallel" "1" "--linearsolver" "3")
    set_tests_properties(RigidBodyUnilateralContactHertzTestP
                         PROPERTIES DEPENDS BehaviourTest
                                    TIMEOUT ${HertzTestTimeout})
  endif(MFEM_USE_MPI)
  # RigidBodyUnilateralContactHertzTestLM: same test as
  # RigidBodyUnilateralContactHertzTest, with the multi-point constraints
  # enforced by Lagrange multipliers. The coupled KKT system is indefinite,
  # hence the direct UMFPack solver is used.
  add_test(NAME RigidBodyUnilateralContactHertzTestLM
           COMMAND ./RigidBodyUnilateralContactHertzTest
                   ${RigidBodyUnilateralContactHertzTestParameters}
                   "--parallel" "0" "--linearsolver" "2" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_tests_properties(RigidBodyUnilateralContactHertzTestLM
                       PROPERTIES DEPENDS BehaviourTest
                                  TIMEOUT ${HertzTestTimeout})

  # RigidBodyUnilateralContactHertzTest3D executable: three dimensional check
  # of the unilateral contact with a rigid spherical indenter, against the
  # analytical Hertz solutions. Exploiting the mirror symmetries about the
  # indenter axis, only the quarter-domain is modelled. As for the two
  # dimensional test, the indentation is prescribed through the motion of the
  # indenter; the total contact force, obtained by multiplying the force
  # summed over the modeled quarter-domain by four to account for the
  # symmetry, is compared with the analytical Hertz force of the prescribed
  # indentation depth, and the vertical displacement of the contacted nodes
  # with the closure profile, with a 5% tolerance. The main
  # linear solver is the iterative MFEM GMRES solver in both sequential and
  # parallel computations, because the direct solvers need too much memory
  # and time for this 3D mesh; the elimination linear solver is therefore set
  # and the nonlinear tolerance is relaxed. In parallel computations, the
  # displacement check is skipped and the force-based checks are run on the
  # sums reduced over the processes.
  add_test_executable(RigidBodyUnilateralContactHertzTest3D)
  set(RigidBodyUnilateralContactHertzTest3DParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mechanics/hertz3d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME RigidBodyUnilateralContactHertzTest3D
           COMMAND ./RigidBodyUnilateralContactHertzTest3D
                   ${RigidBodyUnilateralContactHertzTest3DParameters}
                   "--parallel" "0" "--linearsolver" "1")
  set_tests_properties(RigidBodyUnilateralContactHertzTest3D
                       PROPERTIES DEPENDS BehaviourTest
                                  TIMEOUT ${HertzTestTimeout})
  if(MFEM_USE_MPI)
    add_test(NAME RigidBodyUnilateralContactHertzTest3DP
             COMMAND mpirun -n 2 ./RigidBodyUnilateralContactHertzTest3D
                     ${RigidBodyUnilateralContactHertzTest3DParameters}
                     "--parallel" "1" "--linearsolver" "1")
    set_tests_properties(RigidBodyUnilateralContactHertzTest3DP
                         PROPERTIES DEPENDS BehaviourTest
                                    TIMEOUT ${HertzTestTimeout})
  endif(MFEM_USE_MPI)
  # RigidBodyUnilateralContactHertzTest3DLM: same test as
  # RigidBodyUnilateralContactHertzTest3D, with the multi-point constraints
  # enforced by Lagrange multipliers. No elimination is performed, hence the
  # elimination linear solver is not required: the coupled KKT system, which
  # is indefinite, is solved with the direct UMFPack solver instead of the
  # iterative GMRES solver of the elimination-based test.
  add_test(NAME RigidBodyUnilateralContactHertzTest3DLM
           COMMAND ./RigidBodyUnilateralContactHertzTest3D
                   ${RigidBodyUnilateralContactHertzTest3DParameters}
                   "--parallel" "0" "--linearsolver" "2" "--constraint-strategy"
                   "LagrangeMultipliers")
  # 111.8 s on the reference machine: heavy category
  set_tests_properties(RigidBodyUnilateralContactHertzTest3DLM
                       PROPERTIES DEPENDS BehaviourTest
                                  TIMEOUT ${HertzTestTimeout} LABELS heavy)

  # UniformNormalDisplacementConstraintTest executable: checks the uniform
  # normal displacement constraint when it carries non uniform forces. With
  # three processes, some processes have no node on the constrained boundaries.
  add_test_executable(UniformNormalDisplacementConstraintTest)
  set(UniformNormalDisplacementConstraintTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  add_test(NAME UniformNormalDisplacementConstraintTest
           COMMAND ./UniformNormalDisplacementConstraintTest
                   ${UniformNormalDisplacementConstraintTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST UniformNormalDisplacementConstraintTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME UniformNormalDisplacementConstraintTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3 ./UniformNormalDisplacementConstraintTest
                     ${UniformNormalDisplacementConstraintTestParameters}
                     "--parallel" "1" "--linearsolver" "3")
    set_tests_properties(UniformNormalDisplacementConstraintTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
  endif(MFEM_USE_MPI)

  # PredictionWithConstraintsTest executable: checks that the prediction takes
  # the multi-point constraints into account, with the strategies of the
  # constraints: the predicted state satisfies the constraints and the Newton
  # iterations converge at the first iteration. The three cases run in parallel
  # computations as well
  add_test_executable(PredictionWithConstraintsTest)
  set(PredictionWithConstraintsTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/rectangle.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME PredictionWithConstraintsTest
           COMMAND ./PredictionWithConstraintsTest
                   ${PredictionWithConstraintsTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST PredictionWithConstraintsTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME PredictionWithConstraintsTestP
             COMMAND mpirun -n 2 ./PredictionWithConstraintsTest
                     ${PredictionWithConstraintsTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST PredictionWithConstraintsTestP
                 PROPERTY DEPENDS BehaviourTest)
    # PredictionWithConstraintsTestP4: the same test on four processes. The
    # constrained boundaries are spread over more processes than with two,
    # which checks the assembly of the coupled KKT system for a distribution
    # of the multiplier rows that two processes cannot produce. The oversubscription
    # is required because the continuous integration runners provide only two
    # slots, see MPIRUN_OVERSUBSCRIBE
    add_test(NAME PredictionWithConstraintsTestP4
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 4
                     ./PredictionWithConstraintsTest
                     ${PredictionWithConstraintsTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST PredictionWithConstraintsTestP4
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # RepeatedResolutionTest executable: checks that a non linear evolution
  # problem can be solved twice within the same time step. The first
  # resolution uses a prediction and a relative criterion; the second one
  # disables the prediction and uses an absolute criterion built from the
  # reference norm of the first one, starts from the state at the end of the
  # previous resolution and therefore converges without any iteration. The
  # update and revert operations are finally checked
  add_tfel_test_executable(RepeatedResolutionTest)
  set(RepeatedResolutionTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/unit_tests/beam-tet.mesh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME RepeatedResolutionTest
           COMMAND ./RepeatedResolutionTest
                   ${RepeatedResolutionTestParameters} "--parallel" "0")
  set_property(TEST RepeatedResolutionTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME RepeatedResolutionTestP
             COMMAND mpirun -n 2 ./RepeatedResolutionTest
                     ${RepeatedResolutionTestParameters} "--parallel" "1")
    set_property(TEST RepeatedResolutionTestP PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # RepeatedResolutionFrictionTest executable: the re-entrancy counterpart
  # of RepeatedResolutionTest for the friction path. A block in unilateral
  # contact with Coulomb friction on a rigid foundation is pressed then
  # sheared. Each time step is solved twice and the resolutions must agree
  # on the unknowns and on the contact reaction; revert restores the active
  # set and the friction state saved by the last update and solving the time
  # step again reproduces the discarded resolution. The monolithic route of
  # the friction reproduction is used, hence the unsymmetric linear solver
  # in parallel computations
  add_test_executable(RepeatedResolutionFrictionTest)
  set(RepeatedResolutionFrictionTestParameters
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity
      "--constraint-strategy"
      LagrangeMultipliers)
  add_test(NAME RepeatedResolutionFrictionTest
           COMMAND ./RepeatedResolutionFrictionTest
                   ${RepeatedResolutionFrictionTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST RepeatedResolutionFrictionTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME RepeatedResolutionFrictionTestP
             COMMAND mpirun -n 2 ./RepeatedResolutionFrictionTest
                     ${RepeatedResolutionFrictionTestParameters} "--parallel" "1"
                     "--linearsolver" "6")
    set_property(TEST RepeatedResolutionFrictionTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # PredictionFrictionTest executable: checks that the friction-aware
  # prediction of issue #593 finds the correct solution: at a time step at
  # constant load following a slipping step, the state at the beginning of the
  # step is in equilibrium, the prediction finds it and the Newton algorithm
  # converges at the first iteration. It is the regression check of the
  # round-off-level reference norm: before the fix the constant-load step was
  # declared non-converged although the solution had been reached
  add_test_executable(PredictionFrictionTest)
  set(PredictionFrictionTestParameters
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity
      "--constraint-strategy"
      LagrangeMultipliers)
  add_test(NAME PredictionFrictionTest
           COMMAND ./PredictionFrictionTest
                   ${PredictionFrictionTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST PredictionFrictionTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME PredictionFrictionTestP
             COMMAND mpirun -n 2 ./PredictionFrictionTest
                     ${PredictionFrictionTestParameters} "--parallel" "1"
                     "--linearsolver" "6")
    set_property(TEST PredictionFrictionTestP PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # ContactFrictionExtraRowsTest executable: tests of the combination of the
  # interior point resolution of the Coulomb friction law (issue #599,
  # scope 1) with the extra rows path of the parallel coupled KKT system
  # (issue #572): a block in unilateral contact with Coulomb friction is
  # pressed onto a rigid foundation and sheared, while the horizontal
  # displacements of two nodes owned by distinct processes are tied through
  # a global row whose columns span the processes. The friction unknowns
  # follow the multiplier rows of each process in the interleaved ordering,
  # while the cached parallel matrices of the extra rows path number the
  # multiplier rows without them
  add_test_executable(ContactFrictionExtraRowsTest)
  set(ContactFrictionExtraRowsTestParameters
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity
      "--constraint-strategy"
      LagrangeMultipliers)
  add_test(NAME ContactFrictionExtraRowsTest
           COMMAND ./ContactFrictionExtraRowsTest
                   ${ContactFrictionExtraRowsTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST ContactFrictionExtraRowsTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME ContactFrictionExtraRowsTestP
             COMMAND mpirun -n 2 ./ContactFrictionExtraRowsTest
                     ${ContactFrictionExtraRowsTestParameters} "--parallel" "1"
                     "--linearsolver" "6")
    set_property(TEST ContactFrictionExtraRowsTestP PROPERTY DEPENDS
                            BehaviourTest)
    # ContactFrictionExtraRowsTestP3: the same test on three processes: the
    # interleaved numbering of the extra rows is checked against a third
    # process carrying its own multiplier rows and friction unknowns. The
    # oversubscription is required because the continuous integration runners
    # provide only two slots, see MPIRUN_OVERSUBSCRIBE
    add_test(NAME ContactFrictionExtraRowsTestP3
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./ContactFrictionExtraRowsTest
                     ${ContactFrictionExtraRowsTestParameters} "--parallel" "1"
                     "--linearsolver" "6")
    set_property(TEST ContactFrictionExtraRowsTestP3 PROPERTY DEPENDS
                            BehaviourTest)
  endif(MFEM_USE_MPI)

  # ConstraintNonRegressionTest executable: non-regression tests of the
  # enforcement of the constraints, of the prediction and of the convergence
  # criteria. Three processes are needed to have a process which owns no
  # multiplier row. A timeout is given since most of the defects covered by
  # this test block the parallel computations
  if(MFEM_USE_SUITESPARSE)
    add_test_executable(ConstraintNonRegressionTest)
    add_test(NAME ConstraintNonRegressionTest
             COMMAND ./ConstraintNonRegressionTest "--library"
                     "$<TARGET_FILE:BehaviourTest>" "--parallel" "0")
    set_tests_properties(ConstraintNonRegressionTest
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    if((MFEM_USE_MPI) AND (MFEM_USE_MUMPS))
      foreach(n RANGE 1 4)
        add_test(NAME ConstraintNonRegressionTestP${n}
                 COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n ${n}
                         ./ConstraintNonRegressionTest "--library"
                         "$<TARGET_FILE:BehaviourTest>" "--parallel" "1")
        set_tests_properties(ConstraintNonRegressionTestP${n}
                             PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
      endforeach()
    endif()
  endif()

  # UnilateralRevertSubSteppingTest executable: regression test for H3. Two
  # identical unilateral contact problems are compared: A solves a full time
  # step, reverts it and resolves it in two half steps, B resolves the two half
  # steps directly. The intermediate and final solutions must be identical,
  # which requires revert to discard the active set of the discarded resolution.
  add_test_executable(UnilateralRevertSubSteppingTest)
  set(UnilateralRevertSubSteppingTestParameters
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME UnilateralRevertSubSteppingTest
           COMMAND ./UnilateralRevertSubSteppingTest
                   ${UnilateralRevertSubSteppingTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST UnilateralRevertSubSteppingTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME UnilateralRevertSubSteppingTestP
             COMMAND mpirun -n 2 ./UnilateralRevertSubSteppingTest
                     ${UnilateralRevertSubSteppingTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST UnilateralRevertSubSteppingTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # ParallelReferenceNormTest executable: regression test for the A1 audit
  # finding. The residual norm which feeds the reference norm of the resolution
  # must be the same on all the processes: the test uses an unbalanced
  # partitioning and a load concentrated on the boundary owned by the process 1,
  # so that the local residual norms used to differ dramatically.
  add_tfel_test_executable(ParallelReferenceNormTest)
  set(ParallelReferenceNormTestParameters
      "--mesh"
      "${CMAKE_CURRENT_SOURCE_DIR}/mesh/fracture2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  add_test(NAME ParallelReferenceNormTest
           COMMAND ./ParallelReferenceNormTest
                   ${ParallelReferenceNormTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST ParallelReferenceNormTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    add_test(NAME ParallelReferenceNormTestP
             COMMAND mpirun -n 2 ./ParallelReferenceNormTest
                     ${ParallelReferenceNormTestParameters} "--parallel" "1"
                     "--linearsolver" "3")
    set_property(TEST ParallelReferenceNormTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # InitialPostProcessingFailureTest executable: regression test for the A2
  # audit finding. A failure of the initial post-processings must make every
  # process return from Simulation::run together: the failure is reduced on
  # every process before the branch is taken, else the failing process
  # desynchronises the collective sequence of the time loop.
  add_test_executable(InitialPostProcessingFailureTest)
  add_test(NAME InitialPostProcessingFailureTest
           COMMAND ./InitialPostProcessingFailureTest "--parallel" "0")
  if(MFEM_USE_MPI)
    add_test(NAME InitialPostProcessingFailureTestP
             COMMAND mpirun -n 2 ./InitialPostProcessingFailureTest
                     "--parallel" "1")
    # the test must fail quickly if the fix is reverted: the pre-fix code
    # desynchronises the collectives and may hang
    set_property(TEST InitialPostProcessingFailureTestP PROPERTY TIMEOUT 120)
  endif(MFEM_USE_MPI)

endif(MFEM_MGIS_HAVE_TFEL)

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
