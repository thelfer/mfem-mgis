# unit_tests theme tests.
# Registered by tests/CMakeLists.txt through add_subdirectory. The shared
# helper functions (add_test_executable, add_simple_test, ...), the
# MFEM_MGIS_TESTS_DIR and MPIRUN_OVERSUBSCRIBE variables and the
# BehaviourTest library are defined in the parent tests/CMakeLists.txt.

# Simple test case (no TFEL dependency)
add_simple_test(UnitTestParameters)

add_simple_tfel_test(ParametersValidatorTest)

add_simple_tfel_test(TimeDiscretizationTest)

add_tfel_test_executable(MaximumNumberOfTimeStepsTest)
mfem_mgis_add_test(NAME MaximumNumberOfTimeStepsTest
         COMMAND ./MaximumNumberOfTimeStepsTest)

add_tfel_test_executable(PerTimeStepPostProcessingTest)
mfem_mgis_add_test(NAME PerTimeStepPostProcessingTest
         COMMAND ./PerTimeStepPostProcessingTest)

# processes of a parallel computation must take the same decisions in the
# coupling schemes
add_tfel_test_executable(CouplingSchemesSynchronizationTest)
if(MFEM_USE_MPI)
  mfem_mgis_add_test(NAME CouplingSchemesSynchronizationTestP
           COMMAND mpirun -n 2 ./CouplingSchemesSynchronizationTest)
endif(MFEM_USE_MPI)

add_tfel_test_executable(UnreliableResultsTest)
mfem_mgis_add_test(NAME UnreliableResultsTest
         COMMAND ./UnreliableResultsTest)

add_tfel_test_executable(SubSteppingMessageTest)
mfem_mgis_add_test(NAME SubSteppingMessageTest
         COMMAND ./SubSteppingMessageTest)

# TimeStepValidatorSubSteppingTest executable: regression test for the M5
# audit finding. A time step rejected by an external validator without a
# recommended increment is halved instead of aborting the simulation.
add_tfel_test_executable(TimeStepValidatorSubSteppingTest)
mfem_mgis_add_test(NAME TimeStepValidatorSubSteppingTest
         COMMAND ./TimeStepValidatorSubSteppingTest)

add_simple_tfel_test(QPEvaluatorTest)

add_simple_tfel_test(LoadingEvolutionTest)

add_simple_tfel_test(LoadingEvolutionBoundaryConditionsTest)

add_simple_tfel_test(BoundaryConditionFactoryTest)

if(MFEM_MGIS_HAVE_TFEL)

  # TwoLayerCube executable
  add_test_executable(TwoLayerCube)

  # Helper function for TwoLayerCube cases
  function(add_two_layer_cube_test ncase solver)
    set(test "TwoLayerCube-${ncase}-${solver}")
    set(TwoLayerCubeParameters
        "--mesh"
        "${MFEM_MGIS_TESTS_DIR}/unit_tests/cube_2mat_per.mesh"
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--test-case"
        "${ncase}"
        "--linearsolver"
        "${solver}")
    if(solver STREQUAL "CGSolver" OR solver STREQUAL "GMRESSolver")
      mfem_mgis_add_test(NAME ${test} COMMAND ./TwoLayerCube ${TwoLayerCubeParameters}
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
      mfem_mgis_add_test(NAME ${ptest}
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

  # FiniteElementSpaceOrderingTest executable
  add_test_executable(FiniteElementSpaceOrderingTest)
  set(FiniteElementSpaceOrderingTestParameters
      "--library" "$<TARGET_FILE:BehaviourTest>")
  mfem_mgis_add_test(NAME FiniteElementSpaceOrderingTest
           COMMAND ./FiniteElementSpaceOrderingTest
                   ${FiniteElementSpaceOrderingTestParameters} "--parallel" "0")
  set_property(TEST FiniteElementSpaceOrderingTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME FiniteElementSpaceOrderingTestP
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
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "${behaviour}"
        "--reference-file"
        "${MFEM_MGIS_TESTS_DIR}/references/${behaviour}.ref"
        "--internal-state-variable"
        "${internal_state_variable}")
    mfem_mgis_add_test(NAME ${test} COMMAND ./PartialQuadratureSpaceTest ${params}
                                  "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P COMMAND mpirun -n 2 ./PartialQuadratureSpaceTest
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
    set(params "")
    mfem_mgis_add_test(NAME ${test}
             COMMAND ./PartialQuadratureSpaceTest2 ${params} "--parallel" 0)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./PartialQuadratureSpaceTest2 ${params} "--parallel" 1)
    endif(MFEM_USE_MPI)
  endfunction()

  add_partial_quadrature_space_test2()

  # NonLinearEvolutionProblemPostProcessingsTest executable
  add_tfel_test_executable(NonLinearEvolutionProblemPostProcessingsTest)

  # Helper function for NonLinearEvolutionProblemPostProcessingsTest cases
  function(add_nonlinear_evolution_problem_post_processings_test)
    set(test "NonLinearEvolutionProblemPostProcessingsTest")
    set(params "")
    mfem_mgis_add_test(NAME ${test}
             COMMAND ./NonLinearEvolutionProblemPostProcessingsTest ${params} "--parallel" 0)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./NonLinearEvolutionProblemPostProcessingsTest ${params} "--parallel" 1)
    endif(MFEM_USE_MPI)
  endfunction()

  add_nonlinear_evolution_problem_post_processings_test()

  # UseMultiMaterialNonLinearIntegratorTest executable
  add_tfel_test_executable(UseMultiMaterialNonLinearIntegratorTest)

  # Helper function for UseMultiMaterialNonLinearIntegratorTest cases
  function(add_use_multi_material_non_linear_integrator_test)
    set(test "UseMultiMaterialNonLinearIntegratorTest")
    set(params "")
    mfem_mgis_add_test(NAME ${test}
             COMMAND ./UseMultiMaterialNonLinearIntegratorTest ${params} "--parallel" 0)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./UseMultiMaterialNonLinearIntegratorTest ${params} "--parallel" 1)
    endif(MFEM_USE_MPI)
  endfunction()

  add_use_multi_material_non_linear_integrator_test()

  # AddBehaviourIntegratorTest executable
  add_tfel_test_executable(AddBehaviourIntegratorTest)

  # Helper function for AddBehaviourIntegratorTest cases
  function(add_add_behaviour_integrator_test)
    set(test "AddBehaviourIntegratorTest")
    set(params "--library" "$<TARGET_FILE:BehaviourTest>"
             "--behaviour" "IsotropicLinearElasticity")
    mfem_mgis_add_test(NAME ${test}
             COMMAND ./AddBehaviourIntegratorTest ${params} "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME Parallel${test}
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
    set(params "--library" "$<TARGET_FILE:BehaviourTest>")
    mfem_mgis_add_test(NAME ${test}
             COMMAND ./MaterialQuantityProviderSearchTest ${params} "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME Parallel${test}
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
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/unit_tests/cube_2mat_per.mesh"
               "--library" "$<TARGET_FILE:BehaviourTest>")
    mfem_mgis_add_test(NAME ${test}
             COMMAND ./ParaviewExportSubMeshTest ${params} "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME Parallel${test}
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
    set(params "--library" "$<TARGET_FILE:BehaviourTest>")
    mfem_mgis_add_test(NAME ${test}
             COMMAND ./ParaviewExportL2ProjectionTest ${params} "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME Parallel${test}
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
    set(params "--library" "$<TARGET_FILE:BehaviourTest>")
    mfem_mgis_add_test(NAME ${test}
             COMMAND ./BehaviourIntegratorBaseTest ${params} "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./BehaviourIntegratorBaseTest ${params} "--parallel" 1)
      set_property(TEST Parallel${test} PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_behaviour_integrator_base_test()

  # BehaviourIntegratorCRTPBaseTest executable
  add_tfel_test_executable(BehaviourIntegratorCRTPBaseTest)

  # Helper function for BehaviourIntegratorCRTPBaseTest cases
  function(add_behaviour_integrator_crtp_base_test)
    set(test "BehaviourIntegratorCRTPBaseTest")
    set(params "--library" "$<TARGET_FILE:BehaviourTest>")
    mfem_mgis_add_test(NAME ${test}
             COMMAND ./BehaviourIntegratorCRTPBaseTest ${params})
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
  endfunction()

  add_behaviour_integrator_crtp_base_test()

  # BehaviourIntegratorsSelectionTest executable
  add_test_executable(BehaviourIntegratorsSelectionTest)

  # Helper function for BehaviourIntegratorsSelectionTest
  function(add_behaviour_integrators_selection_test)
    set(test "BehaviourIntegratorsSelectionTest")
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/unit_tests/beam-tet.mesh"
               "--library" "$<TARGET_FILE:BehaviourTest>"
               "--behaviour" "SaintVenantKirchhoffElasticityV2")
    mfem_mgis_add_test(NAME ${test} COMMAND ./BehaviourIntegratorsSelectionTest ${params}
                                  "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P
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
    set(params "--library" "$<TARGET_FILE:BehaviourTest>"
               "--behaviour" "OrthotropicElasticity")
    mfem_mgis_add_test(NAME ${test} COMMAND ./MissingLinearSolverTest ${params}
                       "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P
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
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/unit_tests/beam-tet.mesh"
               "--library" "$<TARGET_FILE:BehaviourTest>"
               "--behaviour" "SaintVenantKirchhoffElasticityV2")
    mfem_mgis_add_test(NAME ${test} COMMAND ./ElementaryResidualConvergenceCriterionTest
                                  ${params} "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P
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
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/unit_tests/beam-tet.mesh"
               "--library" "$<TARGET_FILE:BehaviourTest>"
               "--behaviour" "SaintVenantKirchhoffElasticityV2")
    mfem_mgis_add_test(NAME ${test} COMMAND ./AdditionalConvergenceCriterionTest
                                  ${params} "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P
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
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/unit_tests/beam-tet.mesh"
               "--library" "$<TARGET_FILE:BehaviourTest>"
               "--behaviour" "SaintVenantKirchhoffElasticityV2")
    mfem_mgis_add_test(NAME ${test} COMMAND ./ConvergenceCriteriaTest
                                  ${params} "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P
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
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/mesh/bar.msh"
               "--library" "$<TARGET_FILE:BehaviourTest>"
               "--behaviour" "MicromorphicDamageII")
    mfem_mgis_add_test(NAME ${test} COMMAND ./ReferenceThermodynamicForceAmplitudeTest
                                  ${params} "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P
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
    set(params "")
    mfem_mgis_add_test(NAME ${test}
             COMMAND ./StateManagerTest ${params} "--parallel" 0)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./StateManagerTest ${params} "--parallel" 1)
    endif(MFEM_USE_MPI)
  endfunction()

  add_state_manager_test()

  # MeshDiscretizationTest executable
  add_tfel_test_executable(MeshDiscretizationTest)

  # Helper function for MeshDiscretizationTest cases
  function(add_mesh_discretization_test)
    set(test "MeshDiscretizationTest")
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/unit_tests/beam-tet.mesh")
    mfem_mgis_add_test(NAME ${test} COMMAND ./MeshDiscretizationTest ${params} "--parallel" "0")
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./MeshDiscretizationTest ${params} "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_mesh_discretization_test()

  # FiniteElementDiscretizationTest executable
  add_tfel_test_executable(FiniteElementDiscretizationTest)

  # Helper function for FiniteElementDiscretizationTest cases
  function(add_finite_element_discretization_test)
    set(test "FiniteElementDiscretizationTest")
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/unit_tests/beam-tet.mesh")
    mfem_mgis_add_test(NAME ${test} COMMAND ./FiniteElementDiscretizationTest ${params} "--parallel" "0")
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME Parallel${test}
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
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "${behaviour}"
        "--internal-state-variable"
        "${internal_state_variable}")
    mfem_mgis_add_test(NAME ${test} COMMAND ./PartialQuadratureFunctionTest ${params}
                                  "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./PartialQuadratureFunctionTest ${params}
                       "--parallel" 1)
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_partial_quadrature_function_test(OrthotropicElasticity EquivalentStrain)

  # L2ProjectionTest executable
  add_test_executable(L2ProjectionTest)

  # Helper function for L2ProjectionTest cases
  function(add_l2_projection_test nsolver)
    set(test "L2ProjectionTest-${nsolver}")
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/mesh/bar.msh" "--linearsolver"
               "${nsolver}")
    mfem_mgis_add_test(NAME ${test} COMMAND ./L2ProjectionTest ${params} "--parallel" "0")
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME Parallel${test} COMMAND mpirun -n 2 ./L2ProjectionTest ${params}
                                     "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_l2_projection_test(0)

  # PointsSetCurveTest executable
  add_tfel_test_executable(PointsSetCurveTest)

  # Helper function for PointsSetCurveTest cases
  function(add_points_set_curve_test nsolver)
    set(test "PointsSetCurveTest-${nsolver}")
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/mesh/bar.msh" "--linearsolver"
               "${nsolver}")
    mfem_mgis_add_test(NAME ${test} COMMAND ./PointsSetCurveTest ${params} "--parallel" "0")
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME Parallel${test} COMMAND mpirun -n 2 ./PointsSetCurveTest ${params}
                                     "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_points_set_curve_test(0)

  # GridFunctionTest executable
  add_test_executable(GridFunctionTest)

  # Helper function for GridFunctionTest
  function(add_grid_function_test)
    set(test "GridFunctionTest")
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/mesh/bar.msh")
    mfem_mgis_add_test(NAME ${test} COMMAND ./GridFunctionTest ${params} "--parallel" "0")
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P COMMAND mpirun -n 2 ./GridFunctionTest ${params}
                                     "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_grid_function_test()

  # GridFunctionOnSubMeshTest executable
  add_tfel_test_executable(GridFunctionOnSubMeshTest)

  # Helper function for GridFunctionOnSubMeshTest
  function(add_grid_function_on_submesh_test test mesh)
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/${mesh}")
    mfem_mgis_add_test(NAME ${test} COMMAND ./GridFunctionOnSubMeshTest ${params}
                                  "--parallel" "0")
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P COMMAND mpirun -n 2 ./GridFunctionOnSubMeshTest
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
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/${mesh}")
    mfem_mgis_add_test(NAME ${test} COMMAND ./AssignValuesTest ${params} "--parallel"
                                  "0")
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P COMMAND mpirun -n 2 ./AssignValuesTest ${params}
                                     "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_assign_values_test(AssignValuesTest unit_tests/beam-tet.mesh)
  add_assign_values_test(AssignValuesTest2D unit_tests/quad-2-materials.mesh)

  # GetCoordinatesTest executable
  add_tfel_test_executable(GetCoordinatesTest)

  # Helper function for GetCoordinatesTest cases: the mesh is generated
  function(add_get_coordinates_test test order)
    set(params "--order" "${order}")
    mfem_mgis_add_test(NAME ${test} COMMAND ./GetCoordinatesTest ${params} "--parallel"
                                  "0")
  endfunction()

  add_get_coordinates_test(GetCoordinatesTest 1)
  add_get_coordinates_test(GetCoordinatesTest2 2)

  # ImplicitGradientRegularizationTest executable
  add_test_executable(ImplicitGradientRegularizationTest)

  # Helper function for ImplicitGradientRegularizationTest cases
  function(add_implicit_gradient_regularization_test nsolver)
    set(test "ImplicitGradientRegularizationTest-${nsolver}")
    set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/mesh/bar.msh" "--linearsolver"
               "${nsolver}")
    mfem_mgis_add_test(NAME ${test} COMMAND ./ImplicitGradientRegularizationTest
                                  ${params} "--parallel" "0")
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P
               COMMAND mpirun -n 2 ./ImplicitGradientRegularizationTest
                       ${params} "--parallel" "1")
    endif(MFEM_USE_MPI)
  endfunction()

  add_implicit_gradient_regularization_test(0)

  # Helper function for PredictionTest cases
  function(add_prediction_test test)
    add_test_executable(${test})
    set(params "--library" "$<TARGET_FILE:BehaviourTest>")
    mfem_mgis_add_test(NAME ${test} COMMAND "./${test}" ${params} "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P COMMAND mpirun -n 2 "./${test}" ${params}
                                     "--parallel" "1")
      set_property(TEST ${test}P PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  # PredictionTest cases
  add_prediction_test(PredictionTest)
  add_prediction_test(PredictionTest2)

  if(MGIS_HAVE_TFEL)
    add_tfel_test_executable(GeometryTest)
    mfem_mgis_add_test(NAME GeometryTest COMMAND ./GeometryTest)
  endif(MGIS_HAVE_TFEL)

  if(MFEM_USE_GSLIB AND MGIS_HAVE_TFEL)
    # GridFunctionInterpolatorTest executable
    add_tfel_test_executable(GridFunctionInterpolatorTest)
    
    # Helper function for GridFunctionInterpolatorTest
    function(add_grid_function_interpolator_test)
      set(test "GridFunctionInterpolatorTest")
      set(params "--mesh" "${MFEM_MGIS_TESTS_DIR}/mesh/bar.msh")
      mfem_mgis_add_test(NAME ${test} COMMAND ./GridFunctionInterpolatorTest ${params} "--serial")
      if(MFEM_USE_MPI)
        mfem_mgis_add_test(NAME ${test}P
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
    # Commented out test - can be enabled if needed mfem_mgis_add_test(NAME
    # Restart_Parallel_Read_Mode_MPI_2 COMMAND mpirun -n 2 ./ParallelReadMode
    # --mesh ${MFEM_MGIS_TESTS_DIR}/mesh-test. --library
    # "$<TARGET_FILE:BehaviourTest>" --read-mesh-mode Restart)
  endif()

  # PostProSubMesh executable (MPI only)
  if(MFEM_USE_MPI)
    add_test_executable(PostProSubMesh)
    mfem_mgis_add_test(
      NAME PostProSubMeshPar
      COMMAND
        mpirun -n 2 ./PostProSubMesh --mesh
        ${MFEM_MGIS_TESTS_DIR}/unit_tests/beam-tet.mesh --library
        "$<TARGET_FILE:BehaviourTest>")
  endif()

  # HypreBoomerAMGTest executable
  if(MFEM_USE_MPI)
    add_test_executable(HypreBoomerAMGTest)
    mfem_mgis_add_test(NAME HypreBoomerAMGTestP COMMAND mpirun -n 2 ./HypreBoomerAMGTest)
  endif(MFEM_USE_MPI)

  # SetupConsistencyTest executable: checks the consistency of the nonlinear
  # solver, of the multi-point constraints and of the linear solvers, which
  # is verified by the nonlinear solver at setup, see issue #601. The linear
  # solvers are set by the test itself, hence no --linearsolver option is
  # passed
  add_tfel_test_executable(SetupConsistencyTest)
  set(SetupConsistencyTestParameters
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME SetupConsistencyTest
           COMMAND ./SetupConsistencyTest
                   ${SetupConsistencyTestParameters} "--parallel" "0")
  set_property(TEST SetupConsistencyTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME SetupConsistencyTestP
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME NewtonSolverFacadeTest
           COMMAND ./NewtonSolverFacadeTest
                   ${NewtonSolverFacadeTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST NewtonSolverFacadeTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME NewtonSolverFacadeTestP
             COMMAND mpirun -n 2 ./NewtonSolverFacadeTest
                     ${NewtonSolverFacadeTestParameters} "--parallel" "1"
                     "--linearsolver" "3")
    set_property(TEST NewtonSolverFacadeTestP PROPERTY DEPENDS BehaviourTest)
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
      "${MFEM_MGIS_TESTS_DIR}/unit_tests/beam-tet.mesh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME RepeatedResolutionTest
           COMMAND ./RepeatedResolutionTest
                   ${RepeatedResolutionTestParameters} "--parallel" "0")
  set_property(TEST RepeatedResolutionTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME RepeatedResolutionTestP
             COMMAND mpirun -n 2 ./RepeatedResolutionTest
                     ${RepeatedResolutionTestParameters} "--parallel" "1")
    set_property(TEST RepeatedResolutionTestP PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # ParallelReferenceNormTest executable: regression test for the A1 audit
  # finding. The residual norm which feeds the reference norm of the resolution
  # must be the same on all the processes: the test uses an unbalanced
  # partitioning and a load concentrated on the boundary owned by the process 1,
  # so that the local residual norms used to differ dramatically.
  add_tfel_test_executable(ParallelReferenceNormTest)
  set(ParallelReferenceNormTestParameters
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME ParallelReferenceNormTest
           COMMAND ./ParallelReferenceNormTest
                   ${ParallelReferenceNormTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST ParallelReferenceNormTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME ParallelReferenceNormTestP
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
  mfem_mgis_add_test(NAME InitialPostProcessingFailureTest
           COMMAND ./InitialPostProcessingFailureTest "--parallel" "0")
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME InitialPostProcessingFailureTestP
             COMMAND mpirun -n 2 ./InitialPostProcessingFailureTest
                     "--parallel" "1")
    # the test must fail quickly if the fix is reverted: the pre-fix code
    # desynchronises the collectives and may hang
    set_property(TEST InitialPostProcessingFailureTestP PROPERTY TIMEOUT 120)
  endif(MFEM_USE_MPI)

endif(MFEM_MGIS_HAVE_TFEL)

# Every test registered in this theme is part of the coverage subset: label all
# the tests recorded while processing this directory. Only tests that were
# actually registered are labelled, so this is safe whether or not
# MFEM_MGIS_HAVE_TFEL is on, and it covers tests added in the future.
get_directory_property(_mfem_mgis_cov_tests MFEM_MGIS_COV_CANDIDATES)
foreach(_mfem_mgis_t IN LISTS _mfem_mgis_cov_tests)
  set_property(TEST "${_mfem_mgis_t}" APPEND PROPERTY LABELS coverage)
endforeach()
