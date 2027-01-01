# mechanics theme tests.
# Registered by tests/CMakeLists.txt through add_subdirectory. The shared
# helper functions (add_test_executable, add_simple_test, ...), the
# MFEM_MGIS_TESTS_DIR and MPIRUN_OVERSUBSCRIBE variables and the
# BehaviourTest library are defined in the parent tests/CMakeLists.txt.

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
  mfem_mgis_add_test(NAME InteriorPointContactParallelTestP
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
mfem_mgis_add_test(NAME RigidBodyUnilateralContactInteriorPointContactTest
         COMMAND ./RigidBodyUnilateralContactInteriorPointContactTest
                 ${RigidBodyUnilateralContactInteriorPointContactTestParameters}
                 "--parallel" "0" "--linearsolver" "2")
set_property(TEST RigidBodyUnilateralContactInteriorPointContactTest
             PROPERTY DEPENDS BehaviourTest)

# InteriorPointContactComparisonTest: comparison of the interior point
# resolution of the contact with friction to the augmented Lagrangian method
add_test_executable(InteriorPointContactComparisonTest)
set(InteriorPointContactComparisonTestParameters
    "--library" "$<TARGET_FILE:BehaviourTest>" "--behaviour"
    IsotropicLinearElasticity)
mfem_mgis_add_test(NAME InteriorPointContactComparisonTest
         COMMAND ./InteriorPointContactComparisonTest
                 ${InteriorPointContactComparisonTestParameters}
                 "--parallel" "0" "--linearsolver" "2")
set_property(TEST InteriorPointContactComparisonTest
             PROPERTY DEPENDS BehaviourTest)
if(MFEM_USE_MUMPS)
  mfem_mgis_add_test(NAME InteriorPointContactComparisonTestP
           COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                   ./InteriorPointContactComparisonTest
                   ${InteriorPointContactComparisonTestParameters}
                   "--parallel" "1" "--linearsolver" "6")
  set_property(TEST InteriorPointContactComparisonTestP
               PROPERTY DEPENDS BehaviourTest)
endif()

# InteriorPointContactMultipleContactsTest: the interior point contact
# resolution with several contact constraints (issue #627): the candidate
# nodes of all the constraints are merged into one second-order cone
# complementarity problem
add_test_executable(InteriorPointContactMultipleContactsTest)
set(InteriorPointContactMultipleContactsTestParameters
    "--library" "$<TARGET_FILE:BehaviourTest>" "--behaviour"
    IsotropicLinearElasticity)
mfem_mgis_add_test(NAME InteriorPointContactMultipleContactsTest
         COMMAND ./InteriorPointContactMultipleContactsTest
                 ${InteriorPointContactMultipleContactsTestParameters}
                 "--parallel" "0" "--linearsolver" "2")
set_property(TEST InteriorPointContactMultipleContactsTest
             PROPERTY DEPENDS BehaviourTest)
if(MFEM_USE_MUMPS)
  mfem_mgis_add_test(NAME InteriorPointContactMultipleContactsTestP
           COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 2
                   ./InteriorPointContactMultipleContactsTest
                   ${InteriorPointContactMultipleContactsTestParameters}
                   "--parallel" "1" "--linearsolver" "6")
  set_property(TEST InteriorPointContactMultipleContactsTestP
               PROPERTY DEPENDS BehaviourTest)
endif()

if(MFEM_MGIS_HAVE_TFEL)

  # UniaxialTensileTest executable
  add_test_executable(UniaxialTensileTest)

  # Helper function for UniaxialTensileTest cases
  function(add_uniaxial_tensile_test behaviour internal_state_variable)
    set(test "UniaxialTensileTest-${behaviour}")
    set(UniaxialTensileTestParameters
        "--mesh"
        "${MFEM_MGIS_TESTS_DIR}/mesh/cube.mesh"
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "${behaviour}"
        "--reference-file"
        "${MFEM_MGIS_TESTS_DIR}/references/${behaviour}.ref"
        "--internal-state-variable"
        "${internal_state_variable}")
    mfem_mgis_add_test(NAME ${test}
             COMMAND ./UniaxialTensileTest ${UniaxialTensileTestParameters}
                     "--no-parallel")
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P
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
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "${behaviour}"
        "--reference-file"
        "${MFEM_MGIS_TESTS_DIR}/references/${behaviour}.ref")
    mfem_mgis_add_test(NAME ${test}
             COMMAND ./ImposedPressureTest ${ImposedPressureTestParameters}
                     "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P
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
        "--library"
        "$<TARGET_FILE:BehaviourTest>"
        "--behaviour"
        "${behaviour}"
        "--reference-file"
        "${MFEM_MGIS_TESTS_DIR}/references/${behaviour}.ref")
    mfem_mgis_add_test(NAME ${test}
             COMMAND ./ImposedPressureTest2 ${ImposedPressureTestParameters}
                     "--parallel" "0")
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME ${test}P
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
      "${MFEM_MGIS_TESTS_DIR}/mesh/cube.mesh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      "SaintVenantKirchhoffElasticityV2")
  mfem_mgis_add_test(NAME ImposedPressureFiniteStrainTest
           COMMAND ./ImposedPressureFiniteStrainTest
                   ${ImposedPressureFiniteStrainTestParameters} "--parallel"
                   "0")
  set_property(TEST ImposedPressureFiniteStrainTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME ImposedPressureFiniteStrainTestP
             COMMAND mpirun -n 2 ./ImposedPressureFiniteStrainTest
                     ${ImposedPressureFiniteStrainTestParameters} "--parallel"
                     "1")
    set_property(TEST ImposedPressureFiniteStrainTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # AxisymmetricalCalculationsTest executable
  add_tfel_test_executable(AxisymmetricalCalculationsTest)

  # Helper function for AxisymmetricalCalculationsTest cases
  function(add_axisymmetrical_calculations_test)
    set(test "AxisymmetricalCalculationsTest")
    set(params "--library" "$<TARGET_FILE:BehaviourTest>")
    mfem_mgis_add_test(NAME ${test}
             COMMAND ./AxisymmetricalCalculationsTest ${params} "--parallel" 0)
    set_property(TEST ${test} PROPERTY DEPENDS BehaviourTest)
    if(MFEM_USE_MPI)
      mfem_mgis_add_test(NAME Parallel${test}
               COMMAND mpirun -n 2 ./AxisymmetricalCalculationsTest ${params} "--parallel" 1)
      set_property(TEST Parallel${test} PROPERTY DEPENDS BehaviourTest)
    endif(MFEM_USE_MPI)
  endfunction()

  add_axisymmetrical_calculations_test()

  # RigidBodyUnilateralContactActiveSetTest executable: checks that the
  # nodes are released when the rigid body moves away, with partial contacts and
  # with a node which belongs to two boundaries.
  add_test_executable(RigidBodyUnilateralContactActiveSetTest)
  set(RigidBodyUnilateralContactActiveSetTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME RigidBodyUnilateralContactActiveSetTest
           COMMAND ./RigidBodyUnilateralContactActiveSetTest
                   ${RigidBodyUnilateralContactActiveSetTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST RigidBodyUnilateralContactActiveSetTest
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactActiveSetTestLM: same test, with the contact
  # enforced by Lagrange multipliers.
  mfem_mgis_add_test(NAME RigidBodyUnilateralContactActiveSetTestLM
           COMMAND ./RigidBodyUnilateralContactActiveSetTest
                   ${RigidBodyUnilateralContactActiveSetTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "LagrangeMultipliers")
  set_property(TEST RigidBodyUnilateralContactActiveSetTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME RigidBodyUnilateralContactActiveSetTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3 ./RigidBodyUnilateralContactActiveSetTest
                     ${RigidBodyUnilateralContactActiveSetTestParameters}
                     "--parallel" "1" "--linearsolver" "3")
    set_tests_properties(RigidBodyUnilateralContactActiveSetTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    # RigidBodyUnilateralContactActiveSetTestLMP: parallel variant of
    # RigidBodyUnilateralContactActiveSetTestLM.
    mfem_mgis_add_test(NAME RigidBodyUnilateralContactActiveSetTestLMP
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
  mfem_mgis_add_test(NAME RigidBodyUnilateralContactSphereTest
           COMMAND ./RigidBodyUnilateralContactSphereTest
                   ${RigidBodyUnilateralContactSphereTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "LagrangeMultipliers")
  set_property(TEST RigidBodyUnilateralContactSphereTest
               PROPERTY DEPENDS BehaviourTest)
  mfem_mgis_add_test(NAME RigidBodyUnilateralContactSphereTestElimination
           COMMAND ./RigidBodyUnilateralContactSphereTest
                   ${RigidBodyUnilateralContactSphereTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "Elimination")
  set_property(TEST RigidBodyUnilateralContactSphereTestElimination
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME RigidBodyUnilateralContactSphereTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyUnilateralContactSphereTest
                     ${RigidBodyUnilateralContactSphereTestParameters}
                     "--parallel" "1" "--linearsolver" "6"
                     "--constraint-strategy" "LagrangeMultipliers")
    set_tests_properties(RigidBodyUnilateralContactSphereTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    mfem_mgis_add_test(NAME RigidBodyUnilateralContactSphereTestEliminationP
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
  mfem_mgis_add_test(NAME RigidBodyUnilateralContactNonRegressionTest
           COMMAND ./RigidBodyUnilateralContactNonRegressionTest
                   ${RigidBodyUnilateralContactNonRegressionTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST RigidBodyUnilateralContactNonRegressionTest
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactNonRegressionTestLM: same test, with the contact
  # enforced by Lagrange multipliers.
  mfem_mgis_add_test(NAME RigidBodyUnilateralContactNonRegressionTestLM
           COMMAND ./RigidBodyUnilateralContactNonRegressionTest
                   ${RigidBodyUnilateralContactNonRegressionTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "LagrangeMultipliers")
  set_property(TEST RigidBodyUnilateralContactNonRegressionTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME RigidBodyUnilateralContactNonRegressionTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyUnilateralContactNonRegressionTest
                     ${RigidBodyUnilateralContactNonRegressionTestParameters}
                     "--parallel" "1" "--linearsolver" "3")
    set_tests_properties(RigidBodyUnilateralContactNonRegressionTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    # RigidBodyUnilateralContactNonRegressionTestLMP: parallel variant of
    # RigidBodyUnilateralContactNonRegressionTestLM.
    mfem_mgis_add_test(NAME RigidBodyUnilateralContactNonRegressionTestLMP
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
  mfem_mgis_add_test(NAME RigidBodyFrictionNonRegressionTest
           COMMAND ./RigidBodyFrictionNonRegressionTest
                   ${RigidBodyFrictionNonRegressionTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST RigidBodyFrictionNonRegressionTest
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyFrictionNonRegressionTestLM: same test, with the contact enforced
  # by Lagrange multipliers.
  mfem_mgis_add_test(NAME RigidBodyFrictionNonRegressionTestLM
           COMMAND ./RigidBodyFrictionNonRegressionTest
                   ${RigidBodyFrictionNonRegressionTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "LagrangeMultipliers")
  set_property(TEST RigidBodyFrictionNonRegressionTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    # RigidBodyFrictionNonRegressionTestP: parallel variant of
    # RigidBodyFrictionNonRegressionTest.
    mfem_mgis_add_test(NAME RigidBodyFrictionNonRegressionTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyFrictionNonRegressionTest
                     ${RigidBodyFrictionNonRegressionTestParameters}
                     "--parallel" "1" "--linearsolver" "6")
    set_tests_properties(RigidBodyFrictionNonRegressionTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    # RigidBodyFrictionNonRegressionTestLMP: parallel variant of
    # RigidBodyFrictionNonRegressionTestLM.
    mfem_mgis_add_test(NAME RigidBodyFrictionNonRegressionTestLMP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyFrictionNonRegressionTest
                     ${RigidBodyFrictionNonRegressionTestParameters}
                     "--parallel" "1" "--linearsolver" "6"
                     "--constraint-strategy" "LagrangeMultipliers")
    set_tests_properties(RigidBodyFrictionNonRegressionTestLMP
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME RigidBodyUnilateralContactTest
           COMMAND ./RigidBodyUnilateralContactTest
                   ${RigidBodyUnilateralContactTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST RigidBodyUnilateralContactTest
               PROPERTY DEPENDS BehaviourTest)
  # RigidBodyUnilateralContactTestLM: same test as
  # RigidBodyUnilateralContactTest, with the multi-point constraints enforced
  # by Lagrange multipliers.
  mfem_mgis_add_test(NAME RigidBodyUnilateralContactTestLM
           COMMAND ./RigidBodyUnilateralContactTest
                   ${RigidBodyUnilateralContactTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST RigidBodyUnilateralContactTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME RigidBodyUnilateralContactTestP
             COMMAND mpirun -n 2 ./RigidBodyUnilateralContactTest
                     ${RigidBodyUnilateralContactTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST RigidBodyUnilateralContactTestP
                 PROPERTY DEPENDS BehaviourTest)
    # RigidBodyUnilateralContactTestLMP: parallel variant of
    # RigidBodyUnilateralContactTestLM, with the constraints enforced by
    # Lagrange multipliers.
    mfem_mgis_add_test(NAME RigidBodyUnilateralContactTestLMP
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME RigidBodyFrictionModelTest
           COMMAND ./RigidBodyFrictionModelTest
                   ${RigidBodyFrictionModelTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST RigidBodyFrictionModelTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME RigidBodyFrictionModelTestP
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
  mfem_mgis_add_test(NAME RigidBodyCoulombFrictionTest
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
    mfem_mgis_add_test(NAME RigidBodyCoulombFrictionTestP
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
  mfem_mgis_add_test(NAME RigidBodyCoulombFrictionTestElimination
           COMMAND ./RigidBodyCoulombFrictionTest
                   ${RigidBodyCoulombFrictionTestEliminationParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST RigidBodyCoulombFrictionTestElimination
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME RigidBodyCoulombFrictionTestEliminationP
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
  mfem_mgis_add_test(NAME RigidBodyFrictionReferenceTest
           COMMAND ./RigidBodyFrictionReferenceTest
                   ${RigidBodyFrictionReferenceTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "LagrangeMultipliers")
  set_property(TEST RigidBodyFrictionReferenceTest
               PROPERTY DEPENDS BehaviourTest)
  mfem_mgis_add_test(NAME RigidBodyFrictionReferenceTestElimination
           COMMAND ./RigidBodyFrictionReferenceTest
                   ${RigidBodyFrictionReferenceTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "Elimination")
  set_property(TEST RigidBodyFrictionReferenceTestElimination
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME RigidBodyFrictionReferenceTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./RigidBodyFrictionReferenceTest
                     ${RigidBodyFrictionReferenceTestParameters}
                     "--parallel" "1" "--linearsolver" "6"
                     "--constraint-strategy" "LagrangeMultipliers")
    set_tests_properties(RigidBodyFrictionReferenceTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    mfem_mgis_add_test(NAME RigidBodyFrictionReferenceTestEliminationP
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME Cast3MCoulomb3DTest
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
  # Cast3MCoulomb3DTestIPM: the Cast3M Coulomb3D benchmark in the interior
  # point resolution of the Coulomb friction law (issue #599): the friction
  # forces are the unknowns of
  # the extended coupled system, resolved by the log-barrier homotopy of
  # the ball section of the cone. The same reference reactions are
  # checked; the method is selected by the environment variable, the
  # Lagrange multipliers route (the two-process variant is registered below)
  mfem_mgis_add_test(NAME Cast3MCoulomb3DTestIPM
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
    mfem_mgis_add_test(NAME Cast3MCoulomb3DTestIPMP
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
  mfem_mgis_add_test(NAME Cast3MCoulomb3DTestIPMContact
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
    mfem_mgis_add_test(NAME Cast3MCoulomb3DTestIPMContactP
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
    mfem_mgis_add_test(NAME Cast3MCoulomb3DTestP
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
    mfem_mgis_add_test(NAME Cast3MCoulomb3DTestEliminationP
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME Cast3MCoulomb3DMeshFloorTest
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
  mfem_mgis_add_test(NAME Cast3MCoulomb3DMeshFloorSecondOrderTest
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
  mfem_mgis_add_test(NAME SSNP157RollerOnRubberTest
           COMMAND ./SSNP157RollerOnRubberTest
                   "--length-elements" "60" "--height-elements" "5"
                   ${SSNP157RollerOnRubberTestParameters})
  set_property(TEST SSNP157RollerOnRubberTest PROPERTY DEPENDS BehaviourTest)
  mfem_mgis_add_test(NAME SSNP157RollerOnRubberTestFine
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
  mfem_mgis_add_test(NAME SSNP157RollerOnRubberTestIPMContact
           COMMAND ./SSNP157RollerOnRubberTest
                   "--length-elements" "60" "--height-elements" "5"
                   ${SSNP157RollerOnRubberTestParameters})
  mfem_mgis_add_test(NAME SSNP157RollerOnRubberTestFineIPMContact
           COMMAND ./SSNP157RollerOnRubberTest
                   "--length-elements" "120" "--height-elements" "10"
                   ${SSNP157RollerOnRubberTestParameters})
  set(SSNP157RollerOnRubberTestsIPMContact
      SSNP157RollerOnRubberTestIPMContact
      SSNP157RollerOnRubberTestFineIPMContact)
  if(MFEM_USE_MUMPS)
    mfem_mgis_add_test(NAME SSNP157RollerOnRubberTestIPMContactP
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
  mfem_mgis_add_test(NAME SSNP157RollerOnRubberTestIPM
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
  mfem_mgis_add_test(NAME SSNP157RollerOnRubberTestFineIPM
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
    mfem_mgis_add_test(NAME SSNP157RollerOnRubberTestFineIPMP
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
    mfem_mgis_add_test(NAME SSNP157RollerOnRubberTestFineIPMContactP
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME RigidBodyUnilateralContactMotionTest
           COMMAND ./RigidBodyUnilateralContactMotionTest
                   ${RigidBodyUnilateralContactMotionTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST RigidBodyUnilateralContactMotionTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME RigidBodyUnilateralContactMotionTestP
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME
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
  mfem_mgis_add_test(NAME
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
  mfem_mgis_add_test(NAME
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
  mfem_mgis_add_test(NAME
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
  mfem_mgis_add_test(NAME SSNP155SheetFormingTest
           COMMAND ./SSNP155SheetFormingTest "$<TARGET_FILE:BehaviourTest>")
  set_property(TEST SSNP155SheetFormingTest PROPERTY DEPENDS BehaviourTest)
  # 55.6 s on the reference machine: standard category
  set_property(TEST SSNP155SheetFormingTest PROPERTY LABELS standard)
  mfem_mgis_add_test(NAME SSNP155SheetFormingTestComplete
           COMMAND ./SSNP155SheetFormingTest "$<TARGET_FILE:BehaviourTest>"
                   "complete")
  set_property(TEST SSNP155SheetFormingTestComplete
               PROPERTY DEPENDS BehaviourTest)
  set_property(TEST SSNP155SheetFormingTestComplete PROPERTY TIMEOUT 5400)
  set_property(TEST SSNP155SheetFormingTestComplete PROPERTY LABELS "stress;heavy")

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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME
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
  mfem_mgis_add_test(NAME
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
    mfem_mgis_add_test(NAME
             RigidBodyUnilateralContactCurvatureTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 2
                     ./RigidBodyUnilateralContactCurvatureTest
                     ${RigidBodyUnilateralContactCurvatureTestParameters}
                     "--parallel" "1" "--linearsolver" "3")
    set_tests_properties(RigidBodyUnilateralContactCurvatureTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    # RigidBodyUnilateralContactCurvatureTestLMP: parallel variant of
    # RigidBodyUnilateralContactCurvatureTestLM.
    mfem_mgis_add_test(NAME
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME RigidBodyFactoryTest
           COMMAND ./RigidBodyFactoryTest
                   ${RigidBodyFactoryTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST RigidBodyFactoryTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME RigidBodyFactoryTestP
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
      "${MFEM_MGIS_TESTS_DIR}/mesh/cube2d.msh"
      "--mesh3d"
      "${MFEM_MGIS_TESTS_DIR}/mesh/cube.mesh")
  mfem_mgis_add_test(NAME MeshRigidBodyTest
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME MeshRigidBodyContactTest
           COMMAND ./MeshRigidBodyContactTest
                   ${MeshRigidBodyContactTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST MeshRigidBodyContactTest
               PROPERTY DEPENDS BehaviourTest)
  # MeshRigidBodyContactTestLM: same test, with the multi-point constraints
  # enforced by Lagrange multipliers.
  mfem_mgis_add_test(NAME MeshRigidBodyContactTestLM
           COMMAND ./MeshRigidBodyContactTest
                   ${MeshRigidBodyContactTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--nonlinear-solver" "ConstrainedNewton"
                   "--constraint-strategy" "LagrangeMultipliers")
  set_property(TEST MeshRigidBodyContactTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME MeshRigidBodyContactTestP
             COMMAND mpirun -n 2 ./MeshRigidBodyContactTest
                     ${MeshRigidBodyContactTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST MeshRigidBodyContactTestP
                 PROPERTY DEPENDS BehaviourTest)
    mfem_mgis_add_test(NAME MeshRigidBodyContactTestLMP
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
  mfem_mgis_add_test(NAME RigidBodySignedDistanceTest
           COMMAND ./RigidBodySignedDistanceTest)

  # MeshRigidBodyCurvedFacetsTest executable: checks the distance, the normal and
  # the Hessian of the bodies described by a mesh of second order, in several units
  # and for several representations of the nodes.
  add_test_executable(MeshRigidBodyCurvedFacetsTest)
  mfem_mgis_add_test(NAME MeshRigidBodyCurvedFacetsTest
           COMMAND ./MeshRigidBodyCurvedFacetsTest)

  # MeshRigidBodyActiveSetTest executable: checks the convergence of the
  # unilateral contact on bodies described by a mesh whose edges and corners
  # matter: wedge, punch aligned with nodes, cylindrical die made of facets.
  add_test_executable(MeshRigidBodyActiveSetTest)
  set(MeshRigidBodyActiveSetTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME MeshRigidBodyActiveSetTest
           COMMAND ./MeshRigidBodyActiveSetTest
                   ${MeshRigidBodyActiveSetTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST MeshRigidBodyActiveSetTest
               PROPERTY DEPENDS BehaviourTest)
  # MeshRigidBodyActiveSetTestLM: same test, with the contact enforced by
  # Lagrange multipliers.
  mfem_mgis_add_test(NAME MeshRigidBodyActiveSetTestLM
           COMMAND ./MeshRigidBodyActiveSetTest
                   ${MeshRigidBodyActiveSetTestParameters}
                   "--parallel" "0" "--linearsolver" "2"
                   "--constraint-strategy" "LagrangeMultipliers")
  set_property(TEST MeshRigidBodyActiveSetTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME MeshRigidBodyActiveSetTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./MeshRigidBodyActiveSetTest
                     ${MeshRigidBodyActiveSetTestParameters}
                     "--parallel" "1" "--linearsolver" "3")
    set_tests_properties(MeshRigidBodyActiveSetTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    # MeshRigidBodyActiveSetTestLMP: parallel variant of
    # MeshRigidBodyActiveSetTestLM.
    mfem_mgis_add_test(NAME MeshRigidBodyActiveSetTestLMP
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
      "${MFEM_MGIS_TESTS_DIR}/mechanics/hertz2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME RigidBodyUnilateralContactHertzTest
           COMMAND ./RigidBodyUnilateralContactHertzTest
                   ${RigidBodyUnilateralContactHertzTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_tests_properties(RigidBodyUnilateralContactHertzTest
                       PROPERTIES DEPENDS BehaviourTest
                                  TIMEOUT ${HertzTestTimeout})
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME RigidBodyUnilateralContactHertzTestP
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
  mfem_mgis_add_test(NAME RigidBodyUnilateralContactHertzTestLM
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME RigidBodyUnilateralContactHertzTest3D
           COMMAND ./RigidBodyUnilateralContactHertzTest3D
                   ${RigidBodyUnilateralContactHertzTest3DParameters}
                   "--parallel" "0" "--linearsolver" "1")
  set_tests_properties(RigidBodyUnilateralContactHertzTest3D
                       PROPERTIES DEPENDS BehaviourTest
                                  TIMEOUT ${HertzTestTimeout})
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME RigidBodyUnilateralContactHertzTest3DP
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
  mfem_mgis_add_test(NAME RigidBodyUnilateralContactHertzTest3DLM
           COMMAND ./RigidBodyUnilateralContactHertzTest3D
                   ${RigidBodyUnilateralContactHertzTest3DParameters}
                   "--parallel" "0" "--linearsolver" "2" "--constraint-strategy"
                   "LagrangeMultipliers")
  # 111.8 s on the reference machine: heavy category
  set_tests_properties(RigidBodyUnilateralContactHertzTest3DLM
                       PROPERTIES DEPENDS BehaviourTest
                                  TIMEOUT ${HertzTestTimeout} LABELS heavy)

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
  mfem_mgis_add_test(NAME RepeatedResolutionFrictionTest
           COMMAND ./RepeatedResolutionFrictionTest
                   ${RepeatedResolutionFrictionTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST RepeatedResolutionFrictionTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME RepeatedResolutionFrictionTestP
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
  mfem_mgis_add_test(NAME PredictionFrictionTest
           COMMAND ./PredictionFrictionTest
                   ${PredictionFrictionTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST PredictionFrictionTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME PredictionFrictionTestP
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
  mfem_mgis_add_test(NAME ContactFrictionExtraRowsTest
           COMMAND ./ContactFrictionExtraRowsTest
                   ${ContactFrictionExtraRowsTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST ContactFrictionExtraRowsTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME ContactFrictionExtraRowsTestP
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
    mfem_mgis_add_test(NAME ContactFrictionExtraRowsTestP3
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./ContactFrictionExtraRowsTest
                     ${ContactFrictionExtraRowsTestParameters} "--parallel" "1"
                     "--linearsolver" "6")
    set_property(TEST ContactFrictionExtraRowsTestP3 PROPERTY DEPENDS
                            BehaviourTest)
  endif(MFEM_USE_MPI)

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
  mfem_mgis_add_test(NAME UnilateralRevertSubSteppingTest
           COMMAND ./UnilateralRevertSubSteppingTest
                   ${UnilateralRevertSubSteppingTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST UnilateralRevertSubSteppingTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME UnilateralRevertSubSteppingTestP
             COMMAND mpirun -n 2 ./UnilateralRevertSubSteppingTest
                     ${UnilateralRevertSubSteppingTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST UnilateralRevertSubSteppingTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

endif(MFEM_MGIS_HAVE_TFEL)

# Coverage subset: the selected fast mechanics tests (light category; the heavy
# contact benchmarks are excluded). Only the tests that were actually registered
# are labelled: some of the picks are conditional on MFEM_USE_MPI,
# MFEM_USE_MUMPS or the TFEL tests, so the selection is intersected with the
# tests recorded for this directory. This keeps set_property(TEST ...) away from
# tests that do not exist.
set(_mfem_mgis_mech_cov
  InteriorPointFrictionTest
  InteriorPointContactTest
  InteriorPointContactRowsTest
  InteriorPointContactResolutionTest
  InteriorPointContactExtendedTest
  InteriorPointContactParallelTestP
  InteriorPointContactComparisonTest
  InteriorPointContactComparisonTestP
  RigidBodyUnilateralContactInteriorPointContactTest
  AxisymmetricalCalculationsTest
  ParallelAxisymmetricalCalculationsTest
  RigidBodyFactoryTest
  RigidBodyFactoryTestP
  RigidBodySignedDistanceTest
  MeshRigidBodyTest
  MeshRigidBodyCurvedFacetsTest
  RigidBodyFrictionModelTest
  RigidBodyFrictionModelTestP
  UniaxialTensileTest-OrthotropicElasticity
  UniaxialTensileTest-OrthotropicElasticityP
  ImposedPressureTest-IsotropicLinearElasticity
  ImposedPressureTest-IsotropicLinearElasticityP
  ImposedPressureFiniteStrainTest
  ImposedPressureFiniteStrainTestP)
get_directory_property(_mfem_mgis_cov_tests MFEM_MGIS_COV_CANDIDATES)
foreach(_mfem_mgis_t IN LISTS _mfem_mgis_mech_cov)
  list(FIND _mfem_mgis_cov_tests "${_mfem_mgis_t}" _mfem_mgis_idx)
  if(_mfem_mgis_idx GREATER -1)
    set_property(TEST "${_mfem_mgis_t}" APPEND PROPERTY LABELS coverage)
  endif()
endforeach()
