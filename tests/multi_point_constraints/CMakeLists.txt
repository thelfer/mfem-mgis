# multi_point_constraints theme tests.
# Registered by tests/CMakeLists.txt through add_subdirectory. The shared
# helper functions (add_test_executable, add_simple_test, ...), the
# MFEM_MGIS_TESTS_DIR and MPIRUN_OVERSUBSCRIBE variables and the
# BehaviourTest library are defined in the parent tests/CMakeLists.txt.

if(MFEM_MGIS_HAVE_TFEL)

  # NormalConstraintsTest executable: checks the multi-point constraints built
  # from the normals of the boundaries. With three processes, some nodes of the
  # boundaries belong to a process which has no element of these boundaries.
  add_test_executable(NormalConstraintsTest)
  set(NormalConstraintsTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME NormalConstraintsTest
           COMMAND ./NormalConstraintsTest ${NormalConstraintsTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST NormalConstraintsTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    # --oversubscribe: the continuous integration runners have two processor
    # cores and Open MPI 5 counts them by default, hence two slots only,
    # whereas the test requires three processes. The runners have four
    # hardware threads, so the three processes do run concurrently.
    mfem_mgis_add_test(NAME NormalConstraintsTestP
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
      "${MFEM_MGIS_TESTS_DIR}/multi_point_constraints/trapezoid.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity
      "--reference-file"
      "${MFEM_MGIS_TESTS_DIR}/references/ConstrainedSlidingTest.ref")
  mfem_mgis_add_test(NAME ConstrainedSlidingTest
           COMMAND ./ConstrainedSlidingTest ${ConstrainedSlidingTestParameters}
                   "--reference-lambda-file"
                   "${MFEM_MGIS_TESTS_DIR}/references/ConstrainedSlidingTest-lambda.ref"
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST ConstrainedSlidingTest PROPERTY DEPENDS BehaviourTest)
  # ConstrainedSlidingTestLM: same problem as ConstrainedSlidingTest, with
  # the multi-point constraints enforced by Lagrange multipliers. The coupled
  # KKT system is indefinite, hence the direct UMFPack solver is used.
  mfem_mgis_add_test(NAME ConstrainedSlidingTestLM
           COMMAND ./ConstrainedSlidingTest ${ConstrainedSlidingTestParameters}
                   "--reference-lambda-file"
                   "${MFEM_MGIS_TESTS_DIR}/references/ConstrainedSlidingTest-lambda.ref"
                   "--parallel" "0" "--linearsolver" "2" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST ConstrainedSlidingTestLM PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME ConstrainedSlidingTestP
             COMMAND mpirun -n 2 ./ConstrainedSlidingTest
                     ${ConstrainedSlidingTestParameters} "--parallel" "1"
                     "--linearsolver" "3")
    set_property(TEST ConstrainedSlidingTestP PROPERTY DEPENDS BehaviourTest)
    # ConstrainedSlidingTestLMP: parallel variant of ConstrainedSlidingTestLM,
    # with the multi-point constraints enforced by Lagrange multipliers. The
    # reference-lambda-file is omitted: in parallel computations the multipliers
    # are processor-local and cannot be compared against the sequential
    # reference; multiplier accuracy is checked by the sequential test.
    mfem_mgis_add_test(NAME ConstrainedSlidingTestLMP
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
      "${MFEM_MGIS_TESTS_DIR}/multi_point_constraints/trapezoid.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      SaintVenantKirchhoffElasticityV2
      "--reference-file"
      "${MFEM_MGIS_TESTS_DIR}/references/ConstrainedSlidingTest.ref")
  mfem_mgis_add_test(NAME ImposedNormalDisplacementTest
           COMMAND ./ImposedNormalDisplacementTest
                   ${ImposedNormalDisplacementTestParameters} "--parallel"
                   "0" "--linearsolver" "2")
  set_property(TEST ImposedNormalDisplacementTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME ImposedNormalDisplacementTestP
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
  mfem_mgis_add_test(NAME ImposedNormalDisplacementEvolutionTest
           COMMAND ./ImposedNormalDisplacementEvolutionTest "--library"
                   "$<TARGET_FILE:BehaviourTest>" "--behaviour"
                   IsotropicLinearElasticity "--parallel" "0" "--linearsolver"
                   "2")
  set_property(TEST ImposedNormalDisplacementEvolutionTest
               PROPERTY DEPENDS BehaviourTest)
  # ImposedNormalDisplacementEvolutionTestLM: same test as
  # ImposedNormalDisplacementEvolutionTest, with the multi-point constraints
  # enforced by Lagrange multipliers.
  mfem_mgis_add_test(NAME ImposedNormalDisplacementEvolutionTestLM
           COMMAND ./ImposedNormalDisplacementEvolutionTest "--library"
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
    mfem_mgis_add_test(NAME ImposedNormalDisplacementEvolutionTestLMP
             COMMAND mpirun -n 2 ./ImposedNormalDisplacementEvolutionTest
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
  mfem_mgis_add_test(NAME ImposedNormalDisplacement3DTest
           COMMAND ./ImposedNormalDisplacement3DTest "--mesh"
                   "${MFEM_MGIS_TESTS_DIR}/multi_point_constraints/cube3d.msh" "--library"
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
  mfem_mgis_add_test(NAME ImposedNormalDisplacementUniaxialTensile2DTest
           COMMAND ./ImposedNormalDisplacementUniaxialTensile2DTest "--mesh"
                   "${MFEM_MGIS_TESTS_DIR}/multi_point_constraints/uniaxial2d.msh" "--library"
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
  mfem_mgis_add_test(NAME ImposedNormalDisplacementUniaxialTensile3DTest
           COMMAND ./ImposedNormalDisplacementUniaxialTensile3DTest "--mesh"
                   "${MFEM_MGIS_TESTS_DIR}/multi_point_constraints/uniaxial3d.msh" "--library"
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
      "${MFEM_MGIS_TESTS_DIR}/multi_point_constraints/uniform2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME UniformNormalDisplacementTest
           COMMAND ./UniformNormalDisplacementTest
                   ${UniformNormalDisplacementTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST UniformNormalDisplacementTest
               PROPERTY DEPENDS BehaviourTest)
  # UniformNormalDisplacementTestLM: same test as
  # UniformNormalDisplacementTest, with the multi-point constraints enforced
  # by Lagrange multipliers.
  mfem_mgis_add_test(NAME UniformNormalDisplacementTestLM
           COMMAND ./UniformNormalDisplacementTest
                   ${UniformNormalDisplacementTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST UniformNormalDisplacementTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME UniformNormalDisplacementTestP
             COMMAND mpirun -n 2 ./UniformNormalDisplacementTest
                     ${UniformNormalDisplacementTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST UniformNormalDisplacementTestP
                 PROPERTY DEPENDS BehaviourTest)
    # UniformNormalDisplacementTestLMP: the uniform normal displacement ties
    # degrees of freedom of both processes: the tie is enforced by a tie row
    # with global columns, assembled as an off-diagonal entry of the coupled
    # KKT system, see issue #572
    mfem_mgis_add_test(NAME UniformNormalDisplacementTestLMP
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
      "${MFEM_MGIS_TESTS_DIR}/multi_point_constraints/uniform2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME GlobalRowsTest
           COMMAND ./GlobalRowsTest ${GlobalRowsTestParameters} "--parallel"
                   "0" "--linearsolver" "2" "--nonlinear-solver"
                   "ConstrainedNewton")
  set_property(TEST GlobalRowsTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    # GlobalRowsTestP: same test as GlobalRowsTest on two processes: the
    # global row spans the two processes and its remote part is carried by
    # the parallel multiplier matrix
    mfem_mgis_add_test(NAME GlobalRowsTestP
             COMMAND mpirun -n 2 ./GlobalRowsTest ${GlobalRowsTestParameters}
                     "--parallel" "1" "--linearsolver" "3" "--nonlinear-solver"
                     "ConstrainedNewton")
    set_property(TEST GlobalRowsTestP PROPERTY DEPENDS BehaviourTest)
    # GlobalRowsTestP3 and GlobalRowsTestP4: the same test on three and four
    # processes, see issue #572. The oversubscription is required because the
    # continuous integration runners provide only two slots, see
    # MPIRUN_OVERSUBSCRIBE
    mfem_mgis_add_test(NAME GlobalRowsTestP3
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3 ./GlobalRowsTest
                     ${GlobalRowsTestParameters} "--parallel" "1" "--linearsolver"
                     "3" "--nonlinear-solver" "ConstrainedNewton")
    set_property(TEST GlobalRowsTestP3 PROPERTY DEPENDS BehaviourTest)
    mfem_mgis_add_test(NAME GlobalRowsTestP4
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
      "${MFEM_MGIS_TESTS_DIR}/multi_point_constraints/uniform2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME ConstraintLocalityTestP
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
      "${MFEM_MGIS_TESTS_DIR}/multi_point_constraints/uniform2d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME GlobalRowsGuardsTest
           COMMAND ./GlobalRowsGuardsTest ${GlobalRowsGuardsTestParameters}
                   "--parallel" "0" "--linearsolver" "2" "--nonlinear-solver"
                   "ConstrainedNewton")
  set_property(TEST GlobalRowsGuardsTest PROPERTY DEPENDS BehaviourTest)

  # UniformNormalDisplacement3DTest executable: three dimensional check of the
  # uniform normal displacement constraint.
  add_test_executable(UniformNormalDisplacement3DTest)
  set(UniformNormalDisplacement3DTestParameters
      "--mesh"
      "${MFEM_MGIS_TESTS_DIR}/multi_point_constraints/uniform3d.msh"
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME UniformNormalDisplacement3DTest
           COMMAND ./UniformNormalDisplacement3DTest
                   ${UniformNormalDisplacement3DTestParameters} "--parallel"
                   "0" "--linearsolver" "2")
  set_property(TEST UniformNormalDisplacement3DTest
               PROPERTY DEPENDS BehaviourTest)
  # UniformNormalDisplacement3DTestLM: same test as
  # UniformNormalDisplacement3DTest, with the multi-point constraints enforced
  # by Lagrange multipliers.
  mfem_mgis_add_test(NAME UniformNormalDisplacement3DTestLM
           COMMAND ./UniformNormalDisplacement3DTest
                   ${UniformNormalDisplacement3DTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST UniformNormalDisplacement3DTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME UniformNormalDisplacement3DTestP
             COMMAND mpirun -n 2 ./UniformNormalDisplacement3DTest
                     ${UniformNormalDisplacement3DTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST UniformNormalDisplacement3DTestP
                 PROPERTY DEPENDS BehaviourTest)
    # UniformNormalDisplacement3DTestLMP: the uniform normal displacement ties
    # degrees of freedom of both processes: the tie is enforced by a tie row
    # with global columns, assembled as an off-diagonal entry of the coupled
    # KKT system, see issue #572
    mfem_mgis_add_test(NAME UniformNormalDisplacement3DTestLMP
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME FractureSurfaceTest
           COMMAND ./FractureSurfaceTest
                   ${FractureSurfaceTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST FractureSurfaceTest
               PROPERTY DEPENDS BehaviourTest)
  # FractureSurfaceTestLM: same test as FractureSurfaceTest, with the
  # multi-point constraints enforced by Lagrange multipliers. The unilateral
  # constraints are handled by the same active-set method.
  mfem_mgis_add_test(NAME FractureSurfaceTestLM
           COMMAND ./FractureSurfaceTest ${FractureSurfaceTestParameters}
                   "--parallel" "0" "--linearsolver" "2" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST FractureSurfaceTestLM PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME FractureSurfaceTestP
             COMMAND mpirun -n 2 ./FractureSurfaceTest
                     ${FractureSurfaceTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST FractureSurfaceTestP
                 PROPERTY DEPENDS BehaviourTest)
    # FractureSurfaceTestLMP: parallel variant of FractureSurfaceTestLM, with
    # the multi-point constraints enforced by Lagrange multipliers.
    mfem_mgis_add_test(NAME FractureSurfaceTestLMP
             COMMAND mpirun -n 2 ./FractureSurfaceTest
                     ${FractureSurfaceTestParameters} "--parallel"
                     "1" "--linearsolver" "3" "--nonlinear-solver" "ConstrainedNewton" "--constraint-strategy"
                     "LagrangeMultipliers")
    set_property(TEST FractureSurfaceTestLMP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # FractureSurfaceActiveSetTest executable: checks that the nodes of the
  # fracture surface are released when the surface opens, and that the results
  # do not depend on the previous time steps.
  add_test_executable(FractureSurfaceActiveSetTest)
  set(FractureSurfaceActiveSetTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME FractureSurfaceActiveSetTest
           COMMAND ./FractureSurfaceActiveSetTest
                   ${FractureSurfaceActiveSetTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST FractureSurfaceActiveSetTest
               PROPERTY DEPENDS BehaviourTest)
  # FractureSurfaceActiveSetTestLM: same test, with the multi-point
  # constraints enforced by Lagrange multipliers.
  mfem_mgis_add_test(NAME FractureSurfaceActiveSetTestLM
           COMMAND ./FractureSurfaceActiveSetTest
                   ${FractureSurfaceActiveSetTestParameters} "--parallel" "0"
                   "--linearsolver" "2" "--constraint-strategy"
                   "LagrangeMultipliers")
  set_property(TEST FractureSurfaceActiveSetTestLM
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME FractureSurfaceActiveSetTestP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3 ./FractureSurfaceActiveSetTest
                     ${FractureSurfaceActiveSetTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_tests_properties(FractureSurfaceActiveSetTestP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    # FractureSurfaceActiveSetTestLMP: parallel variant of
    # FractureSurfaceActiveSetTestLM.
    mfem_mgis_add_test(NAME FractureSurfaceActiveSetTestLMP
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 3
                     ./FractureSurfaceActiveSetTest
                     ${FractureSurfaceActiveSetTestParameters}
                     "--parallel" "1" "--linearsolver" "3"
                     "--constraint-strategy" "LagrangeMultipliers")
    set_tests_properties(FractureSurfaceActiveSetTestLMP
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
  endif(MFEM_USE_MPI)

  # NonZeroDirichletWithConstraintTest executable: checks that the constrained
  # Newton solver preserves the values of non zero Dirichlet boundary conditions
  # in presence of multi-point constraints, by comparing the displacement field
  # of a plate pulled vertically on its top edge, whose bottom edge is
  # constrained by a Lagrange multiplier constraint, with the analytical
  # solution of the associated uniaxial stress state.
  add_test_executable(NonZeroDirichletWithConstraintTest)
  set(NonZeroDirichletWithConstraintTestParameters
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME NonZeroDirichletWithConstraintTest
           COMMAND ./NonZeroDirichletWithConstraintTest
                   ${NonZeroDirichletWithConstraintTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST NonZeroDirichletWithConstraintTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    # NonZeroDirichletWithConstraintTestP: parallel variant.
    mfem_mgis_add_test(NAME NonZeroDirichletWithConstraintTestP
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
  mfem_mgis_add_test(NAME HybridConstraintStrategyTest
           COMMAND ./HybridConstraintStrategyTest "--library"
                   "$<TARGET_FILE:BehaviourTest>" "--behaviour"
                   IsotropicLinearElasticity "--parallel" "0" "--linearsolver"
                   "2")
  set_property(TEST HybridConstraintStrategyTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    # HybridConstraintStrategyTestP: parallel variant. The enforcement
    # strategies are hardcoded in the test, hence no --constraint-strategy
    # option is passed.
    mfem_mgis_add_test(NAME HybridConstraintStrategyTestP
             COMMAND mpirun -n 2 ./HybridConstraintStrategyTest "--library"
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME StrategyParameterTest
           COMMAND ./StrategyParameterTest
                   ${StrategyParameterTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST StrategyParameterTest PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME StrategyParameterTestP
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME BoundaryConditionDisjointnessTest
           COMMAND ./BoundaryConditionDisjointnessTest
                   ${BoundaryConditionDisjointnessTestParameters} "--parallel"
                   "0" "--linearsolver" "2")
  set_property(TEST BoundaryConditionDisjointnessTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME BoundaryConditionDisjointnessTestP
             COMMAND mpirun -n 2 ./BoundaryConditionDisjointnessTest
                     ${BoundaryConditionDisjointnessTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST BoundaryConditionDisjointnessTestP
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # LagrangeMultipliersStrategyTest executable: checks the constraints
  # enforced by Lagrange multipliers with an iterative linear solver, with a
  # loose tolerance for a contact which moves slightly at each time step, and
  # with stiffnesses which are very different or which change between two time
  # steps.
  add_test_executable(LagrangeMultipliersStrategyTest)
  mfem_mgis_add_test(NAME LagrangeMultipliersStrategyTest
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
  mfem_mgis_add_test(NAME SmallMeshConstraintTest
           COMMAND ./SmallMeshConstraintTest "--library"
                   "$<TARGET_FILE:BehaviourTest>" "--behaviour"
                   IsotropicLinearElasticity "--parallel" "0")
  set_property(TEST SmallMeshConstraintTest PROPERTY DEPENDS BehaviourTest)

  # UniformNormalDisplacementConstraintTest executable: checks the uniform
  # normal displacement constraint when it carries non uniform forces. With
  # three processes, some processes have no node on the constrained boundaries.
  add_test_executable(UniformNormalDisplacementConstraintTest)
  set(UniformNormalDisplacementConstraintTestParameters "--library"
      "$<TARGET_FILE:BehaviourTest>" "--behaviour" IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME UniformNormalDisplacementConstraintTest
           COMMAND ./UniformNormalDisplacementConstraintTest
                   ${UniformNormalDisplacementConstraintTestParameters}
                   "--parallel" "0" "--linearsolver" "2")
  set_property(TEST UniformNormalDisplacementConstraintTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME UniformNormalDisplacementConstraintTestP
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
      "--library"
      "$<TARGET_FILE:BehaviourTest>"
      "--behaviour"
      IsotropicLinearElasticity)
  mfem_mgis_add_test(NAME PredictionWithConstraintsTest
           COMMAND ./PredictionWithConstraintsTest
                   ${PredictionWithConstraintsTestParameters} "--parallel" "0"
                   "--linearsolver" "2")
  set_property(TEST PredictionWithConstraintsTest
               PROPERTY DEPENDS BehaviourTest)
  if(MFEM_USE_MPI)
    mfem_mgis_add_test(NAME PredictionWithConstraintsTestP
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
    mfem_mgis_add_test(NAME PredictionWithConstraintsTestP4
             COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n 4
                     ./PredictionWithConstraintsTest
                     ${PredictionWithConstraintsTestParameters} "--parallel"
                     "1" "--linearsolver" "3")
    set_property(TEST PredictionWithConstraintsTestP4
                 PROPERTY DEPENDS BehaviourTest)
  endif(MFEM_USE_MPI)

  # ConstraintNonRegressionTest executable: non-regression tests of the
  # enforcement of the constraints, of the prediction and of the convergence
  # criteria. Three processes are needed to have a process which owns no
  # multiplier row. A timeout is given since most of the defects covered by
  # this test block the parallel computations
  if(MFEM_USE_SUITESPARSE)
    add_test_executable(ConstraintNonRegressionTest)
    mfem_mgis_add_test(NAME ConstraintNonRegressionTest
             COMMAND ./ConstraintNonRegressionTest "--library"
                     "$<TARGET_FILE:BehaviourTest>" "--parallel" "0")
    set_tests_properties(ConstraintNonRegressionTest
                         PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
    if((MFEM_USE_MPI) AND (MFEM_USE_MUMPS))
      foreach(n RANGE 1 4)
        mfem_mgis_add_test(NAME ConstraintNonRegressionTestP${n}
                 COMMAND mpirun ${MPIRUN_OVERSUBSCRIBE} -n ${n}
                         ./ConstraintNonRegressionTest "--library"
                         "$<TARGET_FILE:BehaviourTest>" "--parallel" "1")
        set_tests_properties(ConstraintNonRegressionTestP${n}
                             PROPERTIES DEPENDS BehaviourTest TIMEOUT 300)
      endforeach()
    endif()
  endif()

endif(MFEM_MGIS_HAVE_TFEL)

# Every test registered in this theme is part of the coverage subset: label all
# the tests recorded while processing this directory. Only tests that were
# actually registered are labelled, so this is safe whether or not
# MFEM_MGIS_HAVE_TFEL is on, and it covers tests added in the future.
get_directory_property(_mfem_mgis_cov_tests MFEM_MGIS_COV_CANDIDATES)
foreach(_mfem_mgis_t IN LISTS _mfem_mgis_cov_tests)
  set_property(TEST "${_mfem_mgis_t}" APPEND PROPERTY LABELS coverage)
endforeach()
