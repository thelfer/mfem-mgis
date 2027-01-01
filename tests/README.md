The sources of the tests are sorted in subdirectories, one per category
of this document: ``mechanics``, ``multi_point_constraints``,
``heat_transfer``, ``micromorphic_damage``, ``point_wise_models`` and
``unit_tests``. Each mesh file lies in the directory of the tests which
use it, except the meshes shared by several categories, which live in
``mesh``. The MFront behaviours live in ``mfront``, the reference files
in ``references`` and the test headers shared by several categories in
``include/MFEMMGIS/UnitTesting``.

Mechanics
=========

- `UniaxialTensileTest`: a simple test on a unit cube to test various
  behaviours:
  - an orthotropic elastic behaviour,
  - a simple isotropic behaviour,
  - one of the Mazars damage behaviours,
  - the Saint-Venant-Kirchhoff hyperelastic behaviour
  The results are compared to reference results
- `ImposedPressureTest`: a simple test to check that the imposed
  pressure boundary condition works as expected.
- `ImposedPressureTest2`: this test checks that the prediction of the
  solution gives the exact solution for a linear elastic material submitted
  to an external pressure.
	   
- `RigidBodyUnilateralContactTest`: this test checks the unilateral
  contact of the top boundary of a unit square in the hypothesis of
  plane strain on a flat rigid punch described by the implicit surface
  `f(x, y, t) = 1 + g0 - v t - y`, descending with a constant speed. The
  normal displacement is constrained on the left and bottom boundaries.
  Before the contact the constraint is inactive and the solution vanishes;
  once the punch has reached the top boundary the contact is active, the
  normal displacement on the top boundary is equal to the gap and the
  recovered Lagrange multipliers are positive.
  The solution is compared with the analytical solutions of the associated
  linear elasticity problems.
- `RigidBodyUnilateralContactActiveSetTest`: this test moves a rigid body
  closer to a unit square, and then away from it. It checks that the nodes in
  traction are released and that the results do not depend on the previous
  time steps, for a flat punch, a cylinder and a plane in contact with a
  corner of the square. It also checks a side which does not face the rigid
  body and a surface which is not defined everywhere.
- `RigidBodyUnilateralContactMotionTest`: this test checks the unilateral
  contact with a rigid body carrying a prescribed motion. The kinematics of
  the moving bodies is first checked against hand-made values. A flat rigid
  punch, modelled by a line translating downward, descends on the top
  boundary of a unit square and the solution is compared with the
  analytical solution. A circle translating downward indents the top
  boundary: the nodal contact forces are positive, the nodes do not
  penetrate the body at their deformed position, which is guaranteed by
  default, where the gap is measured at the deformed position, and the
  small strain solution differs from the default one. The motion can also
  be added after the constraint has been added to the problem: the flat
  punch of the first test is run again with the motion added afterwards
  and the contact normal is refreshed, so that the solution still matches
  the analytical solution.
- `RigidBodyFactoryTest`: this test checks the rigid body infrastructure:
  the `RigidBodyFactory` builds the six registered bodies from parameters
  and refuses the unknown names and the invalid parameters; a rigid body
  built by a time-independent implicit surface accepts a rigid-body motion,
  while a time-dependent one refuses it; the type-erased handle shares the
  body; a rigid body can be registered at the mesh discretization level
  with `addRigidBody` and retrieved with `getRigidBody`; finally the
  unilateral contact constraint is built by the `ConstraintFactory` from a
  `Body` parameter, which is either a factory argument or the name of a
  rigid body registered in the mesh discretization.
- `RigidBodyUnilateralContactHertzTest`: this test checks the unilateral
  contact of a rigid circular indenter descending with a constant speed, on
  the top boundary of an elastic block in the hypothesis of plane strain,
  against the analytical Hertz solutions. The indenter is defined in two
  ways and the checks are run for every variant: a `CircleRigidBody2D`
  built by the `RigidBodyFactory`, the descent being provided by the
  `Motion` parameter of the body, and a `GeneralRigidBody2D` built by the
  implicit surface of the indenter, the descent being encoded in the time
  dependence of the surface. Exploiting the mirror symmetry about the
  indenter axis, only the half-domain is modelled. The indentation is
  prescribed through the motion of the indenter. The contact half-width is
  fitted from the squared nodal contact forces and the total contact force,
  recovered from the Lagrange multipliers of the active rows and doubled to
  account for the symmetry, and the vertical displacement of the contacted
  nodes are compared with the analytical relations, with a 5% relative
  tolerance. In parallel computations, the displacement check is skipped and
  the force-based checks are run on the sums reduced over the processes.
- `RigidBodyUnilateralContactHertzTest3D`: the three dimensional counterpart
  of the previous test, with a spherical indenter pressing on the top face
  of an elastic block. The indenter is defined in the same two ways: a
  `SphereRigidBody3D` built by the `RigidBodyFactory` or a
  `GeneralRigidBody3D` built by the implicit surface of the indenter, and
  the checks are run for every variant. Exploiting the mirror symmetries
  about the indenter axis, only the quarter-domain is modelled. The total
  contact force, obtained by multiplying the force summed over the modeled
  quarter-domain by four, and the vertical displacement of the contacted
  nodes are checked against the analytical Hertz relations of the prescribed
  indentation depth, with a 5% relative tolerance. The main linear solver is
  iterative, because the direct solvers need too much memory for this mesh;
  the elimination linear solver is therefore set and the nonlinear tolerance
  is relaxed.
- `InteriorPointFrictionTest`: tests of the interior point resolution of
  the Coulomb friction law (issue #599, scope 1): the configuration of the
  barrier law of the ball section of the cone (tangential dimension, active
  nodes, barrier parameter, schedule), its independence of the system of
  units, the primal-dual linearization and the rejections.
- `InteriorPointContactTest`: tests of the Mehrotra predictor-corrector
  driver and of the cone helpers on manufactured states: the stopping test
  blocks, the Jordan product, the cone determinant and the step bound to
  the cone, the tangential norm.
- `InteriorPointContactRowsTest`: tests of the interior point contact rows
  in two and three dimensions: the normal rows, the tangent rows scaled by
  the friction coefficient, the gap-driven kinematic term with the slip
  projected on the tangent basis, and the invalid sizes.
- `InteriorPointContactExtendedTest`: tests of the extended sparse coupled
  system of the paper: its assembly, its parallel partition and the
  parallel assembly of the extended blocks.
- `InteriorPointContactResolutionTest`: tests of the resolution driver on
  manufactured states: the mapping back of the SOCCP forces, the structures
  which are only held by the contact, the units and the failures.
- `InteriorPointContactParallelTestP`: the two-process agreement of the
  parallel extended model with the sequential solution.
- `RigidBodyUnilateralContactInteriorPointContactTest`: the constraint
  dispatch of the full contact-friction interior point resolution (a block
  pressed and sheared on a rigid plane), against the augmented Lagrangian
  reference of the same problem.
- `InteriorPointContactComparisonTest`: comparison of the full
  contact-friction interior point resolution to the augmented Lagrangian
  law, for several units, bodies and boundary conditions (sequential and
  three processes).
- `ContactFrictionExtraRowsTest`: the remote-column numbering regression of
  the extra rows path with the interior point friction unknowns
  (sequential, two and three processes): a frictional contact block tied
  through a global row owned by the second process.

Multi-point constraints
=======================

- `NormalConstraintsTest`: this test checks the constraints built from the
  normals of the boundaries of a rotated cube, when the boundaries share
  edges, when they are not sorted and when a flat face is split into two
  boundaries. Hexahedra and tetrahedra, small and large meshes are used. It
  also checks that a constraint can be added after the first time step.
- `ConstrainedSlidingTest`: this test reproduces the linear elasticity
  problem solved by MFEM Example 28 with multi-point constraints: a
  trapezoid is pushed into a rigid notch, the normal displacement being
  constrained on the bottom and on the left boundaries, while the
  tangential displacement is free. The solution is compared with a
  reference solution obtained by solving the associated constrained
  linear system with a dense LU factorization of the full KKT system.
- `ImposedNormalDisplacementTest`: this test reproduces the problem
  solved by MFEM Example 28 with a non linear resolution: a finite
  strain Saint Venant Kirchhoff material and an incremental loading are
  used. The material parameters are such that the small strain limit
  coincides with the linear problem solved by MFEM Example 28, which
  allows to check the consistency between the non linear solution and
  the linear reference solution. The results of the full load resolution
  are exported to Paraview.
- `ImposedNormalDisplacementEvolutionTest`: this test checks that an
  evolving normal displacement imposed through a multi-point constraint
  is correctly enforced. An evolving normal displacement is imposed on
  the top boundary of a unit square, while the normal displacement is
  constrained on the bottom and left boundaries. The solution is compared
  with the analytical solution of the associated linear elasticity
  problem.
- `ImposedNormalDisplacement3DTest`: this test checks the multi-point
  constraints in three dimensions. An evolving normal displacement is
  imposed on the top face of a unit cube, while the normal displacement
  is constrained on the bottom face and on the interior of the left and
  front faces. The solution is compared with the analytical solution of
  the associated linear elasticity problem.
- `ImposedNormalDisplacementUniaxialTensile2DTest`: this test reproduces
  a cyclic uniaxial tensile test on a unit square in the hypothesis of
  plane strain, with all the boundary conditions imposed through
  multi-point constraints. The axial displacement is imposed on the
  right boundary, while the normal displacement is constrained on the
  left and bottom boundaries. The solution is compared with the
  analytical solution of the associated linear elasticity problem.
- `ImposedNormalDisplacementUniaxialTensile3DTest`: this test reproduces
  a cyclic uniaxial tensile test on a unit cube, with all the boundary
  conditions imposed through multi-point constraints. The axial
  displacement is imposed on the right face, while the normal
  displacement is constrained on the left, front and bottom faces. The
  solution is compared with the analytical solution of the associated
  linear elasticity problem.
- `UniformNormalDisplacementTest`: this test checks the uniform normal
  displacement constraint, which states that all the normal
  displacements on the constrained boundaries are equal, the common
  value being unknown and resulting from the solution of the problem.
  The normal displacement is uniform on the top boundary of a unit
  square submitted to a uniform pressure, while the normal displacement
  is constrained on the bottom and left boundaries. The solution is
  compared with the analytical solution of the associated linear
  elasticity problem.
- `UniformNormalDisplacement3DTest`: this test checks the uniform normal
  displacement constraint in three dimensions. The normal displacement
  is uniform on the top face of a unit cube submitted to a uniform
  pressure, while the normal displacement is constrained on the bottom,
  front and left faces. The solution is compared with the analytical
  solution of the associated linear elasticity problem, and the common
  normal displacement is recovered with the
  `getUniformNormalDisplacement` method of the constraint.
- `FractureSurfaceTest`: this test checks the fracture surface
  constraint, i.e. the unilateral constraint which prescribes that the
  normal displacement on the right boundary of a unit square in the
  hypothesis of plane strain must not exceed an admissible maximal
  normal displacement, against the analytical solutions of the associated
  linear elasticity problems. With a zero admissible gap, the test checks
  both the inactive case (a compressive pressure imposed on the right
  boundary pushes it inward and the constraint is inactive) and the
  active case (a compressive pressure imposed on the top boundary pushes
  the right boundary outward through the Poisson effect and the
  constraint becomes active). Two additional load cases check the
  admissible maximal normal displacement set with the `addGap` method: a
  constant gap, for which the constraint is inactive as long as the
  Poisson effect remains below the gap and active otherwise, and a gap
  growing linearly with time, for which the right-hand side of the active
  rows is refreshed at the beginning of each time step. In all cases the
  Lagrange multipliers associated with the active rows are the positive
  nodal contact forces, divided by the scale factors of the rows.
- `FractureSurfaceActiveSetTest`: this test closes and opens a fracture
  surface several times, with a total or a partial contact. It checks that
  the nodes in traction are released and that the results do not depend on
  the previous time steps.
- `HybridConstraintStrategyTest`: this test mixes constraints enforced by
  elimination and constraints enforced by Lagrange multipliers on a unit
  square. The solutions are compared with the analytical solutions. In parallel
  computations, it checks that the constraints enforced by Lagrange
  multipliers are rejected.
- `BoundaryConditionDisjointnessTest`: this test checks that a degree of
  freedom involved in a multi-point constraint cannot be handled by another
  multi-point constraint or by an essential boundary condition. It also checks
  the accepted cases, e.g. a contact boundary adjacent to a clamped boundary.
- `LagrangeMultipliersStrategyTest`: this test checks the constraints enforced
  by Lagrange multipliers with an iterative linear solver, with a loose
  tolerance for a disc which slides slightly on a unit square at each time
  step, with a disc on a square whose lower part is much stiffer, with a disc
  on a square whose stiffness decreases between two time steps, and with a
  disc in contact with a node of a symmetry plane enforced by elimination. It
  also checks that redundant constraints are rejected and that very small
  elements are accepted.
- `SmallMeshConstraintTest`: this test is the regression test of the
  degeneracy check of the constraint rows, see the review of PR 546: a cube
  whose side is one micrometre, discretized with four elements per side, is
  compressed with the normal displacement being imposed on the top boundary,
  with both strategies, and a unit cube whose corner elements are a million
  times smaller than the others is compressed with the Lagrange multipliers
  strategy. The entries of the constraint rows are proportional to the area of
  the faces, hence they are compared to the norm of the row and not to an
  absolute threshold nor to the largest entry of the constraint matrix.
- `UniformNormalDisplacementConstraintTest`: this test checks the uniform
  normal displacement constraint when it carries non uniform forces, on
  two faces of a cube and in a spherical cavity. In parallel computations,
  some processes have no node on the constrained faces.
Heat transfer
=============

- `StationaryNonLinearHeatTransferTest`: a simple test checking that the
  stationary nonlinear heat transfer behaviour integrator works as
  exepected.

Micromorphic damage
===================

- `MicromorphicDamage2DTest`: this test compares the calculation make
  with the micromorphic with damage behaviour integrator a manufacturaed
  solution in 2D.
- `MicromorphicDamage2DTest2`: this test set describes the failure of a
  bar using an alternate minimization algorithm between a mechanical
  model and a model describing damage evolution in 2D.
- `MicromorphicDamage3DTest`: this test set describes the failure of a
  bar using an alternate minimization algorithm between a mechanical
  model and a model describing damage evolution in 2D. solution.

Point-wise models
=================

- The `PointWiseModelTest`: this test shows how to evaluate a simple
  model of shrinkage of Uranium dioxide under irradiation on a partial
  quadrature space

Unit tests
==========

- `PostProSubMesh`: This test provides some tests of ParaviewExportResults 
- `TwoLayerCube`: a periodic cube made of two elastic layers under an
  imposed macroscopic strain, compared to the analytical solution
- `ParallelReadMode`: This test checks that the reader can read
  correctly a splitted mesh.
- `PartialQuadratureSpaceTest`: This test provides some tests on
  partial quadrature spaces.
- `PartialQuadratureFunctionTest`: This test provides some tests on
  partial quadrature functions.
- `AssignValuesTest`: test the `assign_values` function, which copies the
  values of a partial quadrature function into another one, defined on
  the same mesh or on the same location of another mesh.
- `GridFunctionTest`: test the `update` function which projects a
  `GridFunction` on a partial quadrature function.
- `L2ProjectionTest`: test the `computeL2Projection` function which
  projects a partial quadrature function on a `GridFunction`.
- `ImplicitGradientRegularizationTest`: test the
  `computeImplicitGradientRegularization` which computes the implicit
  gradient regularization of a partial quadrature function.
- `MeshDiscretizationTest`: tests of the `MeshDiscretization` class.
- `FiniteElementDiscretizationTest`: tests of the
  `FiniteElementDiscretization` and `FiniteElementSpacesManager` classes.
- `FiniteElementSpaceOrderingTest`: this test checks that the results do not
  depend on the ordering of the degrees of freedom
  (`FiniteElementSpaceOrdering` parameter). A cube clamped on the face x = 0
  is loaded by a pressure on the face x = 1; the problem is solved with the
  degrees of freedom ordered by nodes and by vector dimension, and the
  thermodynamic forces at the integration points and the resultant force on
  the clamped face must be the same.
- `AddBehaviourIntegratorTest`: this test checks that the non throwing
  version of the `addBehaviourIntegrator` method reports errors in the
  execution context.
- `BehaviourIntegratorBaseTest`: this test checks that the behaviour
  integrators reject behaviours whose type, stress measure, symmetry or
  hypothesis are not the expected ones.
- `BehaviourIntegratorsSelectionTest`: test of the selection of the behaviour
  integrators used by the post-processings.
- `UseMultiMaterialNonLinearIntegratorTest`: this test checks that the
  `UseMultiMaterialNonLinearIntegrator` parameter of a non linear evolution
  problem is taken into account.
- `ReferenceThermodynamicForceAmplitudeTest`: tests of the
  ReferenceThermodynamicForceAmplitude parameter for behaviours declaring
  several thermodynamic forces.
- `MaterialQuantityProviderSearchTest`: this test checks the search of the
  behaviour integrator providing a gradient, a thermodynamic force or an
  internal state variable when several behaviour integrators are defined on
  the same material, and the export of the integration points results at
  nodes in this case.
- `StateManagerTest`: tests of the `StateManager` class.
- `PartialQuadratureSpaceTest2`: tests of the equivalence of partial
  quadrature spaces and of the `PartialQuadratureSpaceIdentifiersManager`
  class.
- `GridFunctionInterpolatorTest`: tests of the `GridFunctionInterpolator`
  class.
- `GridFunctionOnSubMeshTest`: this test checks that a grid function can only
  be built from partial quadrature functions defined on all the materials or
  on all the boundaries from a linear field defined on another mesh.
- `ConvergenceCriteriaTest`: tests of the ConvergenceCriteria parameter of
  the non linear solvers.
- `AdditionalConvergenceCriterionTest`: tests of the additional convergence
  criteria mechanisms.
- `ElementaryResidualConvergenceCriterionTest`: tests of the
  ElementaryResidualConvergenceCriterion class.
- `MaximumNumberOfTimeStepsTest`: this test checks the maximum number of time
  steps performed by a call to the `run` method of the `Simulation` class.
- `SubSteppingMessageTest`: this test checks that, when a time step fails and
  is cut, the message of the simulation describes the failed time step, not
  the sub-step which replaces it.
- `UnreliableResultsTest`: this test checks that a simulation whose time
  steps return unreliable results returns the `unreliableResults` status.
- `HypreBoomerAMGTest`: test of the system and elasticity BoomerAMG
  preconditioners built by the linear solver factory.
- `GeometryTest`: tests of the `makePointsOnCurve` function.
- `PointsSetCurveTest`: tests of the `PointsSetCurvesWriter` class.
- `NonLinearEvolutionProblemPostProcessingsTest`: this test checks that the
  post-processings of a non linear evolution problem are executed at the
  initial time and at the end of the time steps.

<!--
## Benchmark

- `elasticity`: pure elastic test base 

-->
