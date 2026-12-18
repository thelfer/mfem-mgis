Mechanical tests
================

- `UniaxialTensileTest`: a simple test on a unit cube to test various
  behaviours:
  - an orthotropic elastic behaviour,
  - a simple isotropic behaviour,
  - one of the Mazars damage behaviours,
  - the Saint-Venant-Kirchhoff hyperelastic behaviour
  The results are compared to reference results
- `ImposedPressureTest`: a simple test to check that the imposed
  pressure boundary condition works as expected.
	   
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
  contact pressures.
- `FractureSurfaceActiveSetTest`: this test closes and opens a fracture
  surface several times, with a total or a partial contact. It checks that
  the nodes in traction are released and that the results do not depend on
  the previous time steps.
- `RigidBodyUnilateralContactTest`: this test checks the unilateral
  contact of the top boundary of a unit square in the hypothesis of
  plane strain on a flat rigid punch described by the implicit surface
  `f(x, y, t) = 1 + g0 - v t - y`, descending with a constant speed. The
  normal displacement is constrained on the left and bottom boundaries.
  Before the contact the constraint is inactive and the solution vanishes;
  once the punch has reached the top boundary the contact is active, the
  normal displacement on the top boundary is equal to the gap and the
  recovered Lagrange multipliers are the positive contact pressures. The
  solution is compared with the analytical solutions of the associated
  linear elasticity problems.
- `RigidBodyUnilateralContactActiveSetTest`: this test moves a rigid body
  closer to a unit square, and then away from it. It checks that the nodes in
  traction are released and that the results do not depend on the previous
  time steps, for a flat punch, a cylinder and a plane in contact with a
  corner of the square.
- `RigidBodyFrictionTest`: this test checks the Coulomb friction of the
  unilateral contact of the bottom boundary of a unit square in the
  hypothesis of plane strain on a flat rigid foundation rising with a
  constant speed. The block is compressed by the normal displacement
  imposed on the top boundary and sheared by the normal displacement
  imposed on the right boundary. The three resolution methods are
  checked: with the `Regularized` method, in the stick regime the
  interface slip is proportional to the regularization parameter and
  inversely proportional to the friction coefficient, which is checked
  against a frictionless reference resolution; in the slip regime the
  friction force saturates at the Coulomb bound and any increment of the
  drive is converted into slip; with the `FrictionForce` method the stick
  is enforced by tangential rows locking the tangential displacement, the
  interface slip in the stick regime being identical for both friction
  coefficients, and the slip increment to drive increment ratio is one in
  the slip regime; with the `FixedMultiplier` method, restricted to the
  Lagrange-multipliers strategy, the saturated traction is prescribed
  through the multiplier of the tangential rows and the interface slip in
  the stick regime is identical to the `FrictionForce` one. The contact is checked when it is enforced
  by Lagrange multipliers and when it is enforced by elimination, for
  which the two estimates of the normal contact multipliers selected by
  the `MultiplierEstimate` method parameter of the `Elimination` strategy
  converge to the same interface slip. The recovered Lagrange multipliers
  are the positive contact pressures. The parallel variant
  `RigidBodyFrictionTestP` runs the cases enforced by elimination, where
  the per-node comparison is skipped.
- `RigidBodyCoulombFrictionTest`: this test presses a block on a rigid
  plane and shears it in several directions. It checks the contact and
  friction laws at each node, in 2D and 3D, also when the plane turns. In 2D,
  it compares the forces to the ones given by an independent solver.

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

<!--
## Benchmark

- `elasticity`: pure elastic test base 

-->