HybridConstraintStrategyTest
============================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/HybridConstraintStrategyTest.cxx``.

Description:

This test checks the mixed enforcement strategies of the multi-point
constraints in the ``ConstrainedNewtonSolver`` nonlinear solver: the
constraints whose strategy is ``Elimination`` are enforced by elimination
and the constraints whose strategy is ``LagrangeMultipliers`` are
enforced by Lagrange multipliers, in a single Newton solve. Two load
cases are checked, with lambda = mu = 1:

- an evolving normal displacement g(t) = 1e-2 t is imposed on the top
  boundary (attribute 3) through a constraint enforced by Lagrange
  multipliers, while the normal displacement is constrained on the left
  (attribute 4) and on the bottom (attribute 1) boundaries through
  constraints enforced by elimination. The solution is compared with the
  analytical solution of the associated linear elasticity problem;
- a compressive pressure p(t) = 0.1 t is imposed on the top boundary,
  the fracture surface constraint is imposed on the right boundary
  (attribute 2) through a constraint enforced by Lagrange multipliers
  and the normal displacement is constrained on the left and bottom
  boundaries through constraints enforced by elimination. The Poisson
  effect pushes the right boundary outward, hence the fracture surface
  constraint becomes active: the solution is compared with the
  analytical solution of the associated equality constrained problem and
  the recovered Lagrange multipliers are positive.

The figures show the first load case: the scheme of the mixed strategies
and the deformed mesh at the end of the ramp.

.. figure:: ../img/HybridConstraintStrategyScheme.png
    :align: center
    :alt: Scheme of the mixed enforcement strategies.

.. figure:: ../img/HybridConstraintStrategyResult.png
    :align: center
    :alt: Deformed mesh of the unit square.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront:
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - first load case: evolving normal displacement g(t) = 1e-2 t imposed
     on the top boundary (attribute 3), through the
     ImposedNormalDisplacement multi-point constraint whose strategy is
     LagrangeMultipliers; normal displacement constrained on the left
     (attribute 4) and on the bottom (attribute 1) boundaries, tangential
     displacement free, through ImposedNormalDisplacement constraints
     whose strategy is Elimination
   - second load case: uniform pressure p(t) = 0.1 t on the top boundary
     (attribute 3); fracture surface on the right boundary (attribute 2),
     through the FractureSurface multi-point constraint whose strategy is
     LagrangeMultipliers; normal displacement constrained on the left
     (attribute 4) and on the bottom (attribute 1) boundaries, tangential
     displacement free, through ImposedNormalDisplacement constraints
     whose strategy is Elimination

The mesh is a 16x16 grid on the unit square, generated with the
   Cartesian mesh generator.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./HybridConstraintStrategyTest \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``. A parallel
variant of the test is registered: in parallel computations, the per-node
comparison is skipped, as the dof numbering differs from the sequential
one.
