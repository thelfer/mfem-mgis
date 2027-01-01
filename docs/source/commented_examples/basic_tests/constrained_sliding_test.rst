ConstrainedSlidingTest
======================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/ConstrainedSlidingTest.cxx``.

Description:

This test reproduces the linear elasticity problem solved by MFEM Example
28 with multi-point constraints: a trapezoid is pushed into a rigid notch,
the normal displacement being constrained on the bottom and on the slanted
left boundaries, while the tangential displacement is free. A uniform
pressure is imposed on the right boundary. The solution is compared with
the reference solution obtained by solving the associated constrained
linear system with a dense LU factorization of the full KKT system, and
the Lagrange multipliers associated with the constraints are compared with
the reference values.

.. figure:: ../img/ConstrainedSlidingScheme.png
    :align: center
    :alt: Scheme of the trapezoid pushed into the rigid notch.

.. figure:: ../img/ConstrainedSlidingResult.png
    :align: center
    :alt: Deformed mesh of the trapezoid.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - uniform pressure 5e-2 on the right boundary (attribute 2), directed
     towards the notch
   - normal displacement constrained on the bottom (attribute 1) and on
     the slanted left boundary (attribute 4), tangential displacement
     free, through the ImposedNormalDisplacement multi-point constraint

   The mesh trapezoid.msh is a graded 16x16 grid of quadrilaterals on the
   trapezoid whose vertices are (0, 0), (1, 0), (1, 1) and (0.3, 1).

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ConstrainedSlidingTest \
       --mesh multi_point_constraints/trapezoid.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --reference-file references/ConstrainedSlidingTest.ref \
       --reference-lambda-file references/ConstrainedSlidingTest-lambda.ref \
       --parallel 0 --linearsolver 2

The multi-point constraints are enforced by the
``ConstrainedNewtonSolver`` nonlinear solver, selected through the
``NonLinearSolver`` parameter of the problem. The unilateral constraints
are handled by an active-set method; the maximum number of active-set
iterations is set with the optional ``MaximumActiveSetIterations``
parameter of the solver, which defaults to 100 and must be a strictly
positive integer. The common unit-test options are accepted: ``--mesh``
(mesh file), ``--library`` (material library), ``--behaviour`` (name of
the behaviour), ``--order`` (finite element order), ``--parallel``
(sequential or parallel run) and ``--linearsolver`` (linear solver: in
sequential computations 2 selects UMFPackSolver; in parallel computations
2 selects HypreFGMRES and 3 selects MUMPSSolver, or HyprePCG when MFEM is
built without MUMPS). In sequential computations, the
``--constraint-strategy`` option selects the strategy used to enforce the
constraints: ``Elimination`` (default) or ``LagrangeMultipliers``. The other
multi-point constraint tests described below accept the same options.
