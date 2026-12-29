.. _mfem_mgis_contact_and_friction_tests:

Unilateral contact and friction tests
=====================================

The tests of the unilateral contact with Coulomb friction of the ``RigidBodyUnilateralContact`` constraint: the frictionless contact setups and their analytical or reference solutions, the consistent linearization of the contact constraint, and the Coulomb friction reproduction of the Code_Aster R5.03.52 algorithm, validated against the reactions recorded from Cast3M. The algorithms are described in the theory manual, :ref:`Unilateral contact and Coulomb friction <mfem_mgis_theory_contact_friction>`.

.. contents::

ConstrainedSlidingTest
----------------------

The sources of this example live in mfem-mgis, in
``tests/ConstrainedSlidingTest.cxx``.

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

.. figure:: img/ConstrainedSlidingScheme.png
    :align: center
    :alt: Scheme of the trapezoid pushed into the rigid notch.

.. figure:: img/ConstrainedSlidingResult.png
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
       --mesh trapezoid.msh --library libBehaviourTest.so \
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

ImposedNormalDisplacementTest
-----------------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedNormalDisplacementTest.cxx``.

Description:

This test reproduces the problem solved by MFEM Example 28 with a non
linear resolution: a finite strain Saint Venant Kirchhoff material and an
incremental loading are used. The material parameters are such that the
small strain limit coincides with the linear problem solved by MFEM
Example 28, which allows to check the consistency between the non linear
solution and the linear reference solution. The results of the full load
resolution are exported to Paraview.

.. figure:: img/ConstrainedSlidingScheme.png
    :align: center
    :alt: Scheme of the trapezoid pushed into the rigid notch.

.. figure:: img/ConstrainedSlidingResult.png
    :align: center
    :alt: Deformed mesh of the trapezoid.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Finite strain Saint Venant Kirchhoff behaviour,
   SaintVenantKirchhoffElasticityV2.mfront :
   [ parameters       , material ]
   [ YoungModulus     , 2.5      ];
   [ PoissonRatio     , 0.25     ];

   These parameters are such that the first and the second lame
   coefficients are equal to 1, as in the linear problem.

   Boundary conditions and multi-point constraints: as in
   ConstrainedSlidingTest, with an incremental loading.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedNormalDisplacementTest \
       --mesh trapezoid.msh --library libBehaviourTest.so \
       --behaviour SaintVenantKirchhoffElasticityV2 \
       --reference-file references/ConstrainedSlidingTest.ref \
       --parallel 0 --linearsolver 2

ImposedNormalDisplacementEvolutionTest
--------------------------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedNormalDisplacementEvolutionTest.cxx``.

Description:

This test checks that an evolving normal displacement imposed through a
multi-point constraint is correctly enforced. An evolving normal
displacement is imposed on the top boundary of a unit square, while the
normal displacement is constrained on the bottom and left boundaries. The
solution is compared with the analytical solution of the associated linear
elasticity problem, obtained for lambda = mu = 1:

.. math::

   u(x, y) = \left( -\frac{1}{3}\, g(t)\, x, \; g(t)\, y \right)

where :math:`g(t) = 10^{-2}\, t` is the imposed normal displacement at the
end of the time step.

.. figure:: img/ImposedNormalDisplacementEvolutionScheme.png
    :align: center
    :alt: Scheme of the unit square with the evolving normal displacement.

.. figure:: img/ImposedNormalDisplacementEvolutionResult.png
    :align: center
    :alt: Deformed mesh of the unit square.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - evolving normal displacement g(t) = 1e-2 t imposed on the top
     boundary (attribute 3)
   - normal displacement constrained on the bottom (attribute 1) and on
     the left boundary (attribute 4), tangential displacement free

   The mesh rectangle.msh is a 16x16 grid on the unit square.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedNormalDisplacementEvolutionTest \
       --mesh rectangle.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

ImposedNormalDisplacement3DTest
-------------------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedNormalDisplacement3DTest.cxx``.

Description:

This test checks the multi-point constraints in three dimensions. An
evolving normal displacement is imposed on the top face of a unit cube,
while the normal displacement is constrained on the bottom face and on the
interiors of the left and front faces. The solution is compared with the
analytical solution of the associated linear elasticity problem, obtained
for lambda = mu = 1:

.. math::

   u(x, y, z) = \left( -\frac{1}{4}\, g(t)\, x, \;
   -\frac{1}{4}\, g(t)\, y, \; g(t)\, z \right)

where :math:`g(t) = 10^{-2}\, t` is the imposed normal displacement at the
end of the time step. The constraints on the left and front faces are
restricted to the interiors of the faces, so that the sets of nodes
associated with the constrained attributes are pairwise disjoint, as
required by the elimination strategy.

.. figure:: img/ImposedNormalDisplacement3DScheme.png
    :align: center
    :alt: Scheme of the unit cube with the imposed normal displacement.

.. figure:: img/ImposedNormalDisplacement3DResult.png
    :align: center
    :alt: Deformed mesh of the unit cube.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - evolving normal displacement g(t) = 1e-2 t imposed on the top face
     (attribute 2)
   - normal displacement constrained on the bottom face (attribute 1) and
     on the interiors of the left (attribute 3) and front (attribute 4)
     faces, tangential displacement free

   The mesh cube3d.msh is a 4x4x4 grid of hexahedra on the unit cube.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedNormalDisplacement3DTest \
       --mesh cube3d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

ImposedNormalDisplacementUniaxialTensile2DTest
----------------------------------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedNormalDisplacementUniaxialTensile2DTest.cxx``.

Description:

This test reproduces a cyclic uniaxial tensile test on a unit square in
the hypothesis of plane strain, with all the boundary conditions imposed
through multi-point constraints: the axial displacement is imposed on the
right boundary, while the normal displacement is constrained on the left
and bottom boundaries. The solution is compared with the analytical
solution of the associated linear elasticity problem, obtained for
lambda = mu = 1:

.. math::

   u(x, y) = \left( g(t)\, x, \; -\frac{1}{3}\, g(t)\, y \right)

where :math:`g(t)` is the imposed axial displacement at the end of the
time step; it goes up to 0.9 %, down to -2.1 % and back up to 1.9 %, like
in UniaxialTensileTest.

.. figure:: img/ImposedNormalDisplacementUniaxialTensile2DScheme.png
    :align: center
    :alt: Scheme of the cyclic uniaxial tensile test.

.. figure:: img/ImposedNormalDisplacementUniaxialTensile2DResult.png
    :align: center
    :alt: Deformed mesh at the end of the cycle.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - cyclic axial displacement imposed on the right boundary (attribute 3)
   - normal displacement constrained on the left boundary (attribute 1)
     and on the bottom boundary (attribute 2), tangential displacement
     free

   The mesh uniaxial2d.msh is a 16x16 grid on the unit square; it excludes
   the last segment of the bottom boundary, so that the blocks of
   constraints belonging to different constraints do not share degrees of
   freedom.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 100 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedNormalDisplacementUniaxialTensile2DTest \
       --mesh uniaxial2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

ImposedNormalDisplacementUniaxialTensile3DTest
----------------------------------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedNormalDisplacementUniaxialTensile3DTest.cxx``.

Description:

This test reproduces a cyclic uniaxial tensile test on a unit cube, with
all the boundary conditions imposed through multi-point constraints: the
axial displacement is imposed on the right face, while the normal
displacement is constrained on the left, front and bottom faces. The
solution is compared with the analytical solution of the associated linear
elasticity problem, obtained for lambda = mu = 1:

.. math::

   u(x, y, z) = \left( g(t)\, x, \; -\frac{1}{4}\, g(t)\, y, \;
   -\frac{1}{4}\, g(t)\, z \right)

where :math:`g(t)` is the imposed axial displacement at the end of the
time step.

.. figure:: img/ImposedNormalDisplacementUniaxialTensile3DScheme.png
    :align: center
    :alt: Scheme of the cyclic uniaxial tensile test on the unit cube.

.. figure:: img/ImposedNormalDisplacementUniaxialTensile3DResult.png
    :align: center
    :alt: Deformed mesh at the end of the cycle.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - cyclic axial displacement imposed on the right face (attribute 4)
   - normal displacement constrained on the left face (attribute 1) and
     on the partial bottom (attribute 2) and front (attribute 3) faces,
     tangential displacement free

   The mesh uniaxial3d.msh is a 4x4x4 grid of hexahedra on the unit cube;
   the bottom and front attributes are partial, so that the blocks of
   constraints belonging to different constraints do not share degrees of
   freedom.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 100 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedNormalDisplacementUniaxialTensile3DTest \
       --mesh uniaxial3d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

UniformNormalDisplacementTest
-----------------------------

The sources of this example live in mfem-mgis, in
``tests/UniformNormalDisplacementTest.cxx``.

Description:

This test checks the uniform normal displacement constraint, which states
that all the normal displacements on the constrained boundaries are equal,
the common value being unknown and resulting from the solution of the
problem. The normal displacement is uniform on the top boundary of a unit
square submitted to a uniform pressure, while the normal displacement is
constrained on the bottom and left boundaries and the right boundary is
free. The solution is compared with the analytical solution of the
associated linear elasticity problem, obtained for lambda = mu = 1:

.. math::

   u(x, y) = \left( \frac{p(t)\, x}{8}, \; -\frac{3\, p(t)\, y}{8} \right)

where :math:`p(t) = 0.1\, t` is the imposed pressure at the end of the
time step. The pressure is compressive, hence the top boundary moves
downward and the common normal displacement is
:math:`c(t) = -3\, p(t) / 8`, which is also recovered with the
``getUniformNormalDisplacement`` method of the constraint.

.. figure:: img/UniformNormalDisplacementScheme.png
    :align: center
    :alt: Scheme of the pressurised unit square with the uniform normal
      displacement.

.. figure:: img/UniformNormalDisplacementResult.png
    :align: center
    :alt: Deformed mesh of the unit square.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - uniform pressure p(t) = 0.1 t on the top boundary (attribute 4)
   - uniform normal displacement on the top boundary (attribute 4), through
     the UniformNormalDisplacement multi-point constraint
   - normal displacement constrained on the bottom (attribute 1) and on
     the left boundary (attribute 2), tangential displacement free

   The mesh uniform2d.msh is a 16x16 grid on the unit square; the left
   attribute is partial, so that the blocks of constraints belonging to
   different constraints do not share degrees of freedom.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./UniformNormalDisplacementTest \
       --mesh uniform2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

UniformNormalDisplacement3DTest
-------------------------------

The sources of this example live in mfem-mgis, in
``tests/UniformNormalDisplacement3DTest.cxx``.

Description:

This test checks the uniform normal displacement constraint in three
dimensions. The normal displacement is uniform on the top face of a unit
cube submitted to a uniform pressure, the common value being unknown and
resulting from the solution of the problem: the normal displacement is
constrained on the bottom, front and left faces and the right and back
faces are free. The solution is compared with the analytical solution of
the associated linear elasticity problem, obtained for lambda = mu = 1:

.. math::

   u(x, y, z) = \left( \frac{p(t)\, x}{10}, \; \frac{p(t)\, y}{10}, \;
   -\frac{2\, p(t)\, z}{5} \right)

where :math:`p(t) = 0.1\, t` is the imposed pressure at the end of the
time step. The pressure is compressive, hence the top face moves downward
and the common normal displacement is
:math:`c(t) = -2\, p(t) / 5`, which is also recovered with the
``getUniformNormalDisplacement`` method of the constraint.

.. figure:: img/UniformNormalDisplacement3DScheme.png
    :align: center
    :alt: Scheme of the pressurised unit cube with the uniform normal
      displacement.

.. figure:: img/UniformNormalDisplacement3DResult.png
    :align: center
    :alt: Deformed mesh of the unit cube.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - uniform pressure p(t) = 0.1 t on the top face (attribute 4)
   - uniform normal displacement on the top face (attribute 4), through
     the UniformNormalDisplacement multi-point constraint
   - normal displacement constrained on the bottom (attribute 1), on the
     partial front (attribute 2) and on the partial left (attribute 3)
     faces, tangential displacement free; the right and back faces are
     free

   The mesh uniform3d.msh is a 4x4x4 grid of hexahedra on the unit cube;
   the front and left attributes are partial, so that the blocks of
   constraints belonging to different constraints do not share degrees of
   freedom.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./UniformNormalDisplacement3DTest \
       --mesh uniform3d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

FractureSurfaceTest
-------------------

The sources of this example live in mfem-mgis, in
``tests/FractureSurfaceTest.cxx``.

Description:

This test checks the fracture surface constraint, i.e. the unilateral
constraint which prescribes that the normal displacement on the right
boundary of a unit square in the hypothesis of plane strain must not
exceed an admissible maximal normal displacement. The constraint is
handled by an active-set method implemented in the
``ConstrainedNewtonSolver`` nonlinear solver: the rows of the active set
are exposed to the solver as equalities and the Lagrange multipliers
associated with the active rows are the contact pressures. Four load cases
are checked, with lambda = mu = 1:

- a compressive pressure is imposed on the right boundary, which is pushed
  inward: the gap is negative everywhere, hence the constraint is
  inactive and the solution is
  :math:`u(x, y) = (-3\, p\, x / 8, \; p\, y / 8)`;
- a compressive pressure is imposed on the top boundary: the Poisson
  effect pushes the right boundary outward, hence the constraint becomes
  active and the solution is
  :math:`u(x, y) = (0, \; -p\, y / 3)`;
- a constant admissible gap: the constraint is inactive as long as the
  Poisson effect remains below the gap and active otherwise;
- a gap growing linearly with time: the right-hand side of the active rows
  is refreshed at the beginning of each time step.

In all cases the solution is compared with the analytical solutions of the
associated linear elasticity problems to machine precision, and the
contact pressures are positive.

.. figure:: img/FractureSurfaceScheme.png
    :align: center
    :alt: Scheme of the fracture surface on the right boundary.

.. figure:: img/FractureSurfaceResult.png
    :align: center
    :alt: Deformed mesh and contact pressures of the active case.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - uniform pressure p(t) = 0.1 t on the top (attribute 4) or on the
     right (attribute 3) boundary, depending on the load case
   - fracture surface on the right boundary (attribute 3), through the
     FractureSurface multi-point constraint: n . u <= gap, the admissible
     maximal normal displacement being zero or set with the addGap method
   - normal displacement constrained on the left (attribute 1) and on the
     bottom (attribute 2) boundaries, tangential displacement free

   The mesh fracture2d.msh is a 16x16 grid on the unit square, derived
   from uniaxial2d.msh with a complete bottom boundary attribute.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./FractureSurfaceTest \
       --mesh fracture2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

FractureSurfaceActiveSetTest
----------------------------

The sources of this example live in mfem-mgis, in
``tests/FractureSurfaceActiveSetTest.cxx``.

Description:

This test closes and opens a fracture surface several times, with a
total or a partial contact: the fracture surface, which is the right
boundary of a unit square, is alternatively closed by a pressure on the
top boundary and opened by a pressure on the fracture surface itself.
It checks that the nodes in traction are released and that the results
do not depend on the previous time steps.

.. figure:: img/FractureSurfaceActiveSetScheme.png
    :align: center
    :alt: Scheme of the unit square: the fracture surface on the right is closed by a pressure on the top and opened by a pressure on the fracture surface.

.. figure:: img/FractureSurfaceActiveSetResult.png
    :align: center
    :alt: Schematic deformed states: the fracture surface closed and open.


Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./FractureSurfaceActiveSetTest --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the mesh is built by the test.

RigidBodyUnilateralContactTest
------------------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodyUnilateralContactTest.cxx``.

Description:

This test checks the unilateral contact of the top boundary of a unit
square in the hypothesis of plane strain on a flat rigid punch described
by the implicit surface :math:`f(x, y, t) = 1 + g_0 - v\, t - y`,
descending with the constant speed :math:`v`. The normal displacement is
constrained on the left and bottom boundaries. Before the contact the
constraint is inactive and the solution vanishes; once the punch has
reached the top boundary the contact is active, the normal displacement on
the top boundary is equal to the gap and the solution is

.. math::

   u(x, y) = \left( -\frac{(h(t) - 1)\, x}{3}, \; (h(t) - 1)\, y \right)

where :math:`h(t) = 1 + g_0 - v\, t` is the height of the punch. The
recovered Lagrange multipliers are the positive contact pressures
:math:`p_c = 8\, (v\, t - g_0) / 3`. The contact normal does not change, as
this flat rigid body translates without rotating.

.. figure:: img/RigidBodyUnilateralContactScheme.png
    :align: center
    :alt: Scheme of the descending rigid punch.

.. figure:: img/RigidBodyUnilateralContactResult.png
    :align: center
    :alt: Compressed block in contact with the punch.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - unilateral contact on the top boundary (attribute 4), through the
     RigidBodyUnilateralContact multi-point constraint: the rigid body
     outer surface reads f(x, y, t) = 1 + g0 - v t - y = 0, with
     g0 = 0.01 and v = 0.03; the surface and its derivatives are defined
     with the defineRigidBodyOuterSurface method
   - normal displacement constrained on the left (attribute 1) and on the
     bottom (attribute 2) boundaries, tangential displacement free

   The mesh fracture2d.msh is a 16x16 grid on the unit square.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactTest \
       --mesh fracture2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

RigidBodyUnilateralContactActiveSetTest
---------------------------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodyUnilateralContactActiveSetTest.cxx``.

Description:

This test moves a rigid body closer to a unit square, and then away
from it. It checks that the nodes in traction are released and that the
results do not depend on the previous time steps, for a flat punch, a
cylinder and a plane in contact with a corner of the square. It also
checks a side which does not face the rigid body, a surface which is
not defined everywhere, a square which lies on a line and is loaded by a
pressure, and a square pressed and sheared on a line with friction, whose
stick/slip statuses would cycle if they were all changed at each iteration.

.. figure:: img/RigidBodyUnilateralContactActiveSetScheme.png
    :align: center
    :alt: Scheme of the unit square: the rigid body comes closer and then moves away.

.. figure:: img/RigidBodyUnilateralContactActiveSetResult.png
    :align: center
    :alt: Schematic deformed states: the contact is active, then the rows are released.


Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactActiveSetTest \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the meshes are built by the test.

RigidBodyUnilateralContactSphereTest
------------------------------------

The sources of this test live in mfem-mgis, in
``tests/RigidBodyUnilateralContactSphereTest.cxx``.

Description:

An elastic cube is pressed on a rigid sphere, without friction, in one time
step. The indentation is not small: the normal at the deformed position of a
node differs from the one at its initial position. The test checks that no node
penetrates the sphere, that the nodes which carry a force lie on it, and that
these forces are normal to the sphere at the deformed position. With the
``LagrangeMultipliers`` strategy, it also checks that the number of Newton
iterations is the one of a quadratic convergence, which requires the curvature
of the sphere in the tangent operator.

The variants ``RigidBodyUnilateralContactSphereTestP``,
``RigidBodyUnilateralContactSphereTestElimination`` and
``RigidBodyUnilateralContactSphereTestEliminationP`` run the same case on three
processes and with the ``Elimination`` strategy.

RigidBodyUnilateralContactMotionTest
------------------------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodyUnilateralContactMotionTest.cxx``.

Description:

This test checks the unilateral contact with a rigid body carrying a
prescribed motion. The kinematics of the moving bodies is first checked
against hand-made values: a rotating and translating line and a
translating circle. The constraint is then checked on the unit square
in the hypothesis of plane strain: a flat rigid punch, modelled by a
line translating downward, descends on the top boundary and the
solution is compared with the analytical solution; a circle translating
downward indents the top boundary: the nodal contact forces are
positive and the nodes do not penetrate the body at their deformed
position, which is guaranteed by default, where the gap is measured at
the deformed position, and the small strain solution differs from the
default one. The motion can also be added after the constraint has been
added to the problem: the contact normal is refreshed and the solution
still matches the analytical solution.

.. figure:: img/RigidBodyUnilateralContactMotionScheme.png
    :align: center
    :alt: Scheme of the block with the flat rigid punch carrying a prescribed motion, descending on the top boundary.

.. figure:: img/RigidBodyUnilateralContactMotionResult.png
    :align: center
    :alt: Deformed mesh of the block under the descending punch.


Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactMotionTest \
       --mesh fracture2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``RigidBodyUnilateralContactTest``.

RigidBodyFactoryTest
--------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodyFactoryTest.cxx``.

Description:

This test checks the rigid body infrastructure: the ``RigidBodyFactory``
builds the six registered bodies from parameters and refuses the
unknown names and the invalid parameters; a rigid body built by a
time-independent implicit surface accepts a rigid-body motion, while a
time-dependent one refuses it; the type-erased handle shares the body;
a rigid body can be registered at the mesh discretization level with
``addRigidBody`` and retrieved with ``getRigidBody``; finally the
unilateral contact constraint is built by the ``ConstraintFactory``
from a ``Body`` parameter, which is either a factory argument or the
name of a rigid body registered in the mesh discretization.

.. figure:: img/RigidBodyFactoryScheme.png
    :align: center
    :alt: Scheme of the block with the flat rigid punch built from parameters.

.. figure:: img/RigidBodyFactoryResult.png
    :align: center
    :alt: Deformed mesh of the block under the flat punch.


Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyFactoryTest --mesh fracture2d.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``RigidBodyUnilateralContactTest``.

MeshRigidBodyTest
-----------------

The sources of this example live in mfem-mgis, in
``tests/MeshRigidBodyTest.cxx``.

Description:

This test checks the mesh-based rigid bodies of issue #587, whose outer
surface is the boundary of an ``mfem::Mesh``: the signed distance is the
signed minimum distance to the boundary facets, evaluated in the body
frame, and the normal is the facet normal at the closest point,
piecewise constant and exact within a facet. The two- and
three-dimensional bodies reproduce ``LineRigidBody2D`` and
``PlaneRigidBody3D``: the distance and the normal are checked against
the analytic values, above, below and beyond the floor; the Hessian of
the signed distance vanishes within a facet, and is not available at the
edges and at the corners, where the normal jumps. The rigid-body
motion, a uniform translation plus a rotation, is composed with the
facet queries as in the analytic bodies, and can be added after the
construction of the body. The facets extracted from a mesh file follow
the orientation of the mesh: the normals of the unit square and of the
unit cube point outward; ``BoundaryAttributes`` selects the boundary
elements and ``ReverseNormals`` reverses the normals. The
``RigidBodyFactory`` builds the bodies under the name ``Mesh``, which
dispatches on the spatial dimension of the mesh file, the invalid
parameters are refused and a message is registered, the body built from
a closed mesh reports a negative distance inside the body, and the
bodies are registered in the mesh discretization.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MeshRigidBodyTest --mesh2d cube2d.msh --mesh3d cube.mesh

This test does not solve a mechanical problem: it checks the bodies
against hand-made and analytic values. The two mesh files are the unit
square and the unit cube of the test suite.

MeshRigidBodyContactTest
------------------------

The sources of this example live in mfem-mgis, in
``tests/MeshRigidBodyContactTest.cxx``.

Description:

This test checks the unilateral contact of the top boundary of a unit
square on a flat rigid punch built from the boundary of a mesh (issue
#587), against the analytical solutions of the flat punch problem of
``RigidBodyUnilateralContactTest``: the analytic punch of the implicit
surface is replaced by the bottom face of the rectangle [-2, 2] x
[1.01, 1.11] of the body frame, carrying the downward rigid-body
motion. The body is provided to the constraint with both the mesh
overload and the unique pointer overload of ``defineRigidBody``: the
fixed punch first, the moving punch next, which replaces it. The
contact nodes lie within the bottom facets of the punch: the consistent
linearization is then exact, the Hessian of the signed distance
vanishing within a facet. The analytical solution is recovered to
machine precision, the active set and the nodal contact forces are
checked, in sequential and in parallel computations, with and without
the Lagrange multipliers strategy.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MeshRigidBodyContactTest --mesh fracture2d.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``RigidBodyUnilateralContactTest``.

RigidBodySignedDistanceTest
---------------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodySignedDistanceTest.cxx``.

Description:

This test compares the signed distance, the normal and the Hessian of the
rigid bodies to exact values: ellipses and ellipsoids of any size; Hessian of
the distance to an ellipsoid in a plane of symmetry; bodies described by a mesh
when the closest point is an edge or a corner, when only a part of the boundary
is selected, when the mesh has been moved or contains an interface between two
materials; smoothing of the normals of the facets.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodySignedDistanceTest

This test does not solve a mechanical problem.

MeshRigidBodyActiveSetTest
--------------------------

The sources of this example live in mfem-mgis, in
``tests/MeshRigidBodyActiveSetTest.cxx``.

Description:

This test checks the convergence of the contact of a block on bodies described
by a mesh whose edges and corners matter: a sharp wedge which does not touch the
block, a rectangular punch whose sides are aligned with nodes of the block, and
whose solution must not depend on the numbering of its sides, and a cylindrical
die made of facets, whose normals are smoothed and whose reaction is compared to
the one of the exact cylinder.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MeshRigidBodyActiveSetTest --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

RigidBodyUnilateralContactHertzTest
-----------------------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodyUnilateralContactHertzTest.cxx``.

Description:

This test checks the unilateral contact of a rigid circular indenter
descending with a constant speed, on the top boundary of an elastic
block in the hypothesis of plane strain, against the analytical Hertz
solutions. The indenter is defined in three ways and the checks are run
for every variant: a ``CircleRigidBody2D`` built by the
``RigidBodyFactory``, the descent being provided by the ``Motion``
parameter of the body; a ``GeneralRigidBody2D`` built by the implicit
surface of the indenter, the descent being encoded in the time
dependence of the surface; and a ``MeshRigidBody2D`` built from the
boundary of a mesh (issue #587): the regular 16384-gon inscribed in the
circle, triangulated as a fan, carrying the same rigid-body motion. The
sagitta of the inscribed polygon is more than three orders of magnitude
below the indentation depth, hence the tessellated indenter is checked
against the same analytical relations, and the contact zone still spans
about sixteen facets. Exploiting the mirror symmetry about the
indenter axis, only the half-domain is modelled. The contact half-width
is fitted from the squared nodal contact forces and the total contact
force, recovered from the Lagrange multipliers of the active rows and
doubled to account for the symmetry, and the vertical displacement of
the contacted nodes are compared with the analytical relations, with a
5% relative tolerance. In parallel computations, the displacement check
is skipped and the force-based checks are run on the sums reduced over
the processes.

.. figure:: img/RigidBodyUnilateralContactHertzScheme.png
    :align: center
    :alt: Scheme of the half-domain with the circular indenter descending on the top boundary.

.. figure:: img/RigidBodyUnilateralContactHertzResult.png
    :align: center
    :alt: Schematic indentation profile and contact half-width.


Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactHertzTest \
       --mesh hertz2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``RigidBodyUnilateralContactTest``.

RigidBodyUnilateralContactHertzTest3D
-------------------------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodyUnilateralContactHertzTest3D.cxx``.

Description:

This test is the three dimensional counterpart of the previous test: a
spherical indenter presses on the top face of an elastic block, against
the analytical Hertz relations. The indenter is defined in the same two
ways, a ``SphereRigidBody3D`` built by the ``RigidBodyFactory`` or a
``GeneralRigidBody3D`` built by the implicit surface of the indenter,
and the checks are run for every variant. Exploiting the mirror
symmetries about the indenter axis, only the quarter-domain is
modelled. The total contact force, obtained by multiplying the force
summed over the modelled quarter-domain by four, and the vertical
displacement of the contacted nodes are checked against the analytical
Hertz relations of the prescribed indentation depth, with a 5% relative
tolerance. The main linear solver is iterative, because the direct
solvers need too much memory for this mesh; the elimination linear
solver is therefore set and the nonlinear tolerance is relaxed.

.. figure:: img/RigidBodyUnilateralContactHertz3DScheme.png
    :align: center
    :alt: Scheme of the quarter-domain with the spherical indenter descending on the top boundary.

.. figure:: img/RigidBodyUnilateralContactHertz3DResult.png
    :align: center
    :alt: Schematic indentation profile and contact half-width.


Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactHertzTest3D \
       --mesh hertz3d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 1

The options are the same as for ``RigidBodyUnilateralContactTest``.

RigidBodyUnilateralContactConsistentLinearizationTest
-----------------------------------------------------

The sources of this test live in mfem-mgis, in
``tests/RigidBodyUnilateralContactConsistentLinearizationTest.cxx``.

Description:

This test verifies the consistent linearization of the unilateral contact
constraint with an analytic rigid body, `issue #582 <https://github.com/thelfer/mfem-mgis/issues/582>`__: a circular indenter
presses the top boundary of an elastic block under the finite strain
hypothesis, with a significant indentation. The contact normal is
evaluated at the deformed position of the nodes and refreshed at each
active-set iteration, so that the direction of the constraint follows the
actual contact point.

.. figure:: img/RigidBodyUnilateralContactConsistentLinearizationScheme.png
    :align: center
    :alt: Scheme of the block with the circular indenter: the indentation is computed twice with the same total indentation but two different time discretizations.

.. figure:: img/RigidBodyUnilateralContactConsistentLinearizationResult.png
    :align: center
    :alt: Schematic deformed mesh under the indenter.


The final equilibrium state of a quasi-static unilateral contact problem
with a linear elastic body depends only on the final position of the
indenter, not on the path followed to reach it: it is the solution of the
variational inequality defined by the final position of the indenter. The
indentation is therefore computed twice, with the same total indentation
but two different time discretizations: the two final states must agree,
which is the path-independence check of the mechanism.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactConsistentLinearizationTest \
       --mesh cube2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The algorithm is described in the theory manual, :ref:`Unilateral contact
and Coulomb friction <mfem_mgis_theory_contact_friction>`.

RigidBodyUnilateralContactCurvatureTest
---------------------------------------

The sources of this test live in mfem-mgis, in
``tests/RigidBodyUnilateralContactCurvatureTest.cxx``.

Description:

This test verifies the curvature term of the KKT tangent of the
unilateral contact constraint with an analytic rigid body, `issue #582 <https://github.com/thelfer/mfem-mgis/issues/582>`__:
the same circular indentation as in
``RigidBodyUnilateralContactConsistentLinearizationTest``. The contact
rows being refreshed at the deformed position of the nodes, the rows of
the constraint depend on the unknowns and the consistent tangent of the
KKT system contains the term

.. figure:: img/RigidBodyUnilateralContactCurvatureScheme.png
    :align: center
    :alt: Scheme of the block with the circular indenter: the contact rows are refreshed at the deformed position of the nodes.

.. figure:: img/RigidBodyUnilateralContactCurvatureResult.png
    :align: center
    :alt: Schematic deformed mesh under the indenter.


.. math::

   \sum_i \lambda_i\, h_i\, \sigma_i\, \nabla^2 d(\mathbf{x}_i +
   \mathbf{u}_i, t)

accumulated by ``accumulateCurvatureHessian``. The test checks the
signed-distance Hessian of the circle against the
finite-difference Hessian of the normal field (relative error ~2e-11),
the weights of the enforcement against the converged multipliers
(~2e-9), the no-op of the curvature term under the small strain
hypothesis, and the coarse/fine agreement of the indentation end-to-end.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactCurvatureTest \
       --mesh cube2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The parallel and Lagrange-multiplier variants are registered as
``RigidBodyUnilateralContactCurvatureTestP``,
``RigidBodyUnilateralContactCurvatureTestLM`` and
``RigidBodyUnilateralContactCurvatureTestLMP``.

RigidBodyUnilateralContactLargeRotationTest
-------------------------------------------

The sources of this test live in mfem-mgis, in
``tests/RigidBodyUnilateralContactLargeRotationTest.cxx``.

Description:

This test verifies the consistent linearization of the unilateral contact
constraint under a large rotation of the indenter, `issue #582 <https://github.com/thelfer/mfem-mgis/issues/582>`__ (phase 3):
an elliptical indenter, whose semi-axes are 1.6 and 1.0, rotates about
its centre while descending on the top boundary of an elastic block. The
contact point slides over a significant part of the indenter and the
configuration at the end of the step differs from the configuration at
the beginning by 0.4 rad: with the frozen normal of the initial scheme,
the rows of the constraint would point in a direction which differs from
the normal at the contact by a macroscopic angle, whereas the consistent
linearization refreshes the normal at the deformed position of the nodes
at each active-set iteration and assembles the curvature term of the KKT
tangent.

.. figure:: img/RigidBodyUnilateralContactLargeRotationScheme.png
    :align: center
    :alt: Scheme of the block with the elliptical indenter rotating while descending.

.. figure:: img/RigidBodyUnilateralContactLargeRotationResult.png
    :align: center
    :alt: Schematic deformed mesh under the rotated indenter.


Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactLargeRotationTest \
       --mesh cube2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The Lagrange-multiplier variant is registered as
``RigidBodyUnilateralContactLargeRotationTestLM``.

RigidBodyCoulombFrictionTest
----------------------------

The sources of this test live in mfem-mgis, in
``tests/RigidBodyCoulombFrictionTest.cxx``.

Description:

.. figure:: img/RigidBodyFrictionScheme.png
    :align: center
    :alt: Scheme of the block sheared on a rigid foundation with friction.

.. figure:: img/RigidBodyCoulombFrictionResult.png
    :align: center
    :alt: Schematic deformed mesh at the end of the shear.

This test checks the contact and the friction laws at each node of the
contact boundary, in 2D and 3D, of the augmented Lagrangian Coulomb
friction of the ``RigidBodyUnilateralContact`` constraint, reproduced
from the Code_Aster R5.03.52 algorithm. The cases are: the deep shear load case,
whose load sits exactly at the Coulomb saturation bound; the slip and
restick case; the turning rigid plane, with ``mu = 0`` and
``mu = 0.3``; the 3D slip-direction change; and the Dirichlet boundary
touching the contact, whose corner node has an essential degree of
freedom. The reference forces are given by an independent non linear
Gauss-Seidel algorithm on the condensed problem (`issue #547 <https://github.com/thelfer/mfem-mgis/issues/547>`__). At each
time step, the gap, the sign and the complementarity of the normal
forces, the Coulomb bound and the saturation residual of the tangential
forces are checked at each contacted node, with a tolerance of 1e-7.

Each case is run twice: once with the default prediction and once with
the prediction policy enabled. The prediction is friction-aware
(`issue #593 <https://github.com/thelfer/mfem-mgis/issues/593>`__: the
saturated loads of the slipping nodes and the consistent friction tangent
enter the prediction system, with the friction state carried over from
the previous resolution), but the final resolution is unaffected by it:
the two runs must agree on the unknowns at every time step, and the
contact and friction laws must be satisfied in both runs.

The resolution route is selected through ``--constraint-strategy``:

- ``LagrangeMultipliers`` (the acceptance route): the contact and the
  friction are a single monolithic Karush-Kuhn-Tucker system whose
  multipliers are the exact normal and tangential contact forces; the
  default Newton relative tolerance is 1e-5;
- ``Elimination`` (the symmetric, multiplier-free route, `issue #588 <https://github.com/thelfer/mfem-mgis/issues/588>`__): the
  rows are slaved, the reduced system is symmetric positive definite and
  solvable by CG, the friction bound reads the back-computed multiplier
  estimates, refreshed at each Newton step from the residual of the current
  iterate, whose accuracy is proportional to the Newton tolerance: the
  default relative tolerance of the route is 1e-8.

The algorithm is described in the theory manual, :ref:`Unilateral contact
and Coulomb friction <mfem_mgis_theory_contact_friction>`.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyCoulombFrictionTest \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2 --constraint-strategy LagrangeMultipliers

The registered variants are ``RigidBodyCoulombFrictionTestP`` (three
ranks, unsymmetric MUMPS, ``--linearsolver 6``),
``RigidBodyCoulombFrictionTestElimination`` (sequential UMFPack) and
``RigidBodyCoulombFrictionTestEliminationP`` (two ranks, HyprePCG
preconditioned by BoomerAMG, ``--linearsolver 7``).

RigidBodyFrictionReferenceTest
------------------------------

The sources of this test live in mfem-mgis, in
``tests/RigidBodyFrictionReferenceTest.cxx``.

Description:

An elastic block is pressed and sheared on a rigid plane, with a friction
coefficient of 0.3. The total force is compared with the one given by an
independent resolution of the same discrete problem: the stiffness is condensed
on the nodes of the contact boundary and the contact and friction laws are
solved at each of them to 1e-14. The cases are:

- in 3D, a partial slip, then a full slip in another direction;
- in 3D, a change of the direction of the slip, for each value of the
  ``Acceleration`` parameter;
- in 2D, a block pressed and sheared at the same time, by the displacement of
  its top or by the one of the plane. Both give the same forces.

The variants ``RigidBodyFrictionReferenceTestP``,
``RigidBodyFrictionReferenceTestElimination`` and
``RigidBodyFrictionReferenceTestEliminationP`` run the same cases on three
processes and with the ``Elimination`` strategy. In parallel computations, a
single acceleration is used and the case of the moving top is omitted, to limit
the duration of the tests.

RigidBodyFrictionModelTest
--------------------------

The sources of this test live in mfem-mgis, in
``tests/RigidBodyFrictionModelTest.cxx``.

Description:

This test checks the grammar of the ``FrictionModel`` parameter of the
``RigidBodyUnilateralContact`` constraint, `issue #547 <https://github.com/thelfer/mfem-mgis/issues/547>`__: the value of the
parameter is a dictionary with a single key, the name of the friction
model, associated with a dictionary of the parameters of the model. The
only valid key is ``Coulomb`` and its dictionary accepts the required
``FrictionCoefficient`` key, associated with a strictly positive value,
and the optional ``Method`` key, selecting the friction resolution method,
``AugmentedLagrangian`` by default. The augmentation parameter of the
friction law is deduced from the stiffness of the contacted nodes and of
their Coulomb bound: the ``AugmentationParameter`` key of the versions
where it was required is refused. The optional parameters of the
acceleration of the friction and of the Uzawa iterations are checked too.
The test checks that the invalid forms are refused, that a refused model
leaves the constraint unchanged, and that the contact is frictionless
when the parameter is absent. The parallel variant is registered as
``RigidBodyFrictionModelTestP``.

.. figure:: img/RigidBodyFrictionModelScheme.png
    :align: center
    :alt: Scheme of the block on the rigid foundation with the Coulomb friction model.


Cast3MCoulomb3DTest
-------------------

The sources of this test live in mfem-mgis, in
``tests/Cast3MCoulomb3DTest.cxx``.

Description:

This test reproduces the Cast3M test case ``Coulomb3D``: a three
dimensional block in unilateral contact with Coulomb friction on a rigid
floor, pressed onto the floor and then sheared. The block occupies
``[-5, 5] x [0, 10] x [0.1, 8.1]`` and is discretized with the uniform
17 x 17 x 17 grid of trilinear hexahedra of ``coulomb3d-block.msh``
(4913 CUB8 elements), as in the Cast3M test case. The material is the
linear elasticity of ``Coulomb3D.dgibi`` (E = 1.0e1, nu = 0.32) and the
friction coefficient is ``mu = 0.2``. The three components of the
displacement are prescribed on the top face: the vertical displacement
is ramped to -0.5 over the time interval [0, 1] and held, then the
horizontal displacement is ramped to +0.6 over [1, 2]. The time loop
covers [0, 2] with the 8 time steps of the Cast3M test case: the
``--number-of-steps`` option changes this number.

.. figure:: img/Cast3MCoulomb3DScheme.png
    :align: center
    :alt: Scheme of the block pressed onto the rigid floor then sheared.

.. figure:: img/Cast3MCoulomb3DResult.png
    :align: center
    :alt: Schematic deformed mesh at the end of the shear.


The invariants checked by the Cast3M test case are checked: the contact
pressures are non negative, the normalized Coulomb bound excess is below
1e-2 (Cast3M checks it at its own precision 2e-5), the deformed bottom
face does not transverse the floor and sliding does occur. In addition,
the total contact reaction is compared with the values recorded from
Cast3M with ``castem24``: FX = -10.5788, FY = -2.2881e-4 and FZ =
53.0177, with normal reactions within [0.0104, 0.2959]. The reactions
are recovered within 0.4-0.6%. This difference does not come from the time
steps: an independent resolution of the same discrete problem gives the
reactions of this test, FX = -10.5383 and FZ = 52.6979.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./Cast3MCoulomb3DTest \
       --mesh coulomb3d-block.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2 --constraint-strategy LagrangeMultipliers

The run takes about 12 minutes on a core. The registered variants are
``Cast3MCoulomb3DTestP`` (two ranks, unsymmetric MUMPS, ``--linearsolver
6``) and ``Cast3MCoulomb3DTestEliminationP`` (two ranks, HyprePCG
preconditioned by BoomerAMG, ``--linearsolver 7``, about 30 minutes). The
interior point resolutions of the same benchmark (issue #599) are
``Cast3MCoulomb3DTestIPM`` and ``Cast3MCoulomb3DTestIPMP`` (the
friction-only resolution, selected by the ``MFEM_MGIS_IPM_FRICTION``
environment variable) and ``Cast3MCoulomb3DTestIPMContact`` and
``Cast3MCoulomb3DTestIPMContactP`` (the full contact-friction resolution,
``MFEM_MGIS_IPM_CONTACT``): the same reference reactions are checked, the
parallel variants factorizing the coupled system by MUMPS. All the
variants above are in the stress tier, excluded from ``make check`` and
run by ``make check-all``, see `issue #589 <https://github.com/thelfer/mfem-mgis/issues/589>`__.

Cast3MCoulomb3DMeshFloorTest
----------------------------

The sources of this example live in mfem-mgis, in
``tests/Cast3MCoulomb3DMeshFloorTest.cxx``.

Description:

This test reproduces the Cast3M test case ``Coulomb3D`` with a rigid
floor built from the boundary of a mesh (issue #587): the analytic
floor defined by the implicit surface ``f(x, y, z, t) = z`` is replaced
by the thin slab [-6, 6] x [-1, 11] x [-0.1, 0], a grid of trilinear
hexahedra whose top face reads ``z = 0`` with the upward normal
(0, 0, 1), built in memory and passed to ``MeshRigidBody3D``. The slab
extends beyond the footprint of the block and beyond the sliding of its
bottom face, so that the contacted nodes never reach the edges of the
floor: the contact lies within the top facets, where the Hessian of the
signed distance vanishes and the consistent linearization is exact. The
floor being planar, the contact geometry is the one of
``Cast3MCoulomb3DTest`` and the reactions are identical to the ones of
that test, within the Cast3M tolerances: FX = -10.5383 and FZ =
+52.6979, the Coulomb bound excess is zero and the bottom face does not
transverse the floor.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./Cast3MCoulomb3DMeshFloorTest \
       --mesh coulomb3d-block.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2 --constraint-strategy LagrangeMultipliers

The options are the same as for ``Cast3MCoulomb3DTest``. The test is in
the stress tier, like the benchmarks it reproduces.

SSNP157RollerOnRubberTest
-------------------------

The sources of this test live in mfem-mgis, in
``tests/SSNP157RollerOnRubberTest.cxx``.

Description:

NAFEMS contact benchmark 5, test case SSNP157 of Code_Aster (V6.03.157): a
rigid steel roller drags a neo-Hookean rubber belt by Coulomb friction. The
belt is a 300 x 20 mm rectangle in plane strain and the roller is a rigid
circle of radius 30 mm which touches its upper face at the point ``A``. The
belt is neo-Hookean, :math:`W = C_10 (I_1 - 3)` with :math:`C_10 = 10` MPa,
the Poisson ratio is 0.49 as in the Code_Aster model and the friction
coefficient is 0.3 during the whole computation. The computation has two
stages: the roller is fixed and the bottom of the belt is pushed up by
3 mm, then the roller rotates clockwise by 360 degrees, the bottom being
held vertically and the right side being released: the belt is only held by
the friction and is free to move horizontally. The boundary conditions of a
problem can not be removed, hence each stage has its own problem, and the
displacements are the only state to be transferred. The mesh is built by
the test.

The reference is the horizontal displacement of ``A`` at the end of the
rotation, -175 mm within 0.5%: it is the mean of the results of several
codes. Without any slip nor strain the belt would move by the perimeter of
the roller, 188.5 mm. The standard tier checks a coarse mesh (60 x 5
elements, about 1% of error, hence a tolerance of 1.5%) and the stress tier
the mesh of the benchmark (120 x 10 quadrangles), which gives -175.72 mm,
0.41% above the reference (issue #598).

The rolling stage of this case was the source of issue #598: it fell into a
Newton orbit of period 3 to 5 inside a single internal solve, with the
contact and friction statuses frozen. The orbit came from the slipping
nodes which have to stick: in two dimensions the direction of the friction
force of a slipping node is only the sign of the augmented tangential
semi-multiplier, so that a node which has no equilibrium with its load goes
back and forth, the load jumping by twice the Coulomb bound at each
reversal. The orbit is broken by the two corrections of the review of
PR 584: the direction of the friction force can no longer reverse during a
Newton resolution, and a slipping node which moves against its friction
force goes back to stick between two resolutions. The motion of the roller
is also evaluated at the current position of the nodes: evaluating it at
the reference position of the nodes gives a false slip which grows up to
the 175 mm of the displacement of the belt. No chatter treatment is needed:
with these corrections the results are the same with and without it.

.. figure:: img/SSNP157RollerOnRubberScheme.png
    :align: center
    :alt: Scheme of the problem: a rigid roller touches the belt at the point A, the bottom is pushed up during the pressing, then the roller rotates and drags the belt by friction.

.. figure:: img/SSNP157RollerOnRubberResult.png
    :align: center
    :alt: Schematic deformed state after one revolution: the belt is dragged by the roller, its horizontal displacement is compared with the reference.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./SSNP157RollerOnRubberTest \
       --library libBehaviourTest.so \
       --behaviour NeoHookeanElasticity --parallel 0 \
       --linearsolver 2 --constraint-strategy LagrangeMultipliers \
       --length-elements 60 --height-elements 5

The Lagrange multiplier route is used here: with the elimination route, the
case needs the prediction and stops at step 161 of 240 on the mesh of the
benchmark, for a cause which is not known (issue #598). The variant
``SSNP157RollerOnRubberTestFine``, which uses ``--length-elements 120
--height-elements 10``, is in the stress tier. The interior point
resolutions of the same benchmark (issue #599) are
``SSNP157RollerOnRubberTestFineIPM`` and ``SSNP157RollerOnRubberTestFineIPMP``
(the friction-only resolution, ``MFEM_MGIS_IPM_FRICTION``) and
``SSNP157RollerOnRubberTestFineIPMContact`` and
``SSNP157RollerOnRubberTestFineIPMContactP`` (the full contact-friction
resolution, ``MFEM_MGIS_IPM_CONTACT``), on the mesh of the benchmark: on
the coarse mesh (60 x 5) the pressing stage of the full contact-friction
resolution is cleared by the path following (the restarts and the
Levenberg-Marquardt polish) and the rolling stage is a documented
weak-mode limitation of the coupled route (the belt held by friction
alone under drag: the augmented Lagrangian route is its resolution,
verified against the reference displacement); on the mesh of the
benchmark the pressing stage is cleared as well and the resolution fails
in the rolling stage (step 5 of 240, a non-finite correction): the same
weak-mode regime, a different failure mode, under investigation. See the
theory manual.

SSNP155SheetFormingTest
-----------------------

The sources of this test live in mfem-mgis, in
``tests/SSNP155SheetFormingTest.cxx``.

Description:

Code_Aster test SSNP155 (V6.03.155), NAFEMS contact benchmark 3: a rigid
punch bends a plastic sheet into a rigid die, then is removed. Half model
in plane strain, without friction, in mm, N and MPa. The sheet is 1 mm
thick and its half length is 60 mm; the punch is a circle of radius
23.5 mm which touches the middle ``A`` of the upper face of the sheet and
goes down by 28.5 mm, then goes up; the die is the half plane y <= 0 with a
groove of radius 25 mm centred 4 mm below its upper face and a fillet of
radius 4 mm. The sheet turns by about 80 degrees: the behaviour is written
with the Hencky strain measure, with von Mises plasticity and the hardening
table of the manual. The mesh is built by the test.

The manual states that a stabilisation is indispensable and uses a slow
dynamic computation: the quasi-static equilibrium becomes unstable when a
node of the upper face leaves the contact and the sheet jumps. The
stabilisation is here a linear viscosity of the behaviour, larger for the
complete case: without it the computation stops at 21.6 mm of stroke.

The force on the punch is read on the curve of Code_Aster in the manual, to
about 2 N: it is checked up to 15 mm of stroke, later it jumps when a node
leaves or enters the contact. The angle between the two wings of the sheet
is defined by the points of the lower face at 40 mm and 60 mm from the
symmetry plane: NAFEMS gives 20.50 degrees at the end of the stroke, and
the angles at 15 mm and after the removal of the punch are those of an
independent computation with beam elements, since the NAFEMS value after
the removal, 45.53 degrees, is not reproduced: the corrected computation
gives 48.19 degrees, as the beam model (48.20) and OptiStruct (48.38).

.. figure:: img/SSNP155SheetFormingScheme.png
    :align: center
    :alt: Scheme of the problem: a rigid punch touches the sheet at the point A, the die has a groove of radius 25 and a fillet of radius 4.

.. figure:: img/SSNP155SheetFormingResult.png
    :align: center
    :alt: Schematic deformed state at the end of the stroke: the sheet is bent into the die around the punch, the angle between its wings is the checked quantity.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./SSNP155SheetFormingTest libBehaviourTest.so

Only the first 15 mm of the stroke are computed: five forces within 3% and
the angle within 0.5 degree are checked. The variant
``SSNP155SheetFormingTestComplete``, which computes the whole stroke and
the removal of the punch, is in the stress tier. The test fails with a
small-strain behaviour, with yield stresses 5% too high or with a sharp
corner on the die (issue #598).
