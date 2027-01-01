UniformNormalDisplacementTest
=============================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/UniformNormalDisplacementTest.cxx``.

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

.. figure:: ../img/UniformNormalDisplacementScheme.png
    :align: center
    :alt: Scheme of the pressurised unit square with the uniform normal
      displacement.

.. figure:: ../img/UniformNormalDisplacementResult.png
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
       --mesh multi_point_constraints/uniform2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.
