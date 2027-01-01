UniformNormalDisplacement3DTest
===============================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/UniformNormalDisplacement3DTest.cxx``.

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

.. figure:: ../img/UniformNormalDisplacement3DScheme.png
    :align: center
    :alt: Scheme of the pressurised unit cube with the uniform normal
      displacement.

.. figure:: ../img/UniformNormalDisplacement3DResult.png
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
       --mesh multi_point_constraints/uniform3d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.
