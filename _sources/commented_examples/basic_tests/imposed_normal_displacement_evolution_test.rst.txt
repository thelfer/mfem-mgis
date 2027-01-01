ImposedNormalDisplacementEvolutionTest
======================================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/ImposedNormalDisplacementEvolutionTest.cxx``.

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

.. figure:: ../img/ImposedNormalDisplacementEvolutionScheme.png
    :align: center
    :alt: Scheme of the unit square with the evolving normal displacement.

.. figure:: ../img/ImposedNormalDisplacementEvolutionResult.png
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

   ./ImposedNormalDisplacementEvolutionTest \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.
