ImposedNormalDisplacementUniaxialTensile2DTest
==============================================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/ImposedNormalDisplacementUniaxialTensile2DTest.cxx``.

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

.. figure:: ../img/ImposedNormalDisplacementUniaxialTensile2DScheme.png
    :align: center
    :alt: Scheme of the cyclic uniaxial tensile test.

.. figure:: ../img/ImposedNormalDisplacementUniaxialTensile2DResult.png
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
       --mesh multi_point_constraints/uniaxial2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.
