ImposedNormalDisplacementUniaxialTensile3DTest
==============================================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/ImposedNormalDisplacementUniaxialTensile3DTest.cxx``.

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

.. figure:: ../img/ImposedNormalDisplacementUniaxialTensile3DScheme.png
    :align: center
    :alt: Scheme of the cyclic uniaxial tensile test on the unit cube.

.. figure:: ../img/ImposedNormalDisplacementUniaxialTensile3DResult.png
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
       --mesh multi_point_constraints/uniaxial3d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.
