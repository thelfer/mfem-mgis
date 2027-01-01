ImposedNormalDisplacement3DTest
===============================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/ImposedNormalDisplacement3DTest.cxx``.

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

.. figure:: ../img/ImposedNormalDisplacement3DScheme.png
    :align: center
    :alt: Scheme of the unit cube with the imposed normal displacement.

.. figure:: ../img/ImposedNormalDisplacement3DResult.png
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
       --mesh multi_point_constraints/cube3d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.
