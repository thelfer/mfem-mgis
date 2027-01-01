SmallMeshConstraintTest
=======================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/SmallMeshConstraintTest.cxx``.

Description:

This test is the regression test of the degeneracy check of the
constraint rows, see the review of PR 546: the entries of the rows of
the constraints enforced by Lagrange multipliers are proportional to
the area of the faces, hence they are compared to the norm of the row
and not to an absolute threshold nor to the largest entry of the
constraint matrix. A cube whose side is one micrometre, discretized
with four elements per side, is compressed with the normal displacement
being imposed on the top boundary, with both strategies, and a unit
cube whose corner elements are a million times smaller than the others
is compressed with the Lagrange multipliers strategy: the areas of the
faces of the constrained boundary span more than twelve orders of
magnitude.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront:
   [ parameters             , material ]
   [ First Lame Coefficient , 1e11     ];
   [ Shear Modulus          , 1e11     ];

   Boundary conditions:
   - the bottom boundary is clamped
   - the normal displacement is imposed on the top boundary through the
     ImposedNormalDisplacement multi-point constraint, whose strategy is
     Elimination or LagrangeMultipliers

   The meshes are built by the test: a cube of side 1e-6 m with 4x4x4
   elements and a unit cube with 3x3x3 elements whose corner elements
   are 1e-7 m wide.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 1 step from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./SmallMeshConstraintTest \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0
