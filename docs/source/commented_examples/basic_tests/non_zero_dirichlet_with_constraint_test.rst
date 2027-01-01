NonZeroDirichletWithConstraintTest
==================================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/NonZeroDirichletWithConstraintTest.cxx``.

Description:

This test checks that the constrained Newton solver preserves the
values of non zero Dirichlet boundary conditions in presence of
multi-point constraints. The projection of the unknowns onto the
feasible set of the constraints rebuilds the unknowns from the
particular solution of the constraints and the lifting map, which
carries no essential value: the values imposed by the Dirichlet
boundary conditions must be preserved by the projection, else they are
erased and the homogeneous problem is solved. The plate of
``dirichlet-plate.msh`` is submitted to the uniform vertical displacement
``delta`` on its top edge, imposed by a Dirichlet boundary condition,
while the normal displacement is prescribed to zero on its bottom edge
by the ``ImposedNormalDisplacement`` multi-point constraint, enforced
by Lagrange multipliers or by elimination. The solution is the uniaxial
stress state and is checked at every node, with and without prediction.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./NonZeroDirichletWithConstraintTest \
       --mesh multi_point_constraints/dirichlet-plate.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.
