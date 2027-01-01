BoundaryConditionDisjointnessTest
=================================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/BoundaryConditionDisjointnessTest.cxx``.

Description:

This test checks that a degree of freedom involved in a multi-point
constraint cannot be handled by another multi-point constraint or by an
essential boundary condition. It also checks the accepted cases, e.g.
a contact boundary adjacent to a clamped boundary: two multi-point
constraints on adjacent boundaries sharing a corner node are accepted,
these constraints handling different degrees of freedom at this node,
and a unilateral constraint may share nodes with an essential boundary
condition.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./BoundaryConditionDisjointnessTest \
       --mesh mesh/rectangle.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.
