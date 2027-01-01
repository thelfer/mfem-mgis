RigidBodyFrictionReferenceTest
==============================

The sources of this test live in mfem-mgis, in
``tests/mechanics/RigidBodyFrictionReferenceTest.cxx``.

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
