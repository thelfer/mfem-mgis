RigidBodyUnilateralContactSphereTest
====================================

The sources of this test live in mfem-mgis, in
``tests/mechanics/RigidBodyUnilateralContactSphereTest.cxx``.

Description:

An elastic cube is pressed on a rigid sphere, without friction, in one time
step. The indentation is not small: the normal at the deformed position of a
node differs from the one at its initial position. The test checks that no node
penetrates the sphere, that the nodes which carry a force lie on it, and that
these forces are normal to the sphere at the deformed position. With the
``LagrangeMultipliers`` strategy, it also checks that the number of Newton
iterations is the one of a quadratic convergence, which requires the curvature
of the sphere in the tangent operator.

The variants ``RigidBodyUnilateralContactSphereTestP``,
``RigidBodyUnilateralContactSphereTestElimination`` and
``RigidBodyUnilateralContactSphereTestEliminationP`` run the same case on three
processes and with the ``Elimination`` strategy.
