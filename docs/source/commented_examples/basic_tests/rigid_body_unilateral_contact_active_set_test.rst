RigidBodyUnilateralContactActiveSetTest
=======================================

The sources of this example live in mfem-mgis, in
``tests/RigidBodyUnilateralContactActiveSetTest.cxx``.

Description:

This test moves a rigid body closer to a unit square, and then away
from it. It checks that the nodes in traction are released and that the
results do not depend on the previous time steps, for a flat punch, a
cylinder and a plane in contact with a corner of the square. It also
checks a side which does not face the rigid body and a surface which is
not defined everywhere.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactActiveSetTest \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the meshes are built by the test.
