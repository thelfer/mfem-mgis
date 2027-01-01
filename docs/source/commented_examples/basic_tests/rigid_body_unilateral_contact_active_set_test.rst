RigidBodyUnilateralContactActiveSetTest
=======================================

The sources of this example live in mfem-mgis, in
``tests/mechanics/RigidBodyUnilateralContactActiveSetTest.cxx``.

Description:

This test moves a rigid body closer to a unit square, and then away
from it. It checks that the nodes in traction are released and that the
results do not depend on the previous time steps, for a flat punch, a
cylinder and a plane in contact with a corner of the square. It also
checks a side which does not face the rigid body, a surface which is
not defined everywhere, a square which lies on a line and is loaded by a
pressure, and a square pressed and sheared on a line with friction, whose
stick/slip statuses would cycle if they were all changed at each iteration.

.. figure:: ../img/RigidBodyUnilateralContactActiveSetScheme.png
    :align: center
    :alt: Scheme of the unit square: the rigid body comes closer and then moves away.

.. figure:: ../img/RigidBodyUnilateralContactActiveSetResult.png
    :align: center
    :alt: Schematic deformed states: the contact is active, then the rows are released.


Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactActiveSetTest \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the meshes are built by the test.
