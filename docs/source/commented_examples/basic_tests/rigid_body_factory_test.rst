RigidBodyFactoryTest
====================

The sources of this example live in mfem-mgis, in
``tests/mechanics/RigidBodyFactoryTest.cxx``.

Description:

This test checks the rigid body infrastructure: the ``RigidBodyFactory``
builds the six registered bodies from parameters and refuses the
unknown names and the invalid parameters; a rigid body built by a
time-independent implicit surface accepts a rigid-body motion, while a
time-dependent one refuses it; the type-erased handle shares the body;
a rigid body can be registered at the mesh discretization level with
``addRigidBody`` and retrieved with ``getRigidBody``; finally the
unilateral contact constraint is built by the ``ConstraintFactory``
from a ``Body`` parameter, which is either a factory argument or the
name of a rigid body registered in the mesh discretization.

.. figure:: ../img/RigidBodyFactoryScheme.png
    :align: center
    :alt: Scheme of the block with the flat rigid punch built from parameters.

.. figure:: ../img/RigidBodyFactoryResult.png
    :align: center
    :alt: Deformed mesh of the block under the flat punch.


Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyFactoryTest --mesh mesh/fracture2d.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``RigidBodyUnilateralContactTest``.
