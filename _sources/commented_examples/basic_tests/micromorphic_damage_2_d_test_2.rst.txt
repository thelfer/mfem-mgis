MicromorphicDamage2DTest2
=========================

The sources of this example live in mfem-mgis, in
``tests/micromorphic_damage/MicromorphicDamage2DTest2.cxx``.

Description:

This test describes the failure of a bar using an alternate minimization
algorithm between a mechanical model and a model describing damage
evolution, in two dimensions, with the MicromorphicDamageII behaviour.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MicromorphicDamage2DTest2 --mesh mesh/bar.msh \
       --library libBehaviourTest.so \
       --behaviour MicromorphicDamageII --linearsolver 0 \
       --parallel 0

The options are the same as for ``ConstrainedSlidingTest``.
