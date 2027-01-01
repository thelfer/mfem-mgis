MicromorphicDamage3DTest
========================

The sources of this example live in mfem-mgis, in
``tests/micromorphic_damage/MicromorphicDamage3DTest.cxx``.

Description:

This test describes the failure of a bar with a defect, using an
alternate minimization algorithm between a mechanical model and a model
describing damage evolution, in three dimensions, with the
MicromorphicDamageII behaviour.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MicromorphicDamage3DTest --mesh micromorphic_damage/bar-with-defect-3D.msh \
       --library libBehaviourTest.so \
       --behaviour MicromorphicDamageII --linearsolver 0 \
       --parallel 0

The options are the same as for ``ConstrainedSlidingTest``.
