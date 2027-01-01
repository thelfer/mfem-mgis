MicromorphicDamage2DTest
========================

The sources of this example live in mfem-mgis, in
``tests/micromorphic_damage/MicromorphicDamage2DTest.cxx``.

Description:

This test checks the bidimensional micromorphic damage behaviour
integrator on a bar, with the Miehe phase field damage behaviour.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MicromorphicDamage2DTest --mesh mesh/bar.msh \
       --library libBehaviourTest.so \
       --behaviour MiehePhaseFieldDamage --linearsolver 0 \
       --parallel 0

The options are the same as for ``ConstrainedSlidingTest``.
