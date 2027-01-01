RepeatedResolutionTest
======================

The sources of this example live in mfem-mgis, in
``tests/unit_tests/RepeatedResolutionTest.cxx``.

Description:

This test checks that a non linear evolution problem can be solved
several times within the same time step and that update and revert are
correctly taken into account. The problem is solved twice per time
step, with a shared effective convergence criterion, and both
resolutions must converge to the same solution. The update and revert
operations are then checked: revert discards the state at the end of
the time step while update commits it, so that the next time step
starts from the committed state.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RepeatedResolutionTest --mesh unit_tests/beam-tet.mesh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0

The options are the same as for ``ConstrainedSlidingTest``.
