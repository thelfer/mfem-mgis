UnilateralRevertSubSteppingTest
===============================

The sources of this example live in mfem-mgis, in
``tests/mechanics/UnilateralRevertSubSteppingTest.cxx``.

Description:

This test checks that the state of a unilateral constraint is discarded
by ``revert``, so that dividing a time step and resolving it in two
sub-steps gives the same result as resolving it directly in two time
steps from the beginning: two identical problems with a unilateral
contact on a cylinder whose centre moves linearly with time are
compared, and the intermediate and final solutions, the active-set
iteration counts and the active set after the revert must match.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./UnilateralRevertSubSteppingTest --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the mesh is built by the test.
