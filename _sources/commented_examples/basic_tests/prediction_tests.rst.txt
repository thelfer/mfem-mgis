PredictionTest and PredictionTest2
==================================

The sources of these examples live in mfem-mgis, in
``tests/unit_tests/PredictionTest.cxx`` and ``tests/unit_tests/PredictionTest2.cxx``.

Description:

These tests check the prediction of the unknowns at the beginning of a
time step. The second test checks that the prediction gives the exact
solution of a linear elastic problem.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./PredictionTest --mesh mesh/cube.mesh --library libBehaviourTest.so \
       --parallel 0
   ./PredictionTest2 --mesh mesh/cube.mesh --library libBehaviourTest.so \
       --parallel 0

A parallel variant of each test is registered.
