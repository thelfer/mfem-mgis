ImposedPressureTest2
====================

The sources of this example live in mfem-mgis, in
``tests/mechanics/ImposedPressureTest2.cxx``.

Description:

This test checks that the prediction of the solution gives the exact
solution for a linear elastic material submitted to an external
pressure: the predicted state solves the constrained linear problem,
hence the Newton iterations converge at the first iteration.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedPressureTest2 \
       --mesh mesh/cube.mesh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity
