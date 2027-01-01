ImposedPressureTest
===================

The sources of this example live in mfem-mgis, in
``tests/mechanics/ImposedPressureTest.cxx``.

Description:

This test checks that the uniform pressure boundary condition works as
expected: a uniform pressure is imposed on one face of a unit cube and
the results are compared to the reference file
``IsotropicLinearElasticity.ref``. The registered test case is named
``ImposedPressureTest-IsotropicLinearElasticity``.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront

   The mesh cube.mesh is a unit cube.

   Solver : UMFPackSolver

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedPressureTest \
       --mesh mesh/cube.mesh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --reference-file references/IsotropicLinearElasticity.ref

The options are the same as for ``ConstrainedSlidingTest``.
