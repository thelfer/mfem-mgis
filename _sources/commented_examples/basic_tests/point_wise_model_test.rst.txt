PointWiseModelTest
==================

The sources of this example live in mfem-mgis, in
``tests/PointWiseModelTest.cxx`` and ``tests/PointWiseModelTest-2.cxx``.

Description:

These tests show how to evaluate point-wise models: the first test
evaluates a simple model of shrinkage of Uranium dioxide under
irradiation on a partial quadrature space, and the second test checks
the ``PointWiseModel`` class itself.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./PointWiseModelTest --mesh bar.msh --parallel 0
   ./PointWiseModelTest-2 --mesh bar.msh --parallel 0

A parallel variant of each test is registered.
