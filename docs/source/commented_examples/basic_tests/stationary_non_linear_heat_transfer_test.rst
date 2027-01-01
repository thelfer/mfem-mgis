StationaryNonLinearHeatTransferTest
===================================

The sources of this example live in mfem-mgis, in
``tests/heat_transfer/StationaryNonLinearHeatTransferTest.cxx``.

Description:

This test checks the tridimensional stationary non linear heat transfer
behaviour integrator on a unit cube. The registered test cases are named
``StationaryNonLinearHeatTransferTest-1`` and
``StationaryNonLinearHeatTransferTest-2``, with the CG and the GMRES
linear solvers.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./StationaryNonLinearHeatTransferTest \
       --mesh mesh/cube.mesh --library libBehaviourTest.so \
       --behaviour StationaryNonLinearHeatTransfer --linearsolver 1

The options are the same as for ``ConstrainedSlidingTest``.
