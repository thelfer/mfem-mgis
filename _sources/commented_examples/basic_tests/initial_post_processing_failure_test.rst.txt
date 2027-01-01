InitialPostProcessingFailureTest
================================

The sources of this example live in mfem-mgis, in
``tests/unit_tests/InitialPostProcessingFailureTest.cxx``.

Description:

This test checks that a failure of the initial post-processings makes
every process return from ``Simulation::run`` together: the failure of
a post-processing may be detected by one process only, and the branch
taken on the returned status must therefore be synchronised, else the
failing process and the other ones enter different collective sequences.
The test registers a post-processing whose initial post-processing
fails on the process 1 only and checks that the run returns the
unrecoverable error status on every process.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./InitialPostProcessingFailureTest --parallel 0

A parallel variant of the test is registered.
