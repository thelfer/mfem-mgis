ConstraintNonRegressionTest
===========================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/ConstraintNonRegressionTest.cxx``.

Description:

This file gathers the non-regression tests of the enforcement of the
multi-point constraints, of the prediction and of the convergence
criteria: each check describes the defect it covers. The checks run in
sequential and in parallel computations, on any number of processes,
unless they are restricted to one of them.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ConstraintNonRegressionTest --library libBehaviourTest.so \
       --parallel 0

Parallel variants of the test are registered, on two, three and four
processes.
