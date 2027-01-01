ParallelReferenceNormTest
=========================

The sources of this example live in mfem-mgis, in
``tests/unit_tests/ParallelReferenceNormTest.cxx``.

Description:

This test guards the invariant that the residual norm feeding the
reference norm of the resolution is the same on all the processes in
parallel computations. The reference norm drives the convergence
criteria, the active-set release tolerance and the multiplier residual
gate: if it were process-local, the convergence verdicts could diverge
across processes. The test loads a mesh partitioned so that one process
owns most of the elements, applies a pressure load concentrated on the
boundary owned by that process and solves one time step: the reported
reference norm must be the same on all the processes.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ParallelReferenceNormTest --mesh mesh/fracture2d.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.
