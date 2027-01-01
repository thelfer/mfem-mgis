ConstraintLocalityTest
======================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/ConstraintLocalityTest.cxx``.

Description:

This test checks the guard ensuring that the rows of the constraints
enforced by Lagrange multipliers are processor-local in parallel
computations, see `issue #572 <https://github.com/thelfer/mfem-mgis/issues/572>`__: the multiplier rows are interleaved with
the degrees of freedom of the process owning them, hence the columns of
a multiplier row must lie in the local true dof range. A constraint
whose constraint matrix carries a column outside this range is rejected,
which reports the offending constraint, row and column. The guard fires
in parallel computations only: in sequential computations the global and
the local numberings are merged. A positive control checks that a
constraint whose rows are processor-local is accepted and that the
problem is solved.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ConstraintLocalityTest --mesh multi_point_constraints/uniform2d.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``. A parallel
variant of the test is registered: the negative cases run under
``mpirun -n 2``, as the guard fires in parallel computations only.
