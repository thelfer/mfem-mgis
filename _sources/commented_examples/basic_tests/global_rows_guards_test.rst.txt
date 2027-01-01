GlobalRowsGuardsTest
====================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/GlobalRowsGuardsTest.cxx``.

Description:

This test checks the guards checking the global rows of the constraints
enforced by Lagrange multipliers, see `issue #572 <https://github.com/thelfer/mfem-mgis/issues/572>`__: a column outside the
global true dof range, a degenerate (zero) row, a right-hand side whose
size does not match the number of global rows and a local column acting
on a Dirichlet degree of freedom are rejected. These guards fire in
sequential and parallel computations alike, hence the test runs
sequentially. A positive control checks that a well-formed global row is
accepted and enforced.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./GlobalRowsGuardsTest --mesh multi_point_constraints/uniform2d.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2 --nonlinear-solver ConstrainedNewton

The options are the same as for ``GlobalRowsTest``.
