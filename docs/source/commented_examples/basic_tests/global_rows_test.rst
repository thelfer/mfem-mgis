GlobalRowsTest
==============

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/GlobalRowsTest.cxx``.

Description:

This test checks the global rows of the constraints enforced by Lagrange
multipliers, see `issue #572 <https://github.com/thelfer/mfem-mgis/issues/572>`__. A global row is a constraint row whose
columns are numbered in the global true degrees of freedom and whose
columns span several processes: the enforcement splits it into its local
part, appended to the multiplier matrix, and its remote part, carried by
the parallel multiplier matrix as an off-diagonal entry of the coupled
KKT system. The test constraint ties the horizontal displacement of two
nodes of the mesh through a single global row emitted on the process
owning the first node. Two load cases are considered, on a unit square
in the hypothesis of plane strain: a passive case, where the tied
quantity takes the value given by the analytical solution, and an active
case, where the tied displacement is imposed through a right-hand side
different from the value taken by the unconstrained solution. Three
further cases check the generalisation of the global rows: a constraint
exposing several global rows, a constraint exposing a single global row
whose columns span three processes and a problem mixing the tie rows
synthesised from the coarse couplings and a global row.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./GlobalRowsTest --mesh multi_point_constraints/uniform2d.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2 --nonlinear-solver ConstrainedNewton

The options are the same as for ``ConstrainedSlidingTest``.
