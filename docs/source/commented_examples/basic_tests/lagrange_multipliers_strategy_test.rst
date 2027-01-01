LagrangeMultipliersStrategyTest
===============================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/LagrangeMultipliersStrategyTest.cxx``.

Description:

This test checks the constraints enforced by Lagrange multipliers with
an iterative linear solver and a loose tolerance, for a disc which
slides slightly on a unit square at each time step, for a disc on a
square whose lower part is much stiffer, for a disc on a square whose
stiffness decreases between two time steps and for a disc in contact
with a node of a symmetry plane enforced by elimination. It also checks
that redundant constraints are rejected and that very small elements
are accepted.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./LagrangeMultipliersStrategyTest \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the meshes are built by the test.
