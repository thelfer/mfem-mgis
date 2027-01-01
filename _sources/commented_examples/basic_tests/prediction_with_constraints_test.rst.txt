PredictionWithConstraintsTest
=============================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/PredictionWithConstraintsTest.cxx``.

Description:

This test checks the prediction in the presence of multi-point
constraints. The prediction takes the constraints into account, with
the strategies of the constraints: the constraints enforced by
elimination are eliminated in the prediction linear system and the
constraints enforced by Lagrange multipliers enter the coupled KKT
system of the prediction, whose solution yields the predicted Lagrange
multipliers, which warm start the next resolution. The test reproduces
the setup of ``ImposedNormalDisplacementEvolutionTest``: an evolving
normal displacement is imposed on the top boundary of a unit square,
while the normal displacement is constrained on the bottom and on the
left boundaries. Three cases are run: all the constraints are enforced
by elimination, the constraint imposing the evolving normal displacement
is enforced by Lagrange multipliers while the other constraints are
enforced by elimination, and all the constraints are enforced by Lagrange
multipliers. The solution is compared with the analytical solution of
the associated linear elasticity problem at every step, and the test
checks that the Newton iterations converge at the first iteration. The
test also checks that the reduced system arising from the elimination of
the constraints is solved with the elimination linear solver of the
problem, and it runs the cases with elastic moduli given in Pa, so that
the weights of the multiplier rows are checked.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./PredictionWithConstraintsTest \
       --mesh mesh/rectangle.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.
