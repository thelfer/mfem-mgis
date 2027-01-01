StrategyParameterTest
=====================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/StrategyParameterTest.cxx``.

Description:

This test checks the ``Strategy`` parameter of the multi-point
constraints: the parameter reads either the name of the strategy or a
dictionary whose single key is the name of the strategy and whose value
is a dictionary of the method parameters of the strategy, for instance
``{"Strategy", {"Elimination": {"Method": "SchurComplement"}}}``. The
test checks the parsing of the accepted forms, the rejection of the
invalid forms and the fact that the methods which are not implemented
yet are rejected by the enforcement machinery with a meaningful error
message. It also checks the ``Tolerance`` method parameter of the
elimination strategy and the ``MultiplierResidualTolerance`` method
parameter of the Lagrange multipliers strategy.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./StrategyParameterTest --mesh mesh/rectangle.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.
