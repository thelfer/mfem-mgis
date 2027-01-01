RigidBodyUnilateralContactCurvatureTest
=======================================

The sources of this test live in mfem-mgis, in
``tests/mechanics/RigidBodyUnilateralContactCurvatureTest.cxx``.

Description:

This test verifies the curvature term of the KKT tangent of the
unilateral contact constraint with an analytic rigid body, `issue #582 <https://github.com/thelfer/mfem-mgis/issues/582>`__:
the same circular indentation as in
``RigidBodyUnilateralContactConsistentLinearizationTest``. The contact
rows being refreshed at the deformed position of the nodes, the rows of
the constraint depend on the unknowns and the consistent tangent of the
KKT system contains the term

.. figure:: ../img/RigidBodyUnilateralContactCurvatureScheme.png
    :align: center
    :alt: Scheme of the block with the circular indenter: the contact rows are refreshed at the deformed position of the nodes.

.. figure:: ../img/RigidBodyUnilateralContactCurvatureResult.png
    :align: center
    :alt: Schematic deformed mesh under the indenter.


.. math::

   \sum_i \lambda_i\, h_i\, \sigma_i\, \nabla^2 d(\mathbf{x}_i +
   \mathbf{u}_i, t)

accumulated by ``accumulateCurvatureHessian``. The test checks the
signed-distance Hessian of the circle against the
finite-difference Hessian of the normal field (relative error ~2e-11),
the weights of the enforcement against the converged multipliers
(~2e-9), the no-op of the curvature term under the small strain
hypothesis, and the coarse/fine agreement of the indentation end-to-end.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactCurvatureTest \
       --mesh mesh/cube2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The parallel and Lagrange-multiplier variants are registered as
``RigidBodyUnilateralContactCurvatureTestP``,
``RigidBodyUnilateralContactCurvatureTestLM`` and
``RigidBodyUnilateralContactCurvatureTestLMP``.
