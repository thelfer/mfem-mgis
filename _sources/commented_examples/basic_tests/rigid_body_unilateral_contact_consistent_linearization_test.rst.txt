RigidBodyUnilateralContactConsistentLinearizationTest
=====================================================

The sources of this test live in mfem-mgis, in
``tests/mechanics/RigidBodyUnilateralContactConsistentLinearizationTest.cxx``.

Description:

This test verifies the consistent linearization of the unilateral contact
constraint with an analytic rigid body, `issue #582 <https://github.com/thelfer/mfem-mgis/issues/582>`__: a circular indenter
presses the top boundary of an elastic block under the finite strain
hypothesis, with a significant indentation. The contact normal is
evaluated at the deformed position of the nodes and refreshed at each
active-set iteration, so that the direction of the constraint follows the
actual contact point.

.. figure:: ../img/RigidBodyUnilateralContactConsistentLinearizationScheme.png
    :align: center
    :alt: Scheme of the block with the circular indenter: the indentation is computed twice with the same total indentation but two different time discretizations.

.. figure:: ../img/RigidBodyUnilateralContactConsistentLinearizationResult.png
    :align: center
    :alt: Schematic deformed mesh under the indenter.


The final equilibrium state of a quasi-static unilateral contact problem
with a linear elastic body depends only on the final position of the
indenter, not on the path followed to reach it: it is the solution of the
variational inequality defined by the final position of the indenter. The
indentation is therefore computed twice, with the same total indentation
but two different time discretizations: the two final states must agree,
which is the path-independence check of the mechanism.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactConsistentLinearizationTest \
       --mesh mesh/cube2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The algorithm is described in the theory manual, :ref:`Unilateral contact
and Coulomb friction <mfem_mgis_theory_contact_friction>`.
