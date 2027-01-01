RigidBodyUnilateralContactLargeRotationTest
===========================================

The sources of this test live in mfem-mgis, in
``tests/mechanics/RigidBodyUnilateralContactLargeRotationTest.cxx``.

Description:

This test verifies the consistent linearization of the unilateral contact
constraint under a large rotation of the indenter, `issue #582 <https://github.com/thelfer/mfem-mgis/issues/582>`__ (phase 3):
an elliptical indenter, whose semi-axes are 1.6 and 1.0, rotates about
its centre while descending on the top boundary of an elastic block. The
contact point slides over a significant part of the indenter and the
configuration at the end of the step differs from the configuration at
the beginning by 0.4 rad: with the frozen normal of the initial scheme,
the rows of the constraint would point in a direction which differs from
the normal at the contact by a macroscopic angle, whereas the consistent
linearization refreshes the normal at the deformed position of the nodes
at each active-set iteration and assembles the curvature term of the KKT
tangent.

.. figure:: ../img/RigidBodyUnilateralContactLargeRotationScheme.png
    :align: center
    :alt: Scheme of the block with the elliptical indenter rotating while descending.

.. figure:: ../img/RigidBodyUnilateralContactLargeRotationResult.png
    :align: center
    :alt: Schematic deformed mesh under the rotated indenter.


Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactLargeRotationTest \
       --mesh mesh/cube2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The Lagrange-multiplier variant is registered as
``RigidBodyUnilateralContactLargeRotationTestLM``.
