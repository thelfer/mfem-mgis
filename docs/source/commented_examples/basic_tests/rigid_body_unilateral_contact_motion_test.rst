RigidBodyUnilateralContactMotionTest
====================================

The sources of this example live in mfem-mgis, in
``tests/mechanics/RigidBodyUnilateralContactMotionTest.cxx``.

Description:

This test checks the unilateral contact with a rigid body carrying a
prescribed motion. The kinematics of the moving bodies is first checked
against hand-made values: a rotating and translating line and a
translating circle. The constraint is then checked on the unit square
in the hypothesis of plane strain: a flat rigid punch, modelled by a
line translating downward, descends on the top boundary and the
solution is compared with the analytical solution; a circle translating
downward indents the top boundary: the nodal contact forces are
positive and the nodes do not penetrate the body at their deformed
position, which is guaranteed by default, where the gap is measured at
the deformed position, and the small strain solution differs from the
default one. The motion can also be added after the constraint has been
added to the problem: the contact normal is refreshed and the solution
still matches the analytical solution.

.. figure:: ../img/RigidBodyUnilateralContactMotionScheme.png
    :align: center
    :alt: Scheme of the block with the flat rigid punch carrying a prescribed motion, descending on the top boundary.

.. figure:: ../img/RigidBodyUnilateralContactMotionResult.png
    :align: center
    :alt: Deformed mesh of the block under the descending punch.


Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactMotionTest \
       --mesh mesh/fracture2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``RigidBodyUnilateralContactTest``.
