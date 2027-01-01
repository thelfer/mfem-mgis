SSNP157RollerOnRubberTest
=========================

The sources of this test live in mfem-mgis, in
``tests/mechanics/SSNP157RollerOnRubberTest.cxx``.

Description:

NAFEMS contact benchmark 5, test case SSNP157 of Code_Aster (V6.03.157): a
rigid steel roller drags a neo-Hookean rubber belt by Coulomb friction. The
belt is a 300 x 20 mm rectangle in plane strain and the roller is a rigid
circle of radius 30 mm which touches its upper face at the point ``A``. The
belt is neo-Hookean, :math:`W = C_10 (I_1 - 3)` with :math:`C_10 = 10` MPa,
the Poisson ratio is 0.49 as in the Code_Aster model and the friction
coefficient is 0.3 during the whole computation. The computation has two
stages: the roller is fixed and the bottom of the belt is pushed up by
3 mm, then the roller rotates clockwise by 360 degrees, the bottom being
held vertically and the right side being released: the belt is only held by
the friction and is free to move horizontally. The boundary conditions of a
problem can not be removed, hence each stage has its own problem, and the
displacements are the only state to be transferred. The mesh is built by
the test.

The reference is the horizontal displacement of ``A`` at the end of the
rotation, -175 mm within 0.5%: it is the mean of the results of several
codes. Without any slip nor strain the belt would move by the perimeter of
the roller, 188.5 mm. The standard tier checks a coarse mesh (60 x 5
elements, about 1% of error, hence a tolerance of 1.5%) and the stress tier
the mesh of the benchmark (120 x 10 quadrangles), which gives -175.72 mm,
0.41% above the reference (issue #598).

The rolling stage of this case was the source of issue #598: it fell into a
Newton orbit of period 3 to 5 inside a single internal solve, with the
contact and friction statuses frozen. The orbit came from the slipping
nodes which have to stick: in two dimensions the direction of the friction
force of a slipping node is only the sign of the augmented tangential
semi-multiplier, so that a node which has no equilibrium with its load goes
back and forth, the load jumping by twice the Coulomb bound at each
reversal. The orbit is broken by the two corrections of the review of
PR 584: the direction of the friction force can no longer reverse during a
Newton resolution, and a slipping node which moves against its friction
force goes back to stick between two resolutions. The motion of the roller
is also evaluated at the current position of the nodes: evaluating it at
the reference position of the nodes gives a false slip which grows up to
the 175 mm of the displacement of the belt. No chatter treatment is needed:
with these corrections the results are the same with and without it.

.. figure:: ../img/SSNP157RollerOnRubberScheme.png
    :align: center
    :alt: Scheme of the problem: a rigid roller touches the belt at the point A, the bottom is pushed up during the pressing, then the roller rotates and drags the belt by friction.

.. figure:: ../img/SSNP157RollerOnRubberResult.png
    :align: center
    :alt: Schematic deformed state after one revolution: the belt is dragged by the roller, its horizontal displacement is compared with the reference.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./SSNP157RollerOnRubberTest \
       --library libBehaviourTest.so \
       --behaviour NeoHookeanElasticity --parallel 0 \
       --linearsolver 2 --constraint-strategy LagrangeMultipliers \
       --length-elements 60 --height-elements 5

The Lagrange multiplier route is used here: with the elimination route, the
case needs the prediction and stops at step 161 of 240 on the mesh of the
benchmark, for a cause which is not known (issue #598). The variant
``SSNP157RollerOnRubberTestFine``, which uses ``--length-elements 120
--height-elements 10``, is a heavy test. The interior point resolutions of
the same benchmark (issue #599) are ``SSNP157RollerOnRubberTestIPMContact``,
``SSNP157RollerOnRubberTestFineIPMContact`` and their two-process variants,
whose names end with ``P`` (the full contact-friction resolution, selected by
the ``MFEM_MGIS_IPM_CONTACT`` environment variable), and
``SSNP157RollerOnRubberTestIPM``, ``SSNP157RollerOnRubberTestFineIPM`` and
``SSNP157RollerOnRubberTestFineIPMP`` (the friction-only resolution,
``MFEM_MGIS_IPM_FRICTION``). Their categories are given in the developer
guide. The belt is compressed, then only held by the contact and by the
friction during the rolling stage: the structural tangent computed without
the contact is not positive definite, see the theory manual.
