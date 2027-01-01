RigidBodyCoulombFrictionTest
============================

The sources of this test live in mfem-mgis, in
``tests/mechanics/RigidBodyCoulombFrictionTest.cxx``.

Description:

.. figure:: ../img/RigidBodyFrictionScheme.png
    :align: center
    :alt: Scheme of the block sheared on a rigid foundation with friction.

.. figure:: ../img/RigidBodyCoulombFrictionResult.png
    :align: center
    :alt: Schematic deformed mesh at the end of the shear.

This test checks the contact and the friction laws at each node of the
contact boundary, in 2D and 3D, of the augmented Lagrangian Coulomb
friction of the ``RigidBodyUnilateralContact`` constraint, reproduced
from the Code_Aster R5.03.52 algorithm. The cases are: the deep shear load case,
whose load sits exactly at the Coulomb saturation bound; the slip and
restick case; the turning rigid plane, with ``mu = 0`` and
``mu = 0.3``; the 3D slip-direction change; and the Dirichlet boundary
touching the contact, whose corner node has an essential degree of
freedom. The reference forces are given by an independent non linear
Gauss-Seidel algorithm on the condensed problem (`issue #547 <https://github.com/thelfer/mfem-mgis/issues/547>`__). At each
time step, the gap, the sign and the complementarity of the normal
forces, the Coulomb bound and the saturation residual of the tangential
forces are checked at each contacted node, with a tolerance of 1e-7.

Each case is run twice: once with the default prediction and once with
the prediction policy enabled. The prediction is friction-aware
(`issue #593 <https://github.com/thelfer/mfem-mgis/issues/593>`__: the
saturated loads of the slipping nodes and the consistent friction tangent
enter the prediction system, with the friction state carried over from
the previous resolution), but the final resolution is unaffected by it:
the two runs must agree on the unknowns at every time step, and the
contact and friction laws must be satisfied in both runs.

The resolution route is selected through ``--constraint-strategy``:

- ``LagrangeMultipliers`` (the acceptance route): the contact and the
  friction are a single monolithic Karush-Kuhn-Tucker system whose
  multipliers are the exact normal and tangential contact forces; the
  default Newton relative tolerance is 1e-5;
- ``Elimination`` (the symmetric, multiplier-free route, `issue #588 <https://github.com/thelfer/mfem-mgis/issues/588>`__): the
  rows are slaved, the reduced system is symmetric positive definite and
  solvable by CG, the friction bound reads the back-computed multiplier
  estimates, refreshed at each Newton step from the residual of the current
  iterate, whose accuracy is proportional to the Newton tolerance: the
  default relative tolerance of the route is 1e-8.

The algorithm is described in the theory manual, :ref:`Unilateral contact
and Coulomb friction <mfem_mgis_theory_contact_friction>`.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyCoulombFrictionTest \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2 --constraint-strategy LagrangeMultipliers

The registered variants are ``RigidBodyCoulombFrictionTestP`` (three
ranks, unsymmetric MUMPS, ``--linearsolver 6``),
``RigidBodyCoulombFrictionTestElimination`` (sequential UMFPack) and
``RigidBodyCoulombFrictionTestEliminationP`` (two ranks, HyprePCG
preconditioned by BoomerAMG, ``--linearsolver 7``).
