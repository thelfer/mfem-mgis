Cast3MCoulomb3DTest
===================

The sources of this test live in mfem-mgis, in
``tests/mechanics/Cast3MCoulomb3DTest.cxx``.

Description:

This test reproduces the Cast3M test case ``Coulomb3D``: a three
dimensional block in unilateral contact with Coulomb friction on a rigid
floor, pressed onto the floor and then sheared. The block occupies
``[-5, 5] x [0, 10] x [0.1, 8.1]`` and is discretized with the uniform
17 x 17 x 17 grid of trilinear hexahedra of ``coulomb3d-block.msh``
(4913 CUB8 elements), as in the Cast3M test case. The material is the
linear elasticity of ``Coulomb3D.dgibi`` (E = 1.0e1, nu = 0.32) and the
friction coefficient is ``mu = 0.2``. The three components of the
displacement are prescribed on the top face: the vertical displacement
is ramped to -0.5 over the time interval [0, 1] and held, then the
horizontal displacement is ramped to +0.6 over [1, 2]. The time loop
covers [0, 2] with the 8 time steps of the Cast3M test case: the
``--number-of-steps`` option changes this number.

.. figure:: ../img/Cast3MCoulomb3DScheme.png
    :align: center
    :alt: Scheme of the block pressed onto the rigid floor then sheared.

.. figure:: ../img/Cast3MCoulomb3DResult.png
    :align: center
    :alt: Schematic deformed mesh at the end of the shear.


The invariants checked by the Cast3M test case are checked: the contact
pressures are non negative, the normalized Coulomb bound excess is below
1e-2 (Cast3M checks it at its own precision 2e-5), the deformed bottom
face does not transverse the floor and sliding does occur. In addition,
the total contact reaction is compared with the values recorded from
Cast3M with ``castem24``: FX = -10.5788, FY = -2.2881e-4 and FZ =
53.0177, with normal reactions within [0.0104, 0.2959]. The reactions
are recovered within 0.4-0.6%. This difference does not come from the time
steps: an independent resolution of the same discrete problem gives the
reactions of this test, FX = -10.5383 and FZ = 52.6979.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./Cast3MCoulomb3DTest \
       --mesh mechanics/coulomb3d-block.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2 --constraint-strategy LagrangeMultipliers

The run takes about 12 minutes on a core. The registered variants are
``Cast3MCoulomb3DTestP`` (two ranks, unsymmetric MUMPS, ``--linearsolver
6``) and ``Cast3MCoulomb3DTestEliminationP`` (two ranks, HyprePCG
preconditioned by BoomerAMG, ``--linearsolver 7``, about 30 minutes). The
interior point resolutions of the same benchmark (issue #599) are
``Cast3MCoulomb3DTestIPM`` and ``Cast3MCoulomb3DTestIPMP`` (the
friction-only resolution, selected by the ``MFEM_MGIS_IPM_FRICTION``
environment variable) and ``Cast3MCoulomb3DTestIPMContact`` and
``Cast3MCoulomb3DTestIPMContactP`` (the full contact-friction resolution,
``MFEM_MGIS_IPM_CONTACT``): the same reference reactions are checked, the
parallel variants factorizing the coupled system by MUMPS. The categories of
these tests are given in the developer guide, see also `issue #589
<https://github.com/thelfer/mfem-mgis/issues/589>`__.
