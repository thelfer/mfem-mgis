Cast3MCoulomb3DMeshFloorTest
============================

The sources of this example live in mfem-mgis, in
``tests/mechanics/Cast3MCoulomb3DMeshFloorTest.cxx``.

Description:

This test reproduces the Cast3M test case ``Coulomb3D`` with a rigid
floor built from the boundary of a mesh (issue #587): the analytic
floor defined by the implicit surface ``f(x, y, z, t) = z`` is replaced
by the thin slab [-6, 6] x [-1, 11] x [-0.1, 0], a grid of trilinear
hexahedra whose top face reads ``z = 0`` with the upward normal
(0, 0, 1), built in memory and passed to ``MeshRigidBody3D``. The slab
extends beyond the footprint of the block and beyond the sliding of its
bottom face, so that the contacted nodes never reach the edges of the
floor: the contact lies within the top facets, where the Hessian of the
signed distance vanishes and the consistent linearization is exact. The
floor being planar, the contact geometry is the one of
``Cast3MCoulomb3DTest`` and the reactions are identical to the ones of
that test, within the Cast3M tolerances: FX = -10.5383 and FZ =
+52.6979, the Coulomb bound excess is zero and the bottom face does not
transverse the floor.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./Cast3MCoulomb3DMeshFloorTest \
       --mesh mechanics/coulomb3d-block.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2 --constraint-strategy LagrangeMultipliers

The options are the same as for ``Cast3MCoulomb3DTest``. The test is in
the stress tier, like the benchmarks it reproduces.
