MeshRigidBodyActiveSetTest
==========================

The sources of this example live in mfem-mgis, in
``tests/mechanics/MeshRigidBodyActiveSetTest.cxx``.

Description:

This test checks the convergence of the contact of a block on bodies described
by a mesh whose edges and corners matter: a sharp wedge which does not touch the
block, a rectangular punch whose sides are aligned with nodes of the block, and
whose solution must not depend on the numbering of its sides, and a cylindrical
die made of facets, whose normals are smoothed and whose reaction is compared to
the one of the exact cylinder.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MeshRigidBodyActiveSetTest --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2
