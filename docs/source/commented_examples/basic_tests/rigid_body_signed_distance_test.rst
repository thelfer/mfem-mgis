RigidBodySignedDistanceTest
===========================

The sources of this example live in mfem-mgis, in
``tests/mechanics/RigidBodySignedDistanceTest.cxx``.

Description:

This test compares the signed distance, the normal and the Hessian of the
rigid bodies to exact values: ellipses and ellipsoids of any size; Hessian of
the distance to an ellipsoid in a plane of symmetry; bodies described by a mesh
when the closest point is an edge or a corner, when only a part of the boundary
is selected, when the mesh has been moved or contains an interface between two
materials; smoothing of the normals of the facets.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodySignedDistanceTest

This test does not solve a mechanical problem.
