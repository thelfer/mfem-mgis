MeshRigidBodyTest
=================

The sources of this example live in mfem-mgis, in
``tests/mechanics/MeshRigidBodyTest.cxx``.

Description:

This test checks the mesh-based rigid bodies of issue #587, whose outer
surface is the boundary of an ``mfem::Mesh``: the signed distance is the
signed minimum distance to the boundary facets, evaluated in the body
frame, and the normal is the facet normal at the closest point,
piecewise constant and exact within a facet. The two- and
three-dimensional bodies reproduce ``LineRigidBody2D`` and
``PlaneRigidBody3D``: the distance and the normal are checked against
the analytic values, above, below and beyond the floor; the Hessian of
the signed distance vanishes within a facet, and is not available at the
edges and at the corners, where the normal jumps. The rigid-body
motion, a uniform translation plus a rotation, is composed with the
facet queries as in the analytic bodies, and can be added after the
construction of the body. The facets extracted from a mesh file follow
the orientation of the mesh: the normals of the unit square and of the
unit cube point outward; ``BoundaryAttributes`` selects the boundary
elements and ``ReverseNormals`` reverses the normals. The
``RigidBodyFactory`` builds the bodies under the name ``Mesh``, which
dispatches on the spatial dimension of the mesh file, the invalid
parameters are refused and a message is registered, the body built from
a closed mesh reports a negative distance inside the body, and the
bodies are registered in the mesh discretization.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MeshRigidBodyTest --mesh2d mesh/cube2d.msh --mesh3d mesh/cube.mesh

This test does not solve a mechanical problem: it checks the bodies
against hand-made and analytic values. The two mesh files are the unit
square and the unit cube of the test suite.
