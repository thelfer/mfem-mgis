MeshRigidBodyContactTest
========================

The sources of this example live in mfem-mgis, in
``tests/mechanics/MeshRigidBodyContactTest.cxx``.

Description:

This test checks the unilateral contact of the top boundary of a unit
square on a flat rigid punch built from the boundary of a mesh (issue
#587), against the analytical solutions of the flat punch problem of
``RigidBodyUnilateralContactTest``: the analytic punch of the implicit
surface is replaced by the bottom face of the rectangle [-2, 2] x
[1.01, 1.11] of the body frame, carrying the downward rigid-body
motion. The body is provided to the constraint with both the mesh
overload and the unique pointer overload of ``defineRigidBody``: the
fixed punch first, the moving punch next, which replaces it. The
contact nodes lie within the bottom facets of the punch: the consistent
linearization is then exact, the Hessian of the signed distance
vanishing within a facet. The analytical solution is recovered to
machine precision, the active set and the nodal contact forces are
checked, in sequential and in parallel computations, with and without
the Lagrange multipliers strategy.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MeshRigidBodyContactTest --mesh mesh/fracture2d.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``RigidBodyUnilateralContactTest``.
