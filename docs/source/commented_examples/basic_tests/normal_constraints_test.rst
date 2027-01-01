NormalConstraintsTest
=====================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/NormalConstraintsTest.cxx``.

Description:

This test checks the constraints built from the normals of the
boundaries of a rotated cube: boundaries sharing edges, boundaries
given in any order and a flat face split into two boundaries.
Hexahedra and tetrahedra, small and large meshes are used. The results
must not depend on the partition of the mesh. It also checks that a
constraint can be added after the first time step.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./NormalConstraintsTest --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the meshes are built by the test.
