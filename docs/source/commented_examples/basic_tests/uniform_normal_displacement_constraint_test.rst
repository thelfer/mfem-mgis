UniformNormalDisplacementConstraintTest
=======================================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/UniformNormalDisplacementConstraintTest.cxx``.

Description:

This test checks the uniform normal displacement constraint when it
carries non uniform forces: two constrained faces of a cube, where some
processes have no node on these faces, and a spherical cavity. The
results must not depend on the partition of the mesh.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./UniformNormalDisplacementConstraintTest \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the meshes are built by the test.
