RigidBodyUnilateralContactHertzTest3D
=====================================

The sources of this example live in mfem-mgis, in
``tests/mechanics/RigidBodyUnilateralContactHertzTest3D.cxx``.

Description:

This test is the three dimensional counterpart of the previous test: a
spherical indenter presses on the top face of an elastic block, against
the analytical Hertz relations. The indenter is defined in the same two
ways, a ``SphereRigidBody3D`` built by the ``RigidBodyFactory`` or a
``GeneralRigidBody3D`` built by the implicit surface of the indenter,
and the checks are run for every variant. Exploiting the mirror
symmetries about the indenter axis, only the quarter-domain is
modelled. The total contact force, obtained by multiplying the force
summed over the modelled quarter-domain by four, and the vertical
displacement of the contacted nodes are checked against the analytical
Hertz relations of the prescribed indentation depth, with a 5% relative
tolerance. The main linear solver is iterative, because the direct
solvers need too much memory for this mesh; the elimination linear
solver is therefore set and the nonlinear tolerance is relaxed.

.. figure:: ../img/RigidBodyUnilateralContactHertz3DScheme.png
    :align: center
    :alt: Scheme of the quarter-domain with the spherical indenter descending on the top boundary.

.. figure:: ../img/RigidBodyUnilateralContactHertz3DResult.png
    :align: center
    :alt: Schematic indentation profile and contact half-width.


Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactHertzTest3D \
       --mesh mechanics/hertz3d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 1

The options are the same as for ``RigidBodyUnilateralContactTest``.
