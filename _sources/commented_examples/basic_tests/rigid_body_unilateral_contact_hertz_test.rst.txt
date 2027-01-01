RigidBodyUnilateralContactHertzTest
===================================

The sources of this example live in mfem-mgis, in
``tests/mechanics/RigidBodyUnilateralContactHertzTest.cxx``.

Description:

This test checks the unilateral contact of a rigid circular indenter
descending with a constant speed, on the top boundary of an elastic
block in the hypothesis of plane strain, against the analytical Hertz
solutions. The indenter is defined in three ways and the checks are run
for every variant: a ``CircleRigidBody2D`` built by the
``RigidBodyFactory``, the descent being provided by the ``Motion``
parameter of the body; a ``GeneralRigidBody2D`` built by the implicit
surface of the indenter, the descent being encoded in the time
dependence of the surface; and a ``MeshRigidBody2D`` built from the
boundary of a mesh (issue #587): the regular 16384-gon inscribed in the
circle, triangulated as a fan, carrying the same rigid-body motion. The
sagitta of the inscribed polygon is more than three orders of magnitude
below the indentation depth, hence the tessellated indenter is checked
against the same analytical relations, and the contact zone still spans
about sixteen facets. Exploiting the mirror symmetry about the
indenter axis, only the half-domain is modelled. The contact half-width
is fitted from the squared nodal contact forces and the total contact
force, recovered from the Lagrange multipliers of the active rows and
doubled to account for the symmetry, and the vertical displacement of
the contacted nodes are compared with the analytical relations, with a
5% relative tolerance. In parallel computations, the displacement check
is skipped and the force-based checks are run on the sums reduced over
the processes.

.. figure:: ../img/RigidBodyUnilateralContactHertzScheme.png
    :align: center
    :alt: Scheme of the half-domain with the circular indenter descending on the top boundary.

.. figure:: ../img/RigidBodyUnilateralContactHertzResult.png
    :align: center
    :alt: Schematic indentation profile and contact half-width.


Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactHertzTest \
       --mesh mechanics/hertz2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``RigidBodyUnilateralContactTest``.
