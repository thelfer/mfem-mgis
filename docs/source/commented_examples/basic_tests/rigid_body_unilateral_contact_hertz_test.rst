RigidBodyUnilateralContactHertzTest
===================================

The sources of this example live in mfem-mgis, in
``tests/RigidBodyUnilateralContactHertzTest.cxx``.

Description:

This test checks the unilateral contact of a rigid circular indenter
descending with a constant speed, on the top boundary of an elastic
block in the hypothesis of plane strain, against the analytical Hertz
solutions. The indenter is defined in two ways and the checks are run
for every variant: a ``CircleRigidBody2D`` built by the
``RigidBodyFactory``, the descent being provided by the ``Motion``
parameter of the body, and a ``GeneralRigidBody2D`` built by the
implicit surface of the indenter, the descent being encoded in the time
dependence of the surface. Exploiting the mirror symmetry about the
indenter axis, only the half-domain is modelled. The contact half-width
is fitted from the squared nodal contact forces and the total contact
force, recovered from the Lagrange multipliers of the active rows and
doubled to account for the symmetry, and the vertical displacement of
the contacted nodes are compared with the analytical relations, with a
5% relative tolerance. In parallel computations, the displacement check
is skipped and the force-based checks are run on the sums reduced over
the processes.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactHertzTest \
       --mesh hertz2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``RigidBodyUnilateralContactTest``.
