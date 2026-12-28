RigidBodyUnilateralContactTest
==============================

The sources of this example live in mfem-mgis, in
``tests/RigidBodyUnilateralContactTest.cxx``.

Description:

This test checks the unilateral contact of the top boundary of a unit
square in the hypothesis of plane strain on a flat rigid punch described
by the implicit surface :math:`f(x, y, t) = 1 + g_0 - v\, t - y`,
descending with the constant speed :math:`v`. The normal displacement is
constrained on the left and bottom boundaries. Before the contact the
constraint is inactive and the solution vanishes; once the punch has
reached the top boundary the contact is active, the normal displacement on
the top boundary is equal to the gap and the solution is

.. math::

   u(x, y) = \left( -\frac{(h(t) - 1)\, x}{3}, \; (h(t) - 1)\, y \right)

where :math:`h(t) = 1 + g_0 - v\, t` is the height of the punch. The
recovered Lagrange multipliers are the positive contact pressures
:math:`p_c = 8\, (v\, t - g_0) / 3`. The contact normal is evaluated at the
beginning of each resolution at the reference position of the nodes and at
the time at the end of the time step, which corresponds to a small sliding
linearization; for this rigid body translating without rotating the normal
does not change.

.. figure:: ../img/RigidBodyUnilateralContactScheme.png
    :alt: Scheme of the descending rigid punch.

.. figure:: ../img/RigidBodyUnilateralContactResult.png
    :alt: Compressed block in contact with the punch.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - unilateral contact on the top boundary (attribute 4), through the
     RigidBodyUnilateralContact multi-point constraint: the rigid body
     outer surface reads f(x, y, t) = 1 + g0 - v t - y = 0, with
     g0 = 0.01 and v = 0.03; the surface and its derivatives are defined
     with the defineRigidBodyOuterSurface method
   - normal displacement constrained on the left (attribute 1) and on the
     bottom (attribute 2) boundaries, tangential displacement free

   The mesh fracture2d.msh is a 16x16 grid on the unit square.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactTest \
       --mesh fracture2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.
