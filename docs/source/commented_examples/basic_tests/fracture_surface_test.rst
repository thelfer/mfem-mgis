FractureSurfaceTest
===================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/FractureSurfaceTest.cxx``.

Description:

This test checks the fracture surface constraint, i.e. the unilateral
constraint which prescribes that the normal displacement on the right
boundary of a unit square in the hypothesis of plane strain must not
exceed an admissible maximal normal displacement. The constraint is
handled by an active-set method implemented in the
``ConstrainedNewtonSolver`` nonlinear solver: the rows of the active set
are exposed to the solver as equalities and the Lagrange multipliers
associated with the active rows are the contact pressures. Four load cases
are checked, with lambda = mu = 1:

- a compressive pressure is imposed on the right boundary, which is pushed
  inward: the gap is negative everywhere, hence the constraint is
  inactive and the solution is
  :math:`u(x, y) = (-3\, p\, x / 8, \; p\, y / 8)`;
- a compressive pressure is imposed on the top boundary: the Poisson
  effect pushes the right boundary outward, hence the constraint becomes
  active and the solution is
  :math:`u(x, y) = (0, \; -p\, y / 3)`;
- a constant admissible gap: the constraint is inactive as long as the
  Poisson effect remains below the gap and active otherwise;
- a gap growing linearly with time: the right-hand side of the active rows
  is refreshed at the beginning of each time step.

In all cases the solution is compared with the analytical solutions of the
associated linear elasticity problems to machine precision, and the
contact pressures are positive.

.. figure:: ../img/FractureSurfaceScheme.png
    :align: center
    :alt: Scheme of the fracture surface on the right boundary.

.. figure:: ../img/FractureSurfaceResult.png
    :align: center
    :alt: Deformed mesh and contact pressures of the active case.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - uniform pressure p(t) = 0.1 t on the top (attribute 4) or on the
     right (attribute 3) boundary, depending on the load case
   - fracture surface on the right boundary (attribute 3), through the
     FractureSurface multi-point constraint: n . u <= gap, the admissible
     maximal normal displacement being zero or set with the addGap method
   - normal displacement constrained on the left (attribute 1) and on the
     bottom (attribute 2) boundaries, tangential displacement free

   The mesh fracture2d.msh is a 16x16 grid on the unit square, derived
   from uniaxial2d.msh with a complete bottom boundary attribute.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./FractureSurfaceTest \
       --mesh mesh/fracture2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.
