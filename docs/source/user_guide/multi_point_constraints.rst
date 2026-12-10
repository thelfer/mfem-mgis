.. _mfem_mgis_multi_point_constraints:

=======================
Multi-point constraints
=======================

.. contents::
    :depth: 3
    :local:
    :backlinks: none

General purpose
===============

A multi-point constraint reads

.. math::

   \mathbb{C}\,\mathbb{u} = \mathbb{d}

where :math:`\mathbb{C}` is a sparse matrix whose columns are numbered in
the true degrees of freedom of the finite element space of the problem
and :math:`\mathbb{d}` is a known right-hand side. Each row of
:math:`\mathbb{C}` may involve several degrees of freedom, which is why
such constraints are called *multi-point* constraints. The rows of
:math:`\mathbb{C}` can be grouped into independent blocks through row
starts, a block structure which is required by the elimination strategy
used to enforce the constraints, see
:ref:`mfem_mgis_nonlinear_algorithms`.

Multi-point constraints are added to a nonlinear evolution problem with
the :cxx:`addConstraint` method, which mirrors the
:cxx:`addBoundaryCondition` method:

.. code-block:: c++

   problem.addConstraint(
       ctx, std::make_unique<mfem_mgis::NormalSlidingConstraint>(
                ctx, problem.getFiniteElementDiscretization(),
                std::vector<mfem_mgis::size_type>{1, 4})) |
       or_die;

Unlike Dirichlet boundary conditions, which prescribe the value of some
degrees of freedom, multi-point constraints relate several degrees of
freedom to each other. They are enforced by the
:cxx:`ConstrainedNewtonSolver` nonlinear solver, see
:ref:`mfem_mgis_nonlinear_algorithms`, and are not supported by the other
nonlinear solvers.

.. warning::

   The right-hand side of a constraint may depend on the time, but not on
   the solution. The degrees of freedom involved in a constraint must not
   be handled by Dirichlet boundary conditions. An error is reported when
   this is not the case.

The :cxx:`NormalSlidingConstraint` class
----------------------------------------

The :cxx:`NormalSlidingConstraint` class constrains the normal component
of the displacement on a set of boundaries, while leaving the tangential
component free. It is the multi-point counterpart of the sliding boundary
conditions demonstrated by MFEM Example 28: for each boundary node of the
selected boundary attributes, one row of the constraint matrix is added
for each selected attribute. The entries of the row are the components of
the outward unit normal to the boundary, scaled by the local size of the
boundary element, so that the constrained quantity reads

.. math::

   h\,\vec{n}\,\cdot\,\mathbb{u} = 0

where :math:`h` is the local boundary element size and :math:`\vec{n}`
the outward unit normal in the reference configuration. The constraint
matrices are built with |MFEM|'s :cxx:`BuildNormalConstraints` function.

.. warning::

   The normals are those of the reference configuration and are hence
   independent of the current estimate of the solution.

In parallel computations, the mesh is partitioned and a given process may
own no boundary element associated with a given attribute, or no
constrained degree of freedom at all. The check of the boundary attributes
is therefore performed globally and empty constraint matrices are allowed.
Each block of constraints is processor-local, since blocks are grouped per
boundary node, as required by the elimination strategy.

The following snippet constrains the normal displacement on the boundaries
whose attributes are ``1`` and ``4``:

.. code-block:: c++

   problem.addConstraint(
       ctx, std::make_unique<mfem_mgis::NormalSlidingConstraint>(
                ctx, problem.getFiniteElementDiscretization(),
                std::vector<mfem_mgis::size_type>{1, 4})) |
       or_die;

An evolving right-hand side
---------------------------

The right-hand side of a multi-point constraint may depend on the time.
The :cxx:`updateConstraintRHS` method of :cxx:`AbstractConstraint` is
called at the beginning of each time step, with the time at the end of the
time step, and shall update the right-hand side accordingly.

The :cxx:`NormalSlidingConstraint` class provides a constructor taking the
imposed normal displacement as a function of the time at the end of the
time step. The constrained quantity reads

.. math::

   h\,\vec{n}\,\cdot\,\mathbb{u} = h\,g(t)

so that the imposed normal displacement is :math:`g(t)`. The following
snippet imposes an evolving normal displacement on the boundary whose
attribute is ``3``:

.. code-block:: c++

   problem.addConstraint(
       ctx, std::make_unique<mfem_mgis::NormalSlidingConstraint>(
                ctx, problem.getFiniteElementDiscretization(),
                std::vector<mfem_mgis::size_type>{3},
                [](const mfem_mgis::real t) noexcept { return 1e-2 * t; })) |
       or_die;

.. warning::

   The normal vector associated with a boundary element depends on the
   orientation of the boundary elements of the mesh: for a segment whose
   vertices are ``v0`` and ``v1``, the normal is orthogonal to the tangent
   ``v1 - v0``. The sign of the imposed normal displacement therefore
   depends on this orientation.

Lagrange multipliers
--------------------

When the constraints are enforced by the :cxx:`ConstrainedNewtonSolver`
nonlinear solver, the Lagrange multipliers associated with the
constraints can be recovered after a resolution with the
:cxx:`getConstraintMultipliers` method. They represent the forces required
to enforce the constraints, in the convention

.. math::

   \mathbb{A}\,\mathbb{u}+\mathbb{C}^{T}\,\boldsymbol{\lambda}=\mathbb{f}

where :math:`\mathbb{A}` and :math:`\mathbb{f}` are the stiffness matrix
and the right-hand side of the problem. In parallel computations, the
multipliers are stored on the processes owning the associated constraint
rows.

.. code-block:: c++

   mfem::Vector lambda;
   problem.getConstraintMultipliers(ctx, lambda) | or_die;

Writing a custom constraint
---------------------------

Custom multi-point constraints can be written by deriving from the
:cxx:`AbstractConstraint` interface, which requires providing the
constraint matrix :math:`\mathbb{C}`, its row starts and its
right-hand side :math:`\mathbb{d}`. The columns of the constraint matrix
must be numbered in the true degrees of freedom of the finite element
space, as done by :cxx:`DirichletBoundaryConditionBase` for Dirichlet
boundary conditions.

Limitations
===========

- The blocks of constraints must not share degrees of freedom.
- The constrained degrees of freedom must not be handled by Dirichlet
  boundary conditions.
- Multi-point constraints are not supported when |MFEM|'s PETSc interface
  is used, since :cxx:`mfem::PetscNonlinearSolver` bypasses the nonlinear
  solvers of the library.
