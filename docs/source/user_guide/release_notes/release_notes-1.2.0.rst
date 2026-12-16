.. _mfem_mgis_release_notes_1_2:

==============================
Release notes of Version 1.2.0
==============================

Version 1.2.0 has not been released yet.

This version inherits from all the features introduced in:

- Version 1.0.1
- Version 1.0.2
- Version 1.0.3
- :ref:`mfem_mgis_release_notes_1_0_4`
- :ref:`mfem_mgis_release_notes_1_1`

.. contents:: Table of Contents
   :depth: 3
   :local:
   :backlinks: none

Highlights
==========

- Support for multi-point constraints has been introduced (see Issue
  518). The first supported constraint, ``ImposedNormalDisplacementConstraint``,
  constrains the normal component of the displacement on a set of
  boundaries, while leaving the tangential component free, which
  reproduces the sliding boundary conditions demonstrated by MFEM
  Example 28. The constraints are enforced by the new
  ``ConstrainedNewtonSolver`` nonlinear solver, which relies on an
  elimination strategy and works in sequential and parallel computations.
  Constraints can also be created from a dictionary of parameters with the
  new ``addConstraint`` overload taking the name of the constraint and its
  parameters, which builds the constraint with the new ``ConstraintFactory``
  class.

New features
============

Multi-point constraints
-----------------------

Support for multi-point constraints has been introduced (see Issue 518).
A multi-point constraint reads :math:`\mathbb{C}\,\mathbb{u} =
\mathbb{d}`, where :math:`\mathbb{C}` is a sparse matrix whose columns
are numbered in the true degrees of freedom of the finite element space
of the problem. Constraints are added to a nonlinear evolution problem
with the :cxx:`addConstraint` method, which mirrors the
:cxx:`addBoundaryCondition` method.

The first supported constraint is :cxx:`ImposedNormalDisplacementConstraint`, which
constrains the normal component of the displacement on a set of
boundaries, while leaving the tangential component free. It reproduces
the sliding boundary conditions demonstrated by MFEM Example 28:

.. code:: c++

   problem.addConstraint(
       ctx, std::make_unique<mfem_mgis::ImposedNormalDisplacementConstraint>(
                problem.getFiniteElementDiscretization(),
                std::vector<mfem_mgis::size_type>{1, 4})) |
       or_die;

The constraints are enforced by the :cxx:`ConstrainedNewtonSolver`
nonlinear solver, selected through the ``NonLinearSolver`` parameter of
the problem:

.. code:: c++

   auto problem = mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
       ctx,
       mfem_mgis::Parameters{
           ...,
           {"NonLinearSolver",
            mfem_mgis::Parameters{{"ConstrainedNewton",
                                   mfem_mgis::Parameters{}}}},
           ...}) |
       or_die;

The constraints are enforced by elimination, so that they are satisfied
exactly at each Newton iteration. The solver works in sequential and
parallel computations. The value of the constraints may depend
on the time, through the :cxx:`updateConstraintValue` method of
:cxx:`AbstractConstraint`, and the Lagrange multipliers associated with
the constraints, which represent the forces required to enforce them, can
be recovered with the :cxx:`getConstraintMultipliers` method of the
problem. Constraints can also be created from a dictionary of parameters
with the :cxx:`addConstraint` overload taking the name of the constraint and
its parameters, which builds the constraint with the
:cxx:`ConstraintFactory` class:

.. code:: c++

   problem.addConstraint(
       ctx, "ImposedNormalDisplacement",
       mfem_mgis::Parameters{
           {"Boundaries", mfem_mgis::list{1, 4}}}) |
       or_die;

The constrained degrees of freedom must not be handled by
Dirichlet boundary conditions. See
:ref:`mfem_mgis_multi_point_constraints` for details.

A second constraint, :cxx:`UniformNormalDisplacementConstraint`, states
that all the normal displacements on the constrained boundaries are equal,
the common value being unknown and resulting from the solution of the
problem. It is represented by the differences with respect to a reference
node, which form a single block of constraints. In parallel computations,
this block is not processor-local, so the constraint provides a coarse row
through which the :cxx:`ConstrainedNewtonSolver` nonlinear solver ties
together, with a coarse stage, the normal displacements at the reference
nodes of the different processes.

Issues fixed
============

- Issue 518: Add support for multi-point constraints
