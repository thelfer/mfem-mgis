.. _mfem_mgis_boundary_conditions:

===================
Boundary conditions
===================

.. contents::
    :depth: 3
    :local:

General purpose boundary conditions
===================================

The :code:`UniformDirichletBoundaryCondition` boundary condition
----------------------------------------------------------------

The :code:`UniformDirichletBoundaryCondition` allows imposing
a prescribed value on a boundary.

The following snippet sets to zero the first component of the unknowns
on the boundary labeled :code:`5`:

.. tab-set-code::

   .. code:: c++

     problem.addBoundaryCondition(
         ctx, std::make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
                  problem.getFiniteElementDiscretizationPointer(), 5, 0)) |
         or_die;

   .. code-block:: python

     problem.addBoundaryCondition("UniformDirichlet", Boundary=5, Component=0)

Mechanical boundary conditions
==============================

The :code:`UniformImposedPressure` boundary condition
-----------------------------------------------------

By default, the :code:`UniformImposedPressure` boundary condition computes
the residual associated with the following variational operator:

.. math::

   -\int_{\partial\Omega_{r}} p\,J\mathbf{F}^{-\top}\vec{N}\,\cdot\,\vec{u}^{\star}\,\mathrm{d}S

where:

- :math:`\partial\Omega_{r}` denotes the boundary in the reference
  configuration on which the pressure is applied,
- :math:`p` is the imposed pressure,
- :math:`\vec{F} = \vec{I} + \vec{\nabla}_0\vec{u}` is the deformation
  gradient and :math:`J = \det(\vec{F})`,
- :math:`\vec{N}` is normal to the boundary in the reference configuration,
- :math:`\vec{u}^{\star}` is a virtual displacement.

The traction applied to the deformed boundary is pulled back to the initial
configuration with Nanson's formula,
:math:`\vec{t}_0 = -p\,J\mathbf{F}^{-\top}\vec{N}`. The pressure is thus a
follower load: its direction and magnitude depend on the unknowns through the
deformation gradient. The consistent tangent operator includes the associated
load stiffness matrix,

.. math::

   \mathbf{K}_{p,ab} = \int_{\partial\Omega_{r}} N_a\,p\,
   \frac{\partial(J\mathbf{F}^{-\top}\vec{N})}{\partial\vec{u}_b}\,
   \mathrm{d}S

which is not symmetric. An unsymmetric linear solver shall thus be used to
solve the linear systems, else the convergence of the Newton method may be
slowed down or even stall. The integrals are mapped onto the parent
coordinates of the boundary elements and are computed with the reference
jacobian.

This formulation cannot be used with the :code:`PlaneStress` hypothesis,
since the out-of-plane component of the deformation gradient is not known. An
error is raised when the boundary condition is built from parameters under
this hypothesis, unless the small strain formulation is required, see
below.

The following snippet imposes a uniform pressure, which evolves linearly
with time, on the boundary labeled :code:`3`:

.. tab-set-code::

   .. code:: c++

     problem.addBoundaryCondition(
         ctx, "UniformImposedPressure",
         mfem_mgis::Parameters{{"Boundary", 3},
                               {"LoadingEvolution",
                                [](const mfem_mgis::real t) {
                                  return 150e6 * t;
                                }}}) |
         or_die;

   .. code-block:: python

     # a function of time cannot be stored in a dictionary: it is
     # registered as a loading evolution and referenced by name
     problem.addLoadingEvolution("pressure", lambda t: 150e6 * t)
     problem.addBoundaryCondition("UniformImposedPressure",
                                  Boundary=3, LoadingEvolution="pressure")

Small strain formulation
~~~~~~~~~~~~~~~~~~~~~~~~

When the :code:`SmallStrainHypothesis` parameter is set to :code:`true`, the
boundary condition computes the residual associated with the following
variational operator:

.. math::

   -\int_{\partial\Omega_{r}} p\,\vec{N}\,\cdot\,\vec{u}^{\star}\,\mathrm{d}S

The pressure is applied along the normals of the boundary in the reference
configuration and it does not follow the deformation. The load stiffness
matrix is zero. The direct constructors of the
:code:`UniformImposedPressureBoundaryCondition` class default to the finite
strain formulation; the small strain formulation is obtained by passing
:code:`true` as their last argument:

.. code:: c++

   problem.addBoundaryCondition(
       ctx,
       std::make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
           problem.getFiniteElementDiscretization(), 3,
           [](const mfem_mgis::real t) noexcept { return 150e6 * t; },
           true)) |
       or_die;

The same behaviour is obtained from parameters by setting the
:code:`SmallStrainHypothesis` parameter to :code:`true`:

.. tab-set-code::

   .. code:: c++

     problem.addBoundaryCondition(
         ctx, "UniformImposedPressure",
         mfem_mgis::Parameters{{"Boundary", 3},
                               {"LoadingEvolution",
                                [](const mfem_mgis::real t) {
                                  return 150e6 * t;
                                }},
                               {"SmallStrainHypothesis", true}}) |
         or_die;

   .. code-block:: python

     problem.addLoadingEvolution("pressure", lambda t: 150e6 * t)
     problem.addBoundaryCondition(
         "UniformImposedPressure", Boundary=3, LoadingEvolution="pressure",
         SmallStrainHypothesis=True)

Axisymmetrical hypotheses
~~~~~~~~~~~~~~~~~~~~~~~~~

When the boundary condition is built from a non linear evolution problem
whose modelling hypothesis is axisymmetrical (:code:`Axisymmetrical`,
:code:`AxisymmetricalGeneralisedPlaneStrain` or
:code:`AxisymmetricalGeneralisedPlaneStress`), the boundary is a surface of
revolution whose axis is the :math:`z` axis: the pressure load is weighted by
the circumference of the circle described by the integration points,
:math:`2\pi r`, where :math:`r` is their radius, i.e. the first coordinate of
their position. The residual is thus associated with the following variational
operator:

.. math::

   -\int_{\partial\Omega_{r}} p\,2\pi r\,J\mathbf{F}^{-\top}\vec{N}\,\cdot\,\vec{u}^{\star}\,\mathrm{d}S

where :math:`\mathbf{F}` is the deformation gradient in the meridian plane,
:math:`J` its determinant and :math:`r` the radius in the deformed
configuration. With the small strain formulation, :math:`r` is the radius in
the initial configuration. The load stiffness matrix accounts for the
dependence of the radius of the deformed integration points on the radial
displacements.

One dimensional problems (:code:`AxisymmetricalGeneralisedPlaneStrain` and
:code:`AxisymmetricalGeneralisedPlaneStress`) only support the small strain
formulation, since the axial component of the deformation gradient is not
known by the boundary condition: the :code:`SmallStrainHypothesis` parameter
shall be set to :code:`true`. The forces are then given per unit of height. The
boundary shall be one of the ends of the mesh, and the elements shall be
directed towards the increasing radii.

.. warning::

   Boundary conditions built from a finite element discretization are not
   axisymmetrical: in an axisymmetrical problem, the boundary conditions shall
   be built from the problem. :code:`addBoundaryCondition` refuses a boundary
   condition which is not compatible with the modelling hypothesis of the
   problem. The default implementation of :code:`checkCompatibility`, provided
   by the :code:`BoundaryConditionBase` class, refuses the axisymmetrical
   modelling hypotheses: a boundary condition which takes them into account
   shall override this method.

Heat transfer boundary conditions
=================================

The :code:`UniformHeatSource` boundary condition computes the
residual associated with the following variational operator:

.. math::

   \int_{\Omega_{r}} q\,T^{\star}\,\mathrm{d}V

where:

- :math:`\Omega_{r}` denotes the domain of interest in the reference
  configuration,
- :math:`q` is the heat source,
- :math:`T^{\star}` is a virtual temperature.

When the boundary condition is built from a non linear evolution problem
whose modelling hypothesis is axisymmetrical, the domain is a solid of
revolution whose axis is the :math:`z` axis: the volume measure is
:math:`\mathrm{d}V = 2\pi r\,\mathrm{d}S`, where :math:`r` is the radius of
the integration points, i.e. the first coordinate of their position, and the
heat source is weighted by this circumference:

.. math::

   \int_{\Omega_{r}} q\,2\pi r\,T^{\star}\,\mathrm{d}S

The warning given above on the boundary conditions built from a finite element
discretization also holds.

The following snippet imposes a uniform heat source, which evolves
linearly with time, on the material named :code:`fuel`:

.. code:: c++
   
   problem.addBoundaryCondition(
       ctx, std::make_unique<mfem_mgis::UniformHeatSourceBoundaryCondition>(
                problem.getFiniteElementDiscretizationPointer(), "fuel",
                [&q](const auto t) { return q * t; })) |
       or_die;

Multi-point constraints
=======================

Constraints that relate several degrees of freedom to each other, such as
sliding boundary conditions, are not boundary conditions in the sense
defined above. They are implemented as multi-point constraints, see
:ref:`mfem_mgis_multi_point_constraints`.
