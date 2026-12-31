.. _mfem_mgis_ptest:

Pressurized pipes
=================

.. contents::

These demos present how to model pressurized pipes with MFEM/MGIS. They walk
through the whole modelling workflow: the geometry and the mesh, the material
and the MFront behaviour, the boundary conditions and the loading evolutions,
and the comparison against reference solutions. Two modellings are presented:
under the ``Axisymmetrical`` hypothesis the pipe is modelled as its meridian
section, and under the ``Tridimensional`` hypothesis it is modelled as a
sector of hollow cylinder.

The mtest ptest suite (``mtest/tests/ptest``) is used as the reference
implementation to validate the results: its castem cases define pressurized
pipes loaded by internal and external pressures, and the computed
displacements and stress and strain profiles are compared against the mtest
reference solutions and profiles. The original ptest cases are shipped
alongside the scripts for reference, and the validation is documented in
issue #622, which lists the cases that can be validated and the prerequisites
that block the others.

The MFront behaviours are the castem behaviours (``Elasticity``,
``OrthotropicElastic`` and ``LogarithmicStrainElasticity``), compiled with the
generic interface.

.. list-table:: The pipe models and the mtest cases used for the validation
   :align: center
   :widths: 22 20 20 38

   * - Family
     - Axisymmetrical model
     - Tridimensional model
     - mtest reference cases
   * - Elasticity
     - ``pressurized-pipe``
     - ``pressurized-pipe-3d``
     - ``castemelasticity-linear``, ``castemelasticity-quadratic``,
       ``castemelasticity-cubic``, ``castemisotropic-elastic-linear``,
       ``castemisotropic-elastic-quadratic``
   * - End cap effect
     - ``pressurized-pipe-end-cap``
     - ``pressurized-pipe-end-cap-3d``
     - ``castemisotropic-elastic2-linear``,
       ``castemisotropic-elastic2-quadratic``
   * - Tight pipe
     - ``pressurized-pipe-tightpipe``
     - ``pressurized-pipe-tightpipe-3d``
     - ``castemtightpipe-linear``, ``castemtightpipe-quadratic``,
       ``castemtightpipe-gd-linear``, ``castemtightpipe-gd-quadratic``
   * - Orthotropic elasticity
     - ``pressurized-pipe-orthotropic``
     - ``pressurized-pipe-orthotropic-3d``
     - ``castemorthotropic-elastic-linear``,
       ``castemorthotropic-elastic-quadratic``

The physical model
------------------

All the models share the same pipe: a hollow cylinder of inner radius
:math:`R_i = 4.2\,10^{-3}\,\mbox{m}` and outer radius :math:`R_e =
4.7\,10^{-3}\,\mbox{m}` and length :math:`L = 10^{-2}\,\mbox{m}`. The base
model is a pipe made of an isotropic linear elastic material (``YoungModulus =
150 GPa``, ``PoissonRatio = 0.3``, ``Temperature = 293.15 K``), loaded by a
constant inner pressure :math:`\Pi = 1.5\,\mbox{MPa}` and by an outer pressure
:math:`\Pi_e` growing linearly from :math:`1.5\,\mbox{MPa}` to
:math:`10\,\mbox{MPa}`. The families differ by the material, by the loads and
by the axial loading:

- *elasticity*: the resultant axial force vanishes (free ends);
- *end cap effect*: the pipe is closed by the end caps, on which the
  pressures apply, so that the resultant axial force is
  :math:`\Pi\pi R_i^2 - \Pi_e\pi R_e^2`;
- *tight pipe*: the pipe is closed and filled with an ideal gas which is
  heated up, the inner pressure being carried by the ideal gas law;
- *orthotropic elasticity*: the material is orthotropic and the loads are
  larger (inner pressure up to :math:`30\,\mbox{MPa}`, outer pressure up to
  :math:`15\,\mbox{MPa}`).

The two modellings
------------------

The full cylinder has rigid body modes and the single node constraints
(``ImposedDirichletBoundaryConditionAtClosestNode``) are not exposed to
python. Two modellings are therefore used:

- under the ``Axisymmetrical`` hypothesis, the pipe is modelled as its
  meridian section :math:`[R_i, R_e] \times [0, L]` of the :math:`(r, z)`
  plane: the unknowns are the radial and axial displacements and the rigid
  body modes of the full cylinder disappear. The mesh is a structured
  quadrangular grid whose edges are straight lines, so the first-order mesh
  is exact and the Gauss points match the Gauss points of the mtest 1D pipe
  model. This is what makes the comparison of the stress and strain profiles
  with the mtest reference profiles possible;
- under the ``Tridimensional`` hypothesis, the pipe is modelled as a
  :math:`22.5` degree sector wedge, which removes the rigid body modes
  through the symmetry boundary conditions. The mesh is the extrusion of the
  exact sector face, built as the intersection of an annulus with a large
  triangle spanning the sector. The two flat faces of the sector are not
  aligned with the cartesian axes, so their symmetry condition is a zero
  normal displacement (``ImposedNormalDisplacement``) rather than a
  single-component ``UniformDirichlet``.

In both cases, the bottom face carries ``UniformDirichlet``
(:math:`u_z = 0`), which removes the axial translation, and the top face
carries ``UniformNormalDisplacement``: the normal displacement is uniform
over the top boundary, its common value being determined by the loads and by
the bottom constraint.

The pipe models
---------------

Elasticity
~~~~~~~~~~

The pipe is loaded by the inner and outer pressures described above, with a
vanishing resultant axial force. The finite element orders 1, 2 and 3 are
run, following the ``Linear``, ``Quadratic`` and ``Cubic`` element types of
the mtest cases. The radial displacements at the inner and outer boundaries
are compared to the Lamé solution of the pressurized pipe under the
generalized plane strain hypothesis with a vanishing resultant axial force.
The stress profiles (:math:`\sigma_{rr}`, :math:`\sigma_{\theta\theta}` and
:math:`\sigma_{zz}`) computed at the Gauss points are compared to the mtest
reference profiles, with the tolerances of the mtest profile tests
(:math:`10^{-4}\,\mbox{Pa}` for the linear order, :math:`10^{-3}\,\mbox{Pa}`
for the quadratic order). The cubic order has no reference profile.

End cap effect
~~~~~~~~~~~~~~

The same pipe and the same pressures, but the pipe is closed by the end
caps: the resultant axial force is :math:`\Pi\pi R_i^2 - \Pi_e\pi R_e^2`.
For an isotropic material the axial stress is uniform,
:math:`\sigma_{zz} = (\Pi R_i^2 - \Pi_e R_e^2)/(R_e^2 - R_i^2)`, which is
exact: the end cap effect is modelled by a uniform pressure
:math:`Q = -\sigma_{zz}` over the top boundary, whose resultant reproduces
the force exercised by the pressures over the end caps. The pressure is
negative: the wall is in axial tension. The radial displacements are compared
to the Lamé solution under the end cap effect and the stress profile of the
quadratic run is compared to the mtest reference profile.

Tight pipe
~~~~~~~~~~

The pipe is closed and filled with an ideal gas at the filling pressure
:math:`P_0 = 10^5\,\mbox{Pa}` and the filling temperature
:math:`T_0 = 293.15\,\mbox{K}`. The temperature grows linearly up to
:math:`693.15\,\mbox{K}`: at constant volume, the ideal gas law reduces the
inner pressure to :math:`\Pi(t) = P_0 T(t)/T_0`, a plain loading evolution
(there is no outer pressure). Two behaviours are run: the small strain runs
use the castem ``Elasticity`` behaviour and the finite strain runs use the
castem ``LogarithmicStrainElasticity`` behaviour, the multidimensional
counterpart of the ``LogarithmicStrain1D`` wrapper of the mtest cases: the
same Hencky strain measure. The finite strain corrections are of the order of
the strains and are absorbed by the tolerance. The mtest cases check
displacements only: there is no profile check to reproduce.

Orthotropic elasticity
~~~~~~~~~~~~~~~~~~~~~~

The pipe is made of an orthotropic material (``YoungModulus1 = 170 GPa``,
``YoungModulus2 = 100 GPa``, ``YoungModulus3 = 130 GPa``, ``PoissonRatio12 =
0.3``, ``PoissonRatio13 = 0.2``, ``PoissonRatio23 = 0.4``) and is loaded by
an inner pressure growing linearly from 0 to :math:`30\,\mbox{MPa}` and by an
outer pressure growing linearly from 0 to :math:`15\,\mbox{MPa}`, with a
vanishing resultant axial force. The stress and strain profiles are compared
row by row with the mtest reference profiles, with the tolerances of the mtest
profile tests (:math:`10^{-3}\,\mbox{Pa}` for the stresses and
:math:`10^{-14}` for the strains). The material axes are aligned with the
cylindrical directions. The shear moduli, which the mtest cases do not
declare, have no influence on the solution: fake values are computed with the
isotropic formula.

Modelling techniques
--------------------

Small strain hypothesis
~~~~~~~~~~~~~~~~~~~~~~~

The mtest cases are small strain analyses
(``@PerformSmallStrainAnalysis true``): the pressure is applied along the
normals of the undeformed boundary. The pressure boundary conditions therefore
carry the ``SmallStrainHypothesis`` parameter set to ``True``. Without it, the
pressure follows the deformation (follower pressure) and a persistent relative
error, which does not converge to the reference solution, shows up.

Field-based rotation matrix
~~~~~~~~~~~~~~~~~~~~~~~~~~~

In the axisymmetrical model the material axes are aligned with the cylindrical
directions, so the rotation matrix is the uniform identity matrix. In the
tridimensional model the cylindrical directions vary with the angular
coordinate, so the first material axis is given as a field over the quadrature
space of the material: the radial direction
:math:`\vec{e}_r(\theta) = (\cos\theta, \sin\theta, 0)` is built at each
integration point, the second material axis is the fixed axial direction
:math:`\vec{e}_z` and the third material axis is their vector cross product:

.. literalinclude:: ../../../../test-suite/ptest/pressurized-pipe-orthotropic-3d/pressurized-pipe-orthotropic-3d.py
   :language: python
   :lines: 257-270

This is the tridimensional use of the field mechanism, which supports
position-dependent material axes: see the note commented on issue #622.

Validation against the mtest reference
--------------------------------------

Reference solutions
~~~~~~~~~~~~~~~~~~~

The models are checked against analytical solutions, which are the reference
of the mtest cases:

- the Lamé solution of the pressurized pipe, for the elasticity and end cap
  families. The end cap variant subtracts the contribution of the uniform
  axial stress :math:`\sigma_{zz}`;
- the Lamé solution under the end cap effect, evaluated at the end of the
  heating, for the tight pipe family;
- the analytical solution of the orthotropic thick-walled cylinder under the
  generalized plane strain hypothesis with a vanishing resultant axial force,
  for the orthotropic family. With the material axes aligned with the
  cylindrical directions and the displacement :math:`u_r = u(r)`,
  :math:`u_z = \epsilon z`, the radial equilibrium reads
  :math:`C_{00} u'' + C_{00} u'/r - C_{22} u/r^2 + (C_{01} - C_{12})
  \epsilon/r = 0`, whose solution is
  :math:`u = A r^p + B r^{-p} + c\, r` with :math:`p^2 = C_{22}/C_{00}`. The
  constants :math:`A`, :math:`B` and :math:`\epsilon` are fixed by the inner
  and outer pressures and by the vanishing resultant axial force. This
  solution is derived in the script and validated against the converged
  axisymmetrical model.

Stress and strain profiles
~~~~~~~~~~~~~~~~~~~~~~~~~~

The mtest cases check stress and strain profiles against reference profiles.
The coordinates of the integration points are returned by the
``getCoordinates`` function applied to the quadrature space of the material:
the first mesh coordinate is the radius, so the profiles are sorted by this
radius. The solution is z-independent: the entries sharing a radius are
averaged and their spread is checked against the global stress scale, so that
the components whose theoretical value is zero, like the axial stress for a
vanishing resultant axial force, are not judged by their own round-off level:

.. literalinclude:: ../../../../test-suite/ptest/pressurized-pipe/pressurized-pipe.py
   :language: python
   :lines: 213-220

Tolerances
~~~~~~~~~~

The tolerances of the axisymmetrical models are those of the mtest function
and profile tests. The tridimensional discretization of the sector wedge is
much less accurate than the axisymmetrical one, since the curved boundaries
are approximated by straight faces on the first-order mesh: the tolerances
are dominated by the geometric error of the wedge mesh and are larger than
those of the mtest cases. They are documented in each script, together with
the measured errors. The stress and strain profile checks are not carried out
in three dimensions: the Gauss points of the unstructured wedge mesh do not
align with any reference profile.

Run the models
--------------

The behaviours are compiled with MFront and the models are run with
tfel-check:

.. code-block:: bash

   cd <prefix>/share/mfem-mgis/test-suite/ptest
   tfel-check "--@python@=python3"

Each sub-directory is a self-contained model: it contains the MFront
behaviour, the mesh generator (``make_mesh.py``), the mesh (``mesh.msh``),
the analysis script and a ``.check`` file. The mtest reference profiles and
the reference displacements are stored in the ``reference`` sub-directory.
See the ``README.md`` file at the root of the test-suite for the details.

Remaining cases
---------------

The audit commented on issue #622 lists the remaining mtest cases and the
prerequisites that block them: the orthotropic cases with an imposed axial
force require the ``AxisymmetricalGeneralisedPlaneStrain`` hypothesis, whose
behaviour integrator factory is still commented out; the thermoelastic cases
require small thermoelastic behaviours and a way to refresh an external state
variable field between time steps; the cases with an imposed inner radius
require an evolving normal displacement, which cannot cross the python
boundary yet; the cases with a mandrel require an evolving rigid mandrel,
which is not available; the ``norton*`` cases are broken upstream.