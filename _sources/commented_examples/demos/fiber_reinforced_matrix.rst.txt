Damage Evolution in a Fiber Reinforced Matrix
=============================================

.. contents::

This demo reproduces a test case of Manta :cite:`jamond2022manta`, see this
page for details: https://manta-project.gitlab.io/manta/demos/frontend_examples/damage_and_fracture/micromorphic_damage/fiber_reinforced_matrix/fiber_reinforced_matrix.html. It is installed in
``share/mfem-mgis/test-suite/demos/fiber_reinforced_matrix`` when the library
is built with the python bindings (``-Denable-python-bindings=ON``).

This demo shows how to reproduce a classical test case in the field of the
phase-field approach to fracture popularized by the seminal work of Bourdin
:cite:`bourdin_numerical_2000`. A micromorphic approach
:cite:`forest_micromorphic_2009` is used to approximate the classical
phase-field model AT2, following the work of Siedel :cite:`siedel_approche_2023`
and Fandeur et al. :cite:`fandeur_approche_2022`.

The coupled problem between mechanics and damage is solved using a staggered
approach. The micromorphic approach being based on strong variational bases,
this staggered approach reduces the value of a global energy, called the
Lagrangian. This property explains why this staggered approach is also called
alternate minimization in the literature :cite:`bourdin_numerical_2000`.

Problem considered
------------------

Geometry and mesh
~~~~~~~~~~~~~~~~~

We consider a 2D square domain :math:`\Omega` of size :math:`[1, 1]` composed
of a circular fiber of radius :math:`0.2` located at the center of the square
and a matrix which occupies the rest of the square. In this demo, the fiber is
considered extremely stiff, so it will only be accounted through boundary
conditions.

The mesh of the matrix is generated with Cast3M and converted to the Gmsh
format with meshio (see the README of the test-suite): the material
(``matrix``) and the boundaries (``upper_boundary``, ``inner_boundary``) are
tagged in the mesh, and their names are read from the ``$PhysicalNames``
section of the mesh file.

.. figure:: img/fiber_reinforced_matrix_mesh.png
   :align: center
   :width: 70%

   Mesh of the matrix: the square domain with the circular hole where the
   stiff fiber is accounted through boundary conditions.

Material behaviour
~~~~~~~~~~~~~~~~~~

The micromorphic approach to fracture is a class of damage gradient models
where three unknowns are considered:

- the displacement :math:`\vec{u}`,
- the damage :math:`d`,
- the micromorphic damage :math:`d_{\chi}`.

The evolution of :math:`\vec{u}`, :math:`d`, :math:`d_{\chi}` in the matrix is
described by the minimization of the following Lagrangian, denoted
:math:`\mathcal{L}`:

.. math::

   \begin{aligned}
   \left(\vec{u}, d, d_{\chi}\right) &=
   \underset{\left(\vec{u}^{\star}, d^{\star}, d_{\chi}^{\star}\right)}{\mathrm{argmin}}\quad
   \mathcal{L}^{e}\left(\vec{u}^{\star}, d^{\star}\right) + \mathcal{L}^{c}\left(d^{\star}, d_{\chi}^{\star}, \vec{\nabla}\, d_{\chi}^{\star}\right)
   \end{aligned}

where:

- :math:`\mathcal{L}^{e}` describes the energy stored elastically,
- :math:`\mathcal{L}^{c}` describes the energy associated with the evolution
  of the damage and micromorphic damage.

:math:`\mathcal{L}^{e}` is the integral of the elastic part of the free energy
denoted :math:`\Psi^{e}`. The matrix is assumed isotropic and the spectral
split decomposition is used to take into account unilateral effects:

.. math::

   \begin{aligned}
   \mathcal{L}^{e}\left(\vec{u}, d\right) &= \int_{\Omega} \Psi^{e}\left(\vec{\varepsilon}, d\right)\,\mathrm{d} V \\
   \Psi^{e}\left(\vec{u}, d\right) &= g\left(d\right)
   \left(
     \frac{\lambda}{2}\left<\mathrm{tr}\left(\vec{\varepsilon}\right)\right>_{+}^{2}
     +\mu\,\left<\vec{\varepsilon}\right>_{+}\,\colon\,\left<\vec{\varepsilon}\right>_{+}
   \right)
   +\frac{\lambda}{2}\left<\mathrm{tr}\left(\vec{\varepsilon}\right)\right>_{-}^{2}
   +\mu\,\left<\vec{\varepsilon}\right>_{-}\,\colon\,\left<\vec{\varepsilon}\right>_{-}
   \end{aligned}

where:

- :math:`\vec{\varepsilon}` is the total linearised strain (small strain
  hypothesis),
- :math:`\lambda` and :math:`\mu` are the Lamé coefficients,
- :math:`\left<\cdot\right>_{+}` and :math:`\left<\cdot\right>_{-}` denote the
  positive and the negative parts of a scalar or of a tensor,
- :math:`g\left(d\right)` is a degradation function.

To approximate the classical phase-field models, :math:`\mathcal{L}^{c}` is
chosen as follows:

.. math::

   \mathcal{L}^{c}\left(d, d_{\chi}, \vec{\nabla}\, d_{\chi}\right) =
   \int_{\Omega} \frac{G_{c}}{c_w}
   \left(
      \frac{w\left(d\right)}{l_{0}}+
      l_{0}\,\vec{\nabla}\, d_{\chi}\,\cdot\,\vec{\nabla}\, d_{\chi}+
      \beta\,\left(d-d_{\chi}\right)^{2}
   \right)
   +\phi\left(d-d_{t}\right)
   \,\mathrm{d} V

where:

- :math:`G_{c}` is the fracture energy,
- :math:`l_{0}` is a characteristic length,
- :math:`c_{w}` is a constant which depends on the selected model,
- :math:`\beta` is a penalization parameter which enforces that :math:`d` and
  :math:`d_{\chi}` are close,
- :math:`\phi` ensures the irreversibility constraint: :math:`d\ge d_{t}`,
  where :math:`d_{t}` is the value of the damage at the beginning of the time
  step.

In this demo, we approximate the AT2 model, which corresponds to the following
choices: :math:`w\left(d\right)=d^{2}` and :math:`c_w=2`. The degradation
function is modified by a small parameter :math:`k`, a residual stiffness, to
avoid numerical issues if the material is fully damaged:
:math:`g\left(d\right) = \left(1-d\right)^{2} + k`, with
:math:`k = 10^{-6}` in the mechanical behaviour.

Fandeur et al. :cite:`fandeur_approche_2022` shows that:

- minimizing the Lagrangian with respect to the displacement field at constant
  damage and micromorphic damage leads to a standard mechanical problem;
- minimizing the Lagrangian with respect to the micromorphic damage at
  constant displacement field leads to a nonlinear Helmholtz equation where
  the damage can be considered as an internal state variable.

In both cases, the physics is described by a behaviour implemented with
MFront: the mechanical problem is described by
``MicromorphicDamageI_SpectralSplit.mfront``, which reads the damage as an
external state variable and computes the energy release rate driving the
damage evolution, and the damage problem is described by
``MicromorphicDamageII.mfront``, which reads the energy release rate as an
external state variable and solves for the micromorphic damage, from which
the damage is computed.

Material properties
~~~~~~~~~~~~~~~~~~~

.. list-table:: Material properties of the matrix
   :widths: 50 50
   :header-rows: 1
   :align: center

   * - Name
     - Value
   * - ``YoungModulus``
     - :math:`200` (arbitrary unit, a. u.)
   * - ``PoissonRatio``
     - :math:`0.2`
   * - ``FractureEnergy``
     - :math:`1` (a. u.)
   * - ``CharacteristicLength``
     - :math:`2\,\cdot\,10^{-2}` (a. u.)
   * - ``PenalisationFactor``
     - :math:`150`

Modeling hypothesis
~~~~~~~~~~~~~~~~~~~

Plane strain is assumed.

Boundary conditions
~~~~~~~~~~~~~~~~~~~

The upper boundary is blocked in the horizontal direction and a uniform
displacement is applied in the vertical direction: it grows linearly up to
:math:`70\,10^{-3}` at :math:`t = 1` and up to :math:`125\,10^{-3}` at
:math:`t = 2`. On the boundary with the fiber (``inner_boundary``), all the
displacements are assumed null.

The micromorphic damage is assumed null on the boundary of the fiber, mostly
to prevent the propagation of the damage at this interface: the damage is
forced to develop in the matrix.

Run the demo
------------

The two behaviours are compiled with MFront and the simulation is run with
python:

.. code-block:: bash

   mfront --obuild --interface=generic MicromorphicDamageI_SpectralSplit.mfront
   mfront --obuild --interface=generic MicromorphicDamageII.mfront
   python3 fiber_reinforced_matrix.py

The script requires numpy in addition to ``mfem_mgis``. The simulation
generates:

- ``force.res``, which contains the resultant force on the top boundary, as
  in the original test case;
- ``summary.res``, which contains the minimum, the mean and the maximum values
  of the damage and of the micromorphic damage at the end of the simulation;
- ``mechanics-results.pvd`` and ``damage-results.pvd``, which can be used to
  visualize the displacement and the micromorphic damage fields in Paraview.

The energy curves of the original test case integrate internal state variables
over the domain: this post-processing is not available from python yet.

The demo is also run by `tfel-check` (see the
``fiber_reinforced_matrix.check`` file):

.. code-block:: bash

   cd <prefix>/share/mfem-mgis/test-suite/demos
   tfel-check

Commented source code
---------------------

The script starts with the same ``sys.path`` fallback as the other demos (see
the `plate with a hole <plate_with_hole.html>`_ documentation):

.. literalinclude:: ../../../../test-suite/demos/fiber_reinforced_matrix/fiber_reinforced_matrix.py
   :language: python
   :lines: 56-72

The material properties of the two behaviours and the value of the convergence
criterion used by the mechanical model and the micromorphic damage model are
defined. The value :math:`10^{-6}` is generally considered as a stringent
value:

.. literalinclude:: ../../../../test-suite/demos/fiber_reinforced_matrix/fiber_reinforced_matrix.py
   :language: python
   :lines: 78-90

The physical system is declared first, since the mesh discretization is shared
by the two problems: it is obtained from the physical system.

.. literalinclude:: ../../../../test-suite/demos/fiber_reinforced_matrix/fiber_reinforced_matrix.py
   :language: python
   :lines: 92-95

The mechanical problem is declared by a ``NonLinearEvolutionProblem`` with two
unknowns per node, and its behaviour is declared by a behaviour integrator.
The library ``src/libBehaviour.so`` has been generated by MFront (see the
module documentation). The material properties are set on the states of the
material at the beginning (``s0``) and at the end (``s1``) of the time step:

.. literalinclude:: ../../../../test-suite/demos/fiber_reinforced_matrix/fiber_reinforced_matrix.py
   :language: python
   :lines: 97-116

The damage read by the mechanical behaviour is registered as an external state
variable backed by a numpy buffer in the ``EXTERNAL_STORAGE`` mode: the buffer
is refreshed by the python loop with the damage computed by the damage
problem:

.. literalinclude:: ../../../../test-suite/demos/fiber_reinforced_matrix/fiber_reinforced_matrix.py
   :language: python
   :lines: 118-130

The boundary conditions express the boundary conditions of the problem: the
hole is clamped and the top boundary is blocked in the x direction. The
imposed displacement on the top boundary is piecewise linear: it is registered
as a loading evolution wrapping a python function, which uses
``numpy.interp``:

.. literalinclude:: ../../../../test-suite/demos/fiber_reinforced_matrix/fiber_reinforced_matrix.py
   :language: python
   :lines: 132-152

A Newton algorithm is used by default; the convergence tolerance is the one
used in the original test case. The resultant force on the top boundary is written
in ``force.res``:

.. literalinclude:: ../../../../test-suite/demos/fiber_reinforced_matrix/fiber_reinforced_matrix.py
   :language: python
   :lines: 155-170

The micromorphic damage problem is declared the same way, with a single
unknown per node (the micromorphic damage):

.. literalinclude:: ../../../../test-suite/demos/fiber_reinforced_matrix/fiber_reinforced_matrix.py
   :language: python
   :lines: 172-189

The energy release rate read by the damage behaviour is registered the same
way as the damage: its buffer is refreshed by the python loop with the energy
release rate computed by the mechanical problem. The micromorphic damage is
imposed to 0 on the hole:

.. literalinclude:: ../../../../test-suite/demos/fiber_reinforced_matrix/fiber_reinforced_matrix.py
   :language: python
   :lines: 191-217

The time discretization is the one used in the original test case: to reduce the
computational time, a coarse time discretization is used between times
:math:`0` and :math:`1`, and a finer one between :math:`1` and :math:`2`:

.. literalinclude:: ../../../../test-suite/demos/fiber_reinforced_matrix/fiber_reinforced_matrix.py
   :language: python
   :lines: 219-229

The staggered resolution drives the coupling: at each time step, the
mechanical problem is solved, the energy release rate is transferred to the
damage problem, the damage problem is solved and the damage is transferred
back to the mechanical problem. This is the ``FirstIteration`` coupling
criterion of the original test case:

.. literalinclude:: ../../../../test-suite/demos/fiber_reinforced_matrix/fiber_reinforced_matrix.py
   :language: python
   :lines: 231-259

Finally, the minimum, the mean and the maximum values of the damage and of
the micromorphic damage are written in ``summary.res``:

.. literalinclude:: ../../../../test-suite/demos/fiber_reinforced_matrix/fiber_reinforced_matrix.py
   :language: python
   :lines: 261-276

Results
-------

.. figure:: img/fiber_reinforced_matrix_force.png
   :align: center
   :width: 75%

   Resultant force on the top boundary, in arbitrary units.

The resultant force on the top boundary, written in ``force.res``, exhibits
the elastic loading of the matrix up to a maximum force of about
:math:`28.6` reached at :math:`t \simeq 1.36`, then the softening driven by
the propagation of the damage: the force drops down to about :math:`16.1` at
the end of the simulation.

.. figure:: img/fiber_reinforced_matrix_damage.png
   :align: center
   :width: 70%

   Micromorphic damage at the end of the simulation: the damage propagates
   from the hole and localizes in a band.

The damage localizes: at the end of the simulation, the damage reaches
:math:`0.998` in the damaged band, whose mean value over the matrix is about
:math:`0.104` (``summary.res``). The micromorphic damage field at the end of
the simulation is shown above; it can be visualized in Paraview from
``damage-results.pvd``. The documentation of the original test case describes
unstable propagations that break the vertical symmetry of the solution, as
already reported by Bourdin et al. :cite:`bourdin_numerical_2000`.