Fuel Rod Pellet (2D In-Plane Model)
===================================

.. contents::

This demo reproduces a test case of Manta :cite:`jamond2022manta`, see this
page for details: https://manta-project.gitlab.io/manta/demos/frontend_examples/solid_heat_transfer/fuel_rod/nuclear_fuel_pellet_heat_transfer.html. It is installed in
``share/mfem-mgis/test-suite/demos/fuel_rod_in_plane`` when the library is built
with the python bindings (``-Denable-python-bindings=ON``).

In this tutorial we will show how to calculate the temperature profile in the
fuel rod of a Pressurized Water Reactor (PWR). Such a fuel rod is made of a
stack of almost cylindrical pellets made of Uranium Dioxide enclosed in a
cladding made of an alloy of Zirconium. The fuel rod is pressurized with
helium which fills the space left between the fuel pellet and the cladding.
Only one pellet is considered in this tutorial: the demo computes the
temperature field in its :math:`(r, \theta)` cross section. Following common
practices in fuel performance codes :cite:`michel_two_2021`, the small
perturbation hypothesis holds: the problem is a stationary heat conduction
problem solved at the end of the time step, with a temperature-dependent
thermal conductivity. Each material is described by its own MFront behaviour:
``UO2HeatTransfer``, ``GasHeatTransfer`` and ``CladdingHeatTransfer``,
compiled with the generic interface.

.. warning::

   The computations are based on a (very) simplified model, especially when
   compared to the models used in fuel performance codes developed in the
   PLEIADES platform :cite:`michel_two_2021,bernaud_pleiades_2024`.

.. note::

   This tutorial is based on a practical work given during the Master 2
   Materials Science for Nuclear Energy (INP Grenoble - Phelma 2)
   :cite:`helfer2020_basic`.

Description
-----------

Geometry
~~~~~~~~

.. list-table:: Main parameters used in this demo
   :align: center

   * - Radius of the fuel :math:`R_f`
     - :math:`4.0\, \mbox{mm}`
   * - Inner radius of the cladding :math:`R_i`
     - :math:`4.2\, \mbox{mm}`
   * - External radius of the cladding :math:`R_e`
     - :math:`4.4\, \mbox{mm}`
   * - Temperature imposed on the outer boundary :math:`T_e`
     - :math:`613.15\, \mbox{K}`
   * - Heat source in the fuel :math:`q_f`
     - :math:`3\, 10^{8}\, \mbox{W}\,\mbox{m}^{-3}`

The mesh is the :math:`(r, \theta)` cross section of the pellet: a disk of
radius :math:`R_f` (the fuel), enclosed in an annulus of inner radius
:math:`R_i` and external radius :math:`R_e` (the gas gap and the cladding).
The problem is solved under the plane strain hypothesis with first-order
Lagrange finite elements. The heat source grows linearly with time and the
temperature imposed on the outer boundary grows linearly from the initial
temperature :math:`T_i = 293.15\, \mbox{K}` to :math:`T_e`: since the problem
is stationary, the solution is evaluated at the end of the time step, where
the loadings reach their final values.

.. figure:: img/fuel_rod_in_plane_mesh.png
   :align: center
   :width: 70%

   Mesh of the cross section of the pellet: the fuel (orange), the gas gap
   (light blue) and the cladding (grey-blue).

Materials
~~~~~~~~~

The nonlinear thermal conductivity laws are given:

- for the :math:`UO_2` fuel by

  .. math::
     k_f(T) = \frac{1}{A_{f} + B_{f} \cdot T}

  with :math:`A_{f} = 0.0375` and :math:`B_{f} = 2.165\cdot 10^{-4}`,
- for the gas by

  .. math::
     k_g (T) = A_g T^{n_g}

  with :math:`A_g = 2.8424 \cdot 10^{-3}` and :math:`n_g = 0.7`.

The thermal conductivity of the cladding is assumed constant, equal to
:math:`16`.

Analytical solution
~~~~~~~~~~~~~~~~~~~

In the absence of chamfer and dishing, it is possible to establish analytical
solutions for the temperature profiles in the various materials. With
:math:`Q_f = q_f R_f^{2}/2` (the heat generated per unit length of pellet):

- the temperature in the cladding is given by:

  .. math::
     T(r) = T_e + \frac{Q_f}{k_c} \log \Big(\frac{R_e}{r}\Big)

- the temperature in the gas is given by:

  .. math::
     T(r) = \sqrt[{n_g + 1}]{T(R_f)^{n_g + 1} - \frac{n_g +1}{A_g}Q_f \log\Big( \frac{r}{R_f} \Big)}

- the temperature in the fuel is given by:

  .. math::
     T(r) = \frac{1}{B_f} \Bigg([A_f + B_f \;T_0] \exp{\Bigg(-\frac{q_f\,B_f}{4}\,r^{2}\Bigg)}   - A_f  \Bigg)

  where :math:`T_0` is the temperature in the center of the fuel.

In practice, one uses the first profile to determine the temperature at the
inner boundary of the cladding, then the second expression to determine the
temperature at the outer surface of the pellet and the last one to determine
the temperature in the center of the pellet. Such expressions are useful to
verify the implementation.

.. note::

   A quantitative evaluation of the error between the analytical solution and
   the calculated solution is given by the evaluation of the :math:`L_{2}`
   distance. This evaluation is left as an exercise to the reader.

Mesh generation
---------------

The mesh is the cross section of the pellet: it has been generated with Cast3M
from the Cast3M script ``mesh_2d_inplane.dgibi`` and converted to the Gmsh
format with meshio (the ``med2gmsh.py`` converter and the regeneration
commands are shipped with the demo and documented in the README of the
test-suite). The materials (``gas``, ``fuel``, ``cladding``) and the
boundaries are tagged in the mesh: their names are read from the
``$PhysicalNames`` section of the mesh file.

Note that the Cast3M script imposes the outer temperature with the formula
``Te*t - Ti*(1-t)``, which evaluates to ``-Ti`` at ``t = 0``: this looks like
a typo. The linear ramp ``Ti + (Te - Ti)*t/te`` used here evaluates to the
same outer temperature at the end of the time step, where the loading
evolutions are evaluated for this stationary problem.

Run the demo
------------

The three behaviours are compiled with MFront and the simulation is run with
python:

.. code-block:: bash

   mfront --obuild --interface=generic GasHeatTransfer.mfront
   mfront --obuild --interface=generic UO2HeatTransfer.mfront
   mfront --obuild --interface=generic CladdingHeatTransfer.mfront
   python3 fuel_rod_in_plane.py

The script requires meshio and numpy in addition to ``mfem_mgis``. The
simulation generates four files:

- ``Temperature.pvd``, which can be used to visualize the temperature field
  in Paraview;
- ``temperature_fuel.res``, ``temperature_gas.res`` and
  ``temperature_cladding.res``, which contain the temperature profiles along
  the lines ``lr01_0`` (fuel), ``bottomlinegas`` (gas) and
  ``bottomlinecladding`` (cladding), as the ``LineCurves`` post-processing
  does: the first column is the curvilinear abscissa and the second one
  is the temperature. They are computed in python from the unknowns of the
  problem, because the curve post-processings of MFEM/MGIS are not available
  from python yet.

The demo is also run by `tfel-check` (see the ``fuel_rod_in_plane.check``
file):

.. code-block:: bash

   cd <prefix>/share/mfem-mgis/test-suite/demos
   tfel-check

Commented source code
---------------------

The script starts with the same ``sys.path`` fallback as the other demos (see
the `plate with a hole <plate_with_hole.html>`_ documentation):

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_in_plane/fuel_rod_in_plane.py
   :language: python
   :lines: 44-60

The main parameters are the heat source in the fuel, the initial temperature,
the temperature imposed on the outer boundary and the end of the simulation:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_in_plane/fuel_rod_in_plane.py
   :language: python
   :lines: 67-71

The problem is declared by a ``NonLinearEvolutionProblem`` reading the mesh
file: the discretization is ``H1`` of order 1 with a single unknown per node
(the temperature) under the plane strain hypothesis:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_in_plane/fuel_rod_in_plane.py
   :language: python
   :lines: 73-80

Each material is described by its own MFront behaviour through the
``StationaryNonLinearHeatTransfer`` behaviour integrator. The libraries have
been generated by MFront (see the module documentation):

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_in_plane/fuel_rod_in_plane.py
   :language: python
   :lines: 82-94

The heat transfer integrators require the temperature to be provided as a
mutable external state variable: they interpolate the unknowns into it at
each integration point. One numpy buffer per material is allocated and shared
between the state at the beginning (``s0``) and at the end (``s1``) of the
time step, as done by the C++ tests of the library. With the
``EXTERNAL_STORAGE`` mode the manager uses the buffers without copy:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_in_plane/fuel_rod_in_plane.py
   :language: python
   :lines: 96-112

The heat source grows linearly with time and the temperature imposed on the
outer boundary grows linearly from the initial temperature to the imposed
one:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_in_plane/fuel_rod_in_plane.py
   :language: python
   :lines: 114-119

The volumetric heat source is imposed on the fuel with the
``UniformHeatSource`` boundary condition and the temperature is imposed on
the outer boundary of the cladding (``soo_1``) with the ``UniformDirichlet``
boundary condition:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_in_plane/fuel_rod_in_plane.py
   :language: python
   :lines: 121-129

A Newton algorithm is used by default; the convergence tolerance is the one
used in the original test case:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_in_plane/fuel_rod_in_plane.py
   :language: python
   :lines: 131-136

The temperature field is exported in VTK format:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_in_plane/fuel_rod_in_plane.py
   :language: python
   :lines: 138-140

The unknowns are filled with the initial temperature, as done by the C++ tests
of the library. Starting Newton's algorithm from a state that is far from the
imposed boundary temperature would make it overshoot and diverge:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_in_plane/fuel_rod_in_plane.py
   :language: python
   :lines: 142-147

The problem is stationary: a single time step is enough, the loading
evolutions being evaluated at the end of the time step:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_in_plane/fuel_rod_in_plane.py
   :language: python
   :lines: 149-153

The temperature profiles along the named lines are computed in python, in
place of the ``LineCurves`` post-processing, which is not available
from python yet: the edges of the physical group named after the line are
chained into a polyline, the curvilinear abscissa is computed and the
temperatures of the nodes are written. The unknowns of this scalar problem
are the nodal temperatures, sorted by nodes:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_in_plane/fuel_rod_in_plane.py
   :language: python
   :lines: 224-235

Results
-------

.. figure:: img/fuel_rod_in_plane_temperature.png
   :align: center
   :width: 75%

   Temperature profiles along the lines of the fuel, of the gas gap and of
   the cladding.

The temperature profiles written in ``temperature_fuel.res``,
``temperature_gas.res`` and ``temperature_cladding.res`` are shown above: the
temperature reaches :math:`1348.6\, \mbox{K}` in the center of the fuel,
:math:`1000.4\, \mbox{K}` at the fuel/gas interface, :math:`620.1\, \mbox{K}`
at the gas/cladding interface and :math:`613.15\, \mbox{K}` on the outer
boundary of the cladding, where the temperature is imposed. These profiles
can be compared to the analytical solutions given above: the numerical
temperatures at the interfaces (:math:`T(R_f)`, :math:`T(R_i)`), in the
center of the fuel and on the outer boundary of the cladding must match the
analytical values. In the original test case, the profiles of the three
geometric assumptions are compared to the analytical solution obtained with a
simplified geometry, and the computations are further verified by evaluating
the total heat flux through the external surface, which must equal the
integral of the heat source in the pellet in a stationary setting. This
verification requires the reaction on the outer cladding boundary, whose
post-processing is not available from python yet: the temperature field can
be visualized in Paraview from ``Temperature.pvd``.