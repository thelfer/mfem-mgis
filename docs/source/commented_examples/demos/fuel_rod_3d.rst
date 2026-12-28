Fuel Rod Pellet (3D Model)
==========================

.. contents::

This demo reproduces a test case of Manta :cite:`jamond2022manta`, see this
page for details: https://manta-project.gitlab.io/manta/demos/frontend_examples/solid_heat_transfer/fuel_rod/nuclear_fuel_pellet_heat_transfer.html. It is installed in
``share/mfem-mgis/test-suite/demos/fuel_rod_3d`` when the library is built with
the python bindings (``-Denable-python-bindings=ON``).

This demo is the three-dimensional counterpart of the
`2D in-plane model <fuel_rod_in_plane.html>`_ demo: it computes the
temperature field in a three-dimensional model of the pellet of a pressurized
water reactor fuel rod, a cylindrical UO2 fuel pellet enclosed by a zircaloy
cladding with a helium gap in between. The heat is generated in the fuel at a
constant volumetric rate and the temperature is imposed on the outer surface
of the cladding. The small perturbation hypothesis holds: the problem is a
stationary heat conduction problem solved at the end of the time step, with a
temperature-dependent thermal conductivity. Each material is described by its
own MFront behaviour: ``UO2HeatTransfer``, ``GasHeatTransfer`` and
``CladdingHeatTransfer``, compiled with the generic interface.

.. warning::

   The computations are based on a (very) simplified model, especially when
   compared to the models used in fuel performance codes developed in the
   PLEIADES platform :cite:`michel_two_2021,bernaud_pleiades_2024`.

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
   * - Temperature imposed on the outer surface :math:`T_e`
     - :math:`614.15\, \mbox{K}`
   * - Heat source in the fuel :math:`q_f`
     - :math:`3\, 10^{8}\, \mbox{W}\,\mbox{m}^{-3}`

The mesh is a mixed wedge/tetrahedron mesh of the pellet: the fuel disk and
the gas and cladding annuli are meshed with wedges around the axis and
completed with tetrahedra, under the tridimensional hypothesis with
first-order Lagrange finite elements. The Cast3M script only exports the
meshes that the demo needs: the remaining boundaries label symmetry planes,
which are natural (zero-flux) boundaries anyway. The heat source is constant
and the temperature imposed on the outer surface grows linearly from the
initial temperature :math:`T_i = 293.15\, \mbox{K}` to :math:`T_e`: since the
problem is stationary, the solution is evaluated at the end of the time step,
where the loadings reach their final values.

.. figure:: img/fuel_rod_3d_mesh.png
   :align: center
   :width: 70%

   Mixed wedge/tetrahedron mesh of the pellet: the fuel (orange), the gas gap
   (light blue) and the cladding (grey-blue).

Materials
~~~~~~~~~

The thermal conductivity laws are the ones of the
`2D in-plane model <fuel_rod_in_plane.html>`_ demo:

- for the :math:`UO_2` fuel: :math:`k_f(T) = 1/(A_{f} + B_{f} \cdot T)`, with
  :math:`A_{f} = 0.0375` and :math:`B_{f} = 2.165\cdot 10^{-4}`;
- for the gas: :math:`k_g(T) = A_g T^{n_g}`, with :math:`A_g = 2.8424 \cdot
  10^{-3}` and :math:`n_g = 0.7`;
- for the cladding: a constant thermal conductivity, equal to :math:`16`.

The analytical solutions of the
`2D in-plane model <fuel_rod_in_plane.html>`_ demo apply to the
:math:`(r, \theta)` cross section of the pellet: comparing the three-dimensional
computations with these solutions requires a simplified geometry.

Note that the Cast3M script imposes the outer temperature with the formula
``Te*t - Ti*(1-t)``, which evaluates to ``-Ti`` at ``t = 0``: this looks like
a typo. The linear ramp ``Ti + (Te - Ti)*t/te`` used here evaluates to the
same outer temperature at the end of the time step, where the loading
evolutions are evaluated for this stationary problem.

Mesh generation
---------------

The mesh has been generated with Cast3M from the Cast3M script
``mesh_3d.dgibi`` and converted to the Gmsh format with meshio (the
``med2gmsh.py`` converter and the regeneration commands are shipped with the
demo and documented in the README of the test-suite). The materials
(``gas``, ``fuel``, ``cladding``) and the boundaries are tagged in the mesh:
their names are read from the ``$PhysicalNames`` section of the mesh file.

Run the demo
------------

The three behaviours are compiled with MFront and the simulation is run with
python:

.. code-block:: bash

   mfront --obuild --interface=generic GasHeatTransfer.mfront
   mfront --obuild --interface=generic UO2HeatTransfer.mfront
   mfront --obuild --interface=generic CladdingHeatTransfer.mfront
   python3 fuel_rod_3d.py

The script requires meshio and numpy in addition to ``mfem_mgis``. The
simulation generates two files:

- ``results.pvd``, which can be used to visualize the temperature field in
  Paraview;
- ``temperature_by_material.res``, which contains the minimum, the mean and
  the maximum temperature of each material. It replaces the total heat flux
  curve of the original test case, whose post-processing is not available from
  python yet.

The demo is also run by `tfel-check` (see the ``fuel_rod_3d.check`` file):

.. code-block:: bash

   cd <prefix>/share/mfem-mgis/test-suite/demos
   tfel-check

Commented source code
---------------------

The script starts with the same ``sys.path`` fallback as the other demos (see
the `plate with a hole <plate_with_hole.html>`_ documentation):

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_3d/fuel_rod_3d.py
   :language: python
   :lines: 46-62

The main parameters are the heat source in the fuel, the initial temperature,
the temperature imposed on the outer boundary and the end of the simulation:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_3d/fuel_rod_3d.py
   :language: python
   :lines: 69-73

The problem is declared by a ``NonLinearEvolutionProblem`` reading the mesh
file: the discretization is ``H1`` of order 1 with a single unknown per node
(the temperature) under the tridimensional hypothesis:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_3d/fuel_rod_3d.py
   :language: python
   :lines: 75-82

Each material is described by its own MFront behaviour through the
``StationaryNonLinearHeatTransfer`` behaviour integrator. The libraries have
been generated by MFront (see the module documentation):

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_3d/fuel_rod_3d.py
   :language: python
   :lines: 84-96

The temperature is provided to the integrators as a mutable external state
variable backed by a numpy buffer shared between the states at the beginning
(``s0``) and at the end (``s1``) of the time step, as in the
`2D in-plane model <fuel_rod_in_plane.html>`_ demo:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_3d/fuel_rod_3d.py
   :language: python
   :lines: 98-114

The heat source is constant and the temperature imposed on the outer boundary
grows linearly from the initial temperature to the imposed one:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_3d/fuel_rod_3d.py
   :language: python
   :lines: 116-122

The volumetric heat source is imposed on the fuel and the temperature is
imposed on the outer surface of the cladding
(``ext_temperature_surface``):

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_3d/fuel_rod_3d.py
   :language: python
   :lines: 124-132

A Newton algorithm is used by default; the convergence tolerance is the one
used in the original test case:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_3d/fuel_rod_3d.py
   :language: python
   :lines: 134-139

The temperature field is exported in VTK format:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_3d/fuel_rod_3d.py
   :language: python
   :lines: 141-143

The unknowns are filled with the initial temperature, as done by the C++ tests
of the library:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_3d/fuel_rod_3d.py
   :language: python
   :lines: 145-148

The problem is stationary: a single time step is enough, the loading
evolutions being evaluated at the end of the time step:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_3d/fuel_rod_3d.py
   :language: python
   :lines: 150-154

The minimum, the mean and the maximum temperature of each material are
computed in python, in place of the total heat flux curve, whose
post-processing is not available from python yet: each node of the mesh is
mapped to the materials of the volume cells it belongs to and the nodal
temperatures are grouped by material. The unknowns of this scalar problem are
the nodal temperatures, sorted by nodes:

.. literalinclude:: ../../../../test-suite/demos/fuel_rod_3d/fuel_rod_3d.py
   :language: python
   :lines: 174-204

Results
-------

The ``temperature_by_material.res`` file reports the minimum, the mean and
the maximum temperature of the gas, of the fuel and of the cladding at the
end of the simulation. The maximum temperature is reached in the center of
the fuel and the minimum on the outer surface of the cladding, where the
temperature is imposed: the values bracket the analytical solution of the
`2D in-plane model <fuel_rod_in_plane.html>`_ demo, up to the simplifications
of the geometry. In the original test case, the computations are further verified
by evaluating the total heat flux through the external surface, which must
equal the integral of the heat source in the pellet in a stationary setting:
this verification requires the reaction on the outer cladding boundary, whose
post-processing is not available from python yet. The temperature field can
be visualized in Paraview from ``results.pvd``.