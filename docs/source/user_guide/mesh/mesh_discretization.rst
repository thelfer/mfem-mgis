.. _mfem_mgis_mesh_discretization:

==================
MeshDiscretization
==================

The ``MeshDiscretization`` class is used to build the mesh on which the
simulation is run. The mesh is either read from a file (see the :ref:`Mesh
Reader <mfem_mgis_mesh_reader>` page) or built by a mesh generator declared
with the ``MeshGenerator`` parameter. These two parameters are mutually
exclusive: one of them must be defined.

The following parameters are expected:

- ``MeshFileName`` (string): path of the file the mesh is read from. See the
  :ref:`Mesh Reader <mfem_mgis_mesh_reader>` page for details.
- ``MeshGenerator`` (dictionary): parameters of the generator used to build
  the mesh. The only supported generator is ``CartesianMesh``, described
  below.
- ``MeshReadMode`` (string): how the mesh is read. Supported values are
  ``FromScratch`` and ``Restart``. The default value is ``FromScratch``. This
  parameter requires ``MeshFileName`` to be defined.
- ``NumberOfUniformRefinements`` (int): number of uniform refinements applied
  to the mesh.
- ``Materials`` (dictionary): mapping between material names and identifiers.
- ``Boundaries`` (dictionary): mapping between boundary names and identifiers.
- ``Parallel`` (boolean): whether to use parallel (MPI-based) computation.
- ``GeneralVerbosityLevel`` (int): verbosity level for debugging output.

Mesh generator
^^^^^^^^^^^^^^

The ``MeshGenerator`` parameter is a factory argument. The only generator
accepted so far is ``CartesianMesh``, which builds a structured Cartesian
mesh exposing the Cartesian mesh construction helpers of |MFEM|, such as
``mfem::MakeCartesian1D``, ``mfem::MakeCartesian2D`` and
``mfem::MakeCartesian3D``. It expects the following parameters:

- ``SpaceDimension`` (int): spatial dimension of the mesh. Allowed values are
  1, 2 and 3.
- ``Lengths`` (array): lengths of the mesh along each axis. This array shall
  have ``SpaceDimension`` values, each one being strictly positive.
- ``CenterPosition`` (array): position of the center of the mesh. This array
  shall have ``SpaceDimension`` values.
- ``NumberOfElements`` (array): number of elements along each axis. This array
  shall have ``SpaceDimension`` values, each one being a strictly positive
  integer.
- ``Material`` (string): name of the material filling the mesh. The default
  name is ``line`` in 1D, ``square`` in 2D and ``cube`` in 3D.
- ``Boundaries`` (dictionary): mapping between the default names of the
  boundaries and their new names (see the *Cartesian mesh boundaries*
  section below).

The following example builds a 3D mesh of lengths :math:`1`, :math:`2` and
:math:`3` along the axes, centered on the origin and made of :math:`4\times8\times12`
elements:

.. code-block:: c++

   auto omesh = construct<MeshDiscretization>(
       ctx,
       Parameters{{"MeshGenerator",
                   dict{{"CartesianMesh",
                        dict{{"SpaceDimension", 3},
                             {"Lengths", list{1.0, 2.0, 3.0}},
                             {"CenterPosition", list{0.0, 0.0, 0.0}},
                             {"NumberOfElements", list{4, 8, 12}}}}}}});

.. note::

   The ``Boundaries`` parameter of the ``CartesianMesh`` generator is not the
   same as the top-level ``Boundaries`` parameter: it maps the *default names*
   of the boundaries to their *new names*, whereas the top-level ``Boundaries``
   parameter maps boundary names to their identifiers.

Cartesian mesh boundaries
^^^^^^^^^^^^^^^^^^^^^^^^^

When a Cartesian mesh is built, the material filling the mesh and its
boundaries are named so that they can be referred to by their name, for
instance to impose a boundary condition. The default names only depend on the
space dimension.

In 1D, the material is named ``line`` and the two extremities of the segment
are named ``left`` (:math:`x = x_\mathrm{min}`) and ``right``
(:math:`x = x_\mathrm{max}`).

In 2D, the material is named ``square`` and the four sides of the square are
named ``left``, ``right``, ``bottom`` and ``top``:

.. code-block:: text

                  top
           +--------------+
           |              |
           |              |
    left   |    square    |   right
           |              |
           |              |
           +--------------+
                bottom

In 3D, the material is named ``cube`` and the six faces of the cube are named
``left``, ``right``, ``bottom``, ``top``, ``front`` and ``rear``. The sketch
below is an unfolded view of the cube: it shows the six faces, the ``top`` and
``bottom`` faces being respectively above and below the ``front`` face, while
the ``left``, ``front``, ``right`` and ``rear`` faces wrap around it:

.. code-block:: text

             +--------+
             |  top   |
             +--------+
   +--------+--------+--------+--------+
   |  left  | front  | right  |  rear  |
   +--------+--------+--------+--------+
             +--------+
             | bottom |
             +--------+

The position of each boundary along the axes is summarized here:

- 1D: ``left`` (:math:`x = x_\mathrm{min}`) and ``right``
  (:math:`x = x_\mathrm{max}`).
- 2D: ``left`` (:math:`x = x_\mathrm{min}`), ``right``
  (:math:`x = x_\mathrm{max}`), ``bottom``
  (:math:`y = y_\mathrm{min}`) and ``top``
  (:math:`y = y_\mathrm{max}`).
- 3D: ``left`` (:math:`x = x_\mathrm{min}`), ``right``
  (:math:`x = x_\mathrm{max}`), ``front``
  (:math:`y = y_\mathrm{min}`), ``rear``
  (:math:`y = y_\mathrm{max}`), ``bottom``
  (:math:`z = z_\mathrm{min}`) and ``top``
  (:math:`z = z_\mathrm{max}`).

These default names can be modified with the ``Material`` and ``Boundaries``
parameters of the ``CartesianMesh`` generator. The ``Material`` parameter sets
the name of the material filling the mesh, whereas the ``Boundaries`` parameter
maps the default names of the boundaries to their new names. For instance,
``{"Boundaries", dict{{"left", "Oxz0"}}}`` renames the ``left`` boundary to
``Oxz0``. The names shall be valid and unique.