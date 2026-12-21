.. _mfem_mgis_MeshSetDiscretization:

=======================
MeshSetDiscretization
=======================

The ``MeshDiscretization`` class is a fundamental component of ``MFEM-MGIS`` that handles the lifetime of meshes and provides utilities for managing mesh-related operations. It serves as the base class for more specialized discretization classes.

Main Features
-------------

- **Mesh Management**: Handles the creation, storage, and access to both sequential and parallel meshes.
- **Submesh Creation**: Provides methods to create submeshes based on material or boundary identifiers.
- **Identifier Management**: Supports mapping between material/boundary names and their numeric identifiers using regular expressions.
- **Parallel and Sequential Support**: Works with both parallel (MPI-based) and sequential meshes, determined by the ``Parallel`` parameter.
- **Point and Point Set Management**: Allows registration and retrieval of points and point sets in 2D and 3D.

Key Methods
-----------

- ``getMesh<parallel>()``: Returns the underlying mesh (parallel or sequential).
- ``getSubMesh<parallel>()``: Creates or retrieves a submesh based on material or boundary identifiers.
- ``getMaterialsIdentifiers()`` / ``getBoundariesIdentifiers()``: Resolves identifiers from names or numeric values.
- ``isDefinedOnMaterials()`` / ``isDefinedOnBoundaries()``: Checks if a mesh is defined on specific materials or boundaries.
- ``manages()``: Checks if a given mesh is managed by this discretization.

Usage Example
-------------

The following example demonstrates basic usage of ``MeshDiscretization``:

.. code-block:: c++

  using namespace mfem_mgis;
  auto ctx = mgis::Context{};
  auto omesh = construct<MeshDiscretization>(
      ctx,
      Parameters{{{"MeshFileName", "mesh.mesh"}},
                 {"NumberOfUniformRefinements", 0},
                 {"Materials", dict{{"Attr1", 1}, {"Attr2", 2}}},
                 {"Boundaries", dict{{"left", 1}, {"right", 2}}},
                 {"Parallel", false}});
  
  // Get a submesh for material "Attr1"
  const auto osm1 = omesh->getSubMesh<false>(
      ctx, "Attr1", MeshDiscretization::Location::ON_MATERIALS);
  
  // Check if a mesh is defined on materials
  const auto ook = omesh->isDefinedOnMaterials(ctx, *osm1);

Parameters
----------

- ``MeshFileName`` (string): Path to the mesh file.
- ``MeshGenerator`` (dictionary): Parameters of the generator used to build the mesh. This
  parameter is incompatible with ``MeshFileName``. The only supported generator is
  ``CartesianMesh``, which expects the following parameters:

  - ``SpaceDimension`` (int): Spatial dimension of the mesh. Allowed values are 1, 2 and 3.
  - ``Lengths`` (array): Lengths of the mesh along each axis. This array shall have
    ``SpaceDimension`` values, each one being strictly positive.
  - ``CenterPosition`` (array): Position of the center of the mesh. This array shall have
    ``SpaceDimension`` values.
  - ``NumberOfElements`` (array): Number of elements along each axis. This array shall have
    ``SpaceDimension`` values, each one being a strictly positive integer.
  - ``Material`` (string): Name of the material filling the mesh. The default name is ``line``
    in 1D, ``square`` in 2D and ``cube`` in 3D.
  - ``Boundaries`` (dictionary): Mapping between the default names of the boundaries and their
    new names. The default names are ``left``, ``right``, ``bottom``, ``top``, ``front`` and
    ``rear`` (the latter two being only available in 3D). The names shall be valid and unique.
    For instance, ``{"Boundaries", dict{{"left", "Oxz0"}}}`` renames the ``left`` boundary to
    ``Oxz0``.

- ``MeshReadMode`` (string): How to read the mesh. Supported values are ``FromScratch`` and
  ``Restart``. The default value is ``FromScratch``. This parameter requires ``MeshFileName``
  to be defined.
- ``NumberOfUniformRefinements`` (int): Number of uniform refinements to apply to the mesh.
- ``Materials`` (dictionary): Mapping between material names and their identifiers.
- ``Boundaries`` (dictionary): Mapping between boundary names and their identifiers.
- ``Parallel`` (boolean): Whether to use parallel (MPI-based) computation.
- ``GeneralVerbosityLevel`` (int): Verbosity level for debugging output.

.. note::

  The ``MeshDiscretization`` class is designed to be lightweight, movable, and copyable. It uses the PIMPL idiom for its internal implementation.

Cartesian mesh boundaries
~~~~~~~~~~~~~~~~~~~~~~~~~

When a Cartesian mesh is built, the material filling the mesh and its boundaries
are named so that they can be referred to by their name, for instance to impose
a boundary condition. The default names only depend on the space dimension and
are displayed below.

In 2D, the material is named ``square`` and the four sides of the square are
named ``left``, ``right``, ``bottom`` and ``top``:

.. code-block:: text

                     top
              +--------------+
              |              |
              |              |
    left     |     square    |     right
              |              |
              |              |
              +--------------+
                    bottom

In 3D, the material is named ``cube`` and the six faces of the cube are named
``left``, ``right``, ``bottom``, ``top``, ``front`` and ``rear``. Only three
faces are visible on the sketch below; ``bottom``, ``rear`` and ``left`` are the
three hidden faces, opposite to ``top``, ``front`` and ``right`` respectively:

.. code-block:: text

                         top
                  +--------------+
                 /              /|
                /              / |
               +--------------+  |
               |              |  |
               |              |  |  right
               |     cube     |  /
               |              | /
               +--------------+
                      front

The position of each boundary along the axes is summarized here:

- 1D: ``left`` (x = xmin) and ``right`` (x = xmax); the material is named
  ``line``.
- 2D: ``left`` (x = xmin), ``right`` (x = xmax), ``bottom`` (y = ymin) and
  ``top`` (y = ymax).
- 3D: ``left`` (x = xmin), ``right`` (x = xmax), ``front`` (y = ymin), ``rear``
  (y = ymax), ``bottom`` (z = zmin) and ``top`` (z = zmax).

These default names can be modified with the ``Material`` and ``Boundaries``
parameters of the ``CartesianMesh`` generator. The ``Material`` parameter sets
the name of the material filling the mesh, whereas the ``Boundaries`` parameter
maps the default names of the boundaries to their new names, for instance
``{"Boundaries", dict{{"left", "Oxz0"}}}`` renames the ``left`` boundary to
``Oxz0``. The names shall be valid and unique.
