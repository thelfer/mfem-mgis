==================
Commented Examples
==================

The examples come from several sources.

Basic Tests
===========

The basic tests of the library are documented here: their sources live in
the ``tests`` directory of MFEM/MGIS and they are installed in
``share/mfem-mgis/examples``.

.. toctree::
   :maxdepth: 1

   basic_tests

Demos
=====

These demos are python scripts that use the python bindings of the library.
They are ports of Manta examples in which MFront behaviours are used through
the generic interface. They are installed in
``share/mfem-mgis/test-suite`` and run with `tfel-check`.

.. toctree::
   :maxdepth: 1

   demos/plate_with_hole
   demos/micromorphic_damage_bar
   demos/fuel_rod_in_plane
   demos/fuel_rod_3d
   demos/engelen

mfem-mgis-examples
==================

These examples are in https://github.com/latug0/mfem-mgis-examples.

``ctest`` runs their tests. The CMake option ``MFEM_MGIS_EXAMPLES_TEST_MODE``
selects their size:

- ``full`` runs the complete simulations.
- ``restricted`` only runs their beginning or a smaller case. It is much
  faster.
- ``auto``, the default, selects ``restricted`` in the ``Debug`` and
  ``Coverage`` builds and ``full`` otherwise.

Some tests are the same in both modes.

.. toctree::
   :maxdepth: 1

   rve_elastic_inclusions
   rve_mox
   rjh_plate

mm-opera-hpc
============

These examples are in https://github.com/rprat-pro/mm-opera-hpc. They were
developed in the OperaHPC project.

.. toctree::
   :maxdepth: 1

   bubbles
   polycrystal
   cermet