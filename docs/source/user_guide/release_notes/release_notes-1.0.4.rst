.. _mfem_mgis_release_notes_1_0_4:

==============================
Release notes of Version 1.0.4
==============================

Version 1.0.4 has been released on February 13, 2026.
It is meant to work with:

- Tag `TFEL-5.2dev-MFEMMGIS-1.0.4` of the `TFEL`'s project,
- Tag `MFrontGenericInterfaceSupport-3.2dev-MFEMMGIS-1.0.4` of the `MGIS`'s project.

Documentation
=============

Doxygen documentation
---------------------

The `doxygen` documentation is available on `this page <https://thelfer.github.io/mfem-mgis-doxygen/index.html>`_.

New features
============

Projection of a grid function to a partial quadrature function
--------------------------------------------------------------

The :cxx:`update` function allows projecting a grid function to a
partial quadrature function.


:math:`L_{2}` projection of a partial quadrature function to a grid function
----------------------------------------------------------------------------

The :math:`L_{2}` projection :math:`\bar{f}` of a scalar quadrature
function :math:`f` is obtained by minimizing the following functional:

.. math::

   \int_{\Omega} \left(\bar{f}-f\right)^{2}\,\mathrm{d}\,V

where :math:`\Omega` is the domain on which `f` is defined.

For a set of quadrature functions, the projection is computed on the
union of the domains of the quadrature functions.

For vectorial functions, the projection is computed component-wise.

The :cxx:`computeL2Projection` function allows projecting a set of
quadrature functions on nodes by minimizing the :math:`L_{2}` norm of
the difference of the projection and the values of the quadrature
functions.

The :cxx:`computeL2Projection` internally function calls successively
the functions :cxx:`createL2ProjectionResult` and
:cxx:`updateL2Projection`. Those functions can be used directly if the
projection has to be performed several times.

Implicit gradient regularization
--------------------------------

For a scalar function :math:`f`, the implicit gradient regularization
:math:`\bar{f}` is defined as the solution of:

.. math::

   \bar{f}-l_{c}^{2}\cdot\Delta\bar{f}=f

where :math:`l_{c}` is a characteristic length.

See :cite:`peerlings_gradient_1996` for details.

For a vectorial function, the implicit gradient regularization is
computed component-wise.

The :cxx:`computeImplicitGradientRegularization` function allows
projecting a set of quadrature functions on nodes by solving the
previous equation.

The :cxx:`computeImplicitGradientRegularization` function internally
calls successively the functions :cxx:`createL2Projection` and
:cxx:`updateImplicitGradientRegularization`. Those functions can be used
directly if the projection has to be performed several times.

Application programming interface
=================================

New functions and methods
-------------------------

- :cxx:`getUnknownsAsGridFunction` has been added to
  :cxx:`NonLinearEvolutionProblemImplementation<true>` and
  :cxx:`NonLinearEvolutionProblemImplementation<false>`.` See `Issue 168 <https://github.com/thelfer/mfem-mgis/issues/168>`__
  for details.
- The :cxx:`update` allows updating the values for a
  `PartialQuadratureFunction` from the values of a `GridFunction`. See
  `Issue 169 <https://github.com/thelfer/mfem-mgis/issues/169>`__ for details.

Deprecated functions and methods
--------------------------------

- :cxx:`getUnknownsAtTheBeginningOfTheTimeStep` and
  :cxx:`getUnknownsAtTheEndOfTheTimeStep` are deprecated in favor of
  :cxx:`getUnknowns` in :cxx:`AbstractNonLinearEvolutionProblem`,
  :cxx:`NonLinearEvolutionProblem`, and
  :cxx:`NonLinearEvolutionProblemImplementationBase`.

Issues fixed
============

- `Issue 186 <https://github.com/thelfer/mfem-mgis/issues/186>`__: [CI] Integrate OperaHPC CI in MFEM/MGIS
- `Issue 182 <https://github.com/thelfer/mfem-mgis/issues/182>`__: [CI] integrate mfem-mgis-examples
- `Issue 178 <https://github.com/thelfer/mfem-mgis/issues/178>`__: Deployment of the `doxygen` documentation
- `Issue 176 <https://github.com/thelfer/mfem-mgis/issues/176>`__: Modify `MFEMMGISConfig.cmake.in` to define `TFEL_DIR` and
  `MFrontGenericInterface_DIR` using by default the values passed to
  `cmake` at the configuration stage
- `Issue 175 <https://github.com/thelfer/mfem-mgis/issues/175>`__: Update `tests/README.md`
- `Issue 169 <https://github.com/thelfer/mfem-mgis/issues/169>`__: Add the ability to project a :cxx:`GridFunction` to a
  :cxx:`PartialQuadratureFunction`.
- `Issue 168 <https://github.com/thelfer/mfem-mgis/issues/168>`__: Add helper methods to wrap the unknowns of a non linear
  evolution problem as :cxx:`GridFunction`.
- `Issue 167 <https://github.com/thelfer/mfem-mgis/issues/167>`__: Allow tensorial external state variables
- `Issue 165 <https://github.com/thelfer/mfem-mgis/issues/165>`__: [auxiliary task] Add support for the computation of the
  implicit gradient regularization of quadrature functions
- `Issue 162 <https://github.com/thelfer/mfem-mgis/issues/162>`__: Change the API of :cxx:`LinearSolverFactory`
- `Issue 159 <https://github.com/thelfer/mfem-mgis/issues/159>`__: [fix] :cxx:`upgradeGridFunction` seems wrong for grid
  functions defined on a :cxx:`SubMesh` ￼ Status: Closed (completed).
- `Issue 158 <https://github.com/thelfer/mfem-mgis/issues/158>`__: [mechanics] Add standard post-processings
- `Issue 152 <https://github.com/thelfer/mfem-mgis/issues/152>`__: [post-processing] Add support for projecting ip fields at
  nodes using L2 projection
