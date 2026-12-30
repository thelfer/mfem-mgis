.. _mfem_mgis_partial_quadrature_functions:

============================
Partial quadrature functions
============================

Partial quadrature functions map quadrature points to values. A partial
quadrature function is defined on the quadrature points associated with
a unique material or a unique boundary.

.. _mfem_mgis_pqf_names:

Names
=====

A partial quadrature function can hold a name, which is used for
instance when the function is exported to VTK, see the
:ref:`Exporting to VTK <mfem_mgis_pqf_vtk_export>` section below.

- :cxx:`isValidPartialQuadratureFunctionName` states whether a string can
  be used as a name. This function is constexpr: the name shall not be
  empty and shall be a valid C++ identifier, i.e. its first character
  shall be a letter or an underscore and the following characters shall
  be letters, decimal digits or underscores, in the C locale. This
  identifier may be followed by an index between square brackets, such as
  ``ViscoplasticSlip[0]``, which is the name given by ``MFront`` to the
  items of an array of variables.
- :cxx:`setName` sets the name of the function. It fails if the given
  name is not valid. A function which already has a name can be renamed.
- :cxx:`getName` returns an optional const reference to the name of the
  function: the reference is invalid if the function has no name. The
  returned reference shall not be modifiable.

The name is preserved by the copies and the moves of a function. The
:cxx:`getGradient`, :cxx:`getThermodynamicForce` and
:cxx:`getInternalStateVariable` functions set the name of the function
they return to the name of the variable it holds. The functions computing
a mechanical quantity declared in
:cxx:`MechanicalPostProcessings.hxx` set the name of the function they
return after the quantity they compute.

Example of usage
----------------

.. tab-set-code::

   .. code-block:: c++

     auto gradient = getGradient(ctx, material, "Strain") | or_die;
     // the getter names the returned function after the variable it holds
     const auto oname = gradient.getName(ctx);
     // a named function can be renamed
     const auto renamed = gradient.setName(ctx, "OtherName");

   .. code-block:: python

     gradient = getGradient(material, "Strain")
     # the getter names the returned function after the variable it holds
     oname = gradient.getName()
     # a named function can be renamed
     renamed = gradient.setName("OtherName")

Projection of a grid function to a partial quadrature function
==============================================================

The :cxx:`update` function allows projecting a grid function to a
partial quadrature function.

The grid function may be defined on the mesh of the partial quadrature
function or on another mesh containing its material or boundary, for
instance a submesh. In this case, the mapping between the elements of
both meshes is computed internally and, in parallel, the call is
collective. A boundary can only be seen through a submesh defined on
materials if the boundary elements of the submesh are oriented as in the
parent mesh.

Example of usage
----------------

.. code:: c++
   
   const auto success = update(ctx, dest, src);

Extrapolating quadrature functions at nodes
===========================================

Using a so-called :cxx:`GridFunction`, a set of partial quadrature
functions, each associated with a distinct material or each associated
with a distinct boundary, can be extrapolated at nodes:

- the :cxx:`makeGridFunction` creates the :cxx:`GridFunction` and the associated
  finite element space.
- the :cxx:`updateGridFunction` fills the :cxx:`GridFunction` with the values of
  the partial quadrature functions.

The :cxx:`GridFunction` can be defined on the whole mesh or on a submesh.
Functions defined on materials require a mesh built on materials (the
whole mesh or a submesh of materials), and functions defined on
boundaries require a submesh built on boundaries. The partial quadrature
functions must be defined on all the materials (or all the boundaries) of
this mesh, and on those only. Functions defined on materials and on
boundaries can not be mixed.

A :cxx:`GridFunction` being an :cxx:`MFEM` object, the reader may refer
to the :cxx:`MFEM` documentation for further details. In particular, a
:cxx:`GridFunction` can easily be exported to `Paraview` using
:cxx:`MFEM`'s :cxx:`ParaViewDataCollection`.

Projecting quadrature functions at nodes
========================================

The :math:`L_{2}` projection :math:`\bar{f}` of a scalar quadrature
function :math:`f` is obtained by minimizing the following functional:

.. math::

   \int_{\Omega} \left(\bar{f}-f\right)^{2}\,\mathrm{d}\,V

where :math:`\Omega` is the domain on which `f` is defined.

.. note::

   When the quadrature functions are defined by behaviour integrators whose
   modelling hypothesis is axisymmetrical, the domain is a solid of revolution
   whose axis is the :math:`z` axis and the volume measure is
   :math:`\mathrm{d}V = 2\pi r\,\mathrm{d}S`, where :math:`r` is the radius of
   the integration points, i.e. the first coordinate of their position. The
   projection and the implicit gradient regularisation take this measure into
   account. The modelling hypothesis is an argument of the constructor of the
   partial quadrature space, which must be consistent with the one of the
   behaviour. A boundary located on the axis has a null measure: the
   projections have no meaning on such a boundary.

For a set of quadrature functions, the projection is computed on the
union of the domains of the quadrature functions. For quadrature
functions defined on boundaries, the integral is computed on those
boundaries and the result is defined on the submesh of those boundaries.

For vectorial functions, the projection is computed component-wise.

Available functions
-------------------

The :cxx:`computeL2Projection` function allows projecting a set of
quadrature functions on nodes by minimizing the :math:`L_{2}` norm of
the difference of the projection and the values of the quadrature functions.

The :cxx:`computeL2Projection` function internally calls successively the
functions :cxx:`createL2ProjectionResult` and :cxx:`updateL2Projection`.
Those functions can be used directly if the projection has to be
performed several times.

Example of usage
----------------

.. code-block:: c++

   auto f = LinearFactor<parallel>::getFactory();
   auto fct = PartialQuadratureFunction::evaluate(
       fespace, [](const real x, const real y) noexcept { return cos(x) * y; });
   auto os = f.generate(ctx, "MUMPSSolver", fespace, {});
   const auto oresult = computeL2Projection<parallel>(ctx, *os, {*fct});

Implicit gradient regularization
================================

For a scalar function :math:`f`, the implicit gradient regularization
:math:`\bar{f}` is defined as the solution of:

.. math::

   \bar{f}-l_{c}^{2}\cdot\Delta\bar{f}=f

where :math:`l_{c}` is a characteristic length.

See :cite:`peerlings_gradient_1996` for details.

For a vectorial function, the implicit gradient regularization is
computed component-wise.

Available functions
-------------------

The :cxx:`computeImplicitGradientRegularization` function solves
the previous equation to determine :math:`\bar{f}`.

The :cxx:`computeImplicitGradientRegularization` function internally calls
successively the functions :cxx:`createL2Projection` and
:cxx:`updateImplicitGradientRegularization`. Those functions can be used
directly if the projection has to be performed several times.

Example of usage
----------------

.. code-block:: c++

   auto fct = PartialQuadratureFunction::evaluate(
       space, [](const real x, const real) noexcept {
         const auto c = std::cos(4 * pi * x);
         return (1 + l0 * l0 * 16 * pi * pi) * c;
       });
   auto os = f.generate(ctx, "MUMPSSolver", fespace, {});
   const auto oresult =
       computeImplicitGradientRegularization<parallel>(ctx, *os, {*fct}, l0);


.. _mfem_mgis_pqf_vtk_export:

Exporting to VTK
================

The :cxx:`exportToVTK` function declared in :cxx:`VTKExport.hxx` exports a
set of partial quadrature functions to VTK. Each field is named after the
functions defining it: the export fails if a function has no name, see the
:ref:`Names <mfem_mgis_pqf_names>` section above. The functions sharing the
same name, which shall be defined on distinct materials (or boundaries),
define a unique field. All the fields shall be defined on the same materials:
they are exported on a submesh if those materials do not cover the whole mesh.

The functions are mapped onto the nodes of the mesh using the strategy
given by the ``Method`` parameter:

- ``AveragingAtNodes`` (default): the functions are interpolated at the
  nodes of each element without solving any linear system, using the
  same strategy as the :cxx:`ParaviewExportIntegrationPointResultsAtNodes`
  post-processing;
- ``L2Projection``: the functions are projected on the nodes of the mesh
  by a continuous :math:`L_{2}` projection, using the linear solver
  given by the ``LinearSolver`` parameter and the parameters given by
  the ``LinearSolverParameters`` parameter.

The supported parameters are:

- ``OutputDirectory``: name of the output directory holding the
  collection and its root file. This parameter is required;
- ``Method``: the export strategy: ``AveragingAtNodes`` (default) or
  ``L2Projection``;
- ``LinearSolver``: name of the linear solver factory used by the
  :math:`L_{2}` projection (default: ``CGSolver``);
- ``LinearSolverParameters``: parameters passed to the linear solver;
- ``Time``: time associated with the exported cycle (default: 0);
- ``Cycle``: index of the exported cycle (default: 0);
- ``Append``: if false (default), a new collection is written, which refers
  to the data of the current call only. The other files of the output
  directory are left unchanged. If true, the exported cycle is appended to
  the existing collection and the ``Time`` and ``Cycle`` parameters are
  required. The cycles of the existing data whose time is greater than or
  equal to the time to be saved are removed from the collection.
  :cxx:`MFEM` requires that the cycle to be saved is larger than the
  cycles of the existing data whose time is smaller than the time to be
  saved and this condition is verified beforehand, so that a violation
  is reported as a clean error.

Example of usage
----------------

.. tab-set-code::

   .. code-block:: c++

     auto stress = computeCauchyStress(ctx, material,
                                       Material::END_OF_TIME_STEP) |
                   or_die;
     // the export requires named functions
     if (!stress.setName(ctx, "CauchyStress")) {
       // the error is registered in the context
       return;
     }
     const std::vector<ImmutablePartialQuadratureFunctionView> fcts{
         stress.view()};
     const auto exported = exportToVTK(
         ctx, fcts, Parameters{{"OutputDirectory", "CauchyStressOutput"},
                               {"Time", 1.0}});

   .. code-block:: python

     stress = computeCauchyStress(material, mfem_mgis.ets)
     # the export requires named functions: a failure raises an exception
     stress.setName("CauchyStress")
     exported = exportToVTK([stress],
                            {"OutputDirectory": "CauchyStressOutput",
                             "Time": 1.0})

Miscellaneous functions
=======================

:cxx:`rotateThermodynamicForcesToGlobalFrame`
---------------------------------------------

