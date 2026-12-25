.. _mfem_mgis_developer_guide_python_bindings:

================
Python Bindings
================

This document describes the design of the python bindings of the MFEM/MGIS
library and the choices that were made. It is intended for developers who want
to expose additional functions or classes to python.

Rationale
---------

The bindings are built with ``pybind11``. A function taking a ``Context`` as
first argument is bound without the context: a temporary context is created for
each call and an exception is raised if the call failed.

The ``Context`` of MGIS is rich: it controls the verbosity level, the profiling
and the log stream, and it gathers the error messages. Hence the ``Context``
class itself is exposed to python and functions using the MGIS error handling
are exposed **twice**: once without context and once with context.

Build Options
-------------

The bindings are compiled when the ``enable-python-bindings`` option is set:

.. code-block:: bash

   cmake ../mfem-mgis/ -Denable-python-bindings=ON ...
   make _core

The resulting python package is ``mfem_mgis``. In the build tree it lives in
``build/bindings/python/mfem_mgis`` and it can be imported by adding that
directory to ``PYTHONPATH``. The extension module is named ``_core``; the
package ``__init__.py`` re-exports its content.

The ``Context`` class
---------------------

``mgis::Context`` (aliased as ``mfem_mgis::Context``) is exposed as
``mfem_mgis.Context``. It provides access to the verbosity level, the profiling
and the error messages:

.. code-block:: python

   import mfem_mgis

   ctx = mfem_mgis.Context()
   ctx.setVerbosityLevel(mfem_mgis.VerbosityLevel.verboseDebug)
   ctx.enableProfiling(True)

The ``VerbosityLevel`` enumeration and the ``getDefaultVerbosityLevel`` /
``setDefaultVerbosityLevel`` functions are also exposed.

Exposing a Function
-------------------

A function is exposed with the ``mfem_mgis::python::def`` free functions declared
in ``bindings/python/include/MFEMMGIS/PythonBindings.hxx``. They must be used
for functions whose **first argument** is a ``Context&``:

.. code-block:: c++

   using namespace mfem_mgis::python;

   // exposed in the module `m`
   def(m, "convertToVerbosityLevel", &mgis::convertToVerbosityLevel);

The ``def`` functions detect whether the result type of the exposed function is
*monadic*, i.e. whether it carries the information stating whether the call
succeeded or failed.

Monadic Result Types
--------------------

When the result type is monadic, the result is handled as follows: an
**invalid** result triggers an exception and a **valid** result is *unwrapped*,
i.e. the value it holds is returned to python:

- ``bool`` and ``InvalidResult``: nothing is returned (``None``), an exception is
  raised if the result is invalid;
- ``NonLinearResolutionOutput`` and ``LinearSolverHandler``: these types are
  specialized through ``mgis::internal::InvalidValueTraits`` and provide an
  ``isInvalid`` function. There is no unwrapping: nothing is returned (``None``)
  and an exception is raised if the result is invalid;
- ``ExitStatus``: the status is returned to python. A ``recoverableError`` raises
  a ``RecoverableError`` and an ``unrecoverableError`` raises an
  ``UnrecoverableError``;
- ``std::optional<T>``, ``std::unique_ptr<T>`` and ``std::shared_ptr<T>``: the
  held value is returned, an exception is raised if the result is invalid. The
  smart pointers are returned **unchanged**, so that they can be passed back to
  C++ later on;
- ``OptionalReference<T>``: a **reference** to the held value is returned, an
  exception is raised if the result is invalid. The lifetime of the returned
  reference is tied to the first argument of the call (``reference_internal``
  policy), which is the object owning the value for the member functions
  returning an ``OptionalReference``.

The mapping between the monadic result types and the types returned to python is
pinned by static assertions and explicit instantiations in
``bindings/python/src/PythonBindings.cxx``, so that an invalid handling of a
result type is caught at compilation time.

Two Overloads
-------------

For a function or a method using the MGIS error handling, i.e. taking a
``Context&`` as first argument and returning a monadic result, **two overloads**
are exposed under the same name:

- one **without context**, the context being created internally;
- one **with context**, the context being passed explicitly from python.

The result is handled in the exact same way in both cases: an invalid result
triggers an exception and a valid result is unwrapped. The only difference is the
origin of the context:

.. code-block:: python

   # without context: a temporary context is created
   level = mfem_mgis.convertToVerbosityLevel("debug")

   # with context: the context is provided by the caller
   ctx = mfem_mgis.Context()
   level = mfem_mgis.convertToVerbosityLevel(ctx, "debug")

Exposing the version with context is useful when the caller wants to control the
verbosity level, the profiling or the log stream, or to inspect the context after
a call. The version without context is the most commonly used one.

Functions whose result type is not monadic (see `Non-monadic Functions`_) are
bound as they are: the context is the first argument and must be passed
explicitly from python.

Parameters and Keyword Arguments
--------------------------------

The ``Parameter`` and ``Parameters`` classes are not exposed as python classes.
They are transparently converted at the boundary of the bound functions through
the type casters declared in
``bindings/python/include/MFEMMGIS/ParameterCasters.hxx``:

- a ``Parameter`` is converted from a python ``bool``, ``int``, ``float``,
  ``str``, ``list`` or ``dict``. The ``std::function`` alternative of the
  variant is not exposed;
- a ``Parameters`` is converted from a python ``dict``.

This makes it possible to describe a material or a boundary by its index or by
its name: a ``Parameter`` argument accepts an integer or a string:

.. code-block:: python

   # the material is described by its name or by its index
   identifier = problem.getMaterialIdentifier("steel")
   identifier = problem.getMaterialIdentifier(0)

In addition, a function or a constructor whose **last** argument is a
``Parameters`` gets a **keyword-argument overload**: instead of passing a
dictionary, the parameters can be passed as keyword arguments:

.. code-block:: python

   # dictionary form
   problem.setSolverParameters({"MaxIterations": 100})

   # keyword-argument form
   problem.setSolverParameters(MaxIterations=100)

   # constructors are exposed the same way
   problem = mfem_mgis.NonLinearEvolutionProblem(
       MeshFileName="mesh.sym", Hypothesis="PlaneStrain")

The keyword-argument overload is generated automatically by the ``def``
machinery, for the version without context as well as for the version with
context.

Exceptions
----------

Two exception classes are exposed:

- ``RecoverableError``: raised when a function ends with a recoverable error,
  i.e. an error the caller may recover from, e.g. by reducing the time step;
- ``UnrecoverableError``: raised when a function ends with an unrecoverable error.

Both derive from the python ``RuntimeError``. Any other failure raises a
``RuntimeError`` carrying the error messages registered in the context. These
error messages are consumed when the exception is raised, following the MGIS
convention where ``Context::getErrorMessage`` clears the messages it returns.

``noexcept`` Functions
----------------------

Most functions of the MGIS and MFEM/MGIS libraries are marked ``noexcept``. The
signatures used by the ``def`` machinery do not mention ``noexcept``; a
non-``noexcept`` function pointer template parameter still matches a ``noexcept``
function, so no extra overloads are needed.

Adding a New Binding
--------------------

To expose a new function or method whose first argument is a ``Context&``:

1. include the header declaring it;
2. call the appropriate ``def`` overload with the python module or class and the
   address of the function;
3. pass pybind11 annotations (``py::arg``, docstring, ...) as trailing arguments;
   they apply to both overloads, the version with context getting an additional
   leading ``ctx`` argument.

.. code-block:: c++

   // free function: std::unique_ptr<Behaviour> load(Context&, const std::string&, ...)
   def(m, "load", &load, py::arg("library"), py::arg("behaviour"));

   // member function: bool validate(Context&, const Parameters&) const
   def(validator_class, "validate", &ParametersValidator::validate, py::arg("params"));

The types involved in the signature (returned types, argument types, ...) must
already be exposed to python.

Non-monadic Functions
---------------------

Some functions take a ``Context&`` as first argument but return a plain type
(``void``, a container, a concrete object, ...). These functions carry no
invalid/valid state, so the rule above does not apply to them. They are listed in
the ``context.md`` file at the root of the repository. Their binding strategy is
still to be decided; until then they are bound as they are, with the context
passed explicitly.

.. note::

   ``LocationIdentifier`` is specialized through
   ``mgis::internal::InvalidValueTraits`` and provides an ``isInvalid`` function,
   like ``NonLinearResolutionOutput`` and ``LinearSolverHandler``. It shall thus
   be treated as a monadic result type with no unwrapping. It is not handled yet
   because it is nested in the heavy ``MeshDiscretization`` header.

High-Level API Used by the Demos
--------------------------------

The python bindings expose the subset of the library required to run the demos
installed in ``share/mfem-mgis/test-suite``:

- ``NonLinearEvolutionProblem``: the constructors, ``setSolverParameters``,
  ``setLinearSolver``, ``addBehaviourIntegrator``, ``getMaterial``,
  ``addBoundaryCondition``, ``addPostProcessing``, ``setPredictionPolicy``,
  ``executeInitialPostProcessings``, ``solve``, ``executePostProcessings``,
  ``update``, ``getFiniteElementDiscretization`` and ``getUnknowns``;
- ``Material``: the ``s0`` and ``s1`` members give access to the states of the
  material at the beginning and at the end of the time step. Material
  properties and external state variables are set with the
  ``setMaterialProperty`` and ``setExternalStateVariable`` functions;
- the boundary conditions: ``UniformDirichletBoundaryCondition`` and
  ``UniformImposedPressureBoundaryCondition``, whose loading evolutions are
  passed as python callables;
- the prediction policy: ``PredictionPolicy``, ``PredictionStrategy``,
  ``PredictionOperator`` and ``IntegrationOperator``;
- ``TimeStepStage``, used to select the state at which the unknowns are read.

Two pybind11 details are worth noting:

- docstrings of enumerations cannot be assigned with ``doc() = ...`` because
  pybind11 installs a read-only ``__doc__`` property on enumerations when the
  documentation of the members is displayed. The docstring shall thus be passed
  to the constructor of the ``py::enum_`` object;
- classes whose instances are passed to C++ functions taking
  ``std::unique_ptr`` arguments, typically the boundary conditions passed to
  ``addBoundaryCondition``, shall be registered with the ``py::smart_holder``
  holder.
