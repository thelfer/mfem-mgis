.. _mfem_mgis_developer_guide_guidelines:

============
Guidelines
============

This document outlines the coding guidelines for developing in ``mfem-mgis``.
These rules ensure consistency, maintainability, and robustness of the codebase.

General Rules
-------------

1. **C++ Standard**: The project uses **C++20**. All code must conform to this standard.

2. **Code Style**: Follow the project's ``clang-format`` configuration (see ``.clang-format``).
   Run ``clang-format -i $(find . -name "*xx")`` to format your code.

3. **Header Guards**: All header files must use the standard header guard pattern:

   .. code-block:: c++

      #ifndef LIB_MFEMMGIS_<PATH>_HXX
      #define LIB_MFEMMGIS_<PATH>_HXX
      
      // code
      
      #endif /* LIB_MFEMMGIS_<PATH>_HXX */

4. **Includes**: Use forward declarations where possible to reduce compile-time dependencies.
   Include headers in the following order:

   - Standard library headers
   - Third-party library headers (e.g., MFEM, MGIS)
   - Project headers

   Standard library headers come first, even when they are only needed in a
   conditional block.

5. **Namespaces**: All code must be in the ``mfem_mgis`` namespace or a nested namespace.

6. **Doxygen Comments**: All public classes, methods, and functions must have Doxygen comments.
   Avoid redundant ``\brief`` sections if they duplicate the description.

   .. code-block:: c++

      /*!
       * \brief Brief description.
       * 
       * Detailed description if necessary.
       * 
       * \param[in] arg: Description of the argument.
       * \return Description of the return value.
       */

7. **Error Messages**: Error messages must be clear, descriptive, and include relevant context
   (e.g., parameter names, expected types, or constraints).

8. **File-Local Entities**: Entities that are only used within a translation unit
   shall be marked ``static`` rather than placed in an anonymous namespace.

9. **No Abbreviations in Names**: parameter names and method names shall
   not use abbreviations: write ``Maximum`` rather than ``Max``,
   ``Specifications`` rather than ``Spec``, ``Tolerance`` rather than
   ``Tol``, and so on. Full words keep the API self-documenting and avoid
   ambiguous shortenings. Names imposed by external APIs (e.g. MFEM's
   ``SetMaxIter``) are the only exceptions.

10. **Comparisons to Zero**: Floating-point values shall not be compared to zero directly
    with ``==`` or ``!=``: such comparisons are unsafe and raise the ``-Wfloat-equal``
    warning. Use ``tfel::math::ieee754::fpclassify`` (declared in
    ``TFEL/Math/General/IEEE754.hxx``) and compare its result to ``FP_ZERO``:

    .. code-block:: c++

        if (tfel::math::ieee754::fpclassify(x) == FP_ZERO) {
          // x is zero
        }

Error Handling
--------------

The project uses a **dual error handling model** (see `MGIS error handling documentation <https://thelfer.github.io/mgis/web/error_handling.html>`_):

1. **Non-throwing mode**: For functions that accept a ``Context``.
2. **Throwing mode**: For constructors or functions marked with ``attributes::Throwing``.

Non-throwing Mode
~~~~~~~~~~~~~~~~~

- **Never throw exceptions** in functions that accept a ``Context``.
- Report errors using the ``Context``:

  .. code-block:: c++

     bool myFunction(Context& ctx, ...) noexcept {
         if (error_condition) {
             return ctx.registerErrorMessage("descriptive error message");
         }
         return true;
     }

- Use ``isInvalid`` to check for errors in returned values:

  .. code-block:: c++

     auto result = someFunction(ctx, ...);
     if (isInvalid(result)) {
         // Handle error
         return ctx.registerErrorMessage("failed to do something");
     }

- Return types for non-throwing functions:

  - ``bool``: For functions that return a success/failure status.
  - ``std::optional<T>``: For functions that may return a value or nothing.
  - ``OptionalReference<T>``: For functions that may return a reference or nothing.
  - ``InvalidResult``: A special type representing an invalid result.

- **Do not create a local ``Context``** inside a function. The context must be
  supplied by the caller. A non-throwing function takes it as its first
  argument. A constructor obtains it through ``make_unique`` or ``construct``,
  which forward it automatically when the constructor takes ``Context&`` as its
  first parameter:

  .. code-block:: c++

      // EllipseRigidBody2D has a Context& first constructor, so make_unique
      // forwards the context to it
      auto body = make_unique<EllipseRigidBody2D>(ctx, params);

- When calling an ``MGIS`` function, always use the non-throwing overload,
  i.e. the one that takes a ``Context``, whenever it is available:

  .. code-block:: c++

      // preferred
      const auto ov = mgis::behaviour::getVariableSize(ctx, v, h);
      // deprecated when the non-throwing overload exists
      const auto s = mgis::behaviour::getVariableSize(v, h);

Throwing Mode
~~~~~~~~~~~~~

- Reserved for **constructors** or functions marked with ``attributes::Throwing``
  (or its synonym ``attributes::MayThrow``).
- Use the ``raise`` function to throw exceptions:

  .. code-block:: c++

     MyClass::MyClass(...) : member(throwing, ...) {
         if (error_condition) {
             raise("descriptive error message");
         }
     }

- Use the ``throwing`` attribute to call functions that may throw:

  .. code-block:: c++

     const auto value = get<int>(throwing, params, "ParameterName");

- When a throwing helper also needs an execution context, the context is passed
  **after** the attribute:

  .. code-block:: c++

      RigidBodyHandle getRigidBodyHandle(attributes::Throwing may_throw,
                                         Context& ctx, ...);

Error Propagation
~~~~~~~~~~~~~~~~~

- To generate an exception for a function using ``Context`` to report
  errors, use a throwing handler, as follows:

  .. code-block:: c++

     auto or_raise = ctx.getThrowingFailureHandler();
     someFunction(ctx, ...) | or_raise;

Parameter Handling
-------------------

For a detailed guide on using ``Parameter``, ``Parameters``, and ``ParametersValidator``,
see the :ref:`parameter handling page <mfem_mgis_developer_guide_parameter>`.

1. **Use ``ParametersValidator``**: Prefer ``ParametersValidator`` over the deprecated
   ``checkParameters`` functions for new code.

2. **Validate Early**: Validate parameters at the beginning of functions or constructors.

3. **Type Safety**: Use template arguments to restrict parameter types when possible.

4. **Required Parameters**: Mark required parameters explicitly using the ``required`` option.

5. **Incompatible Parameters**: Use ``addIncompatibleParametersList`` to enforce mutual
   exclusivity between parameters.

6. **Accessing Parameters**:

   - Non-throwing mode (recommended):

     .. code-block:: c++

        auto ctx = Context{};
        const auto value = get<int>(ctx, params, "ParameterName");
        if (isInvalid(value)) {
            return ctx.registerErrorMessage("invalid parameter");
        }

   - Throwing mode (for constructors or functions with ``attributes::Throwing``):

     .. code-block:: c++

        const auto value = get<int>(throwing, params, "ParameterName");

7. **Checking Parameter Existence**: Use the ``contains`` function:

   .. code-block:: c++

      if (contains(params, "ParameterName")) {
          // Parameter exists
      }

Memory Management
-----------------

1. **Smart Pointers**: Prefer ``std::unique_ptr`` and ``std::shared_ptr`` over raw pointers.
   Use ``make_unique`` and ``make_shared`` helper functions.

2. **Ownership**: Be explicit about ownership. Use raw pointers or references for non-owning
   relationships.

3. **Move Semantics**: Use move semantics for efficient transfers of resources.
   Mark move constructors and move assignment operators as ``noexcept``.

4. **Copy Semantics**: If copying is expensive or not meaningful, delete the copy constructor
   and copy assignment operator.

Class Design
------------

1. **Use struct Over class**: Prefer ``struct`` for types where public members
   are declared first. This aligns with the project's convention of declaring public members
   before private or protected ones.

2. **Virtual Destructors**: All base classes must have a virtual destructor.
   Mark it as ``noexcept`` and ``= default`` if possible.

   .. code-block:: c++

      virtual ~MyBaseClass() noexcept = default;

2. **Override Specifier**: Always use the ``override`` specifier for virtual functions
   that override a base class method.

3. **Final Specifier**: Use the ``final`` specifier for classes or methods that should not
   be further derived or overridden.

4. **Default Member Functions**: Use ``= default`` for default constructors, destructors,
   copy constructors, and assignment operators when appropriate.

5. **Deleted Member Functions**: Use ``= delete`` to explicitly delete member functions
   that should not be used.

6. **Rule of Five**: If you define any of the copy constructor, copy assignment operator,
   move constructor, move assignment operator, or destructor, you should define all of them.

7. **Explicit member names**: Data member names shall be explicit rather than abbreviated,
   e.g. use ``relative_tolerance`` rather than ``rel_tol``. Function arguments are a
   different story: their meaning is usually clear from the signature and their scope is
   short, so short names such as ``ctx``, ``n``, ``m`` or ``p`` are acceptable.

8. **Public interface of derived classes**: Most of the time, the public interface of a
   class deriving from an abstract class shall be the one defined by the abstract class.
   Methods that are not part of this interface shall not be public: they shall be private
   or protected. Friendship may be granted to a specific client that requires access.

9. **Pure virtual abstract classes**: Virtual functions of an abstract class shall always
   be pure virtual. Default implementations shall be provided by the concrete base classes
   rather than by the abstract class itself.

10. **Never inline a virtual function**: The definition of a virtual function shall not be
    placed inline in a header; only its declaration belongs there. The definition shall be
    placed in the corresponding ``.cxx`` file, **even if it is trivial**. The only exception
    is a virtual function that belongs to a class or function template, whose definition
    shall be placed in the header (or in the corresponding ``.ixx`` file) so that it can be
    instantiated. This keeps the virtual dispatch out of the header and avoids redundant
    definitions across translation units.

    .. code-block:: c++

       // in the header: declaration only
       bool hasMotion() const noexcept override;

       // in the .cxx file: definition, even if trivial
       bool ConcreteBody::hasMotion() const noexcept { return true; }

Testing
-------

1. **Test Framework**: Use the TFEL test framework for unit tests (see `TFELTests documentation <https://thelfer.github.io/tfel/web/TFELTests.html>`_).

2. **Test Naming**: Test files should be named ``<ClassOrFeature>Test.cxx``.

3. **Test Structure**: Each test case should be a class inheriting from ``tfel::tests::TestCase``.

4. **Test Assertions**: Use the ``TFEL_TESTS_CHECK``, ``TFEL_TESTS_CHECK_EQUAL``,
   ``TFEL_TESTS_ASSERT``, and similar macros for assertions.

5. **Error Handling in Tests**: Tests should verify both success and failure cases,
   including error messages.

Documentation
-------------

1. **Doxygen**: All public APIs must be documented using Doxygen comments.

2. **Examples**: Provide usage examples in the documentation where helpful.

3. **Cross-References**: Use ``\see``, ``\ref``, and ``\sa`` to link to related documentation.

4. **Code Comments**: Use inline comments sparingly. Prefer self-documenting code.
   When necessary, use ``//`` for short comments and ``/*! ... */`` for Doxygen comments.

Performance
-----------

1. **Avoid Copies**: Use references, pointers, or move semantics to avoid unnecessary copies.

2. **Reserve Capacity**: Reserve capacity for containers (e.g., ``std::vector``) when the size
   is known in advance.

3. **Algorithms**: Prefer standard library algorithms (e.g., ``std::sort``, ``std::find``) over
   hand-written loops when appropriate.

4. **Profiling**: Use the ``MGIS/Profiling.hxx`` utilities for profiling critical sections.

Modern C++ Features
-------------------

1. **Use Modern Features**: Leverage C++20 features such as:

   - Concepts
   - Ranges
   - ``std::span``
   - Designated initializers
   - ``[[nodiscard]]`` attribute
   - ``std::optional``
   - ``std::variant``

2. **Avoid Legacy Features**: Avoid C-style casts, raw arrays, and manual memory management.

3. **Type Safety**: Use ``enum class`` instead of plain ``enum`` for type safety.

4. **Constants**: Use ``constexpr`` for compile-time constants.

5. **Optional Values**: Do not use the ``has_value`` member function of
   ``std::optional``: use the ``isValid`` and ``isInvalid`` functions of MGIS
   instead.

   .. code-block:: c++

      if (isValid(ovalue)) {
        // ...
      }

Multi-point constraints
-----------------------

1. **Strategies**: each multi-point constraint inherits the strategy
   machinery of ``ConstraintBase``: the ``Strategy`` parameter of the
   constraint selects ``Elimination`` (the default) or
   ``LagrangeMultipliers``. The algebra of the strategies is described in
   the theory manual (:ref:`mfem_mgis_theory_constraint_enforcement`); this
   section lists the restrictions that a constraint author shall fulfil.

2. **Processor-local rows with Lagrange multipliers**: in parallel
   computations, the rows of a constraint enforced by
   ``LagrangeMultipliers`` shall be processor-local: a process owns the rows
   associated with the constrained degrees of freedom that it owns, and the
   columns of a row are numbered in the local true degrees of freedom of
   the process owning the row. ``ConstraintEnforcement::build`` checks this
   requirement and rejects the enforcement with an explicit error message
   otherwise.

   This requirement is a precondition of the parallel coupled KKT assembly
   (``ConstraintEnforcement::assembleCoupledSystemParallel``): the
   multiplier rows are interleaved with the degrees of freedom of the
   process owning them, so the assembly is fully local — there is no
   gather/scatter of rows, right-hand sides or solution — only if the
   multiplier rows of a process couple exclusively to the degrees of
   freedom of that process.

   The constraints provided by the library fulfil the requirement by
   construction: their rows are built with
   ``mfem::ParBuildNormalConstraints`` (resp. the parallel overload of
   ``mfem::BuildNormalConstraints``), which emits one row per boundary
   element owned by the process, with local column numbers. A custom
   constraint used with this strategy in parallel computations shall
   follow the same rule.

3. **Coarse couplings**: the ``Elimination`` strategy supports constraints
   whose blocks span several MPI processes: such a constraint exposes a
   coarse row (``AbstractConstraint::getCoarseRow``), which
   ``ConstraintEnforcement::buildProlongation`` ties across the processes,
   as part of the elimination operator. The ``LagrangeMultipliers``
   strategy supports them as well: the enforcement synthesises, on each
   concerned non-reference process, one tie row per coarse-row constraint,
   whose local part is the coarse row of the process and whose remote part
   is the opposite of the coarse row of the reference process, numbered in
   the global true dof numbering. The tie rows are equilibrated with their
   local part and assembled as the off-diagonal entries of the coupled KKT
   system, see issue #572 and the theory manual. A custom constraint may
   go beyond the coarse-row mechanism and supply rows with global columns
   through ``AbstractConstraint::getGlobalRows`` and their right-hand
   sides through ``AbstractConstraint::getGlobalRowsRHS``: each row is
   emitted on the process owning it and is split by the enforcement into
   its local and remote parts, so that it may act on degrees of freedom
   owned by several processes, see issue #572 and the theory manual.

Miscellaneous
-------------

1. **Boolean Naming**: Use ``is``, ``has``, or ``can`` prefixes for boolean functions:

   .. code-block:: c++

      bool isValid(...) noexcept;
      bool hasFeature(...) const noexcept;
      bool canDoSomething(...) const noexcept;

2. **Getter/Setter Naming**: Use the noun form for getters and ``set`` prefix for setters:

   .. code-block:: c++

      auto getValue() const noexcept;
      void setValue(...) noexcept;

3. **Avoid Abbreviations**: Use descriptive names. Avoid abbreviations unless they are
   widely understood (e.g., ``ctx`` for context, ``params`` for parameters).

4. **Consistency**: Follow the existing naming and coding conventions in the codebase.

5. **Line Length**: Keep lines under 80 characters where possible.

6. **Trailing Commas**: Use trailing commas in lists, parameter lists, and similar constructs
   for easier diffs and version control.

7. **Initialization**: Prefer uniform initialization (braces ``{}``) over parentheses ``()``.

8. **Points and vectors**: a point and a vector are both a ``tfel::math::tvector``.
   Use ``makePoint`` where a point is intended and ``makeVector`` where a vector is
   intended; the distinction is purely semantic and both return a ``tvector``. For
   direct construction ``makePoint``/``makeVector`` take the coordinates (thin aliases
   of ``tfel::math::makeTVector2D``/``tfel::math::makeTVector3D``); to build from
   ``Parameters`` use the ``makePoint``/``makeVector`` overload taking a ``Parameter``,
   which returns a ``std::optional`` to be validated.
