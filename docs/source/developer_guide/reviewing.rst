.. _mfem_mgis_developer_guide_reviewing:

=========
Reviewing
=========

Changes are reviewed before being merged into the project. A review checks that the code is correct, readable and consistent with the :ref:`coding guidelines <mfem_mgis_developer_guide_guidelines>`, and that new features are accompanied by tests and documentation. This page lists the points to check, with a focus on the error handling conventions.

.. note::

   The error handling rules recalled below are fully described in the :ref:`coding guidelines <mfem_mgis_developer_guide_guidelines>`. They must be applied without exception.

Error handling
--------------

The project uses a **dual error handling model**. A function either reports errors through an execution context (``Context``) and never throws, or it belongs to the throwing mode, which is reserved for constructors and functions explicitly marked as throwing. Reviewers must check that every function introduced or modified by the change follows the rule matching its mode.

**Non-throwing functions**, i.e. functions taking a ``Context&``, must:

* never throw an exception;
* report errors through the context with ``ctx.registerErrorMessage``;
* return ``bool``, ``std::optional<T>``, ``OptionalReference<T>`` or ``InvalidResult``;
* **not create a local ``Context``**: the context is supplied by the caller, and a function must not build its own;
* call the non-throwing overload of the ``MGIS`` functions, i.e. the one taking a ``Context``, whenever it exists.

Throwing is reserved for constructors and for functions marked with ``attributes::Throwing`` or its synonym ``attributes::MayThrow``. A throwing function must:

* be a constructor or be marked with ``attributes::Throwing`` / ``attributes::MayThrow``;
* use ``raise`` to report errors;
* take the execution context **after** the attribute when it needs one, as in ``foo(attributes::Throwing, Context& ctx, ...)``.

When a constructor needs an execution context, it must take ``Context&`` as its first parameter, so that ``make_unique`` and ``construct`` forward the context automatically instead of a local one being built:

.. code-block:: c++

   // EllipseRigidBody2D takes Context& first, so make_unique forwards it
   auto body = make_unique<EllipseRigidBody2D>(ctx, params);

When a throwing function calls a context-based function, the result is converted to an exception with a throwing failure handler:

.. code-block:: c++

   auto or_raise = ctx.getThrowingFailureHandler();
   someFunction(ctx, ...) | or_raise;

Automated audit
---------------

Exception usage is audited by ``tools/audit_exceptions.py``, which reports every ``raise``, throwing failure handler and ``throw`` statement found outside a constructor and outside a function marked with ``attributes::Throwing`` / ``attributes::MayThrow``. It is run as:

.. code-block:: bash

   python3 tools/audit_exceptions.py

The script inspects ``src/`` and ``include/`` and prints a summary followed by the list of the reported sites. A change must not add new sites; the file ``tools/exceptions-audit.txt`` records the current state of the library and must be updated when the number of sites changes.

The continuous integration enforces this rule: the ``audit-exceptions.yml`` workflow runs the tool on every push and pull request on ``master`` with ``--baseline tools/exceptions-audit.txt``, and the run fails when the number of sites to review grows beyond the snapshot. The same check can be run locally:

.. code-block:: bash

   python3 tools/audit_exceptions.py --baseline tools/exceptions-audit.txt

Other checks
------------

* Non-regression tests must pass with ``cd build && make check``; new features require tests and documentation.
* The code must follow the :ref:`coding guidelines <mfem_mgis_developer_guide_guidelines>` and be formatted with ``clang-format``.
* Every pull request is built and tested by the continuous integration, see :ref:`continuous integration <mfem_mgis_developer_guide_continuous_integration>`.