.. _mfem_mgis_postprocessing_and_infrastructure_tests:

Post-processings and infrastructure tests
=========================================

The tests of the post-processings, of the discretizations, of the parameters validation and of the other infrastructure of the library. They are described in more details in ``tests/README.md``.

.. contents::

PerTimeStepPostProcessingTest and NonLinearEvolutionProblemPostProcessingsTest
------------------------------------------------------------------------------

The sources of these examples live in mfem-mgis, in
``tests/PerTimeStepPostProcessingTest.cxx`` and
``tests/NonLinearEvolutionProblemPostProcessingsTest.cxx``.

Description:

The first test checks that the per-time-step tasks of a
``PhysicalSystem`` post-processing are executed at every time step: the
guard used to be inverted, which silently disabled these tasks after
the initial call. The second test checks that the post-processings of a
non linear evolution problem are executed at the initial time and at
the end of the time steps.

HypreBoomerAMGTest
------------------

The sources of this example live in mfem-mgis, in
``tests/HypreBoomerAMGTest.cxx``.

Description:

This test checks the system and elasticity BoomerAMG preconditioners
built by the linear solver factory. It runs in parallel computations
only.

FiniteElementSpaceOrderingTest
------------------------------

The sources of this example live in mfem-mgis, in
``tests/FiniteElementSpaceOrderingTest.cxx``.

Description:

This test checks that the results do not depend on the ordering of the
degrees of freedom (``FiniteElementSpaceOrdering`` parameter). A cube,
clamped on the face x = 0, is loaded by a pressure on the face x = 1;
the problem is solved with the degrees of freedom ordered by nodes and
by vector dimension, and the thermodynamic forces at the integration
points and the resultant force on the clamped face must be the same.

PostProSubMesh
~~~~~~~~~~~~~~

This test checks the post-processings defined on submeshes. It runs in
parallel computations only. The parallel registration is
``PostProSubMeshPar``.

ParallelReadMode
~~~~~~~~~~~~~~~~

This test solves a periodic linear elasticity problem on a cube made of
two materials and compares the solution to the analytical one. The mesh
is read in the mode selected by the ``--read-mesh-mode`` option. It runs
in parallel computations only.

PartialQuadratureSpaceTest and PartialQuadratureSpaceTest2
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

These tests check the ``PartialQuadratureSpace`` class, the equivalence
of partial quadrature spaces and the
``PartialQuadratureSpaceIdentifiersManager`` class.

PartialQuadratureFunctionTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This test checks the ``PartialQuadratureFunction`` class.

AssignValuesTest
~~~~~~~~~~~~~~~~

This test checks the ``assign_values`` function: the errors it reports,
the copies between views defined on the same mesh and the copies
between views defined on the same location of two different meshes. All
data layouts are tested: contiguous views and views with a stride.

The two-dimensional variant is registered as ``AssignValuesTest2D``.

GridFunctionTest and GridFunctionInterpolatorTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The first test checks the transfer of values between grid functions and
partial quadrature functions. The second test checks the
``GridFunctionInterpolator`` class.

GridFunctionOnSubMeshTest
~~~~~~~~~~~~~~~~~~~~~~~~~

This test checks that a grid function can only be built from partial
quadrature functions defined on all the materials or on all the
boundaries of its mesh, and that partial quadrature functions are
correctly updated from a linear field defined on another mesh. The
two-dimensional variants are registered as
``GridFunctionOnSubMeshTest2D`` and ``GridFunctionOnSubMeshTest2DP``.

L2ProjectionTest
~~~~~~~~~~~~~~~~

This test checks the ``computeL2Projection`` function, which projects a
partial quadrature function on a grid function.

The parallel counterpart is registered as ``ParallelL2ProjectionTest``.

ImplicitGradientRegularizationTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This test checks the ``computeImplicitGradientRegularization`` function,
which computes the implicit gradient regularization of a partial
quadrature function.

MeshDiscretizationTest and FiniteElementDiscretizationTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

These tests check the ``MeshDiscretization``,
``FiniteElementDiscretization`` and ``FiniteElementSpacesManager``
classes.

The parallel counterparts are registered as ``ParallelMeshDiscretizationTest`` and ``ParallelFiniteElementDiscretizationTest``.

StateManagerTest
~~~~~~~~~~~~~~~~

This test checks the ``StateManager`` class.

The parallel counterpart is registered as ``ParallelStateManagerTest``.

GeometryTest and PointsSetCurveTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The first test checks the ``makePointsOnCurve`` function. The second
test checks the ``PointsSetCurvesWriter`` class.

The parallel counterpart of ``PointsSetCurveTest`` is registered as ``ParallelPointsSetCurveTest``.

UnitTestParameters
~~~~~~~~~~~~~~~~~~

This test checks the ``Parameters`` class.

ParametersValidatorTest
~~~~~~~~~~~~~~~~~~~~~~~

This test checks the ``ParametersValidator`` class.

TimeDiscretizationTest
~~~~~~~~~~~~~~~~~~~~~~

This test checks the construction of the times of a simulation.

QPEvaluatorTest
~~~~~~~~~~~~~~~

This test checks the ``algorithm::copy`` function.
