Infrastructure tests
====================

The following tests check the infrastructure of the library. They are
described in more details in ``tests/README.md``.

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

AddBehaviourIntegratorTest and BehaviourIntegratorBaseTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The first test checks that the non throwing version of the
``addBehaviourIntegrator`` method reports errors in the execution
context. The second test checks that the behaviour integrators reject
behaviours whose type, stress measure, symmetry or hypothesis are not
the expected ones.

BehaviourIntegratorsSelectionTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This test checks the selection of the behaviour integrators used by the
post-processings.

UseMultiMaterialNonLinearIntegratorTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This test checks that the ``UseMultiMaterialNonLinearIntegrator``
parameter of a non linear evolution problem is taken into account.

ReferenceThermodynamicForceAmplitudeTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This test checks the ``ReferenceThermodynamicForceAmplitude`` parameter
for behaviours declaring several thermodynamic forces.

MaterialQuantityProviderSearchTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This test checks the search of the behaviour integrator providing a
gradient, a thermodynamic force or an internal state variable when
several behaviour integrators are defined on the same material, and the
export of the integration points results at nodes in this case.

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
