.. _mfem_mgis_material_and_loading_tests:

Material and loading tests
==========================

The tests of the material integrators, of the behaviours and of the loadings: imposed pressures, evolutions of the boundary conditions, damage and heat transfer models.

.. contents::

ImposedPressureTest
-------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedPressureTest.cxx``.

Description:

This test checks that the uniform pressure boundary condition works as
expected: a uniform pressure is imposed on one face of a unit cube and
the results are compared to the reference file
``IsotropicLinearElasticity.ref``. The registered test case is named
``ImposedPressureTest-IsotropicLinearElasticity``.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront

   The mesh cube.mesh is a unit cube.

   Solver : UMFPackSolver

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedPressureTest \
       --mesh cube.mesh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --reference-file references/IsotropicLinearElasticity.ref

The options are the same as for ``ConstrainedSlidingTest``.

ImposedPressureTest2
--------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedPressureTest2.cxx``.

Description:

This test checks that the prediction of the solution gives the exact
solution for a linear elastic material submitted to an external
pressure: the predicted state solves the constrained linear problem,
hence the Newton iterations converge at the first iteration.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedPressureTest2 \
       --mesh cube.mesh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity

StationaryNonLinearHeatTransferTest
-----------------------------------

The sources of this example live in mfem-mgis, in
``tests/StationaryNonLinearHeatTransferTest.cxx``.

Description:

This test checks the tridimensional stationary non linear heat transfer
behaviour integrator on a unit cube. The registered test cases are named
``StationaryNonLinearHeatTransferTest-1`` and
``StationaryNonLinearHeatTransferTest-2``, with the CG and the GMRES
linear solvers.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./StationaryNonLinearHeatTransferTest \
       --mesh cube.mesh --library libBehaviourTest.so \
       --behaviour StationaryNonLinearHeatTransfer --linearsolver 1

The options are the same as for ``ConstrainedSlidingTest``.

MicromorphicDamage2DTest
------------------------

The sources of this example live in mfem-mgis, in
``tests/MicromorphicDamage2DTest.cxx``.

Description:

This test checks the bidimensional micromorphic damage behaviour
integrator on a bar, with the Miehe phase field damage behaviour.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MicromorphicDamage2DTest --mesh bar.msh \
       --library libBehaviourTest.so \
       --behaviour MiehePhaseFieldDamage --linearsolver 0 \
       --parallel 0

The options are the same as for ``ConstrainedSlidingTest``.

MicromorphicDamage2DTest2
-------------------------

The sources of this example live in mfem-mgis, in
``tests/MicromorphicDamage2DTest2.cxx``.

Description:

This test describes the failure of a bar using an alternate minimization
algorithm between a mechanical model and a model describing damage
evolution, in two dimensions, with the MicromorphicDamageII behaviour.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MicromorphicDamage2DTest2 --mesh bar.msh \
       --library libBehaviourTest.so \
       --behaviour MicromorphicDamageII --linearsolver 0 \
       --parallel 0

The options are the same as for ``ConstrainedSlidingTest``.

MicromorphicDamage3DTest
------------------------

The sources of this example live in mfem-mgis, in
``tests/MicromorphicDamage3DTest.cxx``.

Description:

This test describes the failure of a bar with a defect, using an
alternate minimization algorithm between a mechanical model and a model
describing damage evolution, in three dimensions, with the
MicromorphicDamageII behaviour.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MicromorphicDamage3DTest --mesh bar-with-defect-3D.msh \
       --library libBehaviourTest.so \
       --behaviour MicromorphicDamageII --linearsolver 0 \
       --parallel 0

The options are the same as for ``ConstrainedSlidingTest``.

PointWiseModelTest
------------------

The sources of this example live in mfem-mgis, in
``tests/PointWiseModelTest.cxx`` and ``tests/PointWiseModelTest-2.cxx``.

Description:

These tests show how to evaluate point-wise models: the first test
evaluates a simple model of shrinkage of Uranium dioxide under
irradiation on a partial quadrature space, and the second test checks
the ``PointWiseModel`` class itself.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./PointWiseModelTest --mesh bar.msh --parallel 0
   ./PointWiseModelTest-2 --mesh bar.msh --parallel 0

A parallel variant of each test is registered.

LoadingEvolutionTest and LoadingEvolutionBoundaryConditionsTest
---------------------------------------------------------------

The sources of these examples live in mfem-mgis, in
``tests/LoadingEvolutionTest.cxx`` and
``tests/LoadingEvolutionBoundaryConditionsTest.cxx``.

Description:

The first test checks the loading evolution classes, the
``LoadingEvolutionFactory`` class and the ``LoadingEvolutionManager``
class. The second test checks the boundary conditions making use of
loading evolutions, the ``UniformDirichletBoundaryCondition`` and the
``UniformImposedPressureBoundaryCondition``.

BoundaryConditionFactoryTest
----------------------------

The sources of this example live in mfem-mgis, in
``tests/BoundaryConditionFactoryTest.cxx``.

Description:

This test checks the ``BoundaryConditionFactory`` class and the
``addBoundaryCondition`` method taking the name and the parameters of a
boundary condition.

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
