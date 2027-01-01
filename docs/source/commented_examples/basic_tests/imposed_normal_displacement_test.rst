ImposedNormalDisplacementTest
=============================

The sources of this example live in mfem-mgis, in
``tests/multi_point_constraints/ImposedNormalDisplacementTest.cxx``.

Description:

This test reproduces the problem solved by MFEM Example 28 with a non
linear resolution: a finite strain Saint Venant Kirchhoff material and an
incremental loading are used. The material parameters are such that the
small strain limit coincides with the linear problem solved by MFEM
Example 28, which allows to check the consistency between the non linear
solution and the linear reference solution. The results of the full load
resolution are exported to Paraview.

.. figure:: ../img/ConstrainedSlidingScheme.png
    :align: center
    :alt: Scheme of the trapezoid pushed into the rigid notch.

.. figure:: ../img/ConstrainedSlidingResult.png
    :align: center
    :alt: Deformed mesh of the trapezoid.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Finite strain Saint Venant Kirchhoff behaviour,
   SaintVenantKirchhoffElasticityV2.mfront :
   [ parameters       , material ]
   [ YoungModulus     , 2.5      ];
   [ PoissonRatio     , 0.25     ];

   These parameters are such that the first and the second lame
   coefficients are equal to 1, as in the linear problem.

   Boundary conditions and multi-point constraints: as in
   ConstrainedSlidingTest, with an incremental loading.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedNormalDisplacementTest \
       --mesh multi_point_constraints/trapezoid.msh --library libBehaviourTest.so \
       --behaviour SaintVenantKirchhoffElasticityV2 \
       --reference-file references/ConstrainedSlidingTest.ref \
       --parallel 0 --linearsolver 2
