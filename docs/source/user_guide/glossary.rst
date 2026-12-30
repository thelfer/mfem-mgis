======================
Glossary Of Parameters
======================

``MFEM-MGIS`` offers a simplified API based on encapsulating
``Parameter`` objects in a ``Parameters`` class, which is then given to
various functions to implement the problem to be solved. It is important
to note that if a Parameter is not listed in the glossary, the code will
stop and an error message will specify the available options. In this
section we describe the options available for each part of the code,
both for setting the parameters of the linear solver and for defining
the problem to be solved.

.. contents::
    :depth: 3
    :local:

.. note:: 

  The list of default parameters is adapted according to compilation
  flags. For example, if ``MFEM_USE_MUMPS`` is not active, ``MUMPS`` will
  not appear in the list. So if one of the options listed below doesn't
  appear, ``MFEM-MGIS`` may not have been compiled with all the options.

Setup Your Linear Solver
========================

In this section, we'll distinguish between two types of solver: direct
solvers, which are not always listed in the parallel version of the
problems, and Krylov solvers, which are available in both serial and
parallel versions (except for ``hypre`` solvers).

To choose your solver, pass a Parameters object to the `setLinearSolver`
function.

Direct Solver
-------------

MUMPS Solver
^^^^^^^^^^^^

- Solver name: ``MUMPSSolver``
- Dependencies:
 
  - ``MFEM_USE_MUMPS``
  - parallel

- Parameters:

+----------------------+----------------------------------------------------+
| Key                  | Description                                        |
+======================+====================================================+
| ``Symmetric``        | Specify if the matrix is symmetric. [bool]         |
+----------------------+----------------------------------------------------+
| ``PositiveDefinite`` | Specify if the matrix is positive definite. [bool] |
+----------------------+----------------------------------------------------+


**Example:**

.. tab-set-code::

   .. code-block:: cpp

     problem.setLinearSolver(ctx, "MUMPSSolver", {{"Symmetric", true}}) | or_die;

   .. code-block:: python

     problem.setLinearSolver("MUMPSSolver", Symmetric=True)

UMFPack Solver
^^^^^^^^^^^^^^

- Solver name: ``UMFPackSolver``
- Dependencies: 

  - ``MFEM_USE_SUITESPARSE``
  - not parallel

- Parameters: None

**Example:**

.. tab-set-code::

   .. code-block:: cpp

     problem.setLinearSolver(ctx, "UMFPackSolver", {}) | or_die;

   .. code-block:: python

     problem.setLinearSolver("UMFPackSolver")

.. note::

  Direct solvers do not need any tolerance parameter or preconditioner parameter.

.. note::

  We advise you not to use the direct solvers with the parallel option for large systems,
  this advice is mainly due to the fact that these solvers don't scale
  in memory on large problems (e.g. meshes with more than a hundred
  thousand points). Nevertheless, these solvers are maintained within the
  framework of small computations achievable on a standard laptop.

Krylov Solver
-------------

In this section, we'll start with the solvers present in ``mfem`` and
then describe the ``hypre`` solvers available only in the parallel
version.

Conjugate Gradient
^^^^^^^^^^^^^^^^^^

- Solver name: ``CGSolver``
- Dependencies: None
- Parameters:


+-------------------------------+--------------------------------------------------+
| Key                           | Description                                      |
+===============================+==================================================+
| ``Preconditioner``            | Define your preconditioner. [Parameters]         |
+-------------------------------+--------------------------------------------------+
| ``VerbosityLevel``            | Define the verbosity of the solver. [int: 0,1]   |
+-------------------------------+--------------------------------------------------+
| ``RelativeTolerance``         | Define the relative tolerance, >0. [double]      |
+-------------------------------+--------------------------------------------------+
| ``AbsoluteTolerance``         | Define the absolute tolerance, >= 0. [double]    |
+-------------------------------+--------------------------------------------------+
| ``MaximumNumberOfIterations`` | Maximum number of Krylov iterations, >= 1. [int] |
+-------------------------------+--------------------------------------------------+

**Example:**

.. tab-set-code::

   .. code-block:: cpp

     problem.setLinearSolver(ctx, "CGSolver",
                             {{"VerbosityLevel", 1},
                              {"AbsoluteTolerance", 1e-12},
                              {"RelativeTolerance", 1e-12},
                              {"MaximumNumberOfIterations", 5000}}) |
         or_die;

   .. code-block:: python

     problem.setLinearSolver("CGSolver", VerbosityLevel=1,
                             AbsoluteTolerance=1e-12,
                             RelativeTolerance=1e-12,
                             MaximumNumberOfIterations=5000)


Generalized Minimal Residual (GMRES)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- Solver name: ``GMRESSolver``
- Dependencies: None
- Parameters:

+-------------------------------+--------------------------------------------------+
| Key                           | Description                                      |
+===============================+==================================================+
| ``Preconditioner``            | Define your preconditioner. [Parameters]         |
+-------------------------------+--------------------------------------------------+
| ``VerbosityLevel``            | Define the verbosity of the solver. [int: 0,1]   |
+-------------------------------+--------------------------------------------------+
| ``RelativeTolerance``         | Define the relative tolerance, >0. [double]      |
+-------------------------------+--------------------------------------------------+
| ``AbsoluteTolerance``         | Define the absolute tolerance, >= 0. [double]    |
+-------------------------------+--------------------------------------------------+
| ``MaximumNumberOfIterations`` | Maximum number of Krylov iterations, >= 1. [int] |
+-------------------------------+--------------------------------------------------+

**Example:**

.. tab-set-code::

   .. code-block:: cpp

     problem.setLinearSolver(ctx, "GMRESSolver",
                             {{"VerbosityLevel", 1},
                              {"AbsoluteTolerance", 1e-12},
                              {"RelativeTolerance", 1e-12},
                              {"MaximumNumberOfIterations", 100000}}) |
         or_die;

   .. code-block:: python

     problem.setLinearSolver("GMRESSolver", VerbosityLevel=1,
                             AbsoluteTolerance=1e-12,
                             RelativeTolerance=1e-12,
                             MaximumNumberOfIterations=100000)


Biconjugate Gradient Stabilized (BiCGSTAB)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- Solver name: ``BiCGSTABSolver``
- Dependencies: None
- Parameters:

+-------------------------------+--------------------------------------------------+
| Key                           | Description                                      |
+===============================+==================================================+
| ``Preconditioner``            | Define your preconditioner. [Parameters]         |
+-------------------------------+--------------------------------------------------+
| ``VerbosityLevel``            | Define the verbosity of the solver. [int: 0,1]   |
+-------------------------------+--------------------------------------------------+
| ``RelativeTolerance``         | Define the relative tolerance, >0. [double]      |
+-------------------------------+--------------------------------------------------+
| ``AbsoluteTolerance``         | Define the absolute tolerance, >= 0. [double]    |
+-------------------------------+--------------------------------------------------+
| ``MaximumNumberOfIterations`` | Maximum number of Krylov iterations, >= 1. [int] |
+-------------------------------+--------------------------------------------------+

**Example:**

.. tab-set-code::

   .. code-block:: cpp

     problem.setLinearSolver(ctx, "BiCGSTABSolver",
                             {{"VerbosityLevel", 1},
                              {"AbsoluteTolerance", 1e-12},
                              {"RelativeTolerance", 1e-12},
                              {"MaximumNumberOfIterations", 1000}}) |
         or_die;

   .. code-block:: python

     problem.setLinearSolver("BiCGSTABSolver", VerbosityLevel=1,
                             AbsoluteTolerance=1e-12,
                             RelativeTolerance=1e-12,
                             MaximumNumberOfIterations=1000)


Minimal Residual (MINRES)
^^^^^^^^^^^^^^^^^^^^^^^^^

- Solver name: ``MINRESSolver``
- Dependencies: None
- Parameters:

+-------------------------------+--------------------------------------------------+
| Key                           | Description                                      |
+===============================+==================================================+
| ``Preconditioner``            | Define your preconditioner. [Parameters]         |
+-------------------------------+--------------------------------------------------+
| ``VerbosityLevel``            | Define the verbosity of the solver. [int: 0,1]   |
+-------------------------------+--------------------------------------------------+
| ``RelativeTolerance``         | Define the relative tolerance, >0. [double]      |
+-------------------------------+--------------------------------------------------+
| ``AbsoluteTolerance``         | Define the absolute tolerance, >= 0. [double]    |
+-------------------------------+--------------------------------------------------+
| ``MaximumNumberOfIterations`` | Maximum number of Krylov iterations, >= 1. [int] |
+-------------------------------+--------------------------------------------------+

**Example:**

.. tab-set-code::

   .. code-block:: cpp

     problem.setLinearSolver(ctx, "MINRESSolver",
                             {{"VerbosityLevel", 1},
                              {"AbsoluteTolerance", 1e-12},
                              {"RelativeTolerance", 1e-12},
                              {"MaximumNumberOfIterations", 1000}}) |
         or_die;

   .. code-block:: python

     problem.setLinearSolver("MINRESSolver", VerbosityLevel=1,
                             AbsoluteTolerance=1e-12,
                             RelativeTolerance=1e-12,
                             MaximumNumberOfIterations=1000)

Stationary Linear Iteration (SLI)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- Solver name: ``SLISolver``
- Dependencies: None
- Parameters:

+-------------------------------+--------------------------------------------------+
| Key                           | Description                                      |
+===============================+==================================================+
| ``Preconditioner``            | Define your preconditioner. [Parameters]         |
+-------------------------------+--------------------------------------------------+
| ``VerbosityLevel``            | Define the verbosity of the solver. [int: 0,1]   |
+-------------------------------+--------------------------------------------------+
| ``RelativeTolerance``         | Define the relative tolerance, >0. [double]      |
+-------------------------------+--------------------------------------------------+
| ``AbsoluteTolerance``         | Define the absolute tolerance, >= 0. [double]    |
+-------------------------------+--------------------------------------------------+
| ``MaximumNumberOfIterations`` | Maximum number of Krylov iterations, >= 1. [int] |
+-------------------------------+--------------------------------------------------+

**Example:**

.. tab-set-code::

   .. code-block:: cpp

     problem.setLinearSolver(ctx, "SLISolver",
                             {{"VerbosityLevel", 1},
                              {"AbsoluteTolerance", 1e-12},
                              {"RelativeTolerance", 1e-12},
                              {"MaximumNumberOfIterations", 1000}}) |
         or_die;

   .. code-block:: python

     problem.setLinearSolver("SLISolver", VerbosityLevel=1,
                             AbsoluteTolerance=1e-12,
                             RelativeTolerance=1e-12,
                             MaximumNumberOfIterations=1000)

Preconditioned Conjugate Gradient (HyprePCG)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- Solver name: ``HyprePCG``
- Dependencies:

  - ``hypre``
  - parallel

- Parameters:

+-------------------------------+--------------------------------------------------+
| Key                           | Description                                      |
+===============================+==================================================+
| ``Preconditioner``            | Define your preconditioner. [Parameters]         |
+-------------------------------+--------------------------------------------------+
| ``VerbosityLevel``            | Define the verbosity of the solver. [int: 0,1]   |
+-------------------------------+--------------------------------------------------+
| ``Tolerance``                 | Define the tolerance, >0. [double]               |
+-------------------------------+--------------------------------------------------+
| ``MaximumNumberOfIterations`` | Maximum number of Krylov iterations, >= 1. [int] |
+-------------------------------+--------------------------------------------------+


**Example with a Jacobi preconditioner:**

.. tab-set-code::

   .. code-block:: cpp

     problem.setLinearSolver(ctx, "HyprePCG",
                             {{"VerbosityLevel", 1},
                              {"Tolerance", 1e-12},
                              {"Preconditioner", diagscale},
                              {"MaximumNumberOfIterations", 5000}}) |
         or_die;

   .. code-block:: python

     problem.setLinearSolver("HyprePCG", VerbosityLevel=1, Tolerance=1e-12,
                             Preconditioner={"Name": "HypreDiagScale",
                                             "Options": {"VerbosityLevel": 0}},
                             MaximumNumberOfIterations=5000)

.. note::
  
  Only ``hypre`` preconditioners are allowed with the HyprePCG linear solver.

Generalized Minimal Residual (HypreGMRES)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- Solver name: ``HypreGMRES``
- Dependencies:

  - ``hypre``
  - parallel

- Parameters:

+-------------------------------+--------------------------------------------------+
| Key                           | Description                                      |
+===============================+==================================================+
| ``KDim``                      | Define the Krylov dimension, >= 1. [int]         |
+-------------------------------+--------------------------------------------------+
| ``Preconditioner``            | Define your preconditioner. [Parameters]         |
+-------------------------------+--------------------------------------------------+
| ``VerbosityLevel``            | Define the verbosity of the solver. [int: 0,1]   |
+-------------------------------+--------------------------------------------------+
| ``Tolerance``                 | Define the tolerance, >0. [double]               |
+-------------------------------+--------------------------------------------------+
| ``MaximumNumberOfIterations`` | Maximum number of Krylov iterations, >= 1. [int] |
+-------------------------------+--------------------------------------------------+

**Example with a  Parasail preconditioner:**

.. tab-set-code::

   .. code-block:: cpp

     problem.setLinearSolver(ctx, "HypreGMRES",
                             {{"VerbosityLevel", 1},
                              {"Tolerance", 1e-12},
                              {"Preconditioner", parasail},
                              {"MaximumNumberOfIterations", 5000}}) |
         or_die;

   .. code-block:: python

     problem.setLinearSolver("HypreGMRES", VerbosityLevel=1, Tolerance=1e-12,
                             Preconditioner={"Name": "HypreParaSails",
                                             "Options": {"VerbosityLevel": 0}},
                             MaximumNumberOfIterations=5000)

.. note::
  
  Only ``hypre`` preconditioners are allowed with the HypreGMRES linear solver.


Flexible GMRES (HypreFGMRES)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- Solver name: ``HypreFGMRES``
- Dependencies:

  - ``hypre``
  - parallel

- Parameters:

+-------------------------------+--------------------------------------------------+
| Key                           | Description                                      |
+===============================+==================================================+
| ``KDim``                      | Define the Krylov dimension, >= 1. [int]         |
+-------------------------------+--------------------------------------------------+
| ``Preconditioner``            | Define your preconditioner. [Parameters]         |
+-------------------------------+--------------------------------------------------+
| ``VerbosityLevel``            | Define the verbosity of the solver. [int: 0,1]   |
+-------------------------------+--------------------------------------------------+
| ``Tolerance``                 | Define the tolerance, >0. [double]               |
+-------------------------------+--------------------------------------------------+
| ``MaximumNumberOfIterations`` | Maximum number of Krylov iterations, >= 1. [int] |
+-------------------------------+--------------------------------------------------+

**Example with a ILU preconditioner:**

.. tab-set-code::

   .. code-block:: cpp

     problem.setLinearSolver(ctx, "HypreFGMRES",
                             {{"VerbosityLevel", 1},
                              {"Tolerance", 1e-12},
                              {"Preconditioner", ilu},
                              {"MaximumNumberOfIterations", 5000}}) |
         or_die;

   .. code-block:: python

     problem.setLinearSolver("HypreFGMRES", VerbosityLevel=1, Tolerance=1e-12,
                             Preconditioner={"Name": "HypreILU",
                                             "Options": {"HypreILULevelOfFill": 1}},
                             MaximumNumberOfIterations=5000)


.. note::
  
  Only ``hypre`` preconditioners are allowed with the HypreFGMRES linear solver.

Setup Your Preconditioner
=========================

Currently, only preconditioners from ``hypre`` are integrated into ``MFEM-MGIS``.

Algebraic MultiGrid (AMG) 
-------------------------

- Preconditioner name: ``HypreBoomerAMG``
- Options:

+----------------------+-------------------------------------------------------------------------------------------------------------------------------+
| Key                  | Description                                                                                                                   |
+======================+===============================================================================================================================+
|| ``Strategy``        || Propose strategies that can lead to improve convergence and scalability, [Elasticity, System, None]. [string]                |
||                     || ``Elasticity`` requires the ``FiniteElementSpaceOrdering`` parameter set to ``byVDIM``.                                      |
+----------------------+-------------------------------------------------------------------------------------------------------------------------------+
|| ``StrongThreshold`` || Controls how much of the matrix is ignored. Higher means more values ignored, ie. faster but less powerful preconditioning.  |
||                     || The default is 0.25. For 2D Laplace operators, 0.25 is a good value, for 3D Laplace operators, 0.5 or 0.6 is a better value. |
||                     || For elasticity problems, a large strength threshold, such as 0.9, is often better. [double] 0 <= StrongThreshold <= 1        |
||                     || For more details this the "Strong Threshold" section on `this page`_.                                                        |
+----------------------+-------------------------------------------------------------------------------------------------------------------------------+
| ``VerbosityLevel``   | Define the verbosity of the solver. [int: 0,1]                                                                                |
+----------------------+-------------------------------------------------------------------------------------------------------------------------------+

.. _this page: https://mooseframework.inl.gov/application_usage/hypre.html

- website: https://hypre.readthedocs.io/en/latest/solvers-boomeramg.html

**Example:**

.. tab-set-code::

   .. code-block:: cpp

     auto options = mfem_mgis::Parameters{{"VerbosityLevel", 0}, {"Strategy", "System"}};
     auto amg = mfem_mgis::Parameters{{"Name","HypreBoomerAMG"}, {"Options",options}};

   .. code-block:: python

     amg = {"Name": "HypreBoomerAMG",
            "Options": {"VerbosityLevel": 0, "Strategy": "System"}}

**Reference:**

.. code-block:: text

  J. W. Ruge and K. Stüben. Algebraic multigrid (AMG). In S. F. McCormick, editor, Multigrid Methods, volume 3 of Frontiers in Applied Mathematics, pages 73–130. SIAM, Philadelphia, PA, 1987.

Euclid (HypreEuclid)
--------------------
- Preconditioner name: ``HypreEuclid``
- Options:

+--------------------+------------------------------------------------+
| Key                | Description                                    |
+====================+================================================+
| ``VerbosityLevel`` | Define the verbosity of the solver. [int: 0,1] |
+--------------------+------------------------------------------------+

- website: https://hypre.readthedocs.io/en/latest/solvers-euclid.html 

**Example:**

.. tab-set-code::

   .. code-block:: cpp

     auto options = mfem_mgis::Parameters{{"VerbosityLevel", 0}};
     auto euclid = mfem_mgis::Parameters{{"Name","HypreEuclid"}, {"Options",options}};

   .. code-block:: python

     euclid = {"Name": "HypreEuclid", "Options": {"VerbosityLevel": 0}}

**Reference:**

.. code-block:: text

  D. Hysom and A. Pothen. Efficient parallel computation of ILU(k) preconditioners. In Proceedings of Supercomputing ‘99. ACM, November 1999. Published on CDROM, ISBN #1-58113-091-0, ACM Order #415990, IEEE Computer Society Press Order # RS00197.

Incomplete LU factorization (HypreILU)
--------------------------------------

- Preconditioner name: ``HypreILU``
- Dependencies:
  - ``MFEM_HYPRE_VERSION`` >= 21900
- Options:

+-------------------------+------------------------------------------------+
| Key                     | Description                                    |
+=========================+================================================+
| ``HypreILULevelOfFill`` | [int] TODO                                     |
+-------------------------+------------------------------------------------+
| ``VerbosityLevel``      | Define the verbosity of the solver. [int: 0,1] |
+-------------------------+------------------------------------------------+

- website: https://hypre.readthedocs.io/en/latest/solvers-ilu.html

**Example:**

.. tab-set-code::

   .. code-block:: cpp

     auto ilu = mfem_mgis::Parameters{{"Name","HypreILU"}, {"Options", mfem_mgis::Parameters{{"HypreILULevelOfFill", 1}}}};

   .. code-block:: python

     ilu = {"Name": "HypreILU", "Options": {"HypreILULevelOfFill": 1}}


Sparse Approximate Inverse (HypreParaSails)
-------------------------------------------

- Description: ParaSails is a parallel implementation of a sparse approximate inverse preconditioner, using a priori sparsity patterns and least-squares (Frobenius norm) minimization.
- Preconditioner name: ``HypreParaSails``
- Options:

+--------------------+------------------------------------------------+
| Key                | Description                                    |
+====================+================================================+
| ``VerbosityLevel`` | Define the verbosity of the solver. [int: 0,1] |
+--------------------+------------------------------------------------+

- website: https://hypre.readthedocs.io/en/latest/solvers-parasails.html

**Example:**

.. tab-set-code::

   .. code-block:: cpp

     auto options = mfem_mgis::Parameters{{"VerbosityLevel", 0}};
     auto parasail = mfem_mgis::Parameters{{"Name","HypreParaSails"}, {"Options",options}};

   .. code-block:: python

     parasail = {"Name": "HypreParaSails", "Options": {"VerbosityLevel": 0}}

**Reference:**

.. code-block:: text

  E. Chow. A priori sparsity patterns for parallel sparse approximate inverse preconditioners. SIAM J. Sci. Comput., 21:1804–1822, 2000.

.. warning::

  ParaSails is not actively supported by the hypre development team. 

Jacobi (HypreDiagScale)
-----------------------

- Preconditioner name: ``HypreDiagScale``
- Options:

+--------------------+------------------------------------------------+
| Key                | Description                                    |
+====================+================================================+
| ``VerbosityLevel`` | Define the verbosity of the solver. [int: 0,1] |
+--------------------+------------------------------------------------+

**Example:**

.. tab-set-code::

   .. code-block:: cpp

     auto options = mfem_mgis::Parameters{{"VerbosityLevel", 0}};
     auto diagscale = mfem_mgis::Parameters{{"Name","HypreDiagScale"}, {"Options",options}};

   .. code-block:: python

     diagscale = {"Name": "HypreDiagScale", "Options": {"VerbosityLevel": 0}}

Setup Your NonLinearProblem
===========================

.. warning::

  This section is under construction.

PeriodicNonLinearEvolutionProblem
---------------------------------

+----------------------------+----------------------------------------------------------+
| Key                        | Description                                              |
+============================+==========================================================+
| FiniteElementFamily        | Finite Element Family, ex: H1 [string]                   |
+----------------------------+----------------------------------------------------------+
| MeshFileName               | Path to the mesh file [string]                           |
+----------------------------+----------------------------------------------------------+
| FiniteElementOrder         | Finite Element Order, >= 1 [int]                         |
+----------------------------+----------------------------------------------------------+
| FiniteElementSpaceOrdering | Ordering of the dofs: byNODES (default), byVDIM [string] |
+----------------------------+----------------------------------------------------------+
| UnknownsSize               | Number of unknowns, >=1 [int]                            |
+----------------------------+----------------------------------------------------------+
| NumberOfUniformRefinements | Number of times the mesh is uniformly refined, >= 0 [int]|
+----------------------------+----------------------------------------------------------+
| Parallel                   | Run parallel execution [bool]                            |
+----------------------------+----------------------------------------------------------+

.. note::

  The uniform refinement process is done after splitting the mesh across the mpi processes.

CPP example:

.. tab-set-code::

   .. code-block:: cpp

     auto fed = std::make_shared<mfem_mgis::FiniteElementDiscretization>(
         mfem_mgis::Parameters{{"MeshFileName", p.mesh_file},
         {"FiniteElementFamily", "H1"},
         {"FiniteElementOrder", 2},
         {"UnknownsSize", 3},
         {"NumberOfUniformRefinements", 2},
         {"Parallel", true}});
     mfem_mgis::PeriodicNonLinearEvolutionProblem problem(fed);

   .. code-block:: python

     # the finite element discretization is not exposed: the same
     # parameters are passed to the problem, whose periodic boundary
     # conditions are set from the two opposite corners of the domain
     problem = mfem_mgis.PeriodicNonLinearEvolutionProblem(
         {"MeshFileName": p.mesh_file,
          "FiniteElementFamily": "H1",
          "FiniteElementOrder": 2,
          "UnknownsSize": 3,
          "NumberOfUniformRefinements": 2,
          "Parallel": True},
         [0.0, 0.0, 0.0], [1.0, 1.0, 1.0])


Material parameters
-------------------

Material Identifier
^^^^^^^^^^^^^^^^^^^

Functions: getMaterialIdentifier or 

- Key: ``Material`` or ``Materials``
- 

**Example:**

Boundary Condition parameters
-----------------------------



Boundary Mutators:
^^^^^^^^^^^^^^^^^^

- Functions: `getBoundariesIdentifiers`
- Key: ``Boundary`` or ``Boundaries``

**Example:**

Dirichlet Condition
-------------------

This is how to apply a dirichlet boundary condition to several boundaries.

**Example:**

.. tab-set-code::

   .. code-block:: cpp

     // boundary conditions
     for (const auto boundary : {"left", "right"}) {
       for (const auto dof : {0, 1}) {
         problem.addBoundaryCondition(
             ctx, std::make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
                      problem.getFiniteElementDiscretizationPointer(), boundary,
                      dof)) |
             or_die;
       }
     }

   .. code-block:: python

     # boundary conditions
     for boundary in ("left", "right"):
       for dof in (0, 1):
         problem.addBoundaryCondition("UniformDirichlet",
                                      Boundary=boundary, Component=dof)

