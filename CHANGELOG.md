# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- the `FractureSurface` multi-point constraint, the unilateral
  counterpart of the `ImposedNormalDisplacement` constraint: the normal
  displacement on the selected boundaries must not exceed an admissible
  maximal normal displacement, read `n_i . u_i <= g_i`. The constraint is
  handled by an active-set method implemented in the
  `ConstrainedNewtonSolver` nonlinear solver: the rows of the active set
  are exposed to the solver as equalities and the Lagrange multipliers
  associated with the active rows are the contact pressures. The
  admissible maximal normal displacement is zero by default and can be
  set with the `addGap` method, as a function of the coordinates of the
  boundary node and of the time. The contacted boundary shall be a true
  boundary whose normals point outward
- the `RigidBodyUnilateralContact` multi-point constraint: the unilateral
  contact of a boundary on a rigid body whose outer surface is defined by
  the implicit surface `f(x, y, z, t) = 0`. The constraint is
  instantiated by hand and the rigid body outer surface is defined with
  the `defineRigidBodyOuterSurface` method, which accepts the surface
  function together with the derivatives of this function with respect
  to the spatial coordinates, used to define the normal of the rigid body
  outer surface. This normal is oriented using the normal of the elastic
  boundary so that the initial gap is positive, and the contact condition
  is handled by the same active-set method as the `FractureSurface`
  constraint, the contact normal being frozen at its initial evaluation
  (small sliding linearization) and the gap being refreshed at the
  beginning of each time step
- constraints enforced by Lagrange multipliers (`Strategy =
  LagrangeMultipliers`) are now supported in parallel computations, for
  both the resolution and the prediction: the coupled KKT system is
  assembled as a `mfem::HypreParMatrix` in an interleaved ordering where
  the degrees of freedom of a process and the multiplier rows it owns form
  a contiguous global range, see
  `ConstraintEnforcement::assembleCoupledSystemParallel`. The rows of the
  constraint matrices must be processor-local, i.e. their columns must be
  numbered in the true degrees of freedom of the process owning the row.
  Constraints tying degrees of freedom of several processes, such as
  `UniformNormalDisplacement`, are rejected with this strategy in parallel
  computations (see Issue 557)
- parallel variants of the tests exercising the constraints enforced by
  Lagrange multipliers: `ConstrainedSlidingTestLMP`,
  `ImposedNormalDisplacementEvolutionTestLMP`,
  `UniformNormalDisplacementTestLMP`, `FractureSurfaceTestLMP`,
  `RigidBodyUnilateralContactTestLMP` and
  `NonZeroDirichletWithConstraintTestP` are registered, and
  `HybridConstraintStrategyTestP` and `PredictionWithConstraintsTestP` run
  the Lagrange multiplier cases in parallel computations too; in parallel
  computations the per-node comparisons are skipped, as the dof numbering
  differs from the sequential one (see Issue 557)

### Changed

- the `addBoundaryCondition` method of `AbstractNonLinearEvolutionProblem`
  gains an overload taking a multi-point constraint and an overload taking
  the name and the parameters of a multi-point constraint (see Issue 526)

## [1.1.0] - 2026-12-XX

See the [release notes](https://thelfer.github.io/mfem-mgis/user_guide/release_notes/release_notes-1.1.0.html)
for a detailed description of this version.

### Added

- `Simulation` class, physical systems, coupling schemes
  (`LoopCouplingScheme`, `IterativeCouplingScheme`) and models
  (`NonLinearModel`, `PointWiseModel`)
- prediction of the solution at the end of the time step, see
  `setPredictionPolicy`
- FBar formulation and Faltus 2026 regularization for finite strain
  behaviours
- evaluators of quantities at integration points, usable to define
  material properties and external state variables
- `resolveBehaviourIntegratorsDependencies`
- line-search-like handling of the behaviour integration failures in the
  Newton solver
- `AbstractNonLinearSolver`, `NonLinearSolverFactory` and the
  `NonLinearSolver` parameter of the nonlinear evolution problems
- `addAdditionalConvergenceCriterion`, to register additional
  convergence criteria on the nonlinear solver of a problem
- `PointsSetCurvesPostProcessing`, to export the values of grid
  functions along sets of points
- `StrongThreshold` parameter of the `HypreBoomerAMG` preconditioner
- information on the linear solvers in the output of a simulation
- `ParametersValidator`
- `info` functions displaying information about finite element
  discretizations and partial quadrature spaces
- update of partial quadrature functions and grid functions defined on
  different meshes (whole mesh, submeshes of materials or of boundaries),
  see `MeshDiscretization::getElementsMapping` and `getInverseMapping`
- copy by `assign_values` between partial quadrature functions defined on
  the same location of different meshes
- `PartialQuadratureSpace::getLocation`
- `FiniteElementSpaceOrdering` parameter, to order the degrees of freedom by
  vector dimension (`byVDIM`) instead of by nodes (`byNODES`, the default). The
  `Elasticity` strategy of the `HypreBoomerAMG` preconditioner requires
  `byVDIM`.
- `isMPIMainProcess`, `getMPIRank` and `getMPISize` for a communicator or a
  mesh discretization, and the same functions for the default communicator
- `synchronize` gathers the error messages of a context on all the
  processes of a communicator or of a mesh discretization
- the `MUMPSSolver` warns, on the main MPI process, when it is used with
  more than one MPI process and `OMP_NUM_THREADS` greater than 1, because
  this configuration may lead to an oversubscription of the computational
  resources
- `HighOrderOutput` parameter for the `ParaviewExportResults` and
  `ParaviewExportIntegrationPointResultsAtNodes` post-processings, to export
  the results using high-order elements (see
  `mfem::ParaViewDataCollection::SetHighOrderOutput`)
- pluggable convergence criteria for the nonlinear solvers, selected
  through the `ConvergenceCriterion` parameter of `setSolverParameters`.
  The `L2ConvergenceCriterion` (`L2`) implements the previous default
  check and the `ElementaryResidualConvergenceCriterion`
  (`ElementaryResidual`) checks that the residual is small enough in
  every element of the mesh, using per-element reference residuals
  computed from the behaviour integrators
- `ReferenceThermodynamicForceAmplitude` parameter for the mechanical
  behaviour integrators generated by `BehaviourIntegratorFactory` and
  `canComputeReferenceElementaryResidualNorm` and
  `computeReferenceElementaryResidualNorm` methods of
  `AbstractBehaviourIntegrator`, used by the element-wise convergence
  criterion to compute the per-element reference residuals. The
  parameter holds either the `Value` key, valid only if the behaviour
  declares a unique thermodynamic force, or the `Values` key, mapping
  the name of each declared thermodynamic force to its reference
  amplitude

### Changed

- use std::span instead of mgis::span
- partial quadrature spaces are associated with a location (material or
  boundary). Partial quadrature spaces defined on a boundary using a finite
  element discretization are built on the boundary elements of the mesh
- `QPDependency`, `PartialQuadratureFunctionsSet` and
  `PartialQuadratureSpace::treatInvalidElementIndex` use locations instead
  of material identifiers
- `LocationIdentifier` is no longer an aggregate and can not be assigned
- `PartialQuadratureSpace::getLocationName` returns a description of the
  location, e.g. `material 'BEAM' (12)`
- the static `buildQuadratureSpace` methods of the behaviour integrators take
  `attributes::Throwing` as first argument
- `setMaterialProperty` and `setExternalStateVariable` called with an
  evaluator require an equivalent partial quadrature space and are collective
- `updateL2Projection` reports an error for functions defined outside the
  mesh of the result
- `updateGridFunction` requires a grid function whose finite element space is
  managed by the finite element spaces manager of the partial quadrature
  functions
- `updateGridFunction` takes a `Context` as first argument and returns a
  boolean
- `assign_values` requires both views to be defined on the same mesh
  discretization
- partial quadrature spaces are handled by value: copies share the same
  data and compare equal. Constructors and functions taking a
  `std::shared_ptr<const PartialQuadratureSpace>` take a `const
  PartialQuadratureSpace&`, and the `buildQuadratureSpace` methods of
  the behaviour integrators return a `PartialQuadratureSpace`
- partial quadrature function views can no longer be default constructed nor
  assigned
- `getPartialQuadratureSpacePointer`, replaced by `getPartialQuadratureSpace`
- `AbstractNonLinearEvolutionProblem::getFiniteElementDiscretization`
  returns the finite element discretization by value

### Fixed

- see the list of the issues fixed in the release notes
- the message of a failed time step described its first sub-step instead
  of the failed time step

### Removed

- deprecated methods of `AbstractNonLinearEvolutionProblem` and deprecated
  functions `getGradient`, `getThermodynamicForce` and
  `getInternalStateVariable` which did not take a `Context`
- `PartialQuadratureSpace::getId` and the constructors of
  `PartialQuadratureSpace` taking a material identifier
- the overloads of `updateGridFunction` taking a mesh or a submesh
- `QPDependency::getMaterialIdentifier`,
  `PartialQuadratureFunctionsSet::getMaterialIdentifiers` and the overload of
  `PartialQuadratureFunctionsSet::get` taking a material identifier
- deprecated functions `getMPIrank` and `getMPIsize`
- `AbstractNonLinearEvolutionProblem::getFiniteElementDiscretizationPointer`

## [1.0.0] - 2024-08-02

### Added

- Support for multiple materials with distinct constitutive equations:
  - Micromorphic laws
  - Orthotropic laws
- Support for internal state variables (defined at integration points):
  - Use of MGIS data structures
  - Use of mechanical behavior laws generated by MFront
- Post-processing features for nonlinear mechanics:
  - `ComputeResultantForceOnBoundary`: Compute the resultant of the inner forces on a boundary
  - `ComputeMeanThermodynamicForcesValues`: Compute macroscopic stress and strain for each material
  - `ParaviewExportIntegrationPointResultsAtNodes`: Generate Paraview post-processing files with internal state variables using MGIS
- Flexible C++ API for defining MFEM simulation features
- CI workflow with examples in `test` and 58% coverage
- Profiler for performance analysis
- Support for MFEM solvers:
  - Direct solvers: 
    - MUMPS
    - UMFPackSolver
  - Krylov solvers:
    - CGSolver
    - GMRESSolver
    - BiCGSTABSolver
    - MINRESSolver
    - SLISolver
		- HyprePCG
    - HypreGMRES
		- HypreFGMRES
    - Solver from Petsc
  - Preconditioner:
    - HypreILU
    - HypreEuclid
    - HypreBoomerAMG
    - HypreParaSails
    - HypreDiagScale
    - Preconditioner from Petsc
