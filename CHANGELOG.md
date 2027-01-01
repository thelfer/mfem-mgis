# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- the `AbstractLoadingEvolution` class, which provides the value of a loading
  as a function of time, along with the `LoadingEvolutionFactory` and its
  three implementations, `DataLoadingEvolution`, which interpolates a set of
  time/value pairs, `FormulaLoadingEvolution`, which evaluates a formula, and
  `FunctionLoadingEvolution`, which wraps a `std::function`, and the
  `LoadingEvolutionManager` class, which handles a set of loading evolutions
  sorted by names (see Issue 566). The `UniformDirichletBoundaryCondition`
  and `UniformImposedPressureBoundaryCondition` classes make use of loading
  evolutions; the functions passed as parameters or to the constructors are
  wrapped into `FunctionLoadingEvolution` objects
- the `BoundaryConditionFactory` class, which builds boundary conditions
  from their name and parameters, like the `ConstraintFactory` class does
  for multi-point constraints. The `addBoundaryCondition` method of the
  nonlinear evolution problems taking the name and the parameters of a
  boundary condition or of a multi-point constraint dispatches to the two
  factories. The `AbstractNonLinearEvolutionProblem` class is now a pure
  abstract class: the `addBoundaryCondition` and
  `getConstraintMultipliers` methods are implemented by
  `NonLinearEvolutionProblemImplementationBase` and forwarded by
  `NonLinearEvolutionProblem`
- the loading evolutions registered in a nonlinear evolution problem are
  accessible through the `addLoadingEvolution`,
  `containsLoadingEvolution`, `getLoadingEvolution` and
  `getLoadingEvolutionManager` methods of `AbstractNonLinearEvolutionProblem`.
  The `LoadingEvolution` parameter of the uniform boundary conditions may
  be a string naming a loading evolution registered in the problem; the
  loading evolution is then retrieved lazily, the first time it is
  required, so that it can be declared after the boundary condition. A
  boundary condition built for a problem cannot be added to another
  problem (see Issue 566)
- the `FractureSurface` multi-point constraint, the unilateral
  counterpart of the `ImposedNormalDisplacement` constraint: the normal
  displacement on the selected boundaries must not exceed an admissible
  maximal normal displacement, read `n_i . u_i <= g_i`. The constraint is
  handled by an active-set method implemented in the
  `ConstrainedNewtonSolver` nonlinear solver: the rows of the active set
  are exposed to the solver as equalities and the Lagrange multipliers
  associated with the active rows are the nodal contact forces divided
  by the scale factors of the rows. The admissible maximal normal
  displacement is zero by default and can be set with the `addGap` method,
  as a function of the coordinates of the boundary node and of the time.
  The contacted boundary shall be a true boundary whose normals point
  outward
- the `RigidBodyUnilateralContact` multi-point constraint: the unilateral
  contact of a boundary on a rigid body, handled by the same active-set
  method as the `FractureSurface` constraint. The gap is measured at the
  deformed position of the nodes, unless the small strain hypothesis is chosen
- rigid bodies (line, circle and ellipse in 2D, plane, sphere and ellipsoid
  in 3D, or any implicit surface), which may carry a rigid-body motion.
  They are built by the `RigidBodyFactory` or by hand and can be registered
  in the mesh discretization with `MeshDiscretization::addRigidBody`
- the multi-point constraints can be enforced by Lagrange multipliers: the
  strategy of each constraint is selected with its `Strategy` parameter or
  with the `setStrategy` method: `Elimination` (the default) or
  `LagrangeMultipliers` (see Issues 528 and 530). The constraints enforced
  by Lagrange multipliers are now supported in parallel computations, for
  both the resolution and the prediction: the coupled KKT system is
  assembled as a `mfem::HypreParMatrix` in an interleaved ordering where
  the degrees of freedom of a process and the multiplier rows it owns form
  a contiguous global range, see
  `ConstraintEnforcement::assembleCoupledSystemParallel`. The rows of the
  constraint matrices must be processor-local, i.e. their columns must be
  numbered in the true degrees of freedom of the process owning the row
  (see Issue 557). Constraints tying degrees of freedom of several
  processes, such as `UniformNormalDisplacement`, are enforced by
  additional rows built from `AbstractConstraint::getCoarseRow`, and a
  custom constraint may provide rows with global columns through
  `AbstractConstraint::getGlobalRows` (see Issue 572)
- the `MaximumActiveSetIterations` parameter of `ConstrainedNewtonSolver`,
  which sets the maximum number of active-set iterations performed for the
  unilateral constraints
- python bindings, built with the `enable-python-bindings` option (see the
  `python_bindings.rst` page of the developer guide), and the demos of the
  `test-suite` directory which use them
- the `FiniteElementSpacesManager` class, shared by the problems and the models
  of a physical system
- the `DOFSpace` and `DOFFunction` classes, which describe values at the degrees
  of freedom of a material or of a boundary, and their export by `exportToVTK`
- the `L2ProjectionModel` class and the `StationaryResultConvergenceCriterion`
  convergence criterion
- the `BehaviourIntegratorIdentifier` class, which identifies a behaviour
  integrator. It is accepted by the `getBehaviourIntegrator` and `getMaterial`
  methods (see Issue 410)
- the partial quadrature functions can hold a name, and the `exportToVTK`
  function exports a set of named functions
- the `Times` parameter of `DataLoadingEvolution`, which allows giving the
  times and the values as two lists
- the `Method` parameter of the `ParaviewExportIntegrationPointResultsAtNodes`
  post-processing, which drives the mapping of the integration points results
  onto the nodes of the mesh: `AveragingAtNodes` (the default), which
  interpolates the results at the nodes of each element, or `L2Projection`,
  which projects them on the nodes of the mesh through a continuous L2
  projection solved with the linear solver given by the `LinearSolver` and
  `LinearSolverParameters` parameters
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
- the `InteriorPointFriction` class, which carries the barrier law, the
  schedule, the fraction-to-the-boundary rule on the balls and the state
  management of the friction-only interior point resolution of the Coulomb
  friction law (see Issue 599), and its
  test, `InteriorPointFrictionTest`. The `Method` parameter of the `Coulomb`
  friction model of the `RigidBodyUnilateralContact` constraint accepts the
  `InteriorPoint` value, which selects this resolution: the augmented
  Lagrangian machinery (augmentation parameter, acceleration, Uzawa
  tolerance) is rejected under it, and the schedule is tuned by the optional
  `InteriorPointTheta`, `InteriorPointKappa`,
  `InteriorPointFloor` and `InteriorPointMargin` keys. The resolution is
  wired into the constrained Newton solver on the Lagrange multipliers
  route, in sequential and in parallel computations: the friction forces are
  the unknowns of the extended coupled system, in which the slip rows, the
  loads and the primal-dual friction block follow the multiplier rows, and the
  barrier schedule drives the active-set iterations, which end once the
  friction equations are satisfied. The
  Elimination
  strategy is rejected with an explicit message.
  `RigidBodyCoulombFrictionTest` runs the deep shear and
  slip-then-stick cases in this resolution, against the same reference
  forces as the augmented Lagrangian route
- the full contact-friction interior point resolution (issue #599, scope 2):
  the `InteriorPointContact` value of the `Method` parameter of the `Coulomb`
  friction model resolves the contact membership and the friction state by
  the path following of the reduced second-order cone complementarity problem
  (`InteriorPointContactResolution`, `InteriorPointContact`): at each Newton iterate the Mehrotra
  predictor-corrector runs to an inner tolerance, the Newton correction is
  its displacement correction, and the contact action enters the residual as
  the resolved loads. No row of the constraint is exposed to the enforcement.
  The linearized problem is solved in a dimensionless form, and the Newton
  iterations are resumed until the laws of contact are satisfied.
  If `MFEM` is built with `MUMPS`, the structure is condensed on the contact
  nodes: its tangent is factorized once per Newton iteration, and not at each
  iteration of the predictor-corrector (`InteriorPointContactCondensation`).
  The resolution is available on the Lagrange multipliers route only, in
  sequential and in parallel computations, with a single contact constraint.
  It is validated by
  `RigidBodyUnilateralContactInteriorPointContactTest` and
  `InteriorPointContactComparisonTest` against the augmented Lagrangian
  reference, and by the `SSNP157RollerOnRubberTestIPMContact` benchmark
- the `MeshRigidBody2D` and `MeshRigidBody3D` classes, which build a rigid
  body from the boundary facets of an `mfem::Mesh`: the signed distance is
  the signed minimum distance to the facets, evaluated in the body frame,
  and the normal is the facet normal at the closest point. It is
  interpolated between the facets, which is required by the concave bodies,
  if the `SmoothingAngle` parameter is given. The bodies are registered in the `RigidBodyFactory` under the
  name `Mesh` (`MeshFileName`, `BoundaryAttributes`, `ReverseNormals`,
  `SmoothingAngle` and `Motion` parameters), can be registered in the mesh discretization with
  `MeshDiscretization::addRigidBody` and are provided to
  `RigidBodyUnilateralContact` with the `defineRigidBody` method, including
  a new overload taking the mesh (see Issue 587). The bodies are checked
  against the analytic bodies and the Hertz solutions, with a tessellated
  circular indenter, in `MeshRigidBodyTest`, `MeshRigidBodyContactTest`
  and `RigidBodyUnilateralContactHertzTest`, and the Cast3M Coulomb3D
  benchmark is reproduced with a facet floor in
  `Cast3MCoulomb3DMeshFloorTest`
- Coulomb friction in `RigidBodyUnilateralContact`, set with the
  `FrictionModel` parameter or the `setFrictionModel` method: augmented
  Lagrangian law, for the `LagrangeMultipliers` and the `Elimination`
  strategies, in sequential and in parallel computations (see Issue 547). The
  prediction takes the friction into account (see Issue 593), and the total
  reaction is given by the `computeContactReaction` method. The slip is
  relative to the rigid body, whose motion must be given with the `Motion`
  parameter or the `addMotion` method. The augmentation parameter of the
  friction law is deduced from the stiffness of the contacted nodes and of
  their Coulomb bound
- `MeshRigidBody2D` and `MeshRigidBody3D` follow the geometry of the meshes of
  second order (see Issue 604): their facets are parabolas in 2D, 6-node
  triangles and 9-node quadrilaterals in 3D. The normal and the Hessian of the
  distance are the ones of the curved facet. The meshes of higher order and the
  NURBS meshes are refused
- the `UniformImposedPressureBoundaryCondition` boundary condition now
  implements the finite strain formulation of the pressure boundary
  condition (see Issue 606): the traction applied to the deformed boundary
  is pulled back to the initial configuration with Nanson's formula and the
  associated load stiffness matrix, which is not symmetric, enters the
  tangent operator and the prediction system. This formulation is used by
  default; the previous behaviour, where the pressure is applied along the
  normals of the boundary in the reference configuration, is obtained by
  setting the new `SmallStrainHypothesis` parameter to `true` or by passing
  `true` as the last argument of the direct constructors. The pre-existing
  tests were updated to explicitly require the small strain formulation so
  that their reference results are preserved. The parameters of the boundary
  condition built from parameters are validated with a
  `ParametersValidator`: unknown parameters are rejected. The finite strain
  formulation is rejected under the `PlaneStress` hypothesis, since the
  out-of-plane component of the deformation gradient is not known. The new
  `ImposedPressureFiniteStrainTest` checks the analytical solution of a
  uniaxial strain problem handled by a Saint-Venant Kirchhoff elastic
  material, the ratio between the nodal forces generated by the two
  formulations and the consistency of the load stiffness matrix with finite
  differences
- the weight of the integration points of the behaviour integrators is now
  provided by the `BehaviourIntegratorBase` class and depends on the
  modelling hypothesis: under the axisymmetrical hypotheses, the domain of
  definition of the behaviour is a solid of revolution whose axis is the z
  axis, so the volume measure is \f$ \mathrm{d}V = 2\pi r\,\mathrm{d}S \f$,
  where \f$ r \f$ is the radius of the integration point, i.e. the first
  coordinate of its physical position (see Issue 220)
- `UniformImposedPressureBoundaryCondition` and
  `UniformHeatSourceBoundaryCondition`, when built from a nonlinear
  evolution problem whose modelling hypothesis is axisymmetrical, weight the
  pressure and the heat source by the circumference \f$ 2\pi r \f$ of the
  circle described by the integration points: the boundary is a surface of
  revolution whose axis is the z axis and the domain is a solid of revolution
  whose axis is the z axis (see Issue 220). The load stiffness matrix of the
  pressure boundary condition accounts for the dependence of the radius on
  the radial displacements. The integration rules are augmented so that the
  weighted integrands are integrated exactly if the order of the mesh does not
  exceed the one of the finite elements. Boundary conditions built from
  a finite element discretization are not axisymmetrical. In one dimensional
  problems, which are always axisymmetrical, the pressure applied at a point
  is directed along the outward normal and only the small strain formulation
  is available
- the first coordinate of the points of the mesh shall be positive under the
  axisymmetrical modelling hypotheses (see Issue 220)
- the `AbstractBoundaryCondition` class gains the `checkCompatibility`
  virtual method, which takes the modelling hypothesis of the problem as
  argument: `addBoundaryCondition` refuses a boundary condition which is
  not compatible with it. The new `BoundaryConditionBase` class, from
  which boundary conditions shall derive, implements the default method,
  which refuses the axisymmetrical modelling hypotheses: boundary
  conditions built from a finite element discretization are therefore
  refused by axisymmetrical problems, where the boundary conditions shall
  be built from the problem (see Issue 220)
- the L2 projection machinery and the implicit gradient regularisation take
  the modelling hypothesis into account: when the projected partial
  quadrature functions are defined with an axisymmetrical modelling
  hypothesis, the mass matrix, the right hand side and the diffusion matrix
  are weighted by the circumference \f$ 2\pi r \f$ of the circle described by
  the integration points, and the integration rules are augmented so that the
  weighted integrands are integrated exactly (see Issue 220). The right hand
  side is corrected so that the projection of a uniform function is uniform
  with the integration rules of the behaviour integrators. The modelling
  hypothesis of the partial quadrature spaces can be set through a new
  optional argument of their constructors and can be read with the
  `getHypothesis` method of the `PartialQuadratureSpace` class
- the `StandardBehaviourIntegratorCRTPBase` and
  `FBarBehaviourIntegratorCRTPBase` classes give the radius of each
  integration point to the methods of the generated behaviour integrators
  which require it, through the new `requiresRadius` member of the
  `BehaviourIntegratorTraits` class. The radius is computed by the
  `getRadius` function of `MFEMMGIS/AxisymmetricalUtilities.hxx`. It is
  required by the behaviour laws defined under the axisymmetrical modelling
  hypotheses, which depend on the circumferential strain \f$ u_r / r \f$,
  where \f$ u_r \f$ is the radial displacement of the integration point. The
  new `innerForcesComputationRequiresShapeFunctions` member of the
  `BehaviourIntegratorTraits` class states that the inner forces of the
  behaviours defined with a deformation gradient require the shape functions:
  the CRTP bases then give the values of the shape functions to the
  `updateInnerForces` methods (see Issue 614)
- behaviour integrators have been generated under the `Axisymmetrical`
  modelling hypothesis: `Isotropic` and `Orthotropic` variants of the
  standard small strain, standard finite strain and stationary non linear
  heat transfer integrators, together with the
  `AxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegratorBase` base
  class. The FBar and Faltus2026 regularised integrators are also available
  under this hypothesis. The mesh lies in the meridian plane and the
  unknowns are the radial and axial displacements: the strain and the
  deformation gradient contain the circumferential component \f$ u_r / r \f$,
  where \f$ u_r \f$ is the radial displacement of the integration point, so
  these integrators require the radius of the integration points and the
  values of the shape functions (see Issue 220)
- the `RebuildingLinearSolver` class, which wraps the Krylov solvers of hypre
  built by the `LinearSolverFactory`: the workspace of these solvers is
  allocated at the first setup and is never resized, hence the wrapper runs
  the factory generator again whenever the height of the operator changes,
  rebuilding the linear solver and its preconditioner, and adopts the new
  pair: the Krylov solvers of hypre can thus be used on the coupled KKT
  system of the Lagrange multipliers route, whose size changes with the
  active set (see Issue 610)

### Changed

- the `addBehaviourIntegrator` methods return a vector of
  `BehaviourIntegratorIdentifier` instead of a map (see Issue 410)
- the constructors of the `LoopCouplingScheme`, `IterativeCouplingScheme`,
  `CouplingSchemeBase` and `ModelBase` classes take a
  `FiniteElementSpacesManager`, as returned by the
  `PhysicalSystem::getFiniteElementSpacesManager` method, instead of a
  `MeshDiscretization`
- the `AbstractCouplingItem` class has two new pure virtual methods,
  `getFiniteElementSpacesManager` and `checkCompatibility`, and its
  `getMeshDiscretization` method is no longer `noexcept`
- the constructor of `NonLinearModel` from a mesh and parameters is removed
- a missing linear solver is reported at the beginning of the solve step, and
  is not treated as a convergence failure
- the hierarchy of the nonlinear solvers (see Issues 534 and 535). The
  `NewtonSolver` class, which is the default solver, is now a facade which
  uses `ConstrainedNewtonSolver` if the problem has multi-point constraints
  and `UnconstrainedNewtonSolver` otherwise. The Newton loop and the
  `computeNewtonCorrection` method are moved to the `NewtonSolverBase`
  class, from which the user defined Newton solvers must now derive
- the `AbstractNonLinearSolver` class gains the virtual methods
  `areMultiPointConstraintsEnforced` and `getLagrangeMultipliers`, which
  the nonlinear evolution problems use instead of `dynamic_cast` on the
  concrete solver type to check whether the multi-point constraints are
  enforced and to retrieve their Lagrange multipliers: the solvers which
  enforce the constraints, such as `ConstrainedNewtonSolver`, override
  them
- the convergence criteria of the nonlinear solvers: all the methods of
  the `AbstractNonLinearSolverConvergenceCriterion` class are now pure
  virtual. Neutral default implementations are provided by the new
  `NonLinearSolverConvergenceCriterionBase` class, from which user-defined
  criteria shall derive: a criterion deriving from this base class only has
  to implement `isSatisfied`
- the `addBoundaryCondition` method of `AbstractNonLinearEvolutionProblem`
  gains an overload taking a multi-point constraint and an overload taking
  the name and the parameters of a multi-point constraint (see Issue 526)
- an error is reported as soon as a degree of freedom involved in a
  multi-point constraint is also handled by an essential boundary condition,
  except for the unilateral constraints, for which the error is only reported
  if the node comes into contact (see Issue 532)
- the headers of the boundary conditions have been moved to the
  `MFEMMGIS/BoundaryConditions` directory. The headers at the previous
  locations are kept for backward compatibility and include the new ones
- the `updateImposedValues` and `setImposedValuesIncrements` methods of the
  Dirichlet boundary conditions do not throw exceptions anymore: they take an
  execution context and return whether the operation succeeded, as for the
  other methods of the library. The errors raised by the loading evolutions
  and by the user-provided functions are reported through the context
- the `ParaviewExportIntegrationPointResultsAtNodes` post-processing and the
  `exportToVTK` function share the same field grouping and the same mesh
  selection: the functions sharing a name define a unique field and the
  exported fields are defined on a submesh when the materials on which they
  are defined do not cover the whole mesh. The functions explicitly given to
  the post-processing can be defined on boundaries
- when a resolution involving constraints enforced by Lagrange multipliers
  fails, the solver checks whether the multiplier rows are linearly
  dependent, which makes the coupled system singular: the error message names
  the constraints involved in the dependence instead of only reporting the
  non convergence
- the contact normal of `RigidBodyUnilateralContact` follows the motion of
  the rigid body and the deformation of the boundary under the finite strain
  hypothesis, which is the default: it is evaluated at the deformed position
  of the nodes and at the time at the end of the time step, as the gap, and
  it is refreshed during the resolution. It is frozen at its initial
  evaluation under the small strain hypothesis only: the results of the
  contact computations with the finite strain hypothesis change, except for a
  flat body which does not rotate (see Issue 582)
- once the active sets of the unilateral constraints are stable, the solution
  is corrected until its residual is small with respect to the inner forces,
  if the reference norm of the residual is larger. The displacements imposed by
  the active rows raised this norm, and a state which was not in balance, or a
  contact in traction, was accepted for slender structures. The resolution
  fails if the balance can not be reached
- the degeneracy check of the rows of the constraints enforced by Lagrange
  multipliers compares the entries of each row to the norm of the row: the
  entries are proportional to the area of the faces, hence very small meshes
  were rejected by the previous absolute or matrix-wide thresholds
- the `UMFPackSolver` linear solver uses partial pivoting. With the default
  threshold of UMFPACK, the solution of the non symmetric systems of the
  contacts with friction enforced by Lagrange multipliers could be wrong
  without any error being reported

### Fixed

- the `ParaviewExportIntegrationPointResultsAtNodes` post-processing reports
  the failures of its write operations through the execution context: it used
  to write nothing and to end without any error when the output directory was
  not writable
- the mesh selection of the `ParaviewExportIntegrationPointResultsAtNodes`
  post-processing: the exported fields are defined on the submesh covered by
  the materials on which the exported results are defined. A mesh holding a
  material without behaviour integrator could previously make the post-processing
  select the whole mesh and refuse the export

These corrections change the results of existing computations, even without
any multi-point constraint:

- the post-processings of a `PhysicalSystem` are now executed at each time
  step: only their initial tasks were
- an imposed displacement which is not equal to the unknowns at the beginning
  of the time step was ignored if a prediction was used
- a Dirichlet boundary condition added after the first resolution was ignored
- the `ElementaryResidual` convergence criterion accepted a residual which was
  not a number
- `Simulation`: the balancing of the time increments does not exceed the
  maximal time increment anymore; the relative decrease of a sub-step is
  bounded only if `LimitTimeIncrementDecrease` is active; a time step rejected
  by a validator which recommends no time increment is halved; the
  `initialize` method of the time increment computers is called
- the reference norms of the `ElementaryResidual` convergence criterion are
  computed again at each resolution
- in parallel computations, the resolution converges only if the convergence
  criteria are satisfied on all the processes
- the heap corruption affecting the parallel computations using the Krylov
  solvers of hypre (`HyprePCG`, `HypreGMRES`, `HypreFGMRES`) on the coupled
  KKT system of the Lagrange multipliers route: these solvers allocate their
  internal workspace at the first setup and never resize it, whereas the size
  of the coupled system changes with the active set, so the out-of-bounds
  accesses were corrupting the heap and the Krylov iterations were stagnating;
  the solvers built by the `LinearSolverFactory` are wrapped in a
  `RebuildingLinearSolver`, which rebuilds them when the size of the system
  changes (see Issues 592 and 610)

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
