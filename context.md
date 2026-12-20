# Context-first functions that do not fit the monadic rule

This file tracks the functions of the MFEM/MGIS library that take an execution
context (`Context&`, aliased as `mfem_mgis::Context`) as **first argument** but
whose result type is **not monadic**.

## Background

The python bindings machinery (see `bindings/python/include/MFEMMGIS/PythonBindings.hxx`)
wraps every function whose first argument is a `Context&` and whose result type
is *monadic*. For those, the context is hidden and the single rule applies:

> any **invalid** result triggers an exception, any **valid** result is
> unwrapped.

The monadic result types are: `bool`, `InvalidResult`, `ExitStatus`,
`std::optional<T>`, `mgis::OptionalReference<T>`, `std::unique_ptr<T>` and
`std::shared_ptr<T>`.

The functions listed below return a plain type (`void`, a concrete object, a
container, …). They carry **no invalid/valid state**, so the rule above does
not apply to them and their binding strategy is still to be decided.

## Functions returning a concrete object

| Return type | Function | Header |
|---|---|---|
| `NonLinearResolutionOutput` | `solve(Context&, real, real)` *(pure virtual)* | `AbstractNonLinearEvolutionProblem.hxx` |
| `NonLinearResolutionOutput` | `solve(Context&, real, real)` *(override)* | `NonLinearEvolutionProblem.hxx` |
| `NonLinearResolutionOutput` | `solve(Context&, real, real)` *(override)* | `NonLinearEvolutionProblemImplementationBase.hxx` |
| `LinearSolverHandler` | `generate(Context&, std::string_view, FiniteElementSpace<true>&, const Parameters&)` | `LinearSolverFactory.hxx` |
| `LinearSolverHandler` | `generate(Context&, std::string_view, FiniteElementSpace<false>&, const Parameters&)` | `LinearSolverFactory.hxx` |
| `ContextState` | `update(Context&, AbstractCouplingItem&)` *(static)* | `CouplingSchemeBase.hxx` |

## Functions returning `void`

| Function | Header |
|---|---|
| `synchronize(Context&, const MPI_Comm)` *(MPI only)* | `Config.hxx` |
| `synchronize(Context&, const MeshDiscretization&)` | `MeshDiscretization.hxx` |
| `restore(Context&, const ContextState&)` *(static)* | `CouplingSchemeBase.hxx` |
| `addPostProcessing(std::function<bool(Context&, bool)>)` | `ModelBase.hxx` |
| `setContext(Context&)` *(pure virtual)* | `AbstractNonLinearSolver.hxx` |
| `setContext(Context&)` *(override)* | `NonLinearSolverBase.hxx` |
| `processAdditionalConvergenceCriterionPrepareStep(Context&)` *(pure virtual)* | `AbstractNonLinearSolver.hxx` |
| `processAdditionalConvergenceCriterionPrepareStep(Context&)` *(override)* | `NonLinearSolverBase.hxx` |
| `processAdditionalConvergenceCriterionAfterPrediction(Context&)` *(pure virtual)* | `AbstractNonLinearSolver.hxx` |
| `processAdditionalConvergenceCriterionAfterPrediction(Context&)` *(override)* | `NonLinearSolverBase.hxx` |
| `prepareStep(Context&)` | `AbstractNonLinearSolverConvergenceCriterion.hxx` |
| `afterPrediction(Context&)` | `AbstractNonLinearSolverConvergenceCriterion.hxx` |
| `createSubMesh(Context&, NonLinearEvolutionProblemImplementation<parallel>&)` | `ParaviewExportIntegrationPointResultsAtNodes.hxx` |
| `setPeriodicBoundaryConditions(Context&, …)` *(3 MPI variants)* | `PeriodicNonLinearEvolutionProblem.hxx` |
| `treatParameters(Context&, const Parameters&)` *(protected)* | `Simulation.hxx` |
| `simulateOverATemporalSequence(Context&, ExitStatus&, SimulationOutput&, …)` | `Simulation.hxx` |

## Functions taking a `const Context&`

| Function | Header |
|---|---|
| `printTimeTable(const mgis::Context&)` | `Profiler.hxx` |
| `writeFile(const mgis::Context&)` *(+ overload with a name)* | `Profiler.hxx` |

## Template functions

| Return type | Function | Header |
|---|---|---|
| `auto` | `convert(Context&, const Parameter&)` *(template `<typename ValueType>`)* | `Parameter.hxx` |

## `std::function` aliases and members (not functions)

These mention a `Context&` inside a `std::function` type but are type aliases
or data members, not callable bindings:

| Declaration | Header |
|---|---|
| `std::function<LinearSolverHandler(Context&, FiniteElementSpace<…>&, const Parameters&)>` | `LinearSolverFactory.hxx` |
| `std::function<bool(Context&, bool)>` (parameter of `addPostProcessing`) | `ModelBase.hxx` |
| `std::vector<std::function<bool(Context&, bool)>> postProcessings` *(member)* | `ModelBase.hxx` |
| `std::function<bool(Context&, PartialQuadratureFunction&)>` *(member `update_function`)* | `PartialQuadratureFunctionsSet.hxx`, `ParaviewExportIntegrationPointResultsAtNodes.hxx` |
| `std::function<bool(Context&, const Parameter&)>` *(alias `ParameterValidator`)* | `Utilities/ParametersValidator.hxx` |

## Constructors taking a `Context&`

Constructors are bound through `py::init`, not through the monadic machinery,
but they are context-first and are listed here for completeness:

`CouplingSchemeBase`, `FiniteElementDiscretization`,
`FiniteElementSpacesManager`, `GridFunctionInterpolator`,
`IterativeCouplingScheme`, `LoopCouplingScheme`, `MeanThermodynamicForces`,
`MeshDiscretization`, `ModelBase`, `NonLinearEvolutionProblem`,
`NonLinearEvolutionProblemImplementation`,
`NonLinearEvolutionProblemImplementationBase`, `NonLinearModel`,
`ParaviewExportIntegrationPointPostProcessingsResultsAtNodes`,
`ParaviewExportIntegrationPointResultsAtNodes`,
`ParaviewExportIntegrationPointResultsAtNodesImplementation`,
`ParaviewExportResults`, `PeriodicNonLinearEvolutionProblem`,
`PointWiseModel`, `CurvesPostProcessing`, `CurvesWriter`,
`GridFunctionValuesCurve`, `MultipleCurves`, `Simulation`.

---

*Generated from `include/MFEMMGIS/**/*.hxx` by scanning for declarations whose
first parameter is a `Context&`. Constructors and `std::function` aliases are
reported separately. The list is a working aid for deciding the binding
strategy of the non-monadic functions; verify signatures against the headers
before acting on it.*