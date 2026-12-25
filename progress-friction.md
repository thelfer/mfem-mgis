# Progress — Friction in `RigidBodyUnilateralContact`: analysis of PR #548

> Restart note for the friction work to be started **on top of PR #584**
> (branch `582-mechanics-consistent-linearization-contact-constraint`, see
> `progress-582.md`). It analyses **PR #548** (branch
> `origin/547-mechanics-rigid-body-coulomb-friction`, issue #547,
> "Add the FrictionModel parameter to the RigidBodyUnilateralContact
> constraint"), undertaken "without much success", to extract the ideas
> (the `FrictionModel` keyword) and the tests worth taking.
>
> **Date of the analysis: 2026-12-25.** Nothing has been ported yet; this
> note is the input of the first increment.

## 1. State of PR #548 and why it stalled

PR #548 added, on top of the non-friction stack (base branch
`545-mechanics-constraint-matrix-equilibration`):

- the **`FrictionModel` parameter** of `RigidBodyUnilateralContact`
  (Coulomb model; three resolution methods selected by the `Method` key:
  `FrictionForce` (default), `FixedMultiplier`, `Regularized`);
- the **`ContactConstraintBase`** intermediate class (friction hooks and
  states, out of `AbstractConstraint`);
- the friction orchestration in `ConstrainedNewtonSolver`
  (`initializeFrictionStates`, `updateFrictionStates`,
  `setPrescribedMultipliers`, `computeFrictionForces`, friction
  contributions in the residual/jacobian);
- the **`MultiplierEstimate`** method parameter (`Lagged`/`NewtonStep`) of
  the `Elimination` strategy (estimate of the normal contact multipliers
  setting the Coulomb bound);
- tests `RigidBodyFrictionModelTest`, `RigidBodyFrictionTest`,
  `RigidBodyCoulombFrictionTest`, `EvolvingRigidBodySurfaceTest` (+ the
  `PredictionWithConstraintsTest` and `StrategyParameterTest` cases found
  along the way) and the documentation (theory manual "Friction" section,
  user guide, release notes, commented example + scheme).

Main commit: `72424e99eb` "Add support for Coulomb friction to the
RigidBodyUnilateralContact constraint" (branch tip `bdf62cc75e`, 2026-12-20).

**Two AI-assisted reviews by `trsxvz`, both CHANGES_REQUESTED, PR never
merged:**

- **Review 1** (2026-12-17): `FrictionForce` did not converge on the
  simplest case (end nodes never stick — `computeSharedRows`; no re-stick;
  stick locked at the last iteration position instead of the step-start
  position; 3D friction direction oscillates; `FixedMultiplier` applied no
  friction — residual ignored the prescribed multipliers; friction depended
  on the total displacement instead of the increment; turning rigid body
  broken — stale rows; wrong multipliers under `Elimination` when the
  normal is not along an axis; unit-dependent tolerances; nodes left in
  traction). **The author's patch was applied**: the tip carries
  `initializeFrictionState` with `handled_dofs`, `computeSlip`,
  `row_slips`/`row_tangential_forces`/`slip_stiffness`,
  `releaseTensileRows` with a tolerance argument, rows rebuilt at each
  resolution.
- **Review 2** (2026-12-18, on head `75670ee861`, since force-pushed
  away): after review 1's patch, **192 friction cases match an independent
  solver** of the discrete Coulomb problem (`FrictionForce` and
  `FixedMultiplier`, both strategies, 2 meshes, 4 coefficients, 3 loading
  paths with reversals, flat and inclined plane, sequential and 3
  processes). Remaining problems, **whose patch was never applied to the
  branch** (verified at the tip):
  1. review 1's patch broke `Regularized`: the slip must be measured from
     the start of **contact**, not of the step (the force is a function of
     the total slip; otherwise it relaxes ~3.6 %/step at eps=1e-3 and the
     final force depends on the number of steps);
  2. a Dirichlet boundary touching the contact breaks the parallel
     friction: the friction entries must be removed from the essential
     rows/columns, in the residual **and** in the jacobian;
  3. issues #542 (prediction with `LagrangeMultipliers` + stiff materials:
     the reference norm must use the multiplier-row weights) and #544 (no
     MPI build broken; `Tolerance` inert; `MultiplierResidualTolerance`
     cannot follow an `Elimination` constraint) still present;
  4. docs: frozen-normal claims, stale "friction is rejected" comments,
     broken doxygen blocks.
- **Follow-up PR #550** (semismooth Newton, issue #549, based on the 547
  branch) also stalled with changes requested; its reviewer's advice:
  *"fix #548 first, then rebase, and keep only the methods which pass its
  reference test"*, and confirmed that with #548's patch `FrictionForce` +
  `Elimination` solves the Cast3M Coulomb 3D benchmark (reactions within
  0.4 % of Cast3M) and SSNV128A (0.3–2.4 % errors). The new methods of
  #550 (`SemiSmoothNewton`, `PrimalDualActiveSet`, `AugmentedLagrangian`)
  mostly failed the reference test and were dropped; `FrictionForce` and
  `FixedMultiplier` give the solution of the discrete Coulomb problem
  (192 cases on #548, 288 on #561, all matching the independent solver).

**Conclusion**: the friction law ended up validated for the exact active-set
methods, but the PR is unmerged, its branch predates PR #584's Route A, and
the `Method` trio is contested. The keyword grammar, the design separation
and the tests are the salvageable assets.

## 2. Ideas to take

### 2.1 The `FrictionModel` keyword — TAKE (well received: "the structure is good")

Grammar (single-entry dictionary, extracted by `extractFactoryArgument`):

```c++
{"FrictionModel", mfem_mgis::dict{
                     {"Coulomb", mfem_mgis::dict{{"FrictionCoefficient", 0.7}}}}}
```

- the only valid model key is currently `Coulomb`;
- model dictionary keys:
  - `FrictionCoefficient` — required, strictly positive real;
  - `Method` — optional string, `FrictionForce` (default) |
    `FixedMultiplier` | `Regularized`;
  - `Regularization` — strictly positive real, required by `Regularized`
    only;
- any other form is rejected **when the constraint is created**, with a
  meaningful message (unknown model name, unknown key, wrong type,
  non-positive value, model value not a dictionary, extra parameters);
- absent parameter ⇒ frictionless, current behavior preserved;
- getters: `getFrictionModel`, `getFrictionCoefficient`,
  `getFrictionMethod`, `getRegularization`, `hasFriction()` (=
  `!friction_model.empty()`; quirk: `getFrictionMethod` returns
  `"FrictionForce"` even when frictionless — `hasFriction()` is the gate).

Code to port: the parsing block of `src/RigidBodyUnilateralContact.cxx` on
the 547 branch (lines ~569–645, constructor taking `Parameters`), the
members `friction_model`/`friction_coefficient`/`friction_method`/
`regularization` and the getters of the header.

**Open design decision**: the `Method` set. The evidence (192/288 matching
cases, PR #550 reviews) supports the exact active-set methods
(`FrictionForce`, possibly `FixedMultiplier`); `Regularized` only
approximates the cone (eps -> 0 limit), oscillates for small eps and is the
most fragile — keep it only as a clearly labelled approximation or drop it.

### 2.2 `ContactConstraintBase` — TAKE (design decision, codified)

The PR adds guidelines items 9 (**no abbreviations in names**) and 10
(**separation of concerns**: `AbstractConstraint` stays a pure interface;
domain features live in a dedicated intermediate base class) to
`docs/source/developer_guide/guidelines.rst`. Friction hooks in
`ContactConstraintBase` (inherits `ConstraintBase`):

- `hasFriction()`, `getFrictionMethod()`;
- `addFrictionContribution(ctx, u, normal_multipliers, residual, jacobian)`
  — friction force + consistent tangent added to the residual/jacobian of
  the constrained Newton solver;
- `initializeFrictionState(ctx, u0, handled_dofs)` — beginning of time
  step;
- `updateFrictionState(ctx, u, forces, force_tolerance, slip_tolerance,
  changed)` — after each internal solve;
- `getPrescribedMultipliers(ctx, rows, targets)` — `FixedMultiplier`.

This matches the PR #584 roadmap note (`progress-582.md`, "Friction
roadmap"): friction must not pollute `AbstractConstraint`, and the
constraint plugs into `refreshConstraintRows` (normal, tangents, slip state
at the current `u`) and `accumulateCurvatureHessian` (geometric terms of
the tangential rows), the stick/slip regime assignment staying an outer-loop
decision like the contact membership.

### 2.3 The friction state model — TAKE (the review-1-hardened version)

Per candidate row (547 branch header, members at the end of
`RigidBodyUnilateralContact.hxx`):

- `row_reference_displacements` — node displacement at the beginning of the
  time step (stick reference);
- `sticking_rows` — stick state;
- `row_friction_forces` — saturated friction force applied to the slipping
  nodes, lagged across the internal solves;
- `row_slip_directions` — slip direction recorded at the last update;
- `row_slips`/`row_tangential_forces` — slip and tangential force given by
  the last resolution;
- `slip_stiffness` — secant stiffness between slips and forces;
- `row_tangents` — orthonormal tangents of the friction plane, filtered
  through the handled DOFs.

Key rules (review-1 lessons, all verified in the tip):

1. at the beginning of a time step **all nodes stick** at their last
   tangential displacement (`initializeFrictionState`); slip = tangential
   part (w.r.t. the contact normal) of the displacement since that
   reference (`computeSlip`);
2. DOFs handled by a Dirichlet condition or by another constraint are
   **not locked** (`handled_dofs` = essential DOFs + other constraints;
   tangents involving them are erased);
3. a slipping node **can stick again** (re-stick when the friction force no
   longer opposes the slip);
4. the friction force direction is updated step by step by a projection on
   the Coulomb cone with the secant stiffness rho — this is what made 3D
   converge;
5. stick is enforced by **tangential rows** locking the tangential
   displacement of the sticking nodes (exposed matrix = normal row +
   tangential rows per sticking node: `exposesTangentialRows`,
   `rebuildExposedData`, `fillExposedRHS` with the step-start reference);
   slip releases them and applies the saturated traction mu*lambda_N —
   lagged nodal force for `FrictionForce`, prescribed multiplier for
   `FixedMultiplier` (LM strategy only, rejected by
   `ConstraintEnforcement::build` otherwise);
6. tolerances come from the **solver tolerances** (`rel_tol` x reference
   residual norm, `abs_tol`), never unit-dependent constants;
7. the active-set loop iterates while the friction forces move, so that the
   friction state converges to a fixed point.

### 2.4 `MultiplierEstimate` of `Elimination` — TAKE (conditionally)

Under `Elimination` the normal force lambda_N setting the Coulomb bound is
only recovered after the resolution, hence an estimate, selected by the
`MultiplierEstimate` method parameter of the `Elimination` strategy:

- `Lagged` (default): multipliers recovered from the previous internal
  solve; refreshed after each internal solve, the loop iterates while the
  estimate moves;
- `NewtonStep`: recovered from the residual at each Newton step.

Constants `multiplier_estimate_lagged`/`multiplier_estimate_newton_step`
and `getMethodMultiplierEstimate` in `AbstractConstraint.hxx` (547
branch). Both estimates converge to the same fixed point (checked by
`RigidBodyFrictionTest`). **Caveat**: re-validate the interaction with
PR #584's `ConstraintEnforcement::refreshMultiplierRows` and Route A — the
548 orchestration predates them.

### 2.5 Solver orchestration — DO NOT port as-is; re-implement on Route A

The 548 `ConstrainedNewtonSolver` hooks were built on the pre-Route-A loop.
PR #584 changed exactly that ground: rows refreshed at **each Newton
iteration** (`refreshConstraintRows`, monolithic residual), contact normal
evaluated at the **deformed position** (finite strain),
`releaseTensileRows` with the re-stick probe, `accumulateCurvatureHessian`
for the KKT tangent. The friction hooks must be re-integrated into the new
loop (section 2.2 roadmap); the tangents must be built on the refreshed
(deformed) normal, not on the frozen one.

## 3. Tests to take

| Test | Size / runs | Verdict | Why |
|---|---|---|---|
| `RigidBodyCoulombFrictionTest` | 346 lines; sequential + `mpirun --oversubscribe -n 3` | **TAKE — the acceptance test** | Checks contact & friction laws **at each node, each time step**: gap >= -eps, normal force >= -eps, complementarity (gap < eps or force < eps), \|t\| <= mu*lambda_N + eps, and when slipping (slip > eps) the tangential force saturates at the bound and opposes the slip (force + bound*slip/\|slip\| small). Total normal/tangential forces compared with an **independent solver** (nonlinear Gauss-Seidel on the condensed problem, references hard-coded per step, tol 1e-6). Cases: press + shear to slip + **shear back** (sign reversal), slip -> stick -> slip within a step (mu=0.05), **turning rigid plane** (mu=0 and 0.3, normals change each step), **3D slip-direction change**, stiff material (1e11) under `Elimination`, **Dirichlet side touching the contact** (review-1 addition; the prescribed corner node is excluded from the per-node checks). Method-agnostic checks — the reference test PR #550's reviewer told the author to keep. API surface (`implementation.Mult`, `getUnknowns(ets)`, `UniformDirichletBoundaryCondition`, `Mesh<parallel>`, cyclic partition) all exists on the current branch. |
| `RigidBodyFrictionModelTest` | 272 lines; sequential + `-n 2` (DEPENDS BehaviourTest) | **TAKE (adapt the case list)** | Pure parameter-grammar test, no solves: accepted forms (absent => frictionless; Coulomb + coefficient; each `Method`; `Regularized` + `Regularization`) and ~12 rejected forms (model `Viscous`; empty dict; wrong key `Coefficient`; unknown key `Other`; coefficient -0.5/0.0/"x"; model value 0.7 instead of a dict; extra outer parameter; invalid/non-string `Method`; `Regularized` without `Regularization`; -1.0/"x" `Regularization`) + the solve-level rejection of `FixedMultiplier` + `Elimination` with its error message. Header comment outdated (says `FixedMultiplier` is rejected) — update to the final method set. |
| `RigidBodyFrictionTest` | 1013 lines; sequential + `-n 2` (DEPENDS BehaviourTest) | **TAKE selectively** | Relational checks (no analytical solution) of the unit square on a rising foundation, compressed from the top, sheared from the right: full active contact + positive pressures; friction reduces the interface slip vs the frictionless reference (ratio <= 0.5); stick slip **inversely proportional to mu** (ratio ~ 2, window [1.2, 4]) — witnesses that the normal multipliers set the bound; slip-regime **saturation signature** (slip increment / drive increment ~ 1, window [0.7, 1.3]); `FrictionForce`: stick slip identical for both mu (tangential rows lock the displacement independently of mu, tol 1e-8); **`Lagged` vs `NewtonStep` converge to the same slip and \|\|u\|\|** (1e-6; the \|\|u\|\| part runs in parallel, where the per-node comparison is skipped); `FixedMultiplier`: stick slip identical to `FrictionForce`, slip slope ~ 1. The `Regularized`-specific checks (slip proportional to eps, inversely to mu) only make sense if that method is kept; the review-2 step-count-independence check (5 vs 10 steps) was never applied to the branch. Keep the parts matching the retained features. |
| `EvolvingRigidBodySurfaceTest` | 188 lines; sequential | **SKIP / redundant** | Mechanism test for the normal refresh (rotating plane normal, ratio -tan(t); no solve). Review 1 noted it solves no problem and missed the turning-plane solver bug. On the PR #584 branch the normal mechanics are covered more strongly (`...MotionTest` kinematics + Hessian FD checks, `...ConsistentLinearizationTest`, `...LargeRotationTest` with deformed-position normals). |
| Supporting changes | — | **TAKE if in scope** | `PredictionWithConstraintsTest` stiff-material cases (modulus 1e11, multiplier-row weights in the prediction reference norm — issue #542); `StrategyParameterTest` `Tolerance` pivot-threshold + `MultiplierResidualTolerance`-from-first-LM-constraint cases (issue #544); `tests/README.md` entries; CMake registrations (note `--oversubscribe -n 3` for the parallel Coulomb test, `DEPENDS BehaviourTest` for the two others). |

## 4. Review lessons that must not be lost in the new implementation

1. **Essential DOFs**: friction contributions must be stripped from the
   essential rows/columns in the residual **and** the jacobian (Dirichlet
   touching the contact; this broke parallel runs). Review-2 patch: zero
   the friction jacobian entries where row or column is essential
   (`is_essential`), same in the residual.
2. **Slip reference**: a smooth law measured on the *total* slip
   (`Regularized`) keeps the reference displacement from the start of
   **contact** (not reset each step), else force relaxation and step-count
   dependence; active-set methods measure the slip from the start of the
   time step.
3. **Stick semantics**: lock at the position at the beginning of the time
   step; only DOFs really handled elsewhere are unlocked; re-stick allowed;
   release gated on the solver tolerances.
4. **Rows rebuilt at each resolution** when unilateral rows exist (normals
   may have changed); the multiplier estimate is warm-started across
   rebuilds.
5. **Prediction with `LagrangeMultipliers` + stiff materials**: the
   prediction reference norm must use the multiplier-row weights (#542) —
   relevant because the friction tests use stiff cases.
6. **No-MPI build** must stay green (#544): the 548 branch had missing
   `#ifdef MFEM_USE_MPI` guards in `ConstraintEnforcement::project`,
   `projectTranspose`, `lift`.
7. **Docs**: the frozen-normal statements must be adapted to PR #584 (the
   normal is refreshed at the deformed position at each Newton iteration
   under finite strain); stale "friction is rejected" comments must go.

## 5. Recommended first increment (on top of PR #584)

1. Port the `FrictionModel` grammar + validation (section 2.1) and
   `RigidBodyFrictionModelTest` (adapted to the final method set).
2. Introduce `ContactConstraintBase` + guidelines items 9/10 (section 2.2).
3. Re-implement the friction state + solver integration on Route A
   (sections 2.3, 2.5): stick/slip assignment in the outer loop, slip state
   and tangents refreshed via `refreshConstraintRows`, geometric terms of
   the tangential rows via `accumulateCurvatureHessian`, friction force
   through an `addFrictionContribution`-style hook with the essential-DOF
   stripping (section 4.1). Tangents built on the deformed-position normal.
4. Keep `MultiplierEstimate` (`Lagged`/`NewtonStep`) if `Elimination`
   friction is in scope; re-validate against `refreshMultiplierRows`.
5. Adopt `RigidBodyCoulombFrictionTest` as the acceptance test (per-node
   law checks + independent-solver force references; keep the reversal,
   turning-plane, 3D slip-direction, stiff-material and Dirichlet-side
   cases), plus the selective parts of `RigidBodyFrictionTest` matching the
   retained features.
6. Decide the fate of `Regularized` (approximate, fragile) and
   `FixedMultiplier` (LM-only).

## 6. Extraction map

Everything lives on `origin/547-mechanics-rigid-body-coulomb-friction`:

- parameter parsing: `src/RigidBodyUnilateralContact.cxx` (~lines
  569–645), members/getters in
  `include/MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx`;
- hooks: `include/MFEMMGIS/Constraints/ContactConstraintBase.hxx`,
  `src/ContactConstraintBase.cxx`;
- friction state and laws: `src/RigidBodyUnilateralContact.cxx`
  (`computeSlip`, `initializeFrictionState`, `updateFrictionState`,
  `addFrictionContribution`, `exposesTangentialRows`, `rebuildExposedData`,
  `fillExposedRHS`, `buildRowTangent`);
- solver orchestration: `src/ConstrainedNewtonSolver.cxx`
  (`hasFrictionContacts`, `initializeFrictionStates`,
  `updateFrictionStates`, `setPrescribedMultipliers`,
  `computeFrictionForces`, `updateMultiplierEstimate`) — to re-implement
  on Route A;
- enforcement guard (`FixedMultiplier` rejected outside
  `LagrangeMultipliers`): `src/ConstraintEnforcement.cxx` (~lines 99–114);
- `MultiplierEstimate`: `include/MFEMMGIS/Constraints/AbstractConstraint.hxx`
  (constants + `getMethodMultiplierEstimate`);
- tests: `tests/RigidBodyFrictionModelTest.cxx`,
  `tests/RigidBodyFrictionTest.cxx`, `tests/RigidBodyCoulombFrictionTest.cxx`,
  `tests/EvolvingRigidBodySurfaceTest.cxx`, `tests/CMakeLists.txt`
  (~lines 1288–1420), `tests/README.md`;
- docs: `docs/source/theory_manual/constraint_enforcement.rst` (Friction
  section, lines ~531–665), `docs/source/user_guide/multi_point_constraints.rst`
  (~lines 463–514), `docs/source/user_guide/release_notes/release_notes-1.2.0.rst`,
  `docs/source/commented_examples/basic_tests.rst` (RigidBodyFrictionTest
  example + `img/RigidBodyFrictionScheme.png`),
  `docs/source/developer_guide/guidelines.rst` (items 9 and 10);
- review patches (recoverable from the PR reviews, review 2's is **not** in
  the branch): `gh pr view 548 --json reviews`.
