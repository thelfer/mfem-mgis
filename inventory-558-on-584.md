# Inventory: rebuilding the 558 augmented-Lagrangian friction on top of 584

Status: working note, read-only study. Prepared before any code change, to decide
what can be backported directly (ideas and design first, not code) and what must be
rebuilt, for the "new 558" on top of `584-friction-augmented-lagrangian`.

Branches studied (no checkout, `git show` only):

- **558** = `origin/558-accelerate-convergence-of-augmented-lagrangian-friction`
- **584** = `584-friction-augmented-lagrangian` (current branch, based on PR 584,
  tip `23801dd063`)

## 0. Method

Both branches were read through `git show` / `git log` (never checked out, never
merged). The comparison is grounded in: the two `RigidBodyUnilateralContact`
implementations, the two grammars, the two `ConstrainedNewtonSolver` outer loops,
558's own theory manual and commit messages (the design rationale), and the test
registration. The goal is an accurate inventory, not a patch plan.

## 1. Branch topology

- Merge-base of 584 and 558: `15755b1a4f` ("Make AbstractConstraint a pure virtual
  interface").
- Since that point the two lines developed **in parallel**. `git cherry` (patch
  equivalence) reports 93 commits unique to 558 and 24 shared, but patch-ids
  undercount equivalence when the same change lands in a different context, and it
  is confirmed that part of 558's early work (e.g. `UniformNormalDisplacementConstraint`,
  the multi-point-constraint strategies, `NewtonSolverBase`, the friction grammar and
  `ContactConstraintBase`) is **already in 584**. The unique set should therefore be
  read as: *the friction method portfolio, the nested-AL algorithm, the acceleration
  module, and their tests* — not 93 independent features.
- **584 has, 558 does not:** the PR 584 contact-constraint linearization foundation
  (signed-distance and curvature Hessians, contact normal evaluated at the deformed
  position, the curvature term of the KKT tangent). These are orthogonal to friction
  and must be **preserved** by the rebuild.
- **558 has, 584 does not:** the friction method portfolio (`Regularized`,
  `FrictionForce`, `FixedMultiplier`, `SemiSmoothNewton`, `PrimalDualActiveSet`), the
  nested-AL `AugmentedLagrangian` with adaptive penalties, and the Cast3M /
  code_aster benchmark tests (`Cast3MCoulomb3DTest`, `Cast3MContact3DjeuTest`,
  `CodeAsterSSNV128Test`). The acceleration module was already ported to 584
  (commit `1053f3580e`).

## 2. Inventory of 558

### 2.1 Friction method portfolio (the `Method` key of the `Coulomb` model)

| Method | Algorithm in one line | Status on 558 |
|---|---|---|
| `FrictionForce` (default) | stick by tangential rows; slip = saturated traction `mu*lambda_N` as a lagged nodal force, direction from an under-relaxed blend toward the slip-increment direction; re-stick by an elastic-predictor trial | implemented, tested, 2D + elimination-parallel |
| `FixedMultiplier` | stick rows as above; slip = Dirichlet on the multiplier fixed to the saturated traction (`LagrangeMultipliers` only) | implemented, LM-only |
| `Regularized` | smooth cone `t = -mu*lambda_N*s/sqrt(|s|^2+eps^2)`, differentiated directly by Newton | implemented, tested |
| `SemiSmoothNewton` | exact complementarity (normal map / Fischer-Burmeister), two routes `Eliminated`/`Prescribed` via `TangentialMultiplier` | investigated; branch chatter documented; not a stable production method |
| `PrimalDualActiveSet` | elastic-plastic predictor (`TangentialStiffness`, yields at the Coulomb bound) + primal-dual active-set refinement; re-stick within the loop | implemented, tested (staged hold), 2D LM |
| `AugmentedLagrangian` | nested Uzawa AL (Alart-Curnier / Simo-Laursen), **no constraint rows**, adaptive penalties | implemented; **the rebuild target**, detailed below |

### 2.2 The `AugmentedLagrangian` method (rebuild target), in detail

Source: commit `02a8d9da5d` (method), `583f3d3d6b` (acceleration module),
`9f95558b9f` (UAnderson), and the code in `RUC_558.cxx`
(`addFrictionContribution` ~1776, `updateFrictionState` ~2310).

**Formulation.** Standard nested Uzawa augmented Lagrangian for frictional contact.
The contact reaction is the *elastic predictor of the lagged multipliers*, projected
by a *decoupled return mapping* onto the Coulomb cone, evaluated at the **current**
solution estimate during each internal Newton solve (the multipliers are lagged, the
traction is not):

- normal part: the clamp of the augmented pressure `r_hat_n = lambda_N + eps_n * pen`
  (open when `<= 0`);
- tangential part: the trial traction `r_hat_s = lambda_t + eps_s * du_t` projected
  radially onto the Coulomb disk of radius `mu * r_n` (stick inside, radial return
  onto the boundary outside).

The traction enters the residual with the conjugate sign convention of the KKT system
it replaces, and its **consistent algorithmic tangent** (chained through the
penetration and the tangential slip increment) is added to the Jacobian, so the
internal Newton absorbs the traction/solution feedback. **The tangent is unsymmetric
in the slip regime** (non-associative friction) — this is why the MUMPS test solver
had to switch to unsymmetric mode.

**No constraint rows are exposed.** The resolution is a plain reduced Newton solve
with the reaction as an external load. The normal contact is enforced by the AL clamp,
**not** by an active-set row that is released when tensile. This is the structural
property that removes the release/reactivation cycle.

**Outer Uzawa iteration.** `updateFrictionStates` replaces the lagged multipliers by
the return-mapped traction evaluated at the solution of the last internal solve (same
decoupled return mapping). At the fixed point the multipliers equal the traction and
the gap is exactly closed (AL enforces the normal constraint exactly within the outer
tolerance, unlike a penalty method). The active-set loop stops when the multipliers
stop moving, within `UzawaTolerance` (1e-9 default).

**Adaptive penalties (the `Adaptive` strategy, default).** The contact compliance is
sampled from the reaction differences and the state differences (penetration,
tangential slip increment) across two updates; the penalty is set to the inverse of
the sampled compliance, clamped by the diagonal stiffness estimates
(`row_al_normal_stiffness`, `row_al_tangential_stiffness`, initial fraction 0.01).
Three soundness mechanisms:

1. both sides of each compliance sample are **differences** (the state levels carry
   the driving term of the resolution and would bias the sample);
2. a **sample gate** freezes the adaptation once the row settles (noise differences no
   longer random-walk the parameter into the ceiling);
3. the **tangential sample is gated to sticking rows** (the reaction of a slipping row
   is slaved to the normal force, so its sample measures normal-force leakage per unit
   slip, not the tangential compliance).

The `FixedFactor` strategy of the bibliography fixes the penalties at
`PenaltyFactor * stiffness` (no sampling).

**Lagged stick/slip partition.** The branch is evaluated at the solution of the last
friction-state update and **frozen** during the internal solves, so the internal
Newton sees a smooth traction. The branch switches of the generalized Jacobian are
*not* stabilized against the elastic coupling at the marginal stick/slip front (they
lock the iteration into a period-2); lagging the partition removes them, and at the
fixed point the frozen and the live partitions agree, hence the solution is exact.
**The normal clamp is not frozen** (no candidate row switches open/active at the
front).

**Scope.** Sequential computations only (the contact stiffness estimates are extracted
from the sequential Jacobian diagonal), see issue #552.

### 2.3 State members a rebuild needs (from 558's header)

Per candidate row: `row_al_reactions` (lagged reaction), `row_al_previous_reactions`,
`row_al_previous_penetration`, `row_al_previous_slips` (compliance sampling),
`row_al_frozen_branch` (lagged stick/slip), `row_al_normal_penalty`,
`row_al_tangential_penalty` (adaptive penalties), `row_al_normal_stiffness`,
`row_al_tangential_stiffness` (diagonal estimates / ceilings). Constraint level:
`al_outer_iteration`, `friction_penalty_strategy` (`Adaptive` default), `penalty_factor`,
`friction_acceleration` (`UAnderson` default), `acceleration` (unique_ptr),
`uzawa_tolerance` (1e-9).

### 2.4 Grammar (558's `Coulomb` model)

`FrictionCoefficient` (required, >0), `Method` (optional, default `FrictionForce`),
`Regularization` (>0, for `Regularized`/`PrimalDualActiveSet`), `TangentialMultiplier`
(`Eliminated`/`Prescribed`, `SemiSmoothNewton`), `TangentialStiffness` (>0,
`PrimalDualActiveSet`), `PenaltyStrategy` (`Adaptive`/`FixedFactor`, AL), `PenaltyFactor`
(>0, AL `FixedFactor`), `Acceleration`/`AccelerationTrigger`/`AccelerationPeriod`/
`AccelerationEpsilon`/`AndersonMethodOrder`/`AndersonAlternance`/`UzawaTolerance`
(AL, cross-validated against the method).

### 2.5 Documented limitations — the critical part

1. **The shear-phase stick/slip front is NOT resolved.** Commit `02a8d9da5d` states
   verbatim: *"the stick/slip front of the shear phase is NOT resolved: the internal
   Newton locks into a period-2 which is robust to every penalty and tangent lever
   tested (the full map is recorded in issue #552); the friction active set there
   requires an algebraic (pivot / active-set) resolution, the subject of the
   complementarity program."* This is **the same regime as the deep-shear acceptance
   test on 584** (load exactly at the Coulomb saturation bound). See section 6.
2. **Sequential-only** for the AL method (stiffness estimates from the sequential
   Jacobian diagonal), issue #552.
3. **Slow before acceleration:** at its converging tolerance (1e-10) the 3D Coulomb AL
   variant ran >25 minutes and was dropped from the registered tests
   (commit `342f14a20f`, issue #556); UAnderson brought it to 526 vs 1249 internal
   solves (commit `9f95558b9f`, issue #558).

### 2.6 Tests (detailed inventory)

All friction test files are new on 558 (absent from master). Two cross-cutting facts
first:

- **There is no `AugmentationParameter` on 558.** The AL penalty knobs are
  `PenaltyStrategy` (`Adaptive` default / `FixedFactor`), `PenaltyFactor` (only with
  `FixedFactor`; penalty = factor × the per-row element-stiffness diagonal estimate,
  tangential estimate scaled per channel since `babe6ea412`), the adaptive compliance
  sampling (initial fraction 0.01 of the stiffness estimates), and `UzawaTolerance`
  (1e-9). This differs from 584's single required `AugmentationParameter`.
- **Two-tier suite** (commit `81c55cba77`, issue #556): `make check` runs the standard
  tier (`ctest -E stress`), `make check-all` / `ctest -L stress` the stress tier. At
  the tip exactly one test is labelled stress: `CodeAsterSSNV128Test`.

| CTest name | What it validates | Key references / tolerances |
|---|---|---|
| `RigidBodyFrictionTest` (+P) | the **five lagged rigid methods** (Regularized, FrictionForce, FixedMultiplier, SemiSmoothNewton Eliminated/Prescribed, PrimalDualActiveSet) — **not AL** ("AugmentedLagrangian is checked by the 3D benchmark") | entirely **relational** (no analytical solution): slip ≤ 0.5×frictionless; μ-inversion slip ratio ∈ [1.2, 4.0]; saturation slope ∈ [0.7, 1.3]; tie-slip agreement 1e-8; exact Coulomb-bound excess ≤ 1e-10; Lagged-vs-NewtonStep norm 1e-6; staged-hold PDAS slip stable within 0.15% over 40–80 steps (~0.0097), ~12% coarse-step error at 5 steps |
| `RigidBodyFrictionModelTest` (+P) | **grammar** of the `Coulomb` dict: every key accepted/rejected + cross-validation; 2 behavioural solve-time rejections (FixedMultiplier and SSN-Prescribed under Elimination) | exact error-message fragments asserted; accessors `getPenaltyStrategy/Factor/Acceleration/...` |
| `Cast3MCoulomb3DTest` | **Cast3M `Coulomb3D`** benchmark (3D block, press then shear into partial sliding), E=1e1, ν=0.32, mu=0.2, 17×17×17 hex grid, method via `--friction-method` (default Regularized eps=1e-3) | **Cast3M-style invariants, not hardcoded forces**: pressure ≥ −1e-10; normalised Coulomb-bound excess ≤ 1e-2 (Cast3M PRECISION=2e-5); no penetration ≥ −1e-8; sliding > 1e-2. Cast3M reactions (FX=−10.5788, FY=−2.2881e-4, FZ=53.0177, normal reactions ∈ [0.0104, 0.2959], criterion within 3.2e-6) are recorded from `castem24` but **not asserted** |
| `Cast3MContact3DjeuTest` | **Cast3M `Contact3Djeu`** frictionless baseline (cube, initial gap 1e-3) | **analytical** uniaxial compression field σ_zz=−0.1; relative displacement error ≤ 1e-4 |
| `CodeAsterSSNV128Test` | **code_aster `SSNV128A`** plate with friction, mu=1.0, default PrimalDualActiveSet — the **only stress-tier** test | **hardcoded** code_aster `DX` for 5 bottom nodes (2.86e-5, 2.72e-5, 2.28e-5, 1.98e-5, 1.5e-5) at code_aster's own **5% tolerance** |
| `RigidBodyUnilateralContactTest` (+LM, +P) | frictionless baseline (rigid punch), shared constraint/strategy/pressure machinery | analytical punch solution; L2 error ≤ 1e-8·ref + 1e-14; pressure sign checks |

**AL convergence validation** (the rebuild's acceptance model): the AL variant of
Coulomb3D needs Newton `RelativeTolerance = 1e-10` (it "does not converge at 1e-5";
method-dependent tolerance since `0be0aae3ba`) + the Uzawa loop on `UzawaTolerance`
(1e-9). Evidence of convergence is the **solve count** in commit `9f95558b9f` (1249 →
526 internal solves with UAnderson, identical physics), **not** an asserted counter.
The AL benchmark variant is deliberately **unregistered** for runtime (>25 min at
registration, `342f14a20f`); "once accelerated it can join the stress tier."

**Documented 3D failures** (Coulomb3D header, issues #549/#552): the rigid methods do
*not* converge on this 3D benchmark — `FrictionForce` settles into a **period-2
oscillation** and the `PrimalDualActiveSet` active set does not stabilise, both failing
at the **first-contact step**; the frictionless resolution of the same problem converges
cleanly. This is the same family of marginal-front instabilities as the shear-front
period-2 of section 2.5.

**Acceleration defaults** (for the rebuilt outer loop): UAnderson `Nmax = 4` (method
order), `alMax = 2` (alternance); CrossSecant trigger 2, epsilon 1.0; `AccelerationEpsilon`
1 everywhere. Factory accepts the 11 algorithms + `None`.

## 3. Inventory of 584 (current state)

### 3.1 Foundation (from PR 584 — must be preserved)

Contact-constraint linearization: signed-distance and curvature Hessians, contact
normal evaluated at the deformed position of the nodes, curvature term of the KKT
tangent, the active-set machinery (`updateActiveSet`, `releaseTensileRows`,
`rebuildExposedData`), the elimination and Lagrange-multiplier enforcement strategies,
`ContactConstraintBase`.

### 3.2 My `AugmentedLagrangian` (current, commits `e9a0d6abbe`..`1053f3580e`)

- **Normal contact: active-set rows.** Exposed rows enforce `gap = 0` as an equality
  (elimination or LM); a row is released when its normal multiplier goes tensile
  (`releaseTensileRows`) and re-exposed when it penetrates (`updateActiveSet`). This
  is the discrete in/out decision that cycles at the marginal node.
- **Friction: tangential AL on the semi-multiplier `Lambda`.** Slip `s = P^tau (u -
  u_ref)`; augmented semi-multiplier `h = Lambda + rho_bar * s`; return map
  `Lambda <- Proj_{B(0,1)}(h)`; friction residual `+mu P [S_f h + (1 - S_f) tau]`.
  The stick/slip state `S_f` is **frozen per internal solve** (decided at the
  active-set iterations); the slipping-node force uses the **frozen slip direction
  `tau`** (constant load, zero tangent; in 2D the saturated direction provably does
  not depend on `u`). `Lambda` is kept across release/reactivation within a time
  step.
- **Penalty: fixed `AugmentationParameter`** (`rho_bar`, >0, required), not adaptive.
- **Tangent: symmetric / zero slip tangent** (frozen `tau`), so no unsymmetric-solver
  requirement.
- **Route-A** consistent linearization (friction tangent reduced through
  `addToReducedJacobian` / `reducedJacobianParallel`), essential-DOF stripping.
- **Parallel: supported** (the P tests pass).

### 3.3 Acceleration (ported from 558, commit `1053f3580e`)

The generic acceleration module (`AccelerationAlgorithm` + factory, `UAnderson`
default and 11 others) is ported verbatim and wired into the outer `Lambda`
fixed-point loop in `updateFrictionState`. Grammar keys: `Acceleration`,
`AndersonMethodOrder`, `AndersonAlternance`, `AccelerationTrigger`,
`AccelerationPeriod`, `AccelerationEpsilon`, `UzawaTolerance`.

### 3.4 Grammar (584's `Coulomb` model)

`FrictionCoefficient` (required, >0), `Method` (optional, only
`AugmentedLagrangian` valid), `AugmentationParameter` (required by the law, >0), plus
the acceleration keys above. Absent `FrictionModel` => frictionless.

### 3.5 Tests

- `RigidBodyFrictionModelTest` — registered, passes (sequential + P).
- `RigidBodyCoulombFrictionTest` — written, compiles, **registration disabled**
  (deep-shear cycling note in `tests/CMakeLists.txt`).

### 3.6 Current limitation

The deep-shear acceptance case cycles: with the acceleration active the semi-
multipliers converge (`moved = 0`), but the **contact active set cycles** (a marginal
shear-edge node alternately released and reactivated, exposed rows 8/9/8/9). See
`progress-friction-impl.md` section 9.

## 4. Structural comparison: my formulation (584) vs 558's AL

| Aspect | 584 (current) | 558 `AugmentedLagrangian` |
|---|---|---|
| Normal contact | **active-set rows** (exact `gap = 0`, released when tensile) | **force-based AL clamp** (no rows; `r_hat_n = lambda_N + eps_n pen`, open when <=0) |
| Friction law | tangential AL on `Lambda`, frozen `S_f`, **frozen `tau`** | reaction-based AL (normal + tangential), **lagged branch**, consistent return map |
| Slip tangent | symmetric / zero (frozen `tau` => constant load) | **unsymmetric in slip** (needs unsymmetric linear solver) |
| Penalty | fixed `AugmentationParameter` (`rho_bar`) | **adaptive** (compliance sampling) or `FixedFactor` |
| Outer iteration | active-set loop (force-based `moved`) + `Lambda` fixed point | the active-set loop **is** the Uzawa iteration (reaction `moved` vs `UzawaTolerance`) |
| Parallel | supported (P tests pass) | **sequential-only** (issue #552) |
| Cycling mode | contact active-set release/reactivation | documented period-2 at the **shear-phase stick/slip front** (issue #552) |

The two are genuinely different AL formulations. 584 keeps the normal contact exact
(row equality) and accelerates only the tangential semi-multiplier; 558 makes **both**
normal and tangential force-based AL and resolves them in one nested Uzawa.

## 5. What can be backported directly (ideas / design first, not code)

1. **Force-based normal contact (no rows).** The single most important idea: enforce
   the normal contact by the AL clamp `max(0, lambda_N + eps_n pen)` as an external
   load, not by an active-set row. This removes the release/reactivation degree of
   freedom that cycles on 584. (558 `addFrictionContribution` ~1776, the `r_hat_n > 0`
   clamp.)
2. **Decoupled return mapping + consistent algorithmic tangent.** Normal clamp then
   tangential radial return, with the tangent chained through the penetration and the
   slip increment. Decide whether to adopt the unsymmetric tangent (558) or keep a
   frozen-direction symmetric tangent (584's simplification).
3. **Adaptive penalty (compliance sampling)** with the three soundness mechanisms
   (both-sides-differences, settle-gating, stick-only tangential sample). Or start
   with `FixedFactor` and add adaptivity later.
4. **Lagged stick/slip partition** — 584 already does this (frozen `S_f`); 558 confirms
   the design and adds that the *normal clamp is not frozen*.
5. **Outer Uzawa convergence on `UzawaTolerance`** (reaction motion), merging the
   normal and tangential updates into one fixed point accelerated by UAnderson
   (already ported).
6. **Test methodology:** the Cast3M / code_aster benchmarks (`Coulomb3D`,
   `Contact3Djeu`, `SSNV128A`) as independent validation cases, and the two-tier
   (standard / stress) suite structure.
7. **Grammar cross-validation** of the AL keys against the selected method (already
   partly ported).

## 6. Key risk and finding — expectation setting

**558's own AL method documents, verbatim, that the shear-phase stick/slip front is
NOT resolved** (period-2, robust to every penalty and tangent lever tested; requires
an algebraic / pivot / active-set resolution — "the subject of the complementarity
program", issue #552). The 584 deep-shear acceptance test lives in **exactly that
regime** (load exactly at the Coulomb saturation bound, marginal shear-edge node).

Implications for the rebuild plan:

- Rebuilding 558's nested AL on 584 **will remove the diagnosed mechanism** (the
  contact-active-set release/reactivation cycle), because 558 exposes no rows.
- **But it may not make the deep-shear test converge**, because 558's authors
  documented a *different* period-2 (the internal Newton locking at the shear-phase
  stick/slip front) in the same regime. Whether the 584 test hits it under the rebuilt
  AL is an **empirical question** — the geometry (2D edge node) and the formulation
  details differ from 558's 3D Coulomb3D shear phase.
- Therefore the rebuild should be scoped as: *adopt the sound nested-AL foundation
  (which fixes the row-cycle and aligns with the bibliography), then measure the
  deep-shear case*. If it still cycles, the honest conclusion is that the exact-
  saturation marginal front needs the algebraic resolution 558 deferred — a separate,
  larger piece of work — and the acceptance test should be limited to the load paths
  the AL resolves (press, marginal first contact), exactly as 558 did.

This does **not** argue against Option 2: the nested AL is still the right foundation
(standards-aligned, removes the row-cycle, resolves press/first-contact). It only
corrects the expectation that it will automatically pass the deep-shear case.

## 7. Proposed rebuild plan (high level, for the "new 558" on 584)

Incremental, each step keeps the suite green and is validated before the next:

1. **Preserve the 584 foundation** (contact linearization, active-set machinery for
   the frictionless path). Keep the two behaviours initially: active-set normal contact
   for frictionless, nested AL for friction (the user's decision in this discussion).
2. **Force-based normal contact for the friction path.** Add the per-row AL reaction
   state (`row_al_reactions`, penalties, stiffness estimates); in `addFrictionContribution`
   (friction path) apply the clamped AL traction as an external load over all candidate
   rows; bypass `releaseTensileRows`/`updateActiveSet` on the friction path.
3. **Decoupled return mapping + tangent.** Implement the normal clamp + tangential
   radial return with the consistent tangent; decide frozen-direction (symmetric) vs
   full consistent (unsymmetric) tangent. If unsymmetric, check the linear-solver
   requirement (MUMPS unsymmetric mode) against the 584 test solvers.
4. **Outer Uzawa merge.** Merge the normal `lambda_N` update with the tangential
   `Lambda` update into one fixed point, converged on `UzawaTolerance`, accelerated by
   the already-ported UAnderson.
5. **Adaptive penalty.** Add the compliance sampling (or start with `FixedFactor` and
   add `Adaptive` after the fixed-penalty version converges).
6. **Parallel.** 558's AL is sequential-only; decide whether to keep the 584 AL
   sequential-only or to extend the stiffness sampling to parallel (the 584 frictionless
   path is parallel; a friction-only sequential restriction would be a regression to
   document).
7. **Validate.** Re-enable `RigidBodyCoulombFrictionTest`; measure the deep-shear case
   (section 6). Port the Cast3M / code_aster benchmarks as independent validation.
   Compare the two behaviours (active-set vs AL) on the existing tests, as the user
   proposed, then decide which to keep as the default.

Open decisions to settle before coding:

- (D1) frozen-direction symmetric tangent (584-style) vs full consistent unsymmetric
  tangent (558-style)?
- (D2) fixed `AugmentationParameter` first, or adaptive penalty from the start?
- (D3) AL sequential-only (558) or extend to parallel (584 has parallel frictionless)?
- (D4) which branch carries the result: rebuild on `584-friction-augmented-lagrangian`
  (this branch), or a fresh branch off 584 / off 558 once the inventory is settled?