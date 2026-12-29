# Progress — Issue 582: Consistent linearization of the contact constraint for the analytic rigid bodies

> Restart note for GitHub issue **#582** (`Linearize the contact constraint
> consistently for the analytic rigid bodies`), on branch
> `582-mechanics-consistent-linearization-contact-constraint`.
>
> **Current state (2026-12-25).** The branch was re-based on the current
> `origin/master` (`ca12e3c620`, which includes PR #583, the constraint row
> norm check): the re-base is clean and the full suite passes, **236/236**
> (235 + the new `SmallMeshConstraintTest` of master). The branch carries,
> in order (the progress-notes commits are not listed):
> - `0246d90ebc` — Phase 1 / contribution 1: the contact normal is evaluated
>   at the deformed position of the nodes and refreshed at each active-set
>   iteration (finite-strain hypothesis). Full suite 229/229.
> - `9ce5c61704` — Phase 2: `distanceHessian` interface on the rigid bodies +
>   circle/sphere closed-form Hessian `(I - n ⊗ n) / ρ`, verified by finite
>   difference in `RigidBodyUnilateralContactMotionTest`.
> - `f14a68b222` — Phase 2: `RigidBodyHandle` dispatch for `distanceHessian`.
> - `88e905c9d5` — progress and design notes.
> - `b2d776a3e6` — Phase 2 / contribution 2: the KKT plumbing of the curvature
>   term (`accumulateCurvatureHessian` hook on the constraints, assembled into
>   the (1, 1) block of the coupled system, sequential + parallel) + the
>   circle/sphere contribution + `RigidBodyUnilateralContactCurvatureTest`
>   (sequential, LM, P, LMP variants). Full suite 233/233.
> - `c945e99ec5` — Phase 2 fast follow: the signed-distance Hessian of the
>   ellipse/ellipsoid (parallel-surface shape operator, checked by finite
>   differences of the normal in the kinematics test). Full suite 233/233.
> - `4df92b1dfc` — Phase 3: the large-rotation test (`RigidBodyUnilateralContact
>   LargeRotationTest`, sequential + LM variants): a rotating, descending
>   elliptical indenter. Full suite 235/235.
> - `0c172f765d` — **Route A**: the multiplier constraint rows are
>   refreshed at the current estimate at each Newton iteration
>   (`AbstractConstraint::refreshConstraintRows` +
>   `ConstraintEnforcement::refreshMultiplierRows` +
>   `ConstrainedNewtonSolver::refreshConstraintRows`): the residual
>   driven to zero is the residual of the continuous constraint, so the
>   assembled tangent, curvature term included, is its exact tangent and
>   the Newton iteration on the coupled system converges quadratically
>   again. The large-rotation test absorbs it: cap restored to 10, coarse
>   and fine agree to 1.3e-15 (8.6e-10 before), plus a perturbed-estimate
>   check of the refresh contract. Full suite 235/235.
>
>   **Review flag — inner Newton convergence: RESOLVED by Route A.** The
>   consistent curvature term had made the inner Newton iteration converge
>   linearly (ratio ~ 0.15 in the aggressive transients, 0.005–0.245 in the
>   circle case) instead of quadratically: the rows were rebuilt only at
>   the active-set iterations, so within a solve the residual was the
>   augmented residual of the linearized (affine) rows, whose tangent does
>   not contain the term — a staggered iteration. Control: ActiveSetTestLM
>   (term not assembled) converged quadratically in 2 iterations — the term
>   was the cause; the effect was body-independent (the circle case was at
>   the edge of a cap of 10; a sphere/circle spinning about its centre is
>   axisymmetric and produces no normal rotation, so aggressive circle/sphere
>   transients would need a tangential slide). Route A makes the residual
>   monolithic: the rows are refreshed at each Newton iteration, the term
>   belongs to the residual tangent and quadratic convergence is restored
>   (large-rotation cap back to 10; coarse/fine agreement 1.3e-15). The
>   active-set outer loop is unchanged (membership decisions, tensile
>   release). Notes: the curvature weight remains the plain multiplier
>   `lambda` (root-consistent: the exact augmented weight `lambda + W f`
>   differs by `W f ~ 1e-6 << lambda ~ 0.3` and vanishes at the root); the
>   per-iteration enforcement sync (row re-copy, `d~`, lifted rows) costs a
>   few seconds over the LM test suite — a dirty flag on the refresh would
>   remove it when no constraint geometry changed (e.g. small strain).
>
> **Next step:** the issue work is complete — contributions 1 and 2, the KKT
> plumbing, the circle/sphere and ellipse/ellipsoid Hessians (line/plane are
> zero by default, general bodies quasi-Newton), Route A (monolithic
> residual, quadratic convergence) and the three phases of tests are landed;
> full suite 235/235. What remains is the maintainer review, and the
> optional items: the ellipse-indentation end-to-end through the KKT
> plumbing (the path is body-independent and covered by the circle; the
> bodies are only exercised at `d = 0` in contact, where the parallel-surface
> factor reduces to `kappa`), a dirty flag on the row refresh to skip the
> enforcement sync when no geometry changed, and the friction roadmap item —
> Route A is the prerequisite discussed with the maintainer: a future
> friction constraint will plug into `refreshConstraintRows` and
> `accumulateCurvatureHessian` the same way the contact does.
> The firm quasi-Newton requirement is met: the curvature term is strictly
> optional — the hook is a no-op for bodies without curvature, under the small
> strain hypothesis, and for every constraint but `RigidBodyUnilateralContact`,
> so bodies without curvature keep the deformed-position normal refresh
> (contribution 1).
>
> Build/test commands: section 8. **Use at most 8 cores (`-j8`).** Rebuild the
> library *and* `make build-tests` before running tests (stale test binaries
> mask library changes).

## 1. Goal (from the issue)

`RigidBodyUnilateralContact` enforces non-penetration by an active-set method.
The contact normal `n_r,i` currently follows the rigid-body motion (PR #581,
commit `02b624e1a0`) but is evaluated at the **reference** position of the node
and is **constant during the resolution**. The linearization is therefore
semi-implicit. The issue asks for the **consistent linearization** of the
active contact constraint for the analytic rigid bodies, via two contributions:

1. **Normal at the deformed position** — evaluate the normal at `x_i + u_i`
   at the active-set iteration where the displacement estimate is available
   (`updateActiveSet` receives `u`), so the constraint direction follows the
   actual contact point.
2. **Curvature term of the KKT tangent** — assemble the linearization of the
   constraint gradient w.r.t. the displacement (the surface curvature weighted
   by the multiplier) so the Newton iteration on the coupled system is
   consistent.

Per-body facts stated in the issue:

- `LineRigidBody2D`, `PlaneRigidBody3D`: normal constant in space, zero
  curvature → consistent linearization reduces to the current scheme (these are
  the regression reference cases).
- `CircleRigidBody2D`, `SphereRigidBody3D`: normal at the deformed position is
  the radial direction; Hessian of the signed distance on the surface is
  `(I - n ⊗ n) / R`.
- `EllipseRigidBody2D`, `EllipsoidRigidBody3D`: normal and principal curvatures
  available in closed form.
- General bodies (`GeneralRigidBody2D/3D`, implicit surface): contribution 1 is
  possible via the existing `normal(x, t)` interface, but their curvature is
  **not** available; contribution 2 would require extending the rigid-body
  interface. **Decision point** — this issue is scoped to the analytic bodies.

## 2. Environment / setup state (DONE)

- Repo: `/DISK2/tmp/mfem-mgis`, git repo.
- Base branch used: `fix/constraint-handling-audit` (HEAD `02b624e1a0`, which
  contains PR #581, the prerequisite for #582). PR #581 is part of open PR
  #580 (audit2 fixes) and is **not** merged to `master` yet.
- **Created feature branch:** `582-mechanics-consistent-linearization-contact-constraint`
  (branched off `fix/constraint-handling-audit`).
- Untracked files present (not part of the work): `AGENTS.md`, `build/`,
  `docs/build/`, `install/`.
- Build dir `build/` is configured (Release, `/usr/bin/c++`, MFEM/TFEL/MGIS
  from `/home/th202608/codes/...`). 32 cores available.
- **Build verified:** `make MFEMMGIS -j32` and `make build-tests -j32` succeed.
- **Baseline verified:** `ctest -R RigidBody` → **18/18 passed** (includes
  `RigidBodyUnilateralContactTest`, `...ActiveSetTest`, `...MotionTest`,
  `...HertzTest`, `...HertzTest3D`, `RigidBodyFactoryTest`, plus `P`/`LM`
  variants). Total ~69 s.

## 3. Key code map

### Constraint

- `include/MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx`
- `src/RigidBodyUnilateralContact.cxx` (~1397 lines)
  - `buildCandidateRows` (line ~879): builds the normal rows at the **initial
    time** at the reference position; sets `row_sigmas`, `row_scales`.
  - `refreshContactNormals` (line ~1002): re-evaluates normals at the reference
    position at `current_time` (finite-strain hypothesis), called from
    `updateConstraintValue`.
  - `computeRowGaps` (line ~1064): scaled gap `-h_i sigma_i d(x_i, t)`.
  - `updateConstraintValue` (line ~1095): refreshes normals (finite strain),
    recomputes gaps.
  - `updateActiveSet` (line ~1154): **receives `u`**; computes
    `gap_work = candidate_matrix * u`, distances at the deformed position
    `x_i + u_i`, updates the active set and `row_gaps`; rebuilds exposed data.
    ← **contribution 1 goes here.**
  - `releaseTensileRows` (line ~1286), `rebuildExposedData` (line ~1314),
    `revert` (line ~1342), `update` (line ~1358), `fillExposedRHS` (line ~1362).

### Rigid bodies

- Abstract interfaces: `AbstractRigidBody2D.hxx`, `AbstractRigidBody3D.hxx`
  provide `distance(x, t)`, `normal(x, t)`, `velocity(x, t)`, `hasMotion()`,
  `addMotion()`, `motionVersion()`. **No curvature method yet** ← contribution 2
  needs one (analytic bodies only).
- Type-erased handle: `RigidBodyHandle.hxx` (dispatches 2D/3D by overload).
- Analytic bodies (all in `include|src/.../Constraints/RigidBody/`):
  - `LineRigidBody2D`, `PlaneRigidBody3D` (flat, zero curvature)
  - `CircleRigidBody2D`, `SphereRigidBody3D` (radial normal; Hessian `(I-n⊗n)/R`)
  - `EllipseRigidBody2D`, `EllipsoidRigidBody3D` (closest-point iterative solve;
    `ClosestPointOnEllipsoid.hxx`)
  - `GeneralRigidBody2D`, `GeneralRigidBody3D` (implicit surface)
- Motions: `RigidBodyMotion2D.hxx` / `RigidBodyMotion3D.hxx`
  (`toLocal`, `toGlobal`, `orientation(t)`, `velocity`).

### Solver / enforcement (where the KKT tangent is assembled)

- `src/ConstrainedNewtonSolver.cxx` (~1169 lines)
  - `solveConstrainedProblem` (line ~504): the active-set loop; calls
    `releaseTensileRows` then `updateActiveSet(ctx, x)` per constraint, then
    `buildConstraintData` if changed.
  - `computeResidual` (line ~793): augmented residual
    `r + M^T (lambda + W (M u - d_M))`.
  - `computeNewtonCorrection` (line ~866): solves the coupled KKT system
    (sequential `assembleCoupledSystem`, parallel
    `assembleCoupledSystemParallel`).
- `src/ConstraintEnforcement.cxx` (~2185 lines)
  - `assembleCoupledSystem` (line **2128**): (1,1) block `T^T J T + B^T W B`,
    off-diagonal `B^T S` / `S B`, (2,2) block 0. ← **curvature term would be
    added to the (1,1) block.**
  - `assembleCoupledSystemParallel`, `build`, `reducedJacobian`, etc.
- `include/MFEMMGIS/Constraints/ConstraintEnforcement.hxx`

### Tests

- `tests/RigidBodyUnilateralContactTest.cxx`, `...ActiveSetTest.cxx`,
  `...MotionTest.cxx`, `...HertzTest.cxx`, `...HertzTest3D.cxx`,
  `RigidBodyFactoryTest.cxx`. TFEL framework; reference files in
  `tests/references/`. Parallel tests prefixed `P`; LM variants `LM`.

### Docs

- Theory: `docs/source/theory_manual/constraint_enforcement.rst` (active set,
  KKT conditions, prediction). Guidelines:
  `docs/source/developer_guide/guidelines.rst`.

## 4. Formulation worked out

Row of the active set (node `i`, boundary scale `h_i`, `sigma_i = -1` for an
analytic body with outward normal):

```
n_r,i = sigma_i * n(x_i, t_n) / |n(x_i, t_n)|        (contact normal)
g_i(t, u_i) = n_r,i . u_i - sigma_i d(x_i + u_i, t)   (gap)
row:  h_i n_r,i . u_i = h_i g_i(t, u_i)
```

Row residual (the normal cancels):

```
c_i(u) = h_i n_r,i . u_i - h_i g_i(t, u_i) = h_i sigma_i d(x_i + u_i, t)
```

Exact Jacobian and Hessian of the row residual:

```
dc_i/du_i  = h_i sigma_i n(x_i + u_i, t)          (contribution 1)
d2c_i/du_i = h_i sigma_i Hess d(x_i + u_i, t)     (contribution 2, curvature)
```

For a circle/sphere of radius `R`: `Hess d = (I - n ⊗ n) / R` on the surface.
The curvature contribution to the KKT (1,1) block is `Σ_i lambda_i d2c_i/du_i`
(the surface curvature weighted by the multiplier), evaluated at the current
multiplier estimate.

Fixed point of the active-set iteration is `d(x_i + u_i, t) = 0` (node on the
surface), **independent of the normal direction** → contribution 1 preserves
the fixed point. The gap error `max |d|` over active rows is also independent
of the normal → monotonicity preserved.

## 5. Design decisions / open questions

- **Contribution 1 — where the deformed normal enters.** Chosen direction:
  rebuild the candidate rows with the normal at `x_i + u_i` inside
  `updateActiveSet` (finite-strain hypothesis only; small strain keeps the
  frozen normal). This changes `candidate_matrix`, so `isConstraintDataUpToDate`
  (entry-by-entry compare in `ConstrainedNewtonSolver`) will report a change and
  `buildConstraintData` rebuilds the enforcement data — this is the desired
  behavior. Watch: multiplier warm-start keys on (constraint, columns); a large
  normal change could lose warm start (acceptable). The active-set "changed"
  flag currently tracks only active-set changes, not normal changes — need to
  decide whether normal refresh must also drive re-solve.
- **Contribution 2 — curvature.** Requires a new rigid-body interface method
  (Hessian of the signed distance, or principal curvatures), implemented for
  the analytic bodies. Then assemble `Σ_i lambda_i d2c_i` into the (1,1) block
  of `assembleCoupledSystem` (and the parallel variant). **Decision point** on
  the interface shape (second derivative of the implicit surface vs. a
  curvature method); issue is scoped to analytic bodies.
- **Time discretization** kept as is: body configuration at `current_time` (end
  of time step); small-sliding linearization within the step.
- **Prediction** and the `Elimination` / `LagrangeMultipliers` strategies must
  remain consistent.

## 6. Plan (phased)

- **Phase 1 — contribution 1 (deformed-position normal).** Modify
  `RigidBodyUnilateralContact::updateActiveSet` to re-evaluate the normal rows
  at `x_i + u_i` under the finite-strain hypothesis. Works for all bodies via
  `normal(x, t)`. Keep small-strain behavior unchanged. Add/adjust tests.
- **Phase 2 — contribution 2 (curvature term).** Extend the rigid-body
  interface with a curvature/Hessian method for the analytic bodies; implement
  for circle/sphere and ellipse/ellipsoid; assemble the curvature term in the
  KKT tangent (sequential + parallel).
- **Phase 3 — tests.** Large-displacement / large-rotation contact case
  (rotating or sliding punch) against a fine-step or analytical reference;
  plane and line cases as regression checks (results must not change).

## 7. Status

- [x] Read issue, explored codebase, mapped the formulation.
- [x] Created feature branch `582-mechanics-consistent-linearization-contact-constraint`.
- [x] Verified build (`MFEMMGIS`, `build-tests`) and baseline (18/18 RigidBody
      tests pass) — on the old base.
- [x] Phase 1: deformed-position normal (`0246d90ebc` + verification test).
- [x] Phase 2: curvature term + interface extension (`9ce5c61704`,
      `f14a68b222`, `b2d776a3e6`, `c945e99ec5`): circle/sphere and
      ellipse/ellipsoid Hessians, handle dispatch, KKT plumbing,
      verification tests.
- [x] Phase 3: large-rotation test (`RigidBodyUnilateralContactLargeRotation
      Test`, sequential + LM): rotating, descending elliptical indenter;
      mechanism check (row alignment at the deformed position, guards on the
      normal and configuration rotation) + coarse/fine path independence.
      The flat-punch regression cases are the MotionTest/HertzTest analytical
      solutions, untouched (full suite 235/235).

### 2026-12-25 — restart

- The local branch was re-based on top of `origin/master` (`a0663d2ea2`,
  merge of PR #542), which **includes PR #581 merged** (via #580's branch
  `fix/constraint-handling-audit`, merge commit `476fe18798`). The prerequisite
  is now in master; the old base note in section 2 is obsolete.
- The remote `origin/582-...` branch is 15 commits behind (old base); no
  implementation commits exist yet — phases 1-3 still not started.
- Constraint: **use at most 8 cores** (`-j8`).
- Rebuilt lib + tests on the new base (`-j8`); re-verified the RigidBody
  baseline: **18/18 pass** (~81 s). Code map in section 3 still accurate (line
  numbers unchanged).
- Phase 1 design decision (resolved): the deformed-position normal is rebuilt
  inside `updateActiveSet` (finite-strain branch only). The fixed point
  (`d(x_i+u_i,t)=0`) and the gap-error monotonicity are independent of the
  normal, so the active-set convergence criterion is unchanged; the rebuilt
  normal must nonetheless reach the enforcement data, so a normal change drives
  a re-solve. Fixed point of the normal iteration is detected by comparing the
  rebuilt normal with the previous one within a tolerance (exact comparison
  would never settle, since `u` keeps changing at the round-off level). For
  plane/line the deformed normal equals the reference normal, so the comparison
  reports no change and those results are untouched.
- Next: implement Phase 1 in `RigidBodyUnilateralContact`, rebuild, run the
  RigidBody tests, then Phase 2 (curvature) and Phase 3 (tests).

### Phase 1 — DONE (deformed-position normal)

- `RigidBodyUnilateralContact::updateActiveSet` (finite-strain branch only)
  now evaluates the contact normal at the deformed position `x_i + u_i`,
  rebuilds `candidate_matrix` with it, recomputes `gap_work`/`row_gaps` and
  keeps `row_normals` in sync (new member, also set by `buildCandidateRows`
  and `refreshContactNormals`).
- The normal refresh drives a re-solve: `changed` now also tracks whether the
  normal has settled, with a fixed-point + stagnation test mirroring the gap
  logic (new member `previous_normal_change`, reset in `updateConstraintValue`).
  Tolerance: `max(gap_tolerance*umax, stagnation_position_tolerance*maxpos)`,
  stagnation at `stagnation_tolerance*umax`.
- Small-strain branch untouched (frozen normal, gap at reference position).
- Verified: lib + tests build clean (`-j8`); **23/23** RigidBody +
  ConstraintNonRegression tests pass. Temporary instrumentation confirmed:
  line punch (flat) → `normal_change = 0` (no-op, the regression reference
  case); circle (curved) → `normal_change` decays geometrically
  (`2e-3 → 5e-4 → 2e-5 → 4e-8 → 9e-11 settled`), ~5-6 active-set iterations
  per step, converges. Instrumentation removed afterwards.
- Class `\warning` documentation updated (the old text claimed the normal is
  never evaluated at the deformed position, which is no longer true under
  finite strain).

### Phase 1 verification test — DONE

- New test `tests/RigidBodyUnilateralContactConsistentLinearizationTest.cxx`
  (registered in `tests/CMakeLists.txt`, sequential only). A circle indents
  the top boundary of the square under finite strain; the indentation is run
  with a fine (16 steps) and a coarse (1 step) discretization.
- Two checks:
  1. **mechanism** (the discriminator): every candidate row must be aligned
     with the indenter normal at the *deformed* position of the node. The
     reference node positions are recovered by projecting the coordinate
     functions onto the Fespace (Hertz-test technique); the expected normals
     are recomputed independently from a rebuilt `CircleRigidBody2D`. Tolerance
     1e-8 on `|1 - |row·n_def||`. A guard checks the deformed and reference
     normals actually differ (rotation > 1e-7), so the check is not vacuous.
  2. **path independence** (sanity): the coarse and fine solutions agree
     (Linf rel. 6.5e-10).
- Important finding: a pure coarse-vs-fine comparison is NOT a discriminator —
  the active-set fixed point (nodes-on-surface) is normal-independent, so
  coarse and fine agree with the frozen normal too (verified by temporarily
  reverting the refresh: the difference stayed ~1e-12). The deformed normal
  changes the *row directions / path*, not the converged fixed point. Hence
  the mechanism check is the real verification.
- For a vertically indenting circle the contact-node displacements are mostly
  radial, so the deformed-vs-reference normal rotation is small (2.9e-5); the
  1e-8 alignment tolerance still cleanly separates the deformed from the
  reference normal (a frozen-normal regression would show deviation ~2.9e-5).
- Result: test passes; **45/45** RigidBody/Constraint/LagrangeMultipliers/
  Fracture/Prediction tests pass (~95 s). Full suite: **229/229** pass
  (~152 s). Phase 1 committed as a verified increment.
- Note: the issue also asks for a large-rotation/slide case where the
  consistent linearization visibly converges to a reference while the frozen
  scheme drifts. Building such a case (tangential contact motion) is non-trivial
  and is left to Phase 3; the mechanism check above is the landing verification.

### Phase 2 — design exploration (curvature term of the KKT tangent)

Goal (issue contribution 2): add `Σ_i λ_i ∇²c_i` to the (1,1) block of the
coupled KKT system, where `c_i(u) = h_i σ_i d(x_i + u_i, t)` is the active-row
residual, so `∇²c_i = h_i σ_i Hess d(x_i + u_i, t)` (the surface curvature
weighted by the multiplier). Contribution 1 made the (2,1)/(1,2) blocks exact
(deformed normal); contribution 2 makes the Newton iteration on the coupled
system consistent.

Bodies surveyed (all under `src/Constraints/RigidBody/`):
- `CircleRigidBody2D` / `SphereRigidBody3D`: `d = |x_l - c| - R`, normal radial.
  `Hess d = (I - n ⊗ n) / ρ` with `ρ = |x_l - c|` (= R on the surface). Under a
  rigid motion the global Hessian is `Q (I - n_l ⊗ n_l) Q^T / ρ = (I - n ⊗ n)/ρ`
  with `n` the global normal (the existing `normal(x, t)`).
- `LineRigidBody2D` / `PlaneRigidBody3D`: flat, `Hess d = 0`.
- `EllipseRigidBody2D` / `EllipsoidRigidBody3D`: closest point via bisection on
  `s` (`ClosestPointOnEllipsoid.hxx`); normal in the principal frame is
  `q_i / a_i²` normalized. The Hessian of `d` requires differentiating the
  closest-point map — available in closed form but the most involved case.
- `GeneralRigidBody2D/3D`: implicit surface (only `f`, `df_dx`, … provided);
  curvature NOT available (issue scopes contribution 2 to the analytic bodies).

Planned interface: a virtual method on `AbstractRigidBody2D/3D` (+ handle)
returning the Hessian of the signed distance at `x` for time `t` (a
`tmatrix<N,N,real>`), with a documented "unavailable" signal for the general
bodies (flat bodies return zero). The exact shape (raw Hessian vs. principal
curvatures vs. `std::optional`) is an open decision.

Planned plumbing (the invasive part): the (1,1) block is assembled in
`ConstraintEnforcement::assembleCoupledSystem` / `...Parallel` as `T^T J T +
B^T W B` (W = conditioning weight, NOT the multiplier). The curvature term
needs the current multipliers `λ_i` (held by `ConstraintEnforcement`) and the
constraint's `∇²c_i`, reduced by the lifting `T^T (…) T`. So a new mechanism is
needed for a constraint to contribute a multiplier-weighted Hessian to the
(1,1) block, in both the sequential and the parallel assembly. This touches the
core constrained solver used by every constraint.

Open decision points to confirm before implementing:
1. Interface shape for the curvature (Hessian matrix vs. principal curvatures
   vs. optional).
2. The KKT plumbing mechanism (a new `AbstractConstraint` virtual that
   `ConstraintEnforcement` calls with the row multipliers).
3. Scope: do ellipse/ellipsoid now, or land circle/sphere (+ flat zero) first.

### Phase 2 — FIRM requirements (from the maintainer, 2026-12-25)

- **Quasi-Newton fallback for bodies without curvature.** When the curvature
  cannot be computed (`GeneralRigidBody2D/3D`, and any body for which the
  curvature is not implemented), the contact normal shall STILL be refreshed
  at the deformed position at each iteration (contribution 1), even though the
  linearization is then incomplete (no curvature term): quasi-Newton. The
  curvature term (contribution 2) is strictly optional and must never disable
  or bypass the normal refresh. Phase 1 already satisfies this: the deformed
  normal comes from `rigid_body->normal(x, t)`, implemented by every body.
- Agreed sequencing (staged): design the KKT plumbing generically, add the
  curvature interface, implement circle/sphere (+ line/plane zero) and wire the
  plumbing with tests; ellipse/ellipsoid curvature is a fast follow.
- Phase 1 is committed: `0246d90ebc` "Evaluate the contact normal at the
  deformed position of the nodes" (full suite 229/229).

### Phase 2 — progress log

- [committed `9ce5c61704`] Curvature interface + circle/sphere Hessian:
  `virtual std::optional<tmatrix<N,N,real>> distanceHessian(x, t)` added to
  `AbstractRigidBody2D/3D` (default `std::nullopt` = curvature not available /
  vanishing → quasi-Newton, normal refresh untouched). `CircleRigidBody2D` and
  `SphereRigidBody3D` override it with `(I - n ⊗ n) / ρ`, `ρ = |x_l - center|`,
  `n = normal(x, t)`; `nullopt` at the centre. Line/Plane/General keep the
  `nullopt` default. The circle Hessian is verified in
  `RigidBodyUnilateralContactMotionTest::checkKinematics` against a central
  difference of the normal (exits 0, no failures). Library builds clean; the
  change is purely additive (nothing calls `distanceHessian` yet), so the other
  tests are unaffected — a full-suite re-run will accompany the next increment.
  TFEL `tmatrix` API confirmed: element access `m(i, j)`, `m * tvector` product,
  value-init `tmatrix<N,N,real>{}`.
- [committed `f14a68b222`] `RigidBodyHandle` dispatch for `distanceHessian`
  (Point<2>/Point<3> overloads, `nullopt` for the wrong family), so the
  constraint can reach the curvature. Library builds clean; additive.
- [committed `b2d776a3e6`] KKT plumbing of the curvature term (the invasive
  part), as designed:
  - **Hook**: new virtual `AbstractConstraint::accumulateCurvatureHessian(
    hessian, row_multipliers, u)` — accumulates `Σ λᵢ ∇²cᵢ` into a
    full-space sparse matrix; pure virtual, default no-op in `ConstraintBase`
    (quasi-Newton). The hook shall not perform collective operations: it is
    called by all the processes, which may not own the same rows.
  - **Enforcement**: private `ConstraintEnforcement::assembleCurvatureHessian(
    u)` loops over `multiplier_records` (LM constraints only), converts the
    stored multipliers to physical units (`multipliers[row] /
    multiplier_row_scales[row]`, exactly as
    `ConstrainedNewtonSolver::getLagrangeMultipliers`), and calls the hook
    with the rows of the constraint matrix only (extra rows — tie/global —
    have no exposed multiplier and are skipped). Returns `nullptr` when no
    constraint contributes. The matrix is `Finalize`d before reduction:
    mfem's free-function `Mult`/`TransposeMult` require the CSR format (the
    matrix-vector `AddMult` handles the LIL format, the products do not —
    this cost a segfault found by the new test).
  - **Sequential assembly** (`assembleCoupledSystem`): (1,1) block `+= T^T H T`
    via the lifting map (same reduction as `reducedJacobian`).
  - **Parallel assembly** (`assembleCoupledSystemParallel`): (1,1) block
    `+= P^T H P` with the local projection operator (`AssembleExact`, same as
    the fast path of `B = M P`); the term is processor-local because the rows
    of the constraints which provide it act on local degrees of freedom.
    Degrees of freedom slaved by a coarse coupling are excluded (their rows of
    the reduced jacobian are identity rows — `EliminateZeroRows` — which the
    curvature term would spoil): quasi-Newton fallback for those dofs.
  - **Contact contribution**: `RigidBodyUnilateralContact` overrides the hook:
    finite-strain hypothesis only (small strain: rows constant in u, zero
    curvature); per active row, `λᵢ hᵢ σᵢ Hess d(xᵢ + uᵢ, t)` added to the
    node dof block, `Hess d` from `RigidBodyHandle::distanceHessian` (circle/
    sphere contribute; flat/general bodies and the centre of a circle return
    `nullopt` → no contribution).
  - Weights are the plain multipliers `λᵢ` (issue wording), not the augmented
    values `λᵢ + Wᵢ fᵢ` of the augmented residual: the coupled system is the
    KKT saddle-point system, whose (1,1) block is the Lagrangian Hessian
    `J + Σ λᵢ ∇²cᵢ`; the `B^T W B` term is the existing augmentation.
  - **Sign/definiteness check** (worked out during the design): for a convex
    body (circle/sphere) `Hess d = (I - n ⊗ n)/ρ` is positive semidefinite,
    `σ = -1` and the compressive multipliers are negative, so
    `λᵢ hᵢ σᵢ Hess d` is positive semidefinite: the term hardens the (1,1)
    block, as it must for hard contact.
- [committed `b2d776a3e6`] Verification test
  `RigidBodyUnilateralContactCurvatureTest` (sequential, LM, P, LMP variants,
  registered in `tests/CMakeLists.txt`; circle indentation as in the Phase 1
  test, finite strain):
  1. **Hook vs finite differences**: the hook is called with unit weights on
     the active rows; the accumulated matrix is compared with
     `Σ hᵢ σᵢ ∇²d(xᵢ + uᵢ, t)`, `∇²d` recovered by central differences of the
     normal of an independently rebuilt circle (independent of the body
     implementation). Checks the dof blocks, the row scale `hᵢ` (row norm),
     the orientation factor `σᵢ` (row direction vs body normal), the deformed
     position, the global frame, the symmetry and the sparsity (no entries
     outside the active node blocks). Result: relative error ~2e-11.
  2. **Small strain**: the hook contributes nothing (rows constant in u).
  3. **Enforcement weights** (LM strategy only): a `RecordingContact`
     subclass records the weights passed by the enforcement; the last call
     matches `getConstraintMultipliers` (the physical multipliers) at the
     solver tolerance — this validates the `multipliers[row] /
     multiplier_row_scales[row]` conversion and the row ordering. Result:
     max difference ~2e-9. NOTE: the recording must be read before the test's
     own unit-weight call (the first version of the test compared against its
     own call — the recorded weights were all 1).
  4. **End-to-end**: coarse (1 step) vs fine (16 steps) indentation agrees
     (relative ~3e-15 under LM): the assembled term leaves the solution
     untouched, as it must (the active-set fixed point is linearization-
     independent). The LM variants exercise the sequential `T^T H T` and the
     parallel `P^T H P` reductions with a non-empty `H`; the Hertz tests run
     under the small strain hypothesis and the ActiveSet tests on a general
     body, so neither exercised the term before this test.
  - Note on verification limits: a Newton tangent error does not move the
    converged solution (fixed-point independence), so reference comparisons
    alone cannot verify the term; checks 1 and 3 are the positive verifications
    of the term itself, and check 4 plus the full suite guard the assembly.
- Full suite after the increment: **233/233** (~75 s, `-j8`).
- [committed `c945e99ec5`] Fast follow: ellipse/ellipsoid Hessian. The
  Hessian of the signed distance is the shape operator of the parallel
  surface at distance `d`: `sum_i kappa_i / (1 + d kappa_i) e_i e_i`, the
  principal curvatures/directions being taken at the closest point `q` (the
  bisection solve of `ClosestPointOnEllipsoid.hxx`, reused), mapped to the
  global frame (`axes h axes^T`, then `O h_b O^T` — note the gradient
  transforms by `O`, the Hessian by `O O^T`; the first version of the code
  had the gradient rule). Exact for exterior points (the normal-ray
  structure `d(x(s,nu)) = nu` holds for all exterior points of a convex
  body — the metric projection is unique); for interior points it holds
  only until a centre of curvature along the normal is crossed, i.e. while
  `1 + d kappa_i > 0`: an empty optional is returned otherwise (quasi-Newton
  fallback). Ellipse: closed form from `q` (`|q'|^2 = (a0 q1/a1)^2 +
  (a1 q0/a0)^2`, `kappa = a0 a1 / |q'|^3`, tangent `(-u, v)`). Ellipsoid:
  the Weingarten map `diag(1/a_i^2) / |grad F|` projected onto an
  orthonormal tangent basis (least-aligned coordinate axis crossed with the
  normal), diagonalized in closed form (2x2), eigenvector fallback when the
  map is diagonal. Both reduce to `(I - n n) / rho` for equal semi-axes
  (checked by hand against the circle/sphere implementations).
  Verification: `checkKinematics` in the MotionTest checks both Hessians
  against central differences of the normal (the Hessian of `d` is the
  gradient of the normal field), along enough independent directions to pin
  down the full symmetric matrix (3 directions in 3D: 2 leave the third
  diagonal entry unconstrained). The checks were verified to FAIL when the
  parallel-surface factor is dropped (not vacuous). Full suite 233/233.
  Optional remaining: an ellipse-indentation end-to-end case through the KKT
  plumbing (the path is body-independent and covered by the circle; the
  bodies are only exercised at `d = 0` in contact, where the factor reduces
  to `kappa`).
- [committed `4df92b1dfc`] Phase 3 — large-rotation case:
  `RigidBodyUnilateralContactLargeRotationTest` (sequential + LM variants;
  CMake comment: the parallel variant is omitted, as in the Phase 1 test).
  Geometry: elliptical indenter (semi-axes 1.6 / 1.0, centre at the origin of
  the body frame so that the rotation is about the centre), descending with
  (0, -0.0375) and rotating with 0.1 rad/s: 0.4 rad of body rotation and
  0.15 of descent over T = 4, indentation ~ 0.21, 13 active rows (the whole
  contacted boundary). The eccentricity makes the normal rotate at the
  contact, unlike the near-axisymmetric vertical circle of the Phase 1 test.
  Checks (both discretizations):
  1. mechanism: every candidate row aligned with the normal at the deformed
     position of the node (tolerance 1e-8; measured deviation 2.2e-16 —
     machine precision) with two non-vacuity guards: normal rotation between
     the reference and deformed positions > 1e-5 (measured 2.2e-4) and body
     configuration rotation between t = 0 and t = T > 1e-3 (measured 0.0325);
  2. path independence: coarse (1 step) vs fine (16 steps) agreement
     (measured 4.5e-9 relative, elimination; 8.6e-10, LM — the LM run
     assembles the ellipse curvature term into the coupled system and still
     reproduces the reference).
  The flat-punch regression cases (line/plane: zero curvature, normal
  constant in space) are the MotionTest/HertzTest analytical solutions,
  untouched by the term (full suite 235/235).
  **Finding (review flag, see the header):** within this two-level
  architecture — rows rebuilt only at the active-set iterations — the
  consistent curvature term makes the inner Newton iteration of the
  transient steps converge linearly instead of quadratically. Control
  experiment: ActiveSetTestLM (general body, term not assembled, same LM
  machinery) converges in 2 iterations quadratically — the term is the
  cause. The effect is body-independent: the circle indentation test
  (CurvatureTestLM) shows linear rates 0.005–0.03 (worst block: the coarse
  1-step run, 0.245, ~10 iterations — at the edge of a cap of 10), the
  rotating ellipse 0.11–0.19, which breaks the cap. The reason: the
  residual driven to zero within a solve is the augmented residual of the
  linearized (affine) rows, whose tangent does not contain the term, while
  the term is the tangent of the continuous constraint and is comparable to
  the elastic tangent in the transient state (~17 rows in contact, term /
  stiffness ~ 0.15 for the ellipse, ~ 0.02 for the circle indentation) —
  the iteration matrix is then `I - K_true^{-1} K_solver`, whose spectral
  radius is the measured rate. The root is unaffected (coarse/fine agree to
  1e-9); the test raises `MaximumNumberOfIterations` to 50 (from 10).
  Experiments run to characterise it: disabling the term → 2 iterations
  quadratically, test passes at cap 10; sign flip → a different transient
  step fails (not a sign error); instrumented hook dumps → the Hessian is
  bounded (0.37–0.53) and the distances are benign (min d = -0.021, no
  evolute blow-up); the augmented weight `lambda + W f` is numerically
  identical here (W f ~ 1e-6 ≪ lambda ~ 0.3). The slowdown is the magnitude
  of the consistent term versus the frozen-row residual map, inherent to
  the architecture: either accept the iteration cost, or refresh the rows
  at each inner iteration (then the term belongs to the residual tangent
  and quadratic convergence is restored). The Hertz circle/sphere tests are
  unaffected by construction (small strain: the term is not assembled).

### Route A — monolithic residual (committed `0c172f765d`)

The maintainer chose the second option: refresh the rows at each inner
iteration, so that the term belongs to the residual tangent and quadratic
convergence is restored. Implementation:

- **`AbstractConstraint::refreshConstraintRows(ctx, u)`** — new pure
  virtual: geometry-only refresh of the exposed rows at `u`, the active
  set being left untouched (membership stays an outer-loop decision).
  Default no-op in `ConstraintBase` (returns true).
- **`RigidBodyUnilateralContact`** — the finite-strain geometry of
  `updateActiveSet` (distances and normals at the deformed position,
  candidate matrix rebuild, `row_normals`, `gap_work`/`row_gaps`) is
  factored into a private helper `refreshRowGeometry`, committed on
  success only (A33 pattern); `updateActiveSet` keeps the membership
  decision and the settling bookkeeping on top of it. The override
  `refreshConstraintRows` = helper + `rebuildExposedData`; small strain
  or no rigid body → no-op (rows constant w.r.t. the unknowns). The
  residual of an exposed row becomes `h_i sigma_i d(x_i + u_i, t)`, the
  residual of the continuous constraint.
- **`ConstraintEnforcement::refreshMultiplierRows(ctx)`** — sync of the
  enforcement with the refreshed rows: the main rows of each
  `multiplier_records` entry are re-copied into a fresh multiplier
  matrix, divided by the *stored* equilibration scales — the norm of a
  refreshed row is the row scale times the norm of the unit normal,
  hence invariant (up to the dropped components ~1e-10), so the
  multipliers stay conjugate to the equilibrated rows and no
  re-equilibration is needed; `multiplier_rhs` re-copied (rhs/scale);
  `lifted_multiplier_rhs` recomputed for the main rows
  (`d~ = d_M − M g`, `g` unchanged by the LM refresh, main rows carry
  local columns → local product, no collective);
  `lifted_multiplier_matrix = M T` recomputed (sequential); extra rows
  re-copied unchanged; in parallel with remote columns the cached
  parallel matrix is rebuilt collectively (`buildTieMatrices`) because
  the multiplier actions use it until the next assembly, and the
  scaled/weighted caches are invalidated. Records are validated first:
  the method leaves the enforcement unchanged on failure.
- **`ConstrainedNewtonSolver::refreshConstraintRows(u)`** —
  orchestration at the top of `computeResidual` (called at each Newton
  iteration): refresh of the LM constraints (non short-circuit: a failed
  refresh leaves its constraint unchanged, the sync mirrors what has
  been refreshed), enforcement sync, and re-snapshot of the solver
  `constraint_records` so that `isConstraintDataUpToDate` keeps
  reporting that the data is up to date (no spurious full rebuild at
  the next `Mult`). Elimination-strategy constraints are skipped: their
  rows enter the lifting map, rebuilt only at the active-set iterations.
  Prediction is untouched: it assembles from the built state, internally
  consistent.
- **Documentation** — `ConstrainedNewtonSolver` class doc (monolithic
  residual, `refreshConstraintRows`), its `\warning` on the solution
  dependence of `d` (exception for the refreshed rows),
  `RigidBodyUnilateralContact` class warning (refresh at each Newton
  iteration when enforced by multipliers).

Results:

- LargeRotationTest: iteration cap restored 50 → 10 (the transients
  converge quadratically again); coarse vs fine agreement 1.3e-15
  (8.6e-10 with the frozen rows); mechanism checks unchanged
  (deviation 2.2e-16).
- New perturbed-estimate check in LargeRotationTest: the estimate is
  perturbed horizontally by 1e-2 at one contacted node, the rows are
  refreshed and must align with the normal at the perturbed deformed
  position (tolerance 1e-8), with a non-vacuity guard on the rotation
  of the normal caused by the perturbation (> 1e-5; a *vertical*
  perturbation is vacuous for a node on the axis of the indenter, where
  the normal is vertical — measured 4.7e-11, the guard caught it). The
  candidate matrix pointer is re-acquired after the refreshes: the
  refresh rebuilds it (dangling pointer bug caught while writing the
  test). The refresh is restored at the solution before the main checks.
- Full suite: **235/235**. ActiveSetTestLM (general body, finite
  strain) exercises the refresh path end to end and passes.
- Overhead: the per-iteration enforcement sync (row re-copy, `d~`,
  lifted rows) runs even when no constraint geometry changed (e.g.
  small strain: the contact refresh is a no-op but the sync still
  re-copies identical rows — numerically identical, bit for bit). Cost
  measured over the suite: a few seconds (~+4s on 235 tests, -j8).
  Optional optimisation: a dirty flag on the refresh virtual to skip
  the sync when nothing changed.
- Weight choice: the curvature term keeps the plain multiplier `lambda`
  (not the augmented `lambda + W f`): the mismatch `Σ W f ∇²c` vanishes
  at the root (f → 0), so the iteration is locally quadratic; `W f ~
  1e-6 ≪ lambda ~ 0.3` numerically. The hook contract and the
  CurvatureTest weight check are unchanged.
- Friction roadmap: Route A is the prerequisite discussed with the
  maintainer — a future friction constraint plugs into
  `refreshConstraintRows` (normal, tangent, slip state at the current
  `u`) and `accumulateCurvatureHessian` (geometric terms of the
  tangential rows) the same way the contact does; the stick/slip regime
  assignment stays an outer-loop decision, like the contact membership.

## 8. Build / test commands

```bash
cd /DISK2/tmp/mfem-mgis/build
make MFEMMGIS -j8           # static library only
make build-tests -j8        # link test executables (MUST run after lib changes)
ctest -R RigidBody --output-on-failure
```

---

# IPM contact-friction resolution (issue #599)

> Restart note for the interior-point resolution of the contact-friction problem
> (issue **#599**, Acary/Armand/Nguyen, CMAME 461 Part C, 2026, 119227,
> hal-05551912), on branch `582-ipm-friction-contact-study`. Worktree
> `/tmp/opencode/wt-582`, build `/tmp/opencode/wt-582/build`. The augmented
> Lagrangian law remains the default/acceptance route at every phase; the IPM is
> the added option. Issue #582 (above) is complete — this is the follow-on
> friction/contact SOCCP work on the same branch family.

## Current state (2026-12-27)

Phase 2 — scope 2 (the full contact-friction SOCCP), **reduced route** (staged
plan confirmed by the maintainer: reduced dense Schur first, extended sparse
later). Completed increments (all pushed to
`origin/582-ipm-friction-contact-study`):

- **B3** (`a6edf89624`, format `aa0bbf2362`) — `InteriorPointContact`
  (Constraints/): the Mehrotra driver on the reduced SOCCP `W rt + q + E s = wt`,
  `s = ell(wt)`, `wt∘rt = tau e`, ported line-by-line from the validated Python
  prototype (`study-ipm-prototype.py`). `InteriorPointContactTest` (68 checks:
  manufactured stick/slip/take-off, brute-force enumeration at n=1 d=2, mu
  rescaling, trace interiority). Finding recorded in the spec: the affine and
  corrector steps share one Jacobian; the linear solve must preserve it.
- **Hygiene** (`9d2e0e8fe2`) — `build/` (1907 files) and `__pycache__` had been
  committed by an over-broad `git add -A`; untracked, `.gitignore` added.
- **B4a.1** (`c204791a6d`) — `ContactSchurReduction` (Constraints/): condenses
  the structural dofs out of the contact-friction system, `W = B_t A^-1 B_t^T`,
  `q = w_t - B_t A^-1 res`; `A` factorized once, reused for the `nd` right-hand
  sides. `ContactSchurReductionTest` (manufactured extended solution reproduces
  `W r + q + E s = u` to 1e-10, Schur symmetry, invalid sizes).
- **B4a.2** (`1e0766390d`) — `RigidBodyUnilateralContact::
  buildInteriorPointContactRows` (static, hermetic): the rescaled contact rows
  `B_t` (per candidate node: normal row = unit contact normal, `mesh_dimension-1`
  tangential rows = orthonormal contact-plane basis scaled by μ, at the node
  dofs) and the gap term `w_t` (first cut: normal = gap, tangential = 0).
  `InteriorPointContactRowsTest` (exact entry checks d=2/d=3, invalid sizes).
  Note: clang-format also reflowed some pre-existing scope-1 signatures in
  `RigidBodyUnilateralContact.hxx/.cxx` (cosmetic, verified non-breaking).
- **B4a.2 fix** (`672ba51c73`) — the RR-7727 construction resolved and
  transcribed to the library's displacement-level incremental problem (spec
  section 3.5): the projector `(I - e_k e_k^T)` of eq. (27) is the outer
  product of the unit normal (the printed `e_k^T e_k` degenerates to 1:
  Definition 1 and the sentence preceding eq. (27) fix the reading; the
  contact-status selection reading is excluded), and the stick reference
  `(I - e_k e_k^T) g_k` is encoded by the slip measured from `u_ref`, so
  the kinematic equation `B_t du + w_t + E s = wt` reproduces the
  linearized clearance and slip iff `w_t_i = (g_i, mu_i sigma_i^k . t_j)`:
  the normal block carries the gap at the current estimate (the bias
  `b(t_{k+1})`, the normal part of the previous gap projected out), the
  tangential block mu times the slip at the current estimate. The normal
  rows carry `-n_r,i` (the normal from the body into the structure: `H^T r`
  is the contact action on the structure), the B4a.2 first cut (`+n_r,i`,
  vanishing tangential block) contradicting both equations: corrected.
  `buildInteriorPointContactRows` gains the `slips` argument;
  `InteriorPointContactRowsTest` extended (slip projection on the tangent
  basis, reversed normal rows, zero-slip reduction, invalid slips). Full
  suite 254/254 (the 45-minute `Cast3MCoulomb3DTestIPM` stress case passes
  at 2498 s, unaffected by the increment).
- **B4a.3** (`13a00a7b25`) — `InteriorPointContactResolution`
  (Constraints/): the reduced route composed at a Newton iterate: the
  rescaled rows (`buildInteriorPointContactRows`), the Schur condensation
  (`ContactSchurReduction`: `A` factorized once, reused for the `nd`
  right-hand sides), the Mehrotra driver (`InteriorPointContact`), and the
  mapping back of the reactions to the contact forces (`P_i = rt_i0`,
  `T_ij = mu rt_iT`), the contact load `B_t^T rt` and the displacement
  correction `du = A^-1 (B_t^T rt - res)`. `A` is the free structural
  tangent (reduced jacobian without the friction tangent and without the
  contact rows), `res` the structural residual without the contact loads
  (solver convention `f_int - f_ext`). `InteriorPointContactResolutionTest`
  (hand-computed stick, slip and take-off states in 2D and 3D, mixed
  nodes, vanishing candidate set, invalid sizes).
- **B4a.4** (`3e4fba808a`) — the wiring into the Newton loop: the friction
  model `Method = InteriorPointContact` selects the scope 2 resolution.
  The constraint exposes no row to the enforcement (the contact membership
  and the friction state emerge from the path following: the active-set
  and friction-state updates skip it), the contact action enters the
  residual as the resolved loads (`addFrictionContribution`: `+P n_r` and
  `-T`, no friction tangent: the consistent tangent is the displacement
  correction of the SOCCP), and `ConstrainedNewtonSolver::
  computeNewtonCorrection` resolves the reduced SOCCP at each Newton
  iterate (the driver runs to an inner tolerance of 1e-10; the outer
  Newton loop re-linearizes the materials and the geometry and re-runs
  the path following, the study note's scheme), the Newton correction
  being its displacement correction, lifted to the full space. The
  restrictions are rejected by `buildConstraintData` with an explicit
  message (sequential Lagrange multipliers route, a single contact
  constraint, no other multiplier row): the reduced route condenses the
  structural dofs, which a second multiplier block would corrupt. The
  candidate rows acting on an essential dof are withheld (their contact
  force is the boundary reaction). Validation:
  `RigidBodyUnilateralContactInteriorPointContactTest` (block pressed and
  sheared on a rigid plane, 4 steps: the interior point run agrees with
  the augmented Lagrangian reference on the unknowns (1e-6) and the
  contact and friction laws hold at each node; the complementarity is
  checked in product form and the opposition gated at the slip noise
  floor of the path following, the barrier path settling the product
  rather than the combinatorial split). Fast tier 252/252. The Cast3M
  Coulomb3D scope 2 run remains: the test has no scope 2 mode switch yet
  (the `MFEM_MGIS_IPM_FRICTION` variable selects scope 1), and it is a
  stress-tier case.

- **Stage 2** (`2cbc1313d8`) — the extended sparse route behind the linear
  model seam: `InteriorPointContact::solve` factored onto
  `InteriorPointContactModel` (the iteration is the Algorithm 1 skeleton,
  the linear algebra is the model's), `InteriorPointContactReducedModel`
  (the condensed route, behaviour unchanged — the driver test guards it)
  and `InteriorPointContactExtendedModel` (the sparse coupled system of
  the paper: structural tangent and contact rows keep their sparsity, one
  UMFPack factorization per iteration shared by the affine and corrector
  steps — the shared-Jacobian invariant). `InteriorPointContactExtendedTest`
  (the two routes converge to the same solution blocks on the manufactured
  stick, slip and take-off states in 2D and 3D; the displacement correction
  of the extended route is the free equilibrium correction at the reactions;
  the Coulomb cone holds). The solver wiring of the extended route remains
  (the solver resolves through the reduced route): next increment.
  Fast tier 253/253.

## RR-7727 (the paper's reference [5]) — the w construction

The paper's kinematic relation is `H v + w = u` (eq 21). Reference [5] is
`~/codes/mfem-mgis/bibliography/friction/RR-7727.pdf` (text extracted to
`/tmp/opencode/rr7727.txt`). It gives the incremental contact problem (eq 28,
line 715):

```
M = K + C/h,   f = -C q_k/h - f(t_{k+1}),   H = H(t_{k+1}),
w = b(t_{k+1}) - (I - eT_k e_k) g_k
```

with gap `g(t) = H(t) q(t) + b(t)` (eq 23); `e` a unit normal-direction vector
(Definition 1, cone `K_{e,μ} = {x : |x_T| <= μ x_N}`); the Coulomb law the
disjunctive set `C(e, μ)` (Definition 2: take-off / sticking / sliding); and the
modified incremental gap `g̃_{k+1} = g_{k+1} - (I - eT_k e_k) g_k` (eq 27).

**So `w_t` is NOT simply the gap**: it is the rigid-body bias `b(t_{k+1})` minus
a projection of the previous gap `g_k`. The B4a.2 first cut (normal = gap,
tangential = 0) does not match this and must be corrected.

**Resolved (2026-12-27, `672ba51c73`):** the term is the tangent-plane
projection — the outer product `e_k e_k^T`, the printed `e_k^T e_k` being a
typographical slip (read as the inner product it degenerates to the scalar 1;
Definition 1 defines `x_T = x - (x . e) e = (I - e e^T) x` and the sentence
preceding eq. (27) requires the tangent part) — not a contact-status
selection (the status is a consequence of the law, not an input to it). Its
map to the library's displacement-level incremental problem: the stick
reference `(I - e_k e_k^T) g_k` (the tangential position at the reference) is
encoded by the slip measured from `u_ref` (`initializeFrictionState`), the
total slip `sigma_i(u) = P^tau (u_i - u_ref,i)` being `g_T(u) - g_T(u_ref)`;
at the Newton iterate the kinematic equation reproduces the linearized
clearance `g_i - n.du` and slip `sigma_i + t.du` iff
`w_t_i = (g_i, mu_i sigma_i^k . t_j)` (spec section 3.5), the normal row
carrying `-n_r,i` so that `H^T r` is the contact action on the structure.
The updated-Lagrangian approximation (the slip projected with the current
basis rather than the reference normal `e_k`) and the residual-side signs of
the solver convention remain to be locked end-to-end by B4a.4, as planned.

- **B4a.4 FE-scale fix** (`47d940c214`) — the Cast3M scope 2 run exposed a
  gap recovery bug in the gather of `resolveInteriorPointContact`: the
  physical gap was recovered with the inverse of `scaledGap` applied to the
  *refreshed* row gaps, which store `row . u - h sigma d` (not `-h sigma d`):
  the gathered gap degenerated to the reference gap, the SOCCP saw open nodes
  forever and the contact was never enforced at FE scale (block transversed
  the floor, zero reactions; the 2D FE test masked it because the contact
  pins `n . u_k ~ 0` there). Fixed: the distance is recovered as
  `(row . u - row_gaps) / (h sigma)`, which holds for the refreshed rows
  (the row action at the same estimate) and for the frozen ones (small
  strain: the linearized gap at the current estimate); the `physicalGap`
  helper (wrong inverse) removed; `computeContactReaction` gained the scope
  2 branch assembling the reaction from the resolved forces; the Cast3M test
  reads its per-node reactions from the resolved state. The instrumented run
  showed the gaps tracking the descent (0.1 -> 6e-3 -> 2.5e-13 at contact),
  the normal reaction sum reaching 53.0-53.2 against the Cast3M reference
  FZ = 53.0177, and no penetration.
- **B4a.4 Cast3M verdict**: `Cast3MCoulomb3DTestIPMContact` PASSES on the
  final binary (1426 s, ctest exit 0): the reduced SOCCP route reproduces
  the Cast3M Coulomb3D benchmark end to end -- the reactions within the
  test tolerances (FZ ~ 53.0 against the Cast3M 53.0177), no penetration,
  sliding occurring, the Coulomb bound excess within tolerance, the
  per-node reactions read from the resolved state.

- **Extended route wired into the solver** (`f894a5a9d6`) —
  `InteriorPointContactResolution::Route`: the resolution runs on the
  extended sparse coupled system by default (one sparse factorization per
  Mehrotra iteration; no condensation, no dense elimination), the reduced
  route remains the validation reference behind the parameter. Unit
  validated (`InteriorPointContactResolutionTest` runs the extended route
  end to end through the gather; `InteriorPointContactExtendedTest`
  compares the two routes). FE-scale verdict: `Cast3MCoulomb3DTestIPMContact`
  PASSES on the extended route in 500 s against 1426 s on the reduced route
  (2.9x faster: one sparse factorization per Mehrotra iteration replaces
  the 972-condensation solves and the dense elimination per iteration).
- **Parallel support: design corrected, not implemented** — the IPM
  resolutions remain rejected in parallel computations. The two designs are
  recorded in `ipm-soccp-spec.md` section 10.1; the ordering was corrected
  after reading the parallel assembly in depth: **(b) (the parallel
  extended assembly) is the parallel route** — its cross-rank couplings are
  parcsr off-diagonal blocks with column maps, the pattern
  `assembleCoupledSystemParallel` already implements, the Jordan blocks are
  node-local, the solve is MUMPS unsymmetric — while **(a) (the parallel
  reduced route) does not parallelize cheaply**: the explicit condensed `W`
  needs solution values at dofs owned by other ranks (cross-rank exchange
  per Newton iteration, or a matrix-free driver variant), so (a) stays the
  sequential validation route. The block decomposition of the parallel
  extended system is recorded in the specification; the implementation is
  the next dedicated effort (three to four sessions), validated by a
  two-rank agreement test on a small problem, then the Cast3M parallel
  scope 2 run.

### Deep audit of the constraint enforcement (2026-12-27)

- Three exploration agents (header guidelines; solver + enforcement
  performance and factorization; contact-constraint sources), then **every
  finding re-verified against the sources before any fix**: the agents
  produced line-number drift and several fabricated findings (a duplicated
  `candidate_matrix` member, a null-`unique_ptr` context pattern, a missing
  empty-container guard: all refuted), so nothing was fixed on trust.
- Fixes (`00e427fa25`): the noexcept hazards report instead of aborting (the
  reduced-jacobian cast of the sequential coupled branch; the diagonal size
  of the parallel multiplier row stiffnesses, whose overload gained a
  `Context&` parameter, both callers updated); the rebuilt multiplier matrix
  moved instead of copied on refresh; the `has_state` predicate of
  `rebuildExposedData` sized consistently with `row_reference_displacements`;
  doxygen repairs (corrupted `\note`, uppercase after commands, missing
  `\param` entries, the inline virtual `revert` moved out of the header);
  dead conditions, C-style cast and missing reserves removed.
- Report: `/tmp/opencode/audit-constraint-enforcement.md` (fixed / verified
  clean / deferred with reasons). Deferred highlights: the per-residual deep
  copy of the constraint snapshots and the per-iteration multiplier rebuild
  (both need a change signal from the row refresh — the #582 dirty flag
  item), the per-call `Height x Height` friction jacobian (mfem exposes no
  dimension set on existing storage), the long-function and duplicated-block
  refactorings, the physical ↔ scaled gap conversion helpers, and the
  `noexcept` allocation hardening pass.
- Fast tier (`ctest -LE stress -j8`) 253/253 on the final binary. The whole
  stress tier was re-run on the final binary: 4/4 passed
  (`Cast3MCoulomb3DTest` 404 s, `Cast3MCoulomb3DTestP` 434 s,
  `Cast3MCoulomb3DTestEliminationP` 461 s, `Cast3MCoulomb3DTestIPM` 2282 s,
  ctest exit 0), together with the scope 2 case
  (`Cast3MCoulomb3DTestIPMContact` 1426 s): the gated scope 2 wiring does
  not disturb the augmented Lagrangian, scope 1 and parallel paths at FE
  scale, and the scope 2 route reproduces the Coulomb3D benchmark.

## Next steps

1. ~~Resolve the RR-7727 `w` construction (the `eT_k e_k` term) → correct the
   B4a.2 `w_t` first cut~~ DONE (`672ba51c73`, spec section 3.5).
2. ~~B4a.3 — drive `InteriorPointContact` from the condensed system; map `rt`
   back to contact forces + a displacement correction~~ DONE (`13a00a7b25`).
3. ~~B4a.4 — wire into the Newton loop; validate against the AL reference~~
   DONE (`3e4fba808a`): validated on a focused block-on-plane test (the
   Cast3M Coulomb3D scope 2 run remains: no mode switch in that test yet,
   stress tier).
4. ~~Deep audit of the constraint enforcement (coding guidelines,
   performances, code factorization)~~ DONE (`00e427fa25`, report
   `/tmp/opencode/audit-constraint-enforcement.md`).
5. ~~Later (stage 2): the extended sparse route (the paper's actual method)~~
   PARTIALLY DONE (`2cbc1313d8`): the route is implemented behind the model
   seam and validated against the reduced route; the solver wiring of the
   extended coupled system (and the parallel route) remains.

## Build / test (current worktree)

```bash
cd /tmp/opencode/wt-582/build
# configured with: cmake . -DTFELHOME=/home/th202608/codes/tfel/master/install-python-3.10.12
make MFEMMGIS -j8
make InteriorPointContactTest ContactSchurReductionTest InteriorPointContactRowsTest -j8
(cd tests && ./InteriorPointContactTest && ./ContactSchurReductionTest && ./InteriorPointContactRowsTest)
```

Use at most 8 cores (`-j8`). Rebuild the library and the test targets before
running (stale binaries mask library changes).
## Parallel route status (2026-12-28, session continuation)

Branch `582-ipm-friction-contact-study`. The parallel extended route (option
(b) of the ordering correction: the reduced route stays sequential-only) is
committed up to the model + solver wiring:

- B-1 (`e33a422172` and before): coupled-system assembly split into
  `addExtendedBlocks` + the structural block.
- B-2a: `computeParallelPartition` + column map as pure functions, mock
  two-rank unit test.
- B-2b (`c56973186c`): `assembleExtendedBlocksParallel` (diagonal block =
  structural tangent copied from the parallel reduced jacobian + contact
  couplings + Jordan blocks; off-diagonal block = remote columns through the
  column map; collectives: two `Allgather`s + one `Allgatherv` + the dof
  count `Allgather`) and the `HypreParMatrix` wrapper; one-rank equality
  test against the sequential coupled system.
- B-2c part 1 (`279a07b362`): `InteriorPointContactParallelModel` (state,
  residual, corrector, barrier and stopping test reduced over the processes;
  the free correction of the starting point solved with the passed linear
  solver), wired into `RigidBodyUnilateralContact::resolveInteriorPointContact`
  (the jacobian dispatched between the sparse and the hypre parallel
  matrices; the comm taken from `HypreParMatrix::GetComm`, no MPI type in
  the base header so the sequential-only build stays valid) and into
  `ConstrainedNewtonSolver` (the scope-2 parallel rejection removed).
  MUMPS factorizes the coupled system when available (the sequential
  extended route factorizes with UMFPack; the iterative solver of the
  problem is not robust on the indefinite KKT system).
  Verified: `InteriorPointContactParallelTestP` (mpirun -n 2) — the parallel
  route reaches the same solution as the sequential extended route on the
  global problem (du, rt, wt, s, 1e-6). Fast tier 254/254.

Bugs found and fixed on the way (all in the new code or its test):

1. the `#ifdef MFEM_USE_MPI` guards sat before the mfem includes that define
   the macro (the files preprocessed to nothing): the includes must precede
   the guard;
2. `mfem::Vector` has no `Data()` in this mfem version: `GetData()`;
3. the wrapper row range: `orow[rank]` is the first extended row, the owned
   range starts at `oprim[rank]` (primary dofs first);
4. the `Allgatherv` receive counts of the dof gathering were only set for
   the local rank: the counts are gathered first;
5. test data: the local diag/off-diagonal blocks must match the global
   matrix (a missing coupling and a wrong column-map position made the two
   routes disagree; the column map position of a dof is its index in the
   sorted map of the remote dofs).

### B-3 IN PROGRESS: the Cast3M parallel scope-2 run crashes

`mpirun -n 2 ./Cast3MCoulomb3DTest ... --parallel 1 --linearsolver 2
--constraint-strategy LagrangeMultipliers` with `MFEM_MGIS_IPM_CONTACT=1`
crashes after a few Newton iterations: glibc heap corruption
(`_int_malloc: Assertion 'chunk_main_arena (fwd)' failed`), the crash
surfaces in `ConstraintEnforcement::lift` (parcsr matvec) under gdb, i.e.
the corruption happened earlier, in the parallel scope-2 path.

Diagnosis in progress: an ASAN build (`build-asan`, Debug +
`-fsanitize=address`, same dependencies) is being compiled to pinpoint the
invalid access. Conventions checked and found consistent while waiting:
the dof numbering of the candidate rows is the local true dof numbering
(`GetLocalTDofNumber`) on both sides; the off-diagonal columns of the
parallel jacobians are numbered by global true dof numbers (the enforcement
convention, same as the IPM assembler lookup).

Remaining suspects (unchecked): the model destruction order (`cmap` declared
after `K`: the map is destroyed first while K borrows it — mfem's
`HypreParMatrix::Destroy` only nulls the borrowed pointer, so probably
benign, but the enforcement resets its operator before replacing its map,
the A20 pattern, and the IPM assembler replaces the map before resetting K);
the MUMPS factorization of the interleaved coupled system; a rank with zero
local contact rows (the driver runs with n = 0 there, collectives uniform).

### The Cast3M parallel crash is a pre-existing defect, not the IPM work

The augmented Lagrangian route (no `MFEM_MGIS_IPM_CONTACT`, the IPM code
paths not reached at all) crashes identically on two processes with
`--linearsolver 2`: same iteration count, same `_int_malloc` heap
corruption. The identifier 2 is the direct UMFPack solver in sequential
computations and HypreFGMRES in parallel ones: the sequential registration
of the Cast3M test was written with the sequential semantics, and parallel
FGMRES on the indefinite coupled system was never exercised (it stagnates
at the 5000-iteration cap before the corruption). With `--linearsolver 6`
(MUMPS, the parallel direct solver) the augmented Lagrangian route runs to
completion on two processes and checks the Cast3M reference reactions
(FX = -10.5383, FZ = 52.6979, Coulomb bound excess 0). The parallel FGMRES
defect is out of the scope of issue #599 (it predates it and is independent
of it); the parallel IPM registration uses MUMPS accordingly.

### Next steps

1. ~~Finish the ASAN diagnosis~~ superseded: the corruption is in the
   parallel FGMRES configuration (pre-existing), not in the IPM route.
2. ~~Re-run the Cast3M parallel scope-2 test (B-3) with `--linearsolver 6`~~
   DONE: the parallel interior point contact run completes on two processes
   and its contact reactions are identical to the parallel augmented
   Lagrangian run (FX = -10.5383, FY = 2.45318e-08, FZ = 52.6979; 324 active
   rows, zero Coulomb bound excess): two constraint resolutions agreeing on
   the Cast3M benchmark. The `Cast3MCoulomb3DTestIPMContactP` variant is
   registered in the stress tier (mpirun -n 2, MUMPS).
3. Optional: re-run the sequential stress tier (the sequential paths were
   not modified by the parallel work, the fast tier covers them).
4. Deferred audit items if budget remains (dirty-flag/change-signal first).

## Full parallel resolution (2026-12-28, session 3)

### The B-3 validation was invalid — found and corrected

The "parallel scope-2 verified" run of the previous session was in fact the
**augmented Lagrangian route**: the scope-2 dispatch (`ip_contact` branch of
`ConstrainedNewtonSolver::computeNewtonCorrection`) sat in the
sequential-only body, after the `is_parallel_computation` split. The parallel
branch never called `resolveInteriorPointContact`; with `MFEM_MGIS_IPM_CONTACT`
set, the constraint switched to scope-2 mode but the solver still assembled
the AL coupled system — which is exactly why the reactions were identical to
the AL run (FX = -10.5383, FZ = 52.6979). The two-rank model test
(`InteriorPointContactParallelTestP`) remains valid (it drives the parallel
model and assembler directly); the solver-level parallel dispatch was the gap.

Fingerprint for the real thing: the sequential scope-2 run gives FZ ~ 53.0
(the Cast3M reference 53.0177), the AL route gives 52.6979 — a parallel run
printing ~53.0 engages the IPM route, 52.6979 does not.

### The work (uncommitted, fast tier 254/254)

1. **Scope-2 dispatch hoisted**: the `ip_contact` search + resolution moved
   from the sequential-only body to a prologue shared by both modes. The
   primary-dof loops are bounded by `primary_dofs.size()` (in parallel
   computations the work vector is sized as the local space, which may be
   larger). The jacobian is dispatched inside the constraint (sparse / hypre
   parallel matrix); the parallel branch of `resolveInteriorPointContact`
   (model + assembler + MUMPS) was already in place and model-tested.
2. **Scope-1 friction parallel**: `assembleCoupledSystemParallel` extended by
   the interior point friction unknowns (`with_friction` flag; the prediction
   passes false, as the sequential prediction uses the base coupled system):
   the friction unknowns follow the multiplier rows of each process in the
   interleaved ordering (the counts are gathered, the layout is consistent
   even for a process without friction unknowns); the friction blocks are
   processor-local (the candidate rows of a node act on the dofs of the
   process owning the node; the barrier Hessian is block diagonal per row),
   hence no off-diagonal entry; the extra rows path + friction unknowns is
   registered unsupported. New helper
   `ConstraintEnforcement::assembleParallelFrictionRecord`. The solver
   parallel KKT branch sizes the coupled solution with the friction unknowns
   and scatters the corrections (the scatter already works in the local
   layout). The scope-1 parallel rejection removed.
3. **Schedule lockstep**: `ipm_pending` synchronized with `isTrueOnAnyProcess`
   (the barrier homotopy is driven by the collective active-set iteration; a
   process without friction rows finishes its schedule immediately).
4. **Issue #610 filed** (the parallel HypreFGMRES defect), deferred audit
   items handled (commit before this section): friction workspaces, fallback
   context holder, `physicalGap` helper, named constants, IPM hot-path
   allocations.

### Verification status

- fast tier 254/254 (sequential preserved by the hoist).
- parallel Cast3M scope-2 (IPM contact, mpirun -n 2, MUMPS): running — the
  verdict is the FZ fingerprint (~53.0 = IPM engaged).
- parallel Cast3M scope-1 (IPM friction): to run after.
- sequential stress tier: to re-run before the final commit.

### The column-map numbering bug (found by the parallel run, fixed)

The first real parallel scope-2 run died with `singular Jacobian` at the
first Mehrotra iteration: the column map of the parallel assembler was built
from `enforcement.primaryDofs()`, which are **local** true dof numbers per
rank, while the off-diagonal columns of the reduced jacobian are numbered in
the **global** true dof numbering (the enforcement convention). Rank 0 looked
up global column 14870 in a map whose keys only spanned [0, 9125]. Fix: the
map keys are shifted by the global column offset of each process (the
cumulative count of the reduced jacobian columns — the true dof offset of
the enforcement when the primary space spans the true space, which the
scope-2 resolution requires).

Diagnosis method worth keeping: the deadlock showed as both ranks at 100%
CPU (MPI busy-wait inside a collective the other rank never reached); the
asymmetric driver return was localized with two stderr traces (driver
start/done with the failure message), then the failure branch of the
assembler printed the missing column and the map range.

Note on the reaction fingerprint: FZ is equilibrium-dominated (the total
normal reaction is fixed by the applied loads whatever the friction law), so
it does NOT discriminate the routes; the pressure range does (the IPM run
gives [0.0138656, ...] against [0.0138654, ...] for the AL run — a different
solution, as expected from a different law). The sequential IPMContact run
is the cross-check.

### Runs in flight

- sequential `Cast3MCoulomb3DTestIPMContact` (regression after the hoist +
  fingerprint cross-check).
- parallel `Cast3MCoulomb3DTest` with `MFEM_MGIS_IPM_FRICTION=1` (scope 1:
  the friction-aware parallel coupled system, the schedule lockstep, the
  scatter).

### Verification verdicts (full parallel resolution)

- **Parallel scope-2** (IPM contact, `MFEM_MGIS_IPM_CONTACT=1`, mpirun -n 2,
  MUMPS): completed, internal Cast3M reference checks passed (exit 0),
  pressure range [0.0138656, 0.279098] — distinct from the AL solution
  ([0.0138654, ...]), as expected from a different law. The route is proven
  engaged by the column-map failure of the first attempt (the assembler runs
  only inside the scope-2 branch).
- **Parallel scope-1** (IPM friction, `MFEM_MGIS_IPM_FRICTION=1`, mpirun -n 2,
  MUMPS): completed (2007 Newton iterations), maximum relative Coulomb bound
  excess 0, internal reference checks passed (exit 0), pressure range
  [0.0138669, 0.279098] — distinct from both other solutions.
- **Sequential regression**: `Cast3MCoulomb3DTestIPMContact` passed after the
  dispatch hoist (529 s).
- fast tier: re-run after the final build.

The test-side gate (`(!parallel)` on the two environment variables in
`Cast3MCoulomb3DTest.cxx`) was removed: the IPM modes are now selectable in
the parallel computations too. `Cast3MCoulomb3DTestIPMP` (scope-1 friction,
two processes) is registered in the stress tier next to
`Cast3MCoulomb3DTestIPMContactP`.

Remaining known limitation (documented in the header of
`assembleCoupledSystemParallel`): the extra rows path (constraints with
remote columns, issue #572) together with interior point friction unknowns
is registered unsupported. The scope-2 column-map shift assumes the primary
space spans the true space (the scope-2 resolution requires it: the reduced
jacobian acts on the primary displacements).

## Extra rows + friction, and the dirty flag (2026-12-28, session 4)

### Limitation 1 of PR #611 closed: the extra rows path supports the
### interior point friction unknowns (commit `771e079c53`)

The rejection of `assembleCoupledSystemParallel` (friction unknowns +
remote columns registered unsupported) papered over a numbering mismatch:
the cached parallel matrices of the extra rows path (`buildTieMatrices`,
`buildWeightedCoupledMatrices`) number the multiplier rows in a space
where the rows of each process are contiguous in process order and the
friction unknowns are absent, while the coupled assembly decoded the
remote rows of the transpose of the lifted rows in the interleaved space
of the coupled system (friction unknowns included). The two spaces differ
by the friction unknowns of the preceding processes: the off-diagonal
entries of the transpose of the scaled rows were wired to the wrong rows.

The fix computes the friction-less row offsets of the cached matrices in
`assembleCoupledSystemParallel` and remaps the remote rows through them
(`owner_of_row`/`interleaved_row`). Bit-identical when no process carries
a friction unknown (the spaces coincide): the fast path and the friction-less
extra rows path are untouched.

The regression check is `ContactFrictionExtraRowsTest` (sequential + 2 and
3 processes, fast tier): a block in unilateral contact with Coulomb friction
resolved by the interior point method, pressed and sheared, the horizontal
displacements of two nodes owned by distinct processes tied through a global
row **owned by the second process** (the remote row is then decoded through
the friction-less numbering of the first process, which owns the friction
unknowns: exactly the mis-mapped configuration). A/B validated: with the
previous numbering the two-process resolution diverges at the first time
step; with the fix it converges, the tie is satisfied to the round-off and
the friction is saturated (worst tangential force over the Coulomb bound:
1.00001). The tie constraint was lifted from GlobalRowsTest into the shared
test header `tests/GlobalRowTieConstraint.hxx`.

Note on the test mesh: the cyclic element partitioning of
PredictionFrictionTest owns the vertices in a badly balanced way (the
ownership is that of the process owning the element with the smallest
index: 158/4 true dofs on two processes), so the tied nodes are selected on
a centroid-based strip partitioning, which gives each process the vertices
of its strip.

### Deferred audit items: the dirty flag (issue #582) — implemented

The per-residual enforcement sync (the deep copy of the constraint matrix
snapshots + the entry-by-entry rebuild of the multiplier matrix, audit
findings 3.1.1-3.1.2) ran at each Newton iteration even when no constraint
geometry changed. It is now gated by a change signal covering the exposed
data (matrix + right-hand sides), as the audit requires: gating on the
matrix alone would miss the right-hand sides, which depend on the gaps and
change with the time even when the matrices do not.

- `AbstractConstraint::getConstraintDataRevision`: the revision counter of
  the exposed data (matrix, row starts, right-hand side, global rows and
  their right-hand side); the default is zero (a data that never changes).
- `ConstraintBase`: the counter, the `markConstraintDataChanged` helper and
  the override. The contact family marks its revision at its two commit
  points (`rebuildExposedData`, `fillExposedRHS`), which covers the geometry
  refresh, the time dependence and the active-set updates;
  `ImposedNormalDisplacementConstraint` marks its time-dependent right-hand
  side; the test constraints with a time-dependent right-hand side
  (`RowsConstraint`, `GlobalRowTieConstraint`) mark it too.
- `ConstrainedNewtonSolver`: the records capture the revision at the last
  sync (`buildConstraintData`) and at each re-snapshot; the sync of
  `refreshConstraintRows` is skipped while no constraint enforced by
  Lagrange multipliers has modified its exposed data. The skip status is
  synchronized across the processes (the sync performs collectives on the
  extra rows path). The records of the unchanged constraints are left
  untouched: their snapshots still match their exposed data — this is the
  saving of the deep copy. The records are re-snapshotted only when the
  sync has succeeded, so a failed sync is retried at the next residual.
- The soundness rests on two facts verified in the sources: the time
  dependence of the right-hand sides is carried by the particular solution,
  computed again at each active-set iteration (`computeParticularSolution`
  re-reads the constraint and the global row right-hand sides and updates
  the lifted right-hand side itself), and the lifted right-hand side
  recomputation of `refreshMultiplierRows` is needed only when the
  multiplier matrix changes — which is what the revision tracks. The
  `isConstraintDataUpToDate` comparison is left untouched as a safety net:
  a matrix change missed by a revision is still caught at the next `Mult`.

Measured on `RigidBodyUnilateralContactHertzTestLM` (small strain): 12
syncs against 168 skips over 108 Newton iterations — the enforcement sync
runs once per time step (the time-dependent right-hand side) instead of
once per residual. The finite strain computations are unaffected (the
geometry refresh changes the rows at each iteration:
`PredictionFrictionTest`, 25 syncs, 0 skips). Fast tier 288/288, total time
154 s → 108 s. The FE-scale check (Cast3M Coulomb3D, sequential + parallel)
is run on the same binary.

Remaining deferred items (audit report `/tmp/opencode/audit-constraint-enforcement.md`
section 6): the work-matrix cache and the work buffers (3.1.3-3.1.4:
`mfem::SparseMatrix` cannot resize in place), the linear searches (3.1.5:
the sizes are small today), the tangent basis cache (3.1.6: touches every
friction site at once), the long-function and duplicated-block refactorings
(3.2.10-3.2.11, 3.2.13: pure refactorings of the most safety-critical code
without a protecting test layer), the override documentation sweep
(3.2.14) and the include hygiene (3.2.16).

### Deferred audit items: the tangent basis cache (3.1.6) — implemented

`computeTangentBasis` was called at 11 use sites (the exposed rows and
their right-hand side, the friction forces of the augmented Lagrangian
and of the interior point resolutions, the contact reaction), always on
the unchanged `row_normals`: the orthonormal basis of the contact plane
of a candidate row was recomputed at each site and each Newton iteration.

The basis of a row is now cached (`row_tangent_t1`/`row_tangent_t2`,
mutable: the basis is queried from const methods such as the slip
computation) and rebuilt on demand: `row_normals_generation` is
incremented at the three commits of the row normals (`buildCandidateRows`,
`refreshContactNormals`, `refreshRowGeometry` — the only writers of
`row_normals`, verified) and the per-row generation differing from it
marks the row stale. The candidate rows rebuilt (height changed) reset the
generations: the generation zero never matches the counter, which starts
at one. The computation being deterministic, the cached basis is
bit-identical to the recomputed one.

The twelfth site (`buildInteriorPointContactRows`, the normals passed by
parameter by the scope 2 caller) keeps the direct computation: the basis
of a parameter normal cannot be keyed by the candidate row index.

Fast tier 288/288. NOTE: the machine load made the timing comparisons
unreliable during this session (load average 43 from foreign compilations);
the cache is neutral-to-positive by construction (a cache hit replaces the
basis computation by a vector copy; a miss costs the original computation
plus the generation bookkeeping).

### SSNP157 interior point divergence: diagnosis (2026-12-28, session 4)

The scope 1 divergence of the SSNP157 roller-on-belt benchmark (the
PRESSING stage converges, the ROLLING stage diverges at the first time
step: residual 810 -> oscillation -> NaN) was diagnosed with temporary
instrumentation of the scope 1 path (removed: the working tree is back
to the committed state). The reproduction is on the coarse mesh
(60 x 5 elements), `MFEM_MGIS_IPM_FRICTION=1`.

**The mechanism.** The barrier equations of the friction unknowns
(`sigma(u) + mu_b g(T) = 0`, `g(T) = 2 T / (c^2 - |T|^2)`) are left
unbalanced by each advance of the schedule: at the advance `mu_b` is
multiplied by `kappa` while `T` is unchanged, so the equation residual
becomes `(1 - kappa) sigma` per component. The monolithic coupled KKT
system re-equilibrates them by moving the structure as well as the
friction forces: the structural correction of the re-equilibration grows
like `1/mu_b` along the schedule (measured on the diverging run:
`||sol_p||` = 2.25, 12.8, 172 for `mu_b` = 28248, 5649, 1129, with the
friction equation residual stuck around 8), it is distributed over the
belt (the biggest component around 10, the norm around 172), and the
application `x -= c` of that correction destroys the converged solution:
the next internal solve starts from the residual 810, oscillates and
reaches NaN.

**The scaling with the slip.** The equation residual after the advance
scales with the slip `sigma`: the PRESSING stage (no relative motion,
`sigma` ~ 0.12) survives the same schedule machinery for 30 steps; the
ROLLING stage (the rotating roller drags the belt, `sigma` ~ 3.6 at the
active rows) diverges at the first step. The body-relative slip itself is
computed correctly (the body displacement of the far belt nodes, 242 from
the rotation axis, reaches 25.4: the RK4 backward integration and the
velocity of the rotating body are correct; the active rows near the
roller carry the physical slip ~ 3, the friction forces stay inside their
balls, the cone radii are read from the normal forces).

**The stage dependence.** The structural block of the coupled system is
weak in the tangential direction of the belt: the PRESSING stage fixes
the right side horizontally, the ROLLING stage releases it (the belt is
held by the friction alone). The friction-driven structural correction,
which scales like `1/mu_b`, is amplified by that weak mode. The augmented
Lagrangian route does not exhibit the divergence: the friction forces
are loads of the structural solve, not unknowns of a coupled equation,
so the weak mode is never excited by the friction law.

**Fix directions** (none implemented: they are solver design work):

- limit the structural correction driven by the friction equations (a
  trust-region-like bound on the friction part of the coupled step);
- stagger the resolution: the structural equilibrium at the current
  friction forces, then the update of the friction forces from the
  barrier equations (a fixed point instead of the monolithic KKT);
- rescale the barrier equations by the barrier Hessian (the rows are
  dominated by the structural coupling when `mu_b` is small);
- accept the limitation: the extended route of the scope 1 resolution
  covers the structures whose tangential mode is constrained (the Cast3M
  benchmark), the friction-dominated free belts require the augmented
  Lagrangian route.

The scope 2 divergence (the PRESSING stage, the reduced SOCCP at the
benchmark scale) is a separate mechanism and was not investigated here.

### Deep audit of the interior point implementation vs. the paper (2026-12-28, session 4)

The interior point resolutions (scope 1 and scope 2) were audited against
the original paper (Acary, Armand, Nguyen, CMAME 461 Part C, 2026,
119227, hal-05551912) and the specification `ipm-soccp-spec.md`: four
parallel exploration agents (scope-2 driver, scope-2 system models,
scope-1 barrier homotopy, kinematics and signs), then every finding
re-verified against the sources (the scope-2 driver checklist was also
re-verified line by line directly after the agent's reports were truncated
twice). Report: `/tmp/opencode/audit-ipm-paper.md` (backup:
`/DISK2/tmp/audit-ipm-paper.md`).

**Verdict.** The implementation is faithful to the paper where the spec
says it is: scope 2 implements the paper's Algorithm 1 faithfully (the
stopping test, the gap-based tau update, the predictor gate, the affine
and corrector steps, the centering heuristics, the adaptive boundary
margin, the parameter defaults — all verified), the systems (22)/(34)/(35)
and the Jordan machinery are exact, and the kinematic transcription
(w_t, the row signs, the RR-7727 stick reference, the gap recovery, the
body-relative slip) is faithful. Scope 1 is the documented deviation
(spec section 9): a faithful log-barrier homotopy on the central path —
faithful to the path, but not to the paper's path-following algorithm.

**The SSNP157 scope-1 divergence is root-caused** (HIGH finding): it is
not an implementation deviation from spec 9 — the code faithfully
instantiates the monolithic solve, the unconditional schedule advance
(`std::ignore = advanceSchedule`) and the friction-limited correction
placement. The `1/mu_b` structural amplification of an un-re-equilibrated
barrier residual is a feature of the spec-9 Newton matrix `[A D; S mu_b H]`
in weak tangential modes, and the spec expects the inner Newton solve to
re-equilibrate the barrier equations at each mu_b but states no mechanism
to verify or enforce it (the barrier tolerance `p.tolerance` is dormant in
the integration; the internal solve converges on the structural residual
only). The paper's central-path theory supplies exactly the missing
safeguard (the gap-based tau update and the centering), which scope 1
dropped on the premise that an exact inner solve makes them unnecessary —
a premise the weak tangential mode falsifies; the paper's own section 6
validates more centering as the remedy near the cone boundary.

**Other findings** (ranked in the report, section 5.3): the physical
starting point of spec section 5 was never implemented (the dimensionless
paper start is used — a FE-scale robustness risk flagged by the study
note); the Slater diagnostic claimed by the spec does not exist; the
extended-route stopping test omits the kinematic residual block; the
extended `linearStep` never reports a singular factorization; the parameter
defaults deviate from the spec suggested values (theta, kappa, floor); the
predictor gate thresholds at sqrt(c1) for c1 != 1; a set of spec
documentation fixes (the Jacobian row-2 sign transcription, the q_t and du
notations, the central-path section label).

The fix directions for the HIGH finding are decision items for the
workstream owner: gate the schedule advance on a barrier-residual check,
reintroduce a centering/gap mechanism, bound the friction-driven structural
correction, or accept the limitation (the extended scope-1 route covers
the tangentially-constrained structures; the friction-dominated free belts
stay on the augmented Lagrangian route).

### Scope-2 divergence: the essential-candidate-row force scatter (2026-12-28, session 4)

The scope-2 (full contact-friction SOCCP, the paper's Algorithm 1)
divergence of SSNP157 was diagnosed with temporary instrumentation and
traced to a force-layout mismatch in the residual contribution.

**The bug.** `resolveInteriorPointContact` withholds the candidate rows
acting on an essential degree of freedom from the SOCCP (their contact
force is the boundary reaction): the resolved normal and friction forces
(`result.P`, `result.T`) are therefore compacted, one entry per withheld-
free node. They were assigned directly to `ip_contact_normal_forces` /
`ip_contact_friction_forces`, but `addFrictionContribution` — which adds
the resolved contact action to the structural residual — expects them in
the full candidate layout (`Size() == candidate_matrix->Height()`, indexed
by candidate row). When a candidate row is essential the sizes differ, the
guard "not resolved yet: no contact load" fires on every call, and the
contact reaction never enters the residual: the Newton loop monitors the
structural residual alone, which the SOCCP balances with a zero displacement
correction (the driver's equilibrium reads `B_t^T rt = res`), so the
residual froze at 0.677 and the resolution stalled at the first time step.
Cast3M does not exhibit it: it has no essential candidate row, so the
compacted layout coincides with the candidate layout.

**The fix.** The candidate row of each SOCCP node is recorded while the
node list is built (`row_of`), and the resolved forces are scattered back
to the candidate layout before they are stored (the withheld rows carry no
contact load). The scatter serves both the sequential and the parallel
route.

**Validation.** SSNP157 scope 2 progresses from the first time step (frozen
residual) to the sixteenth; the fast tier is 288/288. Cast3M scope 2 is
unaffected (no essential candidate row: the scatter is the identity).

**Remaining.** At the sixteenth time step the Mehrotra driver stops
converging (residual 0.83 after 200 iterations): the path following stalls
on a contact configuration the plain predictor-corrector cannot follow.
This is distinct from the fixed scatter bug and matches the failure mode
the paper documents (section 1.4: the central path grazes the cone boundary;
the remedy is the ANM continuation, phase 3, or the conservative centering
strategy). It is the next investigation target.

### ANM continuation: increment 1, the bilinear system (2026-12-28, session 4)

The Asymptotic Numerical Method continuation of the interior point path
following (issue #599, phase 3; the paper's Algorithms 2 and 3 and
Appendix C, extracted from hal-05551912) is being built in verified
increments on the model seam of the Mehrotra driver.

**Increment 1 — the bilinear system** (`InteriorPointContactANMSystem`,
`include/MFEMMGIS/Constraints/InteriorPointContactANM.hxx` +
`src/InteriorPointContactANM.cxx`): the contact-friction SOCCP cast as
`R(x, tau) = A x + b + Q(x, x) - tau F = 0` in the conventions of the
library residual (the state `[du; rt; wt; s]` of the extended coupled
system; the kinematic row is the opposite of the second row of the paper):

- the linear part `A x + b`: the equilibrium row `A_struct du - B_t^T rt
  + res` and the kinematic row `B_t du + w_t + E s - wt`;
- the bilinear part `Q(x, xtilde)`: the Jordan row `wt ∘ rttilde` and the
  Hadamard row `s . stilde - ell(wt) . ell(wttilde)` — the non-smooth
  equation is cast as a difference of Hadamard products so that the series
  expansion of the continuation is smooth at zero slip (the paper, eq.
  (41) and the paragraph below it);
- the barrier vector `F`: the unit of the Jordan algebra in the Jordan row
  of each node;
- the residual `R(x, tau)` and the action of the Jacobian `J(x) delta`:
  the Jordan row carries the arrow matrices `Arw(wt)` and `Arw(rt)`
  (`Arw(a) b = a ∘ b`), and the Hadamard row carries the derivative of
  `ell(wt)^2`, which is twice the tangential part of `wt` contracted with
  the tangential part of `delta_wt`, plus `2 diag(s)`.

**Validation** (`tests/InteriorPointContactANMTest.cxx`, fast tier): the
linear and bilinear parts are checked against an explicit row-major
computation independent of the library matrix operators; the bilinear form
against its linearity in the first argument; the barrier vector; the
residual decomposition `R(x,0) = A x + b + Q(x,x)` and
`R(x,tau) - R(x,0) = -tau F`; and the Jacobian against a central
finite-difference derivative of the residual — the residual being piecewise
quadratic in the state (affine linear part, quadratic bilinear part), the
central difference is exact up to round-off, so this check validates the
whole sign-sensitive assembly (arrow matrices, Hadamard block, kinematic
signs). Fast tier 289/289.

**Next increments** (the method is fully specified: Algorithms 2 and 3,
eqs. (47)-(56)): increment 2, the Taylor recurrence (order 0 shift, eq.
(48); order 1, `J xbar_1 = F`, `lambda_1 = kappa / sqrt(1 + ||xbar_1||^2)`,
`x_1 = lambda_1 xbar_1`; order k >= 2, `J xbar_k = -sum Q(x_i, x_{k-i})`,
`lambda_k = -lambda_1 (x_1^T xbar_k) / kappa^2`, `x_k = (lambda_k/lambda_1)
x_1 + xbar_k`, from a single factorization of `J`); increment 3, the
continuation loop (series evaluation at `delta a_max`, direction reversal
at the tau turning points, root finding for `tau -> 0`, roll-back +
guarded Newton refinement, radius `a_max = (tol ||x_1|| / ||x_N||)^{1/(N-1)}`);
increment 4, the integration with the Mehrotra driver (stall detection ->
ANM -> polish) and the validation on the SSNP157 step-16 stall.

## Merge of origin/master (2026-12-28)

`origin/master` (tip `ca69d63fc9`) was merged into the branch
(`b900202a56`, merge-base `5d9a2fbbdf`). Master carried a structural
refactor of the constrained-solver infrastructure which competed with
the branch's interior point work: 15 conflict hunks across 8 files.

Resolution principles:

- **Master's interface refactor wins where the branch added nothing**:
  `revert` is a pure virtual of `AbstractNonLinearSolver` with the
  defaults in `NonLinearSolverBase`; the branch's overrides
  (`ConstrainedNewtonSolver::revert` — warm-start invalidation,
  `NewtonSolver::revert`) match master's versions and are kept.
- **The prediction machinery moved**: master deleted ~860 lines of
  `NonLinearEvolutionProblemImplementation.cxx` into
  `NonLinearSolverBase.cxx`. The branch held no change to that block
  beyond the merge-base content (verified by diff against the
  merge-base), so master's version is taken; master's updated
  friction-state and multiplier comments (second review) are
  preserved.
- **The branch's API extensions are re-applied onto master's
  patterns**: `assembleCoupledSystemParallel` keeps the execution
  context and `with_friction` with master's `OptionalReference`
  return; the two prediction-path callers in `NonLinearSolverBase`
  pass the context; `computeMultiplierRowStiffnesses` keeps its
  context overload.
- **`OptionalReference` conversions**: `getCandidateConstraintMatrix`
  and `getGlobalRows` return `OptionalReference` on master; the
  branch's call sites which deduce a pointer use `.get()`. The shared
  test header `GlobalRowTieConstraint.hxx` ports master's issue #572
  width fix (the global rows span all the global true dofs).
- **Master's robustness guards are taken**: the `isfinite` checks on
  the `FrictionCoefficient` and `AccelerationEpsilon` parameters sit
  alongside the branch's tangent-basis cache, scatter fix and interior
  point friction state.

The SSNP157 work (uncommitted) was stashed across the merge and
restored on the merged `tests/CMakeLists.txt` (purely additive).

Validation: full build clean; fast tier 295/295 (master's new
axisymmetrical and pressure-boundary-condition tests, the branch's
interior point contact tests and `InteriorPointContactANMTest`).

## ANM increment 2: the Taylor recurrence (2026-12-28)

`6d193361da` implements the continuation step of Algorithm 2 of the
paper on top of the increment-1 bilinear system.

- `InteriorPointContactANMSystem::jacobianMatrix` assembles the
  jacobian of the bilinear system as an explicit sparse matrix, with
  the blocks of `jacobianApply`: constant equilibrium and kinematic
  rows, Jordan rows carrying `Arw(wt)` and `Arw(rt)`, Hadamard rows
  carrying `2 wt_T` and `2 diag(s)`. The explicit matrix lets the
  recurrence factorise once (UMFPack) and reuse it at every order.
- `InteriorPointContactANMStep::compute` runs the recurrence of eqs.
  (47)-(56): the barrier vector is shifted by the residual at the
  expansion point (eq. (48)); the first order solves `J xbar_1 = F~`
  with `tau_1^2 + ||x_1||^2 = kappa^2`; the orders `k >= 2` carry the
  bilinear terms of the lower orders with `x_k^T x_1 + tau_k tau_1 = 0`
  fixing `tau_k`; the radius follows eq. (56) and `kappa` is rescaled
  when the last coefficient degenerates.

A subtle bug was caught by the orthogonality test: the first-order
coefficient was moved into the result vector and then reused (moved-
from) in the recurrence, which silently zeroed the higher-order barrier
coefficients. The recurrence now reads the coefficient back from the
result vector.

The tests check the explicit jacobian against the matrix-free one, the
recurrence identities and the radius of convergence, and the refusal of
the inconsistent inputs. The ANM files are clang-formatted (increment 1
had left them parameter-packed). Fast tier 295/295.

**Next**: increment 3, the continuation loop (Algorithm 3): series
evaluation at `delta a_max`, error estimate, direction reversal at the
`tau` turning points, root finding for `tau -> 0`, roll-back + guarded
Newton refinement and the stopping criteria; then increment 4, the
integration with the Mehrotra driver and the validation on the SSNP157
step-16 stall.

## ANM increment 3: the continuation loop (2026-12-28)

`20c8c5df06` implements Algorithm 3 of the paper on top of the
increment-2 recurrence: `InteriorPointContactANMContinuation` follows
the central path from a stalled Mehrotra iterate toward the exact
complementarity `tau -> 0`.

Per step: the Taylor coefficients are computed, the series is
evaluated at `delta a_max`, the error is the residual (eq. (38)), and
the direction is set from the sign of the first-order barrier term so
that `tau` decreases. When the barrier becomes negative, the first root
of `tau(a)` is found by bisection (the solution). A step is accepted
when the state stays feasible (`s` positive, `(rt, wt)` in the cones,
via `InteriorPointContact::coneDet`) and its residual is below
`tolANM`; otherwise the method rolls back to the last accepted state
and refines it by a cone-guarded Newton iteration at fixed `tau`, the
correction being clipped by `InteriorPointContact::fractionToBoundary`.
Stopping criteria: radius collapse, barrier divergence above its
smallest value, its maximum, state stagnation.

The helpers `evalSeries` (Horner), `findTauRoot` (bisection),
`isFeasible` and `refine` are exposed for testing. The tests check the
series evaluation against the explicit sum, the root finder against
known roots and a sign-change-free bracket, the feasibility test, the
refinement (converged state feasible, below tolerance, a fixed point)
and the loop (terminates, drives the barrier down, refuses the
inconsistent inputs). On the small algebraic test system the first
step is rolled back and refined (its ANM point is inaccurate) and the
following steps are accepted with a monotonically decreasing barrier;
the test system's path is slow to reach `tau = 0`, so convergence on
the real problem is left to the driver integration.

**Next**: increment 4, the integration with the Mehrotra driver (stall
detection -> ANM -> polish) and the validation on the SSNP157 step-16
stall. The integration points to study: where the driver detects the
stall, how the ANM system is built from the driver state (the extended
assembly of `InteriorPointContactExtendedModel`), and how the ANM
solution is polished and returned.

## The stall rescue works: restart from the start point (2026-12-28)

`023be4dd80` — the sequential contact-friction resolutions fall back to
the ANM continuation when the Mehrotra driver stalls, on both linear
routes. Two findings shaped it:

1. **The stalled iterate is not a valid expansion point.** Diagnostics
   on the SSNP157 step-16 stall: the stalled state lies off the central
   path (kinematic residual 166, |wt| = 43, while equilibrium and
   non-smooth residuals vanish), so the series coefficients explode
   (||x_1|| = 1 vs ||x_N|| = 1.1e7), the radius collapses (0.0037) and
   the path is flat in the barrier (tau_1 = 0.0003). Following the
   paper, the continuation now runs from the driver's starting point
   (Algorithm 3: "the same starting point"), the dimensionless cone
   point with the free displacement correction.

2. **The acceptance must use the shifted residual.** The series solves
   the shifted system of eq. (48), so along the path the raw residual
   is proportional to the barrier; requiring it below tolANM rejects
   every step until the barrier decreased by orders of magnitude. A
   step is now accepted on its residual with respect to the shifted
   system — the paper's "residual on the central path" — plus
   feasibility. The raw residual drives the success test; the root
   finding closes it at tau = 0.

**Validation**: the SSNP157 roller-on-rubber benchmark with friction
and contact (60 x 5, Lagrange multipliers) completes all 30 steps —
the step-16 stall is resolved — DX(A) = -176.259 mm vs -175 mm
reference (0.72%, tolerance 1.5%). Fast tier 295/295.

**Remaining**: the parallel route (Stage 3): the parallel ANM system
(HypreParMatrix jacobian with the Hadamard rows, MUMPS factorization)
and the parallel continuation (reductions for the norms, feasibility
and the stopping criteria), wired into the parallel branch of
`RigidBodyUnilateralContact::resolveInteriorPointContact`.

---

# Siconos ANM study + the far-node decision — restart plan (2026-12-29)

> Restart note for a fresh session. The ANM continuation is implemented
> and the SSNP157 stall is rescued; what remains is (a) the far-node
> mechanism decision, (b) aligning the library ANM with Acary's
> reference implementation (studied in siconos), (c) the reduced-route
> fallback validation, (d) Stage 3, the parallel ANM. Everything
> needed to resume without re-reading is below.

## State at the pause

- Branch `582-ipm-friction-contact-study`, HEAD `28a497a19a` ("Factor
  the ANM continuation behind a linear model seam"). Chain since the
  master merge `b900202a56`: increment 2 `6d193361da` (Taylor
  recurrence), increment 3 `20c8c5df06` (continuation loop), stall
  rescue `023be4dd80` (+ notes `351319bbe3`), model seam
  `28a497a19a`. The branch is ahead of
  `origin/582-ipm-friction-contact-study`; **push awaits user
  approval**.
- Working tree (uncommitted by design — keep out of every commit):
  - `tests/CMakeLists.txt` + `tests/SSNP157RollerOnRubberTest.cxx`:
    the SSNP157 IPM test work.
  - `src/InteriorPointContactResolution.cxx`: a leftover DIAGNOSTIC
    block (stderr dump `[IPM subproblem]` of the `w_t` normal/tangent
    maxima, gap min/max, slip maxima, residual, in
    `resolveInteriorPointContact`) — the instrumentation that measured
    the far-node gaps. Keep it while the far-node work is open, or
    revert it (`git checkout -- src/InteriorPointContactResolution.cxx`);
    never commit it.
  - Untracked: `AGENTS.md`, `Testing/` (ctest output).
- Validation state: the SSNP157 scope-2 repro **passes** post-rescue —
  all 30 steps, DX(A) = -176.259 mm vs the -175 mm reference (0.72%,
  tolerance 1.5%). Fast tier 295/295.

Repro command (passes):

```bash
cd build/tests && MFEM_MGIS_IPM_FRICTION=1 MFEM_MGIS_IPM_CONTACT=1 timeout 2400 \
  ./SSNP157RollerOnRubberTest --length-elements 60 --height-elements 5 \
  --library ./libBehaviourTest.so --behaviour NeoHookeanElasticity \
  --parallel 0 --linearsolver 2 --constraint-strategy LagrangeMultipliers
```

Environment: the root partition is 100% full — **always
`TMPDIR=/DISK2/tmp`** (`TMPDIR=/DISK2/tmp make -C build build-tests
-j8`; logs to `/DISK2/tmp`). At most 8 cores. After any library change
run `make build-tests` before ctest (stale binaries mask changes).

## Open problem 1 — far contact nodes dominate the SOCCP

Diagnosis (confirmed with the instrumentation above): at the SSNP157
step-16 stall the `w_t` normal block is the gap, which is ~209 at the
far belt nodes (constant across all steps; slip there is ≤ 0.37). Far
nodes are not contact points in the paper / RR-7727 / FCLIB models —
all of them assume explicitly declared near-contact points — so **no
reference filtering mechanism exists to copy**. `buildCandidateRows`
(`src/RigidBodyUnilateralContact.cxx`) has no search distance: every
candidate node enters the SOCCP.

Candidate mechanisms (decision pending the siconos study — the user
directed the study first):

1. solve-layer clearance cutoff (drop candidates whose gap exceeds a
   multiple of a characteristic clearance/mesh size before building
   the rows);
2. upstream search distance (a `searchDistance`-style exclusion in
   `buildCandidateRows`, changing the candidate set itself);
3. a siconos-inspired approach (so far the study says siconos has no
   filtering — its problem data assumes declared contacts — but its
   refinement/roll-back machinery may navigate with far nodes present;
   confirm empirically).

The rescue (`023be4dd80`) already masks the stall (restart from the
driver's starting point + shifted-residual acceptance); the far-node
work makes the step fundamentally tractable, not just rescued.

## Open problem 2 — align the library ANM with Acary's reference

**Locations (verified identical copies).** The user's copy
`/DISK2/codes/siconos/master/src/siconos` and the study clone
`/DISK2/tmp/siconos-main` (mainline @ `5803acd`):

- Code: `numerics/src/FrictionContact/gfc3d_ipm_anm.c` (1923 lines, a
  C port of the Python reference `ipm_anm_socp.py`, citing the CMAME
  2026 paper). Map: `anm_refinement` 761, `anm_series` 807 (the Taylor
  recurrence), `anm_pade_*` 916-1059, `anm_find_root` 1060,
  `anm_history` 1100, `anm_pc_loop` 1219 (predictor-corrector), the
  main driver ~1494-1877, `gfc3d_IPM_ANM_set_default` 1877.
- Design doc: `docs/devel/GLOBAL_FRICTION_CONTACT.md`, §GFC3D_IPM_ANM
  at line 2319+. **Still unread**: "Degeneracy at the end of the path
  (Chute)" at 2471+, "Regularization u = Hᵀv + b + εr" at 2569+, and
  the IPM_SNM/FP sections 1582-2318 (the non-ANM solvers + polishing).
- Adjacent: `gfc3d_ipm_fp_internal.h`, `gfc3d_Solvers.h`,
  `gfc3d_existence.h`, `fc3d_Path.c`,
  `numerics/src/optimization/JordanAlgebra.h`.

**Verified: our homotopy matches his.** His
`R(x) − μ(F + R0) = 0` with `R0 = R(x0)/μ0 − F` is
`R(x) − μ·R(x0)/μ0 = 0` — identical to our eq. (48) shift. The
difference is entirely in the **continuation management**, which our
increments 2-3 lack:

| Mechanism | siconos | library (current) |
|---|---|---|
| Roll-back at first change of monotony of μ(a) | yes; direction reversed only if the change repeats (= true turning point) | direction set once from the sign of τ₁ |
| Periodic roll-back | every 10 steps while residual > 1e-5, then every 50 | none |
| Roll-back ring | 10 entries, undo up to 5 | single last-accepted state |
| Refinement | fixed-μ IPM, ≤ 10 iter, tol 1e-16, step to 0.99 of the cone boundary, then `R0 += R(x,μ)/μ` | cone-guarded Newton, looser tol |
| Stuck detection | 10 consecutive no-progress steps (μ reused within a 16-step window, or movement < 1e-10 relative) → flag, **best point returned** | stagnation stop only |
| Rescaling | consistent version (x₁ kept up to date; the Python reference kept a stale x₁ — a bug) | κ rescaled when the last coefficient degenerates (verify consistency) |
| Series parameters | N = 25, tol_series = 1e-16 | N = 8, tolANM = max(1e-6, 1e3·driver tol), κ₀ = 1 |
| Pivot threshold | partial pivoting with a DBL_EPSILON threshold: no-pivot LU loses ~9 digits at the path end (Arrow(u) ~1e-9) | none (UMFPack default) |
| Pade step extension | t up to 20× the polynomial step, ratio 1.02, shorten 8, tol 1e-6; safeguard: inside the cones, μ > 0, s ≥ 0, homotopy residual ≤ 10× the polynomial point's | none |
| Success metric | **original-problem error** (per-contact natural map), not the system residual; best point tracked | raw residual + feasibility |
| Polishing | NSN/Newton stage after ANM (Chute: ANM 4.9e-6 → polished 3.3e-9) | none |
| Hybrid start | predictor-corrector loop first (switch at error 1e-6 / μ_end 3.06e-11), then the series from its end point or checkpoints; fall back to older checkpoints, last from the starting point, when the series fail | direct from the starting point (the rescue) |

Doc quote (why these matter): *"These three features (rescaling,
roll-back at the first change of monony, periodic roll-back over the
whole run) are what made the reference solve Chute."* Chute is exactly
our step-16 failure class: the central path not monotone in μ, where
the SNM/FP solvers stall at error 6-8 and ANM+polish reaches 3.3e-9.

Constants (`gfc3d_ipm_anm.c`): `ANM_HISTORY 10`, `ANM_ROLL_BACK_MAX 5`,
`ANM_REFINEMENT_MAX_ITER 10`, `ANM_PADE_T_MAX 20.0`,
`ANM_PADE_T_RATIO 1.02`, `ANM_PADE_SHORTEN 8`,
`ANM_ROLL_BACK_PERIOD_FAR 10`, `ANM_ROLL_BACK_PERIOD_NEAR 50`,
`ANM_ROLL_BACK_ERROR_NEAR 1e-5`, `ANM_FLATNESS 1e-20`,
`ANM_STUCK_STEPS 10`, `ANM_STUCK_WINDOW 16`, `ANM_STUCK_REL 1e-10`,
`ANM_ROOT_SAMPLES 100`, `ANM_POLISH_MAX_ITER 100`; predictor-corrector:
`ANM_PC_KMAX 4`, `ANM_PC_ETA 0.1`, `ANM_PC_THETA 0.1`,
`ANM_PC_GROW 1.5`, `ANM_PC_ATTEMPTS 40`, `ANM_PC_MAX_RESTARTS 10`,
`ANM_PC_MAX_STEPS 600`, `ANM_PC_CK_MAX 8`, `ANM_PC_CK_RATIO 3.0`.

Defaults (`gfc3d_IPM_ANM_set_default`): max_iter 5000, tol 1e-12,
degree 25, tol_series 1e-16, arc_length 1.0, starting point scale 10.0,
tol_refinement 1e-16, pade_tol 1e-6, PC_SWITCH_ERROR 1e-6,
PC_MU_END 3.06e-11, PC_SMOOTHING 1.0.

His model layout: x = (u, r, s, v) with `ANM_U = 0`, `ANM_R = nd`,
`ANM_S = 2nd`, `ANM_V = 2nd + n`; P = diag(1, μ, μ); F = (0, 2e, 0, 0);
μ0 = uᵀr/nd.

## Library ANM conventions (do not re-derive)

- State `[du (m); rt (nd); wt (nd); s (n)]`, nd = n·d (the extended
  coupled-system layout); the library kinematic row is −(paper row 2);
  the Hadamard recast is `s·s − ell(wt)·ell(wt)` (matches the paper's
  `s² − |u_T|² = 0`).
- `jprod` / `tangentialNorm` / `coneDet` / `coneStepBound` /
  `fractionToBoundary` / `isConeStateFeasible` are public statics of
  `InteriorPointContact`.
- `mfem::Vector::operator*` is the dot product, `*=` scales; there is
  no `Dot`/`Scale`/resize-on-Mult — pre-size outputs before `Mult`.
- ANM files: `src/InteriorPointContactANM.cxx`,
  `include/MFEMMGIS/Constraints/InteriorPointContactANM.hxx`, tests
  `tests/InteriorPointContactANMTest.cxx` (fast tier).
- Driver + routes: `src/InteriorPointContact.cxx` (Mehrotra driver,
  extended/reduced/parallel models, `addExtendedBlocks` 684-692,
  parallel K assembly 863-913);
  `src/InteriorPointContactResolution.cxx` (`runANMFallback`, wired on
  both sequential routes by `023be4dd80`);
  `src/RigidBodyUnilateralContact.cxx`
  (`resolveInteriorPointContact` sequential ~3716, parallel ~3690;
  `buildCandidateRows`; the `updateActiveSet` IPM early return ~1934 —
  the active set is inert for IPM by design).

## Plan (ordered)

1. **Finish the siconos study** (read-only): the doc sections Chute
   (2471+), regularization (2569+), IPM_SNM/FP (1582-2318, the
   polishing); skim the contact-set / w handling in `gfc3d_ipm_anm.c`,
   `gfc3d_ipm_fp_internal.h`, `gfc3d_Solvers.h` (how M, H, w, b are
   formed for FE-like problems; confirm there is no far-node handling
   anywhere).
2. **Decide + implement the far-node mechanism** (candidates above).
   Validate: the SSNP157 step-16 behaviour + fast tier.
3. **Align the library ANM with siconos** (table above): event-driven
   roll-back + ring, periodic roll-back, stuck/stall detection with
   best-point return, refinement upgrade (tol 1e-16, 0.99 cone bound,
   ≤ 10 iter, R0 update), consistent rescaling, pivot threshold, Pade
   extension, original-problem success metric, polishing stage. Keep
   the model seam (`InteriorPointContactANMModel`): all of this sits
   behind it.
4. **Re-validate**: the SSNP157 repro (must keep passing; ideally the
   ANM fallback becomes unnecessary or much cheaper) + fast tier
   295/295.
5. **Reduced-route fallback validation**: `runANMFallback` is wired on
   both sequential routes (`023be4dd80`) but only the extended route
   was exercised (the SSNP157 repro default). Force the reduced route
   (parameter) and validate.
6. **Stage 3 — parallel ANM**: the parallel ANM model implementing the
   seam (HypreParMatrix jacobian with Hadamard rows via
   `assembleCoupledSystemParallel` + a `hadamard_rows` flag — header
   signatures were prepared then reverted; glue in the parallel branch
   of `RigidBodyUnilateralContact::resolveInteriorPointContact`);
   reductions for the norms, feasibility and stopping; MUMPS
   (`--linearsolver 6`; the parallel IPM requires MUMPS — issue #610,
   the HypreFGMRES stagnation, is pre-existing and independent).
   Validate: a two-rank agreement test (`InteriorPointContactParallel
   TestP`-style), then SSNP157/Cast3M parallel.
7. **Discipline**: detailed prose commit messages; keep
   `tests/CMakeLists.txt`, `tests/SSNP157RollerOnRubberTest.cxx` and
   the diagnostic block in `src/InteriorPointContactResolution.cxx`
   out of every commit; `progress-582.md` notes commits are fine;
   clang-format; doxygen rules (no uppercase after commands, no
   `\brief` duplicating `\return`); never inline virtual functions;
   re-verify every subagent finding against the sources before
   acceptance; **push only on user approval**.

## Siconos study: conclusions and decisions (2026-12-29, session 5)

The study of the restart plan item 1 is DONE. Sources read (all
re-verified against the sources, no agent reports):
`GLOBAL_FRICTION_CONTACT.md` sections GFC3D_IPM_ANM (2319-2780), the
Chute hybrid section (2783-3123), the rescaling section (3127-3149),
the polishing sections (2007-2065); `gfc3d_ipm_anm.c` (the model,
`anm_refinement` 761, `anm_series` 807, the Pade block 886-1058,
`anm_find_root` 1060, the predictor-corrector 1160-1493, the driver
1494-1875, the defaults 1877-1897). The two copies (`/DISK2/codes/
siconos/master` and `/DISK2/tmp/siconos-main`) carry the same file.

### Far-node decision: solver-layer clearance cutoff (mechanism 1)

The study confirms: **siconos has no filtering of any kind** — the
GFC3D problem data (`M`, `H`, `q`, `b`) is an input with every contact
already declared; no search distance, no gap cut anywhere in
`gfc3d_ipm_anm.c`, `gfc3d_Solvers.h`, `gfc3d_ipm_fp_internal.h` or
`fc3d_Path.c`. Its robustness machinery (roll-backs, Pade, stuck test)
navigates the path with all declared contacts present, as our rescue
demonstrates.

Decision: **mechanism 1, the solver-layer clearance cutoff** — the
interior point resolution withholds the candidate rows whose physical
gap at the current estimate exceeds a generous multiple of the
characteristic mesh length before building the SOCCP rows. Reasons:

- it is scoped to the interior point resolution: the augmented
  Lagrangian route, the candidate set and the active-set method are
  untouched (zero regression risk on the established benchmarks);
- it aligns the SOCCP with the model of the paper / RR-7727 / FCLIB
  (declared near-contact points): the far candidates are open nodes
  (gap ~ 209 on SSNP157) whose reaction is ~ tau/gap ~ 0 at the
  solution — dropping them changes the converged solution only by
  their vanishing contribution;
- it removes the scale disparity which dominates the kinematic block
  of the stopping test and the conditioning of the Jordan system
  (the gap enters `w_t` unscaled in the rescaled rows);
- the converged solution is unaffected: an outer Newton iterate
  re-resolves with the gaps at the new estimate, so a node which
  approaches contact is re-admitted at the next iterate; a node with a
  negative gap (penetrating) is always below the cutoff.

The characteristic length is the maximal edge length of the boundary
elements of the contacted boundary attributes, computed once in the
constructor (the constraint does not keep the mesh: it is computed
from `getMesh(fed)` at construction). The multiple is a named constant
(generous: the SSNP157 gap distribution is bimodal, ~0.1 at contact
against ~209 far, so any multiple in between separates the two; ten
times the characteristic length is the contact-search convention).
The cutoff is an internal detail of the interior point resolution, not
a modelling parameter: it is documented in the class documentation
rather than exposed as a parameter.

### Alignment of the library ANM with the siconos reference: decisions

The alignment table of the restart plan is confirmed by the code. The
mechanisms to implement behind the model seam (the model seam of
`28a497a19a` is kept: all of this sits behind
`InteriorPointContactANMModel`):

1. **Roll-back ring + event-driven roll-backs**: a ring of 10 accepted
   states, undo up to 5 steps; a roll-back restores a history point,
   refines it at fixed tau (the fixed-mu IPM of the library is
   `InteriorPointContactANMContinuation::refine`) and re-anchors the
   homotopy (the library re-anchors at each step already: the shifted
   vector `F~ = F + R(x0, tau0)/tau0` of eq. (48) is rebuilt from the
   current point — this is the siconos option B of the roll-back study,
   kept because the acceptance test is on the shifted residual).
   Events: a change of monotony of tau(a) within a step (the sign of
   the first-order coefficient against the derivative at the step
   end): roll back, and reverse the direction only when the next step
   sees the change again (a true turning point); periodically, every 10
   steps while the residual is above 1e-5, then every 50; when tau < 0
   or a cone is left (try the root of tau(a) as an end point first);
   when s < 0.
2. **Stuck detection with best-point return**: 10 consecutive steps
   without progress — a step starts from a tau already used within the
   last 16 steps (a replayed cycle) or it moves the state and tau by
   less than 1e-10 relative (a collapsed series). On stuck: stop and
   return the best point (the smallest residual seen).
3. **Refinement upgrade**: the fixed-tau refinement goes to 0.99 of
   the cone boundary (not 1.0), at most 10 iterations, tolerance
   1e-16 (a parameter), then the homotopy is re-anchored through the
   refined point.
4. **Consistent rescaling**: the series parameter is rescaled within
   the recurrence when a coefficient leaves [1e-100, 1e100] (the term
   k is multiplied by rho^k, the scaling updated consistently — the
   C port keeps the first-order coefficient up to date, the Python
   reference kept it stale); the arc length of the next step is adapted
   when the last coefficient leaves [1e-10, 1e10] (the library already
   rescales kappa at the end of the recurrence: kept, made consistent
   with the within-recurrence rescaling).
5. **Pivot threshold**: NOT ported — it is a CSparse no-pivot LU
   remedy (keep the diagonal pivot when |x_kk| >= eps max|x_ik|; the
   no-pivot factors lose ~9 digits at the path end where the arrow
   matrices are ~1e-9). The library factorizes the ANM Jacobian with
   UMFPack (partial pivoting), which does not have the defect; the
   sequential extended route uses the same solver. Documented.
6. **Pade step**: the [N-1/N-1] approximant with a denominator common
   to all the unknowns and to tau, built from one QR (modified
   Gram-Schmidt with reorthogonalization) of the scaled terms; the
   step is the largest t in [1, 20] scanned by 1.02 with
   |P_N(t) - P_{N-1}(t)| <= tol |P_N(t) - y_0| and both denominators
   positive on [0, t]; the safeguard: the Pade point inside the cones,
   tau > 0, s >= 0 and the homotopy residual at most 10 times the
   polynomial point's (+1e-13 ||x||), t brought back towards 1 at most
   8 times, the polynomial step otherwise. The degree must be >= 4 for
   it; the library order is 8 — the order goes to the siconos 25 with
   the solves cheap (one factorization, no refinement): the Pade step
   shortens the path by a factor ~2.5 on the Chute problems.
7. **Original-problem success metric + best point**: the error is the
   residual of the system at the point (eq. (38) of the paper, the
   library metric — the velocity-level natural map of siconos has no
   counterpart in the displacement-level incremental SOCCP: the
   equilibrium and the kinematics are the residual blocks); the best
   point (the smallest residual seen) is tracked and returned on
   failure or stuck.
8. **Polishing stage**: the siconos polish is an NSN (semismooth
   Newton on the Alart-Curnier function) on the original problem, 100
   iterations — the library has no NSN. The faithful analogue: a
   cone-guarded Newton iteration on the system at tau = 0 (the exact
   complementarity `wt (.) rt = 0`, the Hadamard recast keeping the
   system smooth except at zero slip), at most 100 iterations, its
   point replacing the continuation point only when its tau = 0
   residual is smaller (the siconos acceptance rule).
9. **Hybrid predictor-corrector**: NOT ported — it is an option of the
   siconos solver (the default is the plain ANM). The library already
   has the hybrid composition: the Mehrotra driver follows the bulk of
   the path, the ANM continuation takes over when the driver stalls
   (the rescue of `023be4dd80`). The siconos PC loop would add a
   third path-following scheme; documented as not ported.

Constants to port (verified in `gfc3d_ipm_anm.c`): ANM_HISTORY 10,
ANM_ROLL_BACK_MAX 5, ANM_REFINEMENT_MAX_ITER 10, ANM_PADE_T_MAX 20.0,
ANM_PADE_T_RATIO 1.02, ANM_PADE_SHORTEN 8, roll-back periods 10/50
with the error threshold 1e-5, ANM_FLATNESS 1e-20, ANM_STUCK_STEPS 10,
ANM_STUCK_WINDOW 16, ANM_STUCK_REL 1e-10, ANM_ROOT_SAMPLES 100,
ANM_POLISH_MAX_ITER 100; defaults: max_iter 5000, tol 1e-12, degree
25, tol_series 1e-16, arc length 1, starting point scale 10,
refinement tol 1e-16, Pade tol 1e-6.

### The plan, updated

1. ~~Finish the siconos study~~ DONE (this section).
2. Far-node mechanism: implement the solver-layer clearance cutoff
   (this section's decision), validate: SSNP157 step-16 behaviour +
   fast tier.
3. Align the library ANM: the mechanisms 1-8 above (the order of
   implementation: the recurrence rescaling and the refinement upgrade
   first — they are the basis of the roll-backs; then the roll-back
   ring and the events; then the stuck detection and the best point;
   then the Pade step; then the polishing). Re-validate: SSNP157
   repro + fast tier + the ANM unit tests extended for the new
   mechanisms.
4. Reduced-route fallback validation: force the reduced route
   (parameter) and validate.
5. Stage 3 — parallel ANM: the parallel ANM model implementing the
   seam (the HypreParMatrix Jacobian with the Hadamard rows, MUMPS),
   the reductions for the norms, the feasibility and the stopping
   criteria, wired into the parallel branch of
   `resolveInteriorPointContact`; validate: a two-rank agreement test,
   then SSNP157/Cast3M parallel.

## Session 6 (2026-12-29): far-node cutoff, ANM continuation increments, the SSNP157 verdict

Three commits landed on `582-ipm-friction-contact-study` (each verified:
the algebraic tests, the fast tier 295/295, and for the cutoff the FE-scale
Cast3M scope-2 benchmark):

- `969c4b0bd6` — the continuation accepts the feasible steps and tracks
  the best point; the series is rescaled consistently. The acceptance gate
  (shifted residual below `tolANM`) sat at the series truncation error: an
  accurate step slightly above the tight tolerance was rejected, rolled
  back to the same expansion point and recomputed — a roll-back loop that
  stagnated the continuation at the starting barrier. The acceptance is
  now the feasibility of the ANM point (the siconos event-driven
  acceptance); the residual with respect to the shifted system is a
  diagnostic. The best point (smallest residual) is tracked and returned
  on failure. The series is rescaled within the recurrence (a coefficient
  leaving [1e-100, 1e100] rescales the parameter, the terms kept up to
  date — the consistent version of the reference). The dead `tolANM`
  parameter was removed.
- `e798324029` — the far-node clearance cutoff (the decision of the study
  section above): the interior point resolution withholds the candidate
  nodes whose clearance exceeds ten times the characteristic boundary
  length. Verified at FE scale: `Cast3MCoulomb3DTestIPMContact` passes.
- `941ada10f8` — the roll-back ring and the continuation management
  events of the siconos reference: the history is a stack of the visited
  states (the roll-back pops it instead of restoring the expansion point,
  which was a no-op), the periodic roll-back, the stuck detection with
  the best-point return, the 0.99 cone margin of the refinement. The
  direction stays the sign of the first-order barrier coefficient (the
  turning-point reversal is left for a path with folds).

### The SSNP157 scope-2 verdict: the stall is a series divergence, not a
### candidate-set or continuation-management problem

The far-node cutoff and the continuation management were each tested on
the SSNP157 scope-2 repro (60 x 5, `MFEM_MGIS_IPM_CONTACT=1`), alone and
combined, at several cutoff factors (cutoff 50/10/1 and disabled). The
run stalls at the PRESSING step 16 in every configuration. The diagnosis
(the per-step continuation trace, since removed):

- with the cutoff at 50 (54 of 121 candidates kept): the continuation
  progresses (the barrier 1.01 -> 0.96) but the residual stalls at ~45
  (the largest retained gap) and the radius of convergence collapses
  (0.65 -> 0.003): the series coefficients grow, the steps shrink;
- with the cutoff at 10 (21 kept): the series degenerates at the expansion
  point (the last coefficient ~1e-97, the radius explodes to 1e12) — the
  aggressive cutoff makes the reduced problem degenerate;
- with the cutoff disabled (120 kept): the same stall as at 50.

The residual is dominated by the kinematic block of the open (far) nodes:
their gap enters `w_t` unscaled, the starting point (the dimensionless
cone point) is far from the central path there, and the series around the
starting point diverges before the path is reached. The Mehrotra driver
itself reaches a residual of 0.83 at step 16 (it makes Newton progress
before stalling); the continuation from the dimensionless starting point
does less well (~45), so the fallback is worse than the driver it rescue.

Conclusion: the step-16 stall is a degeneracy of the central path near the
solution (the siconos "Chute" class: contacts grazing the cone boundary,
the path not monotone, the series limited by the round-off), not a
candidate-set or continuation-management defect. The remedies the study
identified are the ones the library lacks: a polishing stage (the siconos
NSN, a semismooth Newton on the Alart-Curnier function, 100 iterations —
the library has no NSN) or a continuation with the turning-point reversal
and the Pade step extension. The cutoff and the roll-back ring are
robustness improvements (they fix the roll-back loop and condition the
subproblem) but they do not repair this stall.

The SSNP157 scope-2 repro is therefore left failing at step 16; it is the
known-hard case the restart plan hoped the far-node work would open. The
scope-2 resolution itself is validated by `Cast3MCoulomb3DTestIPMContact`
(the FE-scale benchmark, passing). The SSNP157 scope-1 (friction-only)
divergence was root-caused in an earlier session and is a separate
mechanism (the weak tangential mode of the free belt).

### Next steps (updated)

1. ~~Far-node mechanism~~ DONE (the cutoff, `e798324029`).
2. ~~Align the library ANM (the core management)~~ DONE in part (the
   acceptance, the rescaling, the roll-back ring, the events, `969c4b0bd6`
   and `941ada10f8`). Remaining, in the order of the study: the Pade step
   extension, the turning-point reversal, the polishing stage (the NSN —
   a new solver, the largest remaining item, and the one the SSNP157 stall
   needs).
3. Reduced-route fallback validation: force the reduced route and
   validate (the ANM fallback is route-independent — it always runs on the
   extended system — so this validates the reduced driver and the mapping
   back; a unit test on `InteriorPointContactResolution::solve` with
   `Route::reduced` against the extended route).
4. Stage 3 — parallel ANM: the parallel ANM model implementing the seam
   (the HypreParMatrix Jacobian with the Hadamard rows, MUMPS), the
   reductions, wired into the parallel branch of
   `resolveInteriorPointContact`; validate: a two-rank agreement test,
   then SSNP157/Cast3M parallel.

### Addendum (end of session 6)

The reduced-route validation landed (`339242c2e2`): the reduced route
(the dense Schur condensation) runs the resolution test cases and matches
the extended route on the reactions, the contact load and the displacement
correction. The ANM fallback is route-independent (it always runs on the
extended system), so this validates the reduced driver and the mapping
back; the continuation itself is covered by `InteriorPointContactANMTest`.
The reduced route at FE scale is not a practical target (the SSNP157
scope-2 repro stalls at step 16 on any route; the dense condensation does
not scale to the Cast3M mesh). Fast tier 295/295.

Final state of the session — the paper's algorithm (the Mehrotra driver,
the ANM Taylor recurrence and the ANM continuation loop, sequential) is
implemented and validated; landed this session: the continuation
acceptance/best-point/consistent-rescaling (`969c4b0bd6`), the far-node
clearance cutoff (`e798324029`), the roll-back ring and the continuation
management events (`941ada10f8`), the reduced-route validation
(`339242c2e2`). Verified: fast tier 295/295, `Cast3MCoulomb3DTestIPMContact`
(the FE-scale scope-2 benchmark), the ANM algebraic tests.

What remains, in the order of the study:

1. **Stage 3 — the parallel ANM**: the parallel ANM model implementing the
   seam (the HypreParMatrix Jacobian with the Hadamard rows, MUMPS), the
   global reductions (the seam already exposes them), wired into the
   parallel branch of `resolveInteriorPointContact` (which currently has no
   ANM fallback); validated by a two-rank agreement test, then the
   Cast3M/SSNP157 parallel runs. A multi-session effort (the parallel
   Mehrotra took three to four sessions).
2. **The polishing stage**: the siconos NSN (semismooth Newton on the
   Alart-Curnier function, 100 iterations) — a new solver the library does
   not have. It is the one remedy the SSNP157 step-16 stall needs (the
   continuation endpoint is limited by the degenerate contacts); the
   library has no NSN, so this is the largest remaining item after the
   parallel route.
3. **The Pade step extension and the turning-point reversal**: the
   remaining continuation-management mechanisms of the reference (longer
   steps, folding paths). The Pade step is unit-testable against the
   series; the turning-point reversal needs a path with folds, of which the
   library has none (the SSNP157 stall is a divergence, not a fold).

## Session 6 (cont.): continuation management completed, NSN is the next step

The continuation-management mechanisms of the siconos reference are now
in place, except the two items below:

- landed this session on top of the earlier increments: the roll-back
  ring and the events (`941ada10f8`), the best-point tracking and the
  consistent rescaling (`969c4b0bd6`), and the direction reversal at the
  confirmed turning points (`8b31a4e5e2`). The continuation now follows
  the siconos management: roll-backs at the first change of monotony of
  the barrier (reversal when the fold is confirmed), periodic roll-backs,
  stuck detection with the best-point return, the consistent rescaling of
  the series, the 0.99 cone margin of the refinement.

**Deferred: the Pade step extension.** Studied in full (the reference
`anm_pade_*` in `gfc3d_ipm_anm.c`: the [N-1/N-1] approximant with a
common denominator, the QR of the scaled terms, the scan of t up to 20
with the polynomial-consistency test, the safeguard). It is deferred
because its benefit is a shorter path on problems the continuation
already follows (2 to 3 times fewer steps on the siconos Chute class),
and it does not address the failure that is actually blocking: the
SSNP157 step-16 configuration, where the series diverges before the path
is reached (see below). It is a speed-up, not a remedy, and the
continuation is only a fallback in the library.

**The next step: the NSN polishing stage.** The user marked it as the
next step. It is the semismooth Newton polish (Alart-Curnier function,
Goldstein-Padé line search, Levenberg-Marquardt fallback) that the
siconos reference runs after the ANM (100 iterations for the ANM). It is
a new solver the library does not have.

### The SSNP157 step-16 finding (important for the NSN decision)

A feasibility study was run on the step-16 stall (temporary
instrumentation, since removed). The Mehrotra driver stalls at the
barrier tau = 0.47 after 200 iterations (a converging interior point
method drives the barrier toward the 1e-10 inner tolerance), and at that
stalled point the residual of the tau = 0 system (the contact-friction
problem) is 33 — far from any solution. Fixed-barrier Newton refinement
fails at every barrier tried (0, 1e-4, 1e-2, and the driver's own 0.47):
the stall point is not refinable. The direction reversal (landed) does
not change this: the failure is a severe series divergence, not a fold.

This matches the siconos "Chute" degeneracy: the central path grazes the
cone boundary, contacts are undecided (r_i and u_i both ~ sqrt(mu)), and
the reference itself only reaches a round-off floor there (~3e-9
per-contact, ~1e-11 per-vector) even with the full ANM + Pade + NSN
machinery — not machine precision. The siconos doc is explicit: "The
degeneracy is a property of the friction problem near its solution, not
of a few specific contacts."

Implication for the NSN decision: the NSN polish is the right next step
(it is the reference's remedy for the undecided contacts), but on a
Chute-like configuration it settles the contacts to a floor, it does not
drive the residual to the 1e-10 inner tolerance. If the SSNP157 step-16
configuration is Chute-like, the 1e-10 inner tolerance may itself be
beyond reach for any of these methods, and the question becomes whether
that tolerance is appropriate for a degenerate configuration, or whether
a different strategy is needed there. The NSN should be implemented and
tried, with this expectation.

## Session 7: the NSN polishing stage is implemented

The polishing stage the siconos reference runs after the ANM is now in
the library: `InteriorPointContactPolish` (in
`include/MFEMMGIS/Constraints/InteriorPointContactANM.hxx` and
`src/InteriorPointContactANM.cxx`), committed `01f9c8d14f`.

It is a globalized Newton iteration on the system at a fixed barrier.
The Newton direction solves `J delta = -R` with the jacobian factorized
at the current state (the `InteriorPointContactANMModel` seam, so the
sequential bilinear system and the parallel coupled system share it).
Two globalizations keep the iteration from oscillating where a plain
Newton stalls:

- a backtracking line search on the residual norm: the first step that
  decreases the residual is accepted, the step is halved otherwise, and
  the iteration stops below `alphaMin`;
- the fraction to the cone boundary (`coneStepLimit`) caps the step so
  the state stays feasible.

The polish reports the refined state, its residual, the convergence
flag and the number of iterations, and it terminates (rather than
diverges) on a singular jacobian, a non-finite direction, an infeasible
input or a stalled line search.

Design notes:

- The library's SOCCP system at tau = 0 is smooth (the Hadamard
  reformulation `s.s - |wt_T|^2 = 0` has the smooth derivative
  `2 wt_T`); the nonsmoothness is in the cone complementarity, not the
  equations. So the siconos Alart-Curnier function is not needed here:
  the polish is a plain globalized Newton on the residual, which is the
  faithful analogue for this formulation. The Levenberg-Marquardt
  fallback of the siconos NSN is not added: the line search already
  globalizes the iteration, and the LM would only matter where the
  jacobian is singular, which the polish treats as a termination.
- The polish is a standalone stage; wiring it into the resolution
  (calling it after the ANM fallback, or after a stalled Mehrotra) is
  the next integration step, not part of this commit.

Verified: InteriorPointContactANMTest passes (the polish converges at a
fixed barrier, a converged state is a fixed point, an infeasible input
terminates); fast tier 295/295.

## Session 7 (cont.): the polish is wired in; SSNP157 step-16 still blocked

The polish is wired into the resolution as a recovery stage of the ANM
fallback (`600ee9396a`): when the continuation does not reach the
solution, its best point is refined at tau = 0 by the globalized Newton
iteration. The fast tier is unchanged (295/295): the stage only runs on
the failure path.

### The SSNP157 step-16 evaluation (temporary instrumentation, removed)

The stage runs on the step-16 configuration but does not recover the
solution. The instrumented run gives:

- the continuation starts at tau_start = 1.01 and returns its best point
  at tau = 0.96 after the full 300 steps — the series diverges almost
  immediately, so the best point is essentially the starting point;
- the polish, started from that far state at tau = 0, runs 5 iterations
  and stalls at a residual of 41 (it does not reach the tolerance, nor
  even the siconos Chute floor of ~3e-9).

So the polish is the right stage but it needs a continuation that gets
close first. The blocker is confirmed to be the series divergence of the
continuation near the degenerate contacts, not the polish: there is no
good starting point to polish. The deferred Pade step extension — which
extends the path radius against the series divergence — is the candidate
to get the continuation close; until then the step-16 configuration is
beyond reach, consistent with the siconos finding that the degeneracy is
a property of the friction problem near its solution.

Options for the next step, in order of promise:

1. implement the Pade step extension (the deferred item), which is the
   siconos mechanism that keeps the continuation following the path on
   the Chute class;
2. investigate why the continuation diverges at the first steps on this
   configuration (the expansion order N, the arc-length kappa, the
   roll-back behaviour);
3. accept the configuration as Chute-like and beyond the 1e-10 tolerance,
   and treat the polish as the settling stage it is.

## Session 7 (cont.): the Pade extension is implemented; the path blocker is a path singularity

The Pade step extension is implemented and committed (`d8fa5bae90`):
`InteriorPointContactANMPade` builds the [N-1/N-1] rational approximant of
each ANM step (modified Gram-Schmidt of the scaled series terms, the
denominators read from the triangular factor, the scan of the step length
with the polynomial-consistency test, the feasibility/residual safeguard),
ported from the siconos `anm_pade_*`. It is gated by the new continuation
parameter `padeTol` (the siconos default 1e-6 in the ANM fallback, zero
elsewhere). The fast tier is unchanged (295/295).

### The Pade works but does not reach the solution

On the SSNP157 step-16 configuration the extension walks the path about
ten times faster — the continuation reaches the same barrier in 31 steps
instead of 300, each step extended 3 to 7 times (the siconos Chute class
gets 2 to 3.4) — but it does not reach the exact complementarity. This
confirms the earlier assessment recorded above: the Pade is a speed-up of
the path following, not a remedy for the blocker.

### The path blocker: a singularity of the central path, not a small radius

A per-step trace of the continuation (temporary instrumentation, removed)
shows why. Starting from tau = 1.01 the radius of convergence collapses:
amax = 0.65, 0.52, 0.38, 0.27, 0.19, 0.12, 0.07, 0.045, 0.028, 0.016,
0.009, ... down to 8.8e-4 at step 16, while the residual of the system
stays pinned at 45 to 47 and the barrier barely moves (1.01 -> 0.965). The
first-order barrier coefficient tau_1 falls to 1e-4, the ANM approaches
tau = 0.965184 asymptotically, the path direction is reversed at the
confirmed turning point, and the state then freezes — identical tau,
residual and amax at every step (a roll-back loop at a fixed point) —
until the stuck detection returns the best point.

amax -> 0 means the series diverges: the central path has a degeneracy
near tau = 0.965 that the continuation approaches but cannot pass. The
Pade extends the radius of a convergent series; it cannot resolve a true
path singularity, which is what the residual floor (45, nowhere near the
tolerance) records. So the step-16 configuration is bounded by a
singularity of the path itself, not by the step size.

### Differences from the siconos reference (candidate leads)

The siconos ANM differs in three ways that could matter for this
configuration:

1. the starting point puts the tangential components of the reaction and
   the kinematic vector on OPPOSITE signs (r_T = -0.1, u_T = +0.1), while
   the library uses the same sign for both — the starting point may lie on
   a different branch of the path;
2. the siconos reference has an optional hybrid path following: a
   predictor-corrector loop first, then the ANM series from its end point
   or from a checkpoint, which the library does not have;
3. the siconos model carries a smoothing parameter (smooth_mu) at the
   starting point.

None of these is known to remove the singularity; resolving the blocker
would require establishing whether the singularity is a property of the
friction problem near its solution (as the siconos doc states for the
degeneracy) or an artifact of the library formulation, which needs a
side-by-side study of the two path following setups.

## Session 7 (cont.): the deep audit task — restart note (2026-12-29)

> Restart note for a fresh session. The task is the **deep audit of the
> differences between the current MFEM/MGIS interior point implementation
> and (a) the paper (Acary, Armand, Nguyen, CMAME 461 Part C, 2026,
> 119227, hal-05551912v2) and (b) the siconos sources**. The opposite-sign
> start experiment was run and reverted (it did not fix SSNP157 step-16);
> the working tree is back to the committed state.

### State at the pause

- Branch `582-ipm-friction-contact-study`, HEAD `eaa56eac38`. Chain since
  the polish: `01f9c8d14f` (the globalized Newton polish), `600ee9396a`
  (the polish wired into the ANM fallback), `d8fa5bae90` (the Pade step
  extension), plus the notes `cc6fe09728`, `31ce0f3884`, `eaa56eac38`.
  The branch is ahead of origin; **push awaits user approval**.
- Working tree: only the intentionally-kept-out files
  (`tests/CMakeLists.txt`, `tests/SSNP157RollerOnRubberTest.cxx`) and the
  untracked `AGENTS.md`, `Testing/`. `src/InteriorPointContact.cxx` is
  clean (the sign experiment reverted with `git checkout --`).
- Validation state: fast tier 295/295; `InteriorPointContactANMTest`
  passes. The SSNP157 scope-2 repro **fails at step 16** (the known-hard
  case): the Mehrotra driver stalls at tau = 0.47, the ANM fallback (with
  Pade) reaches tau = 0.965 in 31 steps and freezes (path singularity),
  the polish stalls at residual 41.

### The audit sources (all verified to exist)

- **The paper**: `~/codes/mfem-mgis/bibliography/friction/p.pdf` (the
  CMAME 2026 paper; also `AMAEPNTN_2026.pdf` in the same directory). The
  spec transcription is `ipm-soccp-spec.md` (878 lines) in the repo root.
- **The study notes**: `study-ipm-friction-contact.md` (the what-the-paper-
  proposes / what-the-library-implements mapping, the design options, the
  plan), `study-ipm-prototype-results.md`, `study-ipm-scope1-results.md`.
- **The previous paper audit** (session 4, 2026-12-28): report at
  `/tmp/opencode/audit-ipm-paper.md` (backup
  `/DISK2/tmp/audit-ipm-paper.md`, 28986 bytes). It audited scopes 1 and 2
  against the paper and the spec: verdict "faithful where the spec says it
  is", with the SSNP157 scope-1 divergence root-caused (HIGH finding) and a
  ranked list of other findings. **This new audit should extend it** (the
  ANM continuation, the Pade, the polish, and the siconos comparison are
  newer than that report).
- **The siconos sources**: `/DISK2/codes/siconos/master/src/siconos` and
  the study clone `/DISK2/tmp/siconos-main` (identical copies). Key files:
  `numerics/src/FrictionContact/gfc3d_ipm_anm.c` (1923 lines: the model,
  `anm_refinement` 761, `anm_series` 807, the Pade block 886-1058,
  `anm_find_root` 1060, the predictor-corrector 1160-1493, the driver
  1494-1875, the defaults 1877-1897),
  `numerics/src/NonSmoothSolvers/nonsmooth_newton_levenberg_marquardt.c`
  (the LM fallback, 76 lines),
  `numerics/src/FrictionContact/gfc3d_nonsmooth_Newton_AlartCurnier.c`
  (the NSN, 1693 lines), and the design doc
  `docs/devel/GLOBAL_FRICTION_CONTACT.md` (3466 lines: the ANM section
  2319+, the Chute section 2783+, the rescaling 3127-3149, the polishing
  2007-2065).
- **The library implementation** (the audit subject):
  `src/InteriorPointContact.cxx` (the Mehrotra driver, the extended /
  reduced / parallel models, the starting points),
  `src/InteriorPointContactANM.cxx` +
  `include/MFEMMGIS/Constraints/InteriorPointContactANM.hxx` (the ANM
  system, the step, the continuation, the Pade, the polish),
  `src/InteriorPointContactResolution.cxx` (the resolution, the ANM
  fallback wiring), `src/RigidBodyUnilateralContact.cxx`
  (`buildInteriorPointContactRows`, `resolveInteriorPointContact`, the
  far-node cutoff), `src/InteriorPointContactParallelModel.cxx`.

### What is already established (do not re-derive)

- The library's homotopy shift matches siconos (`R(x) - mu R(x0)/mu0 = 0`).
- The continuation management is aligned with siconos (roll-back ring,
  events, periodic roll-back, stuck detection, best point, consistent
  rescaling, 0.99 cone margin, turning-point reversal).
- The Pade and the polish are implemented (this session).
- The SSNP157 step-16 blocker is a **path singularity** near tau = 0.965:
  amax collapses to ~1e-3, the residual pins at ~45, the state freezes.
  The Pade speeds the path following ~10x but cannot pass the singularity.
- The opposite-sign start (siconos convention) was tested and **did not**
  fix it (reverted).
- The siconos reference reaches only a ~3e-9 floor on the Chute class even
  with the full ANM + Pade + NSN; the degeneracy "is a property of the
  friction problem near its solution".

### The audit plan (for the fresh session)

Compare the library implementation against the paper and siconos, section
by section, and report the differences. Suggested structure (extend the
previous audit report rather than starting a new one):

1. **The problem transcription** (the SOCCP, the kinematics `w_t`, the row
   signs, the RR-7727 stick reference, the far-node cutoff): library vs.
   paper eqs. (20)-(27) vs. siconos GFC3D model (`M`, `H`, `q`, `b`, `w`).
   The previous audit covered this; verify it still holds and add the
   far-node cutoff (a library-only mechanism, no siconos counterpart).
2. **The Mehrotra driver** (Algorithm 1): stopping test, tau update,
   predictor gate, centering, defaults. Covered by the previous audit;
   spot-check.
3. **The ANM continuation** (Algorithms 2-3, the paper; `anm_series`,
   `anm_refinement`, the driver in `gfc3d_ipm_anm.c`): the Taylor
   recurrence, the radius, the rescaling, the acceptance, the roll-backs,
   the stuck detection, the direction. Compare the library's
   `InteriorPointContactANMStep` / `Continuation` against the siconos
   mechanisms (the alignment table in the session-5 section above is the
   checklist).
4. **The Pade step**: library `InteriorPointContactANMPade` vs. siconos
   `anm_pade_*` (the QR, the denominators, the scan, the safeguard) —
   verify the port is faithful (the scaling, the column-major R indexing,
   the consistency test).
5. **The polish**: library `InteriorPointContactPolish` vs. siconos NSN
   (`gfc3d_nonsmooth_Newton_AlartCurnier.c`, the LM fallback). The library
   uses a plain globalized Newton on the smooth Hadamard system (the
   siconos Alart-Curnier function is not needed); document whether this is
   faithful or a deviation, and whether the LM fallback matters.
6. **The starting point and the path-following setup**: the dimensionless
   start (library) vs. siconos (`start` scale 10, opposite tangential
   signs, `smooth_mu`, the hybrid predictor-corrector hand-over). This is
   where the SSNP157 step-16 difference likely lives.
7. **Synthesis**: the differences that matter for the SSNP157 step-16
   blocker, ranked, with the fix directions.

Discipline: detailed prose; re-verify every finding against the sources
(before, a subagent pass produced fabricated findings — trust nothing not
checked in the code); clang-format; doxygen rules; keep
`tests/CMakeLists.txt` and `tests/SSNP157RollerOnRubberTest.cxx` out of
commits; `progress-582.md` notes commits are fine; **push only on user
approval**. Use at most 8 cores (`-j8`), `TMPDIR=/DISK2/tmp`, rebuild lib
+ tests before ctest.

## Deep audit II (2026-12-29): library vs. the paper and the siconos sources

The deep audit of the restart plan is DONE. Report:
`/DISK2/tmp/audit-ipm-paper-v2.md` (copy `/tmp/opencode/audit-ipm-paper-v2.md`),
extending the first audit (`audit-ipm-paper.md`). Every finding read in the
sources at the line references given; no subagent reports on trust. The v1
findings were re-verified where the code moved (the extended
`stoppingBlocks` kinematic omission, the `sqrt(c1)` predictor gate, the
dimensionless start, the scalar `mu` — all still present).

**The findings that matter, ranked** (full table C.3 of the report):

1. **HIGH — the Hadamard bilinear splitting is the product of norms, not
   the polarization** (`InteriorPointContactANMSystem::bilinearPart`,
   `InteriorPointContactANM.cxx:108-115`): `l_x * l_xt` (the paper's eq.
   (41) read literally, `l` the norm map) is **not bilinear**; the ANM
   recurrence needs the polarization `s.s~ - wt_x,T . wt_x~,T`, which is
   what Acary's own siconos/Python reference uses (`gfc3d_ipm_anm.c:205`).
   Orders 1-2 are correct (the diagonal agrees); orders >= 3 are wrong
   whenever the tangential parts of two coefficients are not co-directed.
   The library's bilinearity unit test is **vacuous** on this (`d = 2`,
   co-directed test states: `|a+b| = |a| + |b|`). Library-specific; the
   siconos reference does not carry it (its Chute floor is ~3e-9 with the
   full machinery, the library's step-16 floor ~45). Fix: one line + a
   non-vacuous test (anti-parallel tangentials, `d = 3`), then re-run the
   step-16 repro. Causality for step 16 is not claimed — but every other
   ANM mechanism rests on this.
2. **MEDIUM-HIGH — the continuation terminates at the first negative-barrier
   step** (`:873-877`: `tauMinSeen` updated unconditionally, so
   `tau_anm > 1e3 * tauMinSeen` is identically true for `tau_anm < 0`; the
   `tau_anm < 0` roll-back trigger at `:890` is dead code). Siconos guards
   the minimum (`mu > 0`); the paper rolls back. Not exercised by step 16
   (`tau` stays ~0.965) but a hard stop on any `tau` crossing.
3. **MEDIUM — the parameters deviate from both references**
   (`InteriorPointContactResolution.cxx:73-78`): `N = 8` (the paper: `N = 25`,
   "with smaller series (N < 10) the accuracy is insufficient"); one
   `tol = 1e-10` for success/radius/refinement (paper: tol / tolANM = 1e-12
   / 1e-16; siconos the same split) — the radius tolerance alone makes
   `amax` ~7x longer than the series supports at `N = 8`; maxSteps 300
   (siconos 5000); `tauMax = 10 tau0` (siconos `mu0`); refinement
   iterations 50 (siconos 10). The session-5 alignment plan (`N = 25`,
   refinement tol 1e-16) was never implemented.
4. **MEDIUM — re-anchoring + acceptance**: the homotopy is re-anchored at
   every step at unrefined (potentially far off-path) expansion points (the
   paper/siconos re-anchor only at refined points), and the acceptance is
   feasibility-only (the paper gates on the residual). The two compound:
   the expansion points drift off-path and degrade.
5. **MEDIUM — the polish**: all-or-nothing acceptance discards the best
   point (siconos keeps it, `info = 1`); no polish on the Mehrotra-stall
   path (only after the ANM); no LM counterpart at singular Jacobians
   (siconos NSN has one — exactly where degenerate contacts bite).
6. **MEDIUM — no restart with a different starting point**: the paper's
   prescribed remedy for trajectories that do not pass through 0 (text
   lines 1720-1723) is absent; the fallback runs once.
7. Corrections to the notes above: "the continuation management is aligned
   with siconos" is **partly wrong** (the dead `tau < 0` trigger, the
   direction not restored from history, `sinceRollBack` not reset at every
   roll-back, the lax refinement acceptance). "The homotopy shift matches
   siconos" and "the Pade is ported from siconos" are **confirmed** (the
   Pade port is faithful mechanism by mechanism; one LOW: the safeguard is
   stricter than siconos). The first-order normalization follows the paper
   (`tau_1^2 + ||x_1||^2 = kappa^2`); siconos deviates (`||x_1|| = s`) —
   do not "align" towards siconos there.

**Fix order** (report C.2): the splitting fix + non-vacuous test; the
parameter alignment; the `tauMinSeen` guard; the re-anchoring/acceptance
policy; the polish acceptance/wiring; the restart remedy. The policy
question stands (report C.1 item 7): the 1e-10 inner tolerance may be
beyond reach for a degenerate configuration even with the full machinery.

No code was changed by this audit (read-only). Build/test state unchanged:
fast tier 295/295, the SSNP157 scope-2 repro fails at step 16 (the known
hard case).

## Post-audit fixes (2026-12-29): increments 1-6 and the step-16 verdict

The audit's fix list (report C.2) was implemented on
`582-ipm-friction-contact-study` (uncommitted; at most 2 cores, `-j2`,
`TMPDIR=/DISK2/tmp`). The four algebraic/robustness fixes first, then the
restart remedy:

- **Increment 1 — the Hadamard splitting** (`InteriorPointContactANM.cxx`,
  `bilinearPart`): the tangential dot product (the polarization of
  `|wt_T|^2`) replaces the product of the tangential norms. The product of
  norms is not bilinear and gave wrong Taylor coefficients from order 3 on
  (audit B.3.2). The bilinearity test is now non-vacuous (anti-parallel
  tangential components, both arguments; `tests/InteriorPointContactANMTest.cxx`).
- **Increment 2 — the `tauMinSeen` guard**: the smallest barrier is tracked
  over the positive values only, so a negative barrier no longer makes the
  turning-back criterion fire identically (the `tau < 0` roll-back trigger
  was dead code; audit B.3.5).
- **Increment 3 — the parameter alignment**: `N = 25`, and the series
  tolerance (`tolSeries = 1e-16`) and the refinement tolerance
  (`refineTol = 1e-16`, 10 Newton iterations) are split from the success
  tolerance (the driver's inner tol) in the continuation `Parameters` and the
  fallback wiring (audit B.3.8).
- **Increment 4 — re-anchoring**: the continuation refines the expansion
  point onto the central path at each step (the first step keeps the
  starting point), so the per-step re-anchoring no longer drifts off-path
  (audit B.3.3). Feasibility acceptance kept (the residual gate stays a
  diagnostic).

**Instrumented re-run of the step-16 repro** (temporary `[ANM-DBG]` traces,
removed): increments 1-4 did **not** move the failure. The numbers are
identical to the pre-fix record — Mehrotra stalls at tau = 0.4679, the ANM
freezes at tau = 0.9649 with residual floor 45.2, the polish stalls at 41.45.
The residual floor is therefore not a bilinear-splitting artifact: it is the
genuine central-path degeneracy.

- **Issue #616 opened** (`thelfer/mfem-mgis`): a standalone augmented
  Lagrangian friction-contact (SOCCP) solver — the AL counterpart of the
  interior point resolution. Motivation: the FCLIB problems map to the
  standalone scope-2 IPM but not to the FE-coupled AL (level mismatch), so the
  AL cannot be stressed on the FCLIB class and the AL-vs-IPM comparison on
  identical problems is not available. Full context in the issue.

- **Increment 6 — the restart remedy** (`InteriorPointContactResolution.cxx`,
  `runANMFallback`): the paper's prescription for a trajectory that does not
  pass through zero barrier — retry the continuation from another initial
  point. The fallback now loops over three strictly feasible starting points
  (the standard dimensionless point first, so the behaviour is unchanged when
  it works; then the siconos opposite-sign tangential point; then a rescaled
  point at the siconos start scale), each with the continuation + polish; the
  first that reaches the solution wins. A `buildRestartStartingState` helper
  builds each start (cone pattern + equilibrium-consistent `du`).

  **Verdict (instrumented, then cleaned):** the restart works — all three
  variants run — but it does **not** clear step 16. Per variant at step 16:
  standard (tau_start 1.01) → continuation fails at tau 0.965 (13 steps),
  polish residual 41.45; opposite-sign (tau_start 0.99) → fails at tau 0.947
  (46 steps), polish 38.09; rescaled (tau_start 101) → fails at tau 78.0 (14
  steps), polish 19.17. The rescaled start gives the best polish residual, but
  every path hits the same wall far above the 1e-10 tolerance. This confirms
  the step-16 blocker is the intrinsic path degeneracy, not a starting-point
  problem.

Build/test state: library builds clean (`-j2`); the four IPM tests
(`InteriorPointContactResolutionTest`, `...ANMTest`, `...Test`,
`...ExtendedTest`) pass; fast tier **295/295** (`-j2`, 165 s). The changed
code is the Mehrotra-stall fallback, which no fast-tier test reaches (they all
converge), so the common path is untouched by construction. The SSNP157
step-16 repro still fails at step 16 (the known hard case).

**What remains for the step-16 class:** the restart (increment 6) and the
splitting/parameter fixes (increments 1-4) are in, but the degeneracy is
intrinsic. The remaining levers are increment 5 (the NSN polish with the
Levenberg-Marquardt fallback — the siconos end-game, though it too only
settles to a floor from a good endpoint), the tolerance-policy question (the
1e-10 inner tolerance may be beyond reach for a degenerate configuration), or
a different approach. The AL SOCCP solver (issue #616) would provide the
AL-vs-IPM comparison on this class.

## Increment 5 (2026-12-29): the Levenberg-Marquardt polish — and it clears step 16

The polish gained the Levenberg-Marquardt regularization the siconos NSN
carries (audit B.5). The seam `InteriorPointContactANMModel::factorize`
gained a `lambda` parameter (default 0): the jacobian diagonal is shifted by
`lambda` before the factorization (damped Newton). The polish iteration
(`InteriorPointContactPolish::run`) wraps the Newton step + backtracking line
search in a regularization loop: the plain Newton step (lambda = 0) is tried
first; when it yields no residual-decreasing step — the jacobian is singular
or ill-conditioned at the degenerate contacts, where the Jordan and Hadamard
blocks vanish — the diagonal is shifted by a growing `lambda`
(`lambdaStart * lambdaGrowth^(lm-1)`, up to `lmMaxRegularization`) and the
step retried. The backtracking line search only ever accepts residual-decreasing
steps, so the regularization widens the set of usable directions without ever
degrading the accepted step. (The coupled jacobian is indefinite, so the
damped Newton is not the siconos normal-equations form; the line search is the
safety net. Normal equations `(J^T J + lambda I)` would guarantee descent but
need a larger seam change — kept as a fallback if the damped form proves
insufficient.) The ANM seam has a single implementer (the sequential system;
the parallel ANM model does not exist yet), so the seam change is contained.

**The result — increment 5 + increment 6 clear the documented step-16
blocker.** The SSNP157 scope-2 repro (coarse 60x5) now gets past PRESSING
step 16 for the first time. Per starting-point variant at step 16 (the
restart of increment 6), with the LM polish:

| variant | polish residual (was) | converged |
|---|---|---|
| standard (1, +0.1, +0.1) | 37.2 (was 41.4) | no |
| opposite-sign (1, -0.1, +0.1) | 38.1 (was 38.1) | no |
| **rescaled (10, +1, +1)** | **8.96e-11** (was 19.2) | **yes** (< 1e-10) |

The rescaled variant is the one that works, and only with the LM polish: the
LM took its residual from 19 down through eight orders of magnitude to
8.96e-11, converging at iteration 101. Two consequences:

- **the fix needs increment 5 and increment 6 together** — the standard and
  opposite-sign starts stall at ~37-38 even with the LM; only the rescaled
  start reaches the tolerance;
- **the polish needed more than the siconos 100 iterations** (it converged at
  101, one past the cap): `maxIter` was raised 100 -> 300 in the fallback
  wiring. The end of the convergence is fast (the last factor ~2.8 per
  iteration); the ~100 iterations are the LM escaping the degenerate
  contacts. A persistent-lambda LM (decrease on success, increase on failure,
  instead of the current cold start that retries lambda = 0 each iteration)
  would be more efficient, but the current form converges.

**A new, separate failure surfaced: the ROLLING stage, step 1.** With step 16
no longer blocking the run, the repro advances to the ROLLING stage (the roller
rotates and drags the belt) and fails at its first step: the outer structural
Newton is sublinear there (convergence order ~0.54, vs ~2.0 in PRESSING), the
scope-2 ANM produces garbage best points (the polish input residual is
~1e13-1e16), and the polish stalls on them immediately (0-5 iterations). This
is **not** caused by the LM change — the garbage comes from the continuation,
and it was simply never reached before (step 16 blocked it). It is the
strong-rotation / weak-tangential regime (the belt held by friction alone),
analogous to the scope-1 ROLLING divergence that was root-caused earlier as a
separate mechanism. It needs its own diagnosis; it is beyond increment 5.

Build/test state: library builds clean; the ANM + resolution tests pass;
fast tier **295/295** (`-j8`). The changed code (the polish, the ANM fallback)
is not exercised by the fast tier (it runs only on Mehrotra stalls). The
instrumentation used for the per-variant numbers was removed (the working tree
and the binaries are clean). The changes are uncommitted (commit/push awaits
approval).

**State of the step-16 effort:** the documented scope-2 hard case (PRESSING
step 16) is cleared by increments 5 + 6. The repro now fails later, at the
ROLLING stage step 1 — a separate, harder problem (weak tangential modes under
strong rotation). Remaining: the ROLLING step-1 diagnosis (separate effort),
the polish best-point acceptance (audit 5c — not needed for the step-16 fix,
which converged outright), and the tolerance-policy question (the 1e-10 inner
tolerance was reached here, but only just, by the rescaled start + LM).

## Point 2 (2026-12-29): the best-point acceptance (audit 5c) — committed

The fallback's best-point acceptance is implemented and committed
(`05ec8997a5`). The ANM fallback no longer discards its result when no
starting-point attempt converges: it keeps the best state reached over the
attempts — the lowest polish residual at the exact complementarity — and, when
none converges, writes it into the driver result and reports the failure with
that best residual (the siconos `info = 1` semantics: the best point is
returned, not thrown away). The state write-back is factored into a helper
shared by the success and best-point paths.

The success path is unchanged (the same state copy, the same converged
result), verified at FE scale: the SSNP157 step-16 configuration still
converges (the repro's failure moved from PRESSING step 16 to ROLLING step 1),
and the new failure path is exercised there — at ROLLING step 1 every starting
point fails, and the best state is retained and reported ("the best state
reached by the path following and its polish is retained"), without a crash.

Honest scope note: in the current architecture the retained state is not
consumed by the Newton loop on failure (the scope-2 resolution reports failure
and the time step fails regardless), so the acceptance is diagnostic — it makes
the failure informative (how close the best effort got) and future-proofs the
result — rather than changing any outcome. It is siconos parity, as requested.

Tests: the ANM, resolution, driver and extended tests pass; fast tier 295/295.
Commits so far this workstream session: `e6322be81d` (increments 1-6),
`1d976eb474` (notes), `05ec8997a5` (point 2). The ROLLING step-1 failure (point
1) is the next investigation.

## Point 1 diagnosis (2026-12-29): the ROLLING step-1 failure is a garbage
## starting point from a near-singular structural tangent — root-caused

Diagnosed with temporary instrumentation (the `du` amplification probe in
`buildRestartStartingState` and a per-step ANM trace; both removed, the working
tree back to `05ec8997a5`, the run log at `/DISK2/tmp/ssnp157-p1diag.log`).
**Root cause, confirmed by direct measurement.**

The scope-2 starting displacement is the free correction
`du = A^-1 (B_t^T rt - res)`, where `A` is the *structural* tangent (the
jacobian without the contact rows). The SSNP157 test adds the horizontal
Dirichlet boundary condition (attribute 2, component 0) **only in the PRESSING
stage** (`tests/SSNP157RollerOnRubberTest.cxx:117-122`): in the ROLLING stage
the belt is held horizontally by the friction contact alone. So in ROLLING the
structural tangent `A` has a near-null space (the free horizontal mode) and is
near-singular.

The amplification probe (`‖du‖ / ‖B_t^T rt - res‖`) separates the two stages
decisively:

| stage | ‖rhs‖ | ‖du‖ | amplification |
|---|---|---|---|
| PRESSING (standard / rescaled) | ~20-29 | ~1.7 / 16 | **0.06 / 0.81** |
| ROLLING step 1 (standard) | 53.6 | **7.8e14** | **1.4e13** |
| ROLLING step 1 (opposite-sign) | 53.6 | **6.1e13** | **1.1e12** |
| ROLLING step 1 (rescaled) | 44.7 | **1.1e16** | **2.4e14** |

In PRESSING `A` is well-conditioned (amplification < 1); in ROLLING step 1 it
is near-singular (amplification 1e12-1e14), so the starting `du` is garbage
(~1e14-1e16). The ANM trace shows the consequence from that garbage start:
`x_1 = 1.4e15`, `x_N` explodes to `1e28`, `res_anm ~ 1e16`, frozen by step 13
(stuck detection). The Mehrotra driver stalls for the same reason — **both
resolutions start from a garbage state.** The outer Newton's sublinear rate
(order 0.54) is a consequence (the contact correction it gets back is garbage),
not an independent defect.

This is why the failure is stage-specific (PRESSING completes, ROLLING fails at
step 1) and why it is scope-2-specific: the scope-1 / augmented Lagrangian
routes solve the *coupled* structure+contact system, which the contact rows
`B_t` regularize; the scope-2 starting point isolates `A^-1`, which is
ill-posed when the structure is held by contact alone. The restart remedy
(increment 6) cannot help — every restart variant uses the same `A^-1` for its
`du` (the probe shows all three variants garbage in ROLLING).

**Fix directions** (the starting `du` must be robust to a near-singular `A`;
the coupled SOCCP system itself is well-posed — `B_t` regularizes the free
mode — so a sound start should let it be solved):

1. **`du = 0` fallback** when `A` is ill-conditioned (detect via the
   amplification or a failed/poor solve): `du` is an SOCCP unknown driven to
   satisfy equilibrium during the iteration, so a zero start is a valid
   interior point. Loses the equilibrium-satisfied convenience of the start.
2. **Regularized `A`** for the start: solve `(A + epsilon diag(A)) du = rhs`
   (Jacobi-scaled regularization lifts the free mode to a small fraction of the
   stiffness scale, bounding the amplification; `≈ A` when well-conditioned).
   `epsilon` is a heuristic.
3. **Coupled-system start**: compute the starting `(du, rt, wt)` from the
   coupled equilibrium+kinematics system (regularized by `B_t`) rather than
   `A^-1` alone — always well-posed. The most principled, the most work.

**Caveat (honest):** removing the garbage start is necessary but possibly not
sufficient. The weak tangential mode is physical (the belt held by friction
alone); even with a sound start the coupled SOCCP may be hard in ROLLING (the
scope-1 ROLLING divergence was a weak-mode mechanism too). Whether the coupled
SOCCP then converges to the 1e-10 inner tolerance at ROLLING step 1 is the
experiment after the fix. The diagnosis establishes the root cause of the
immediate failure (the garbage start); it does not establish that a sound start
alone clears the stage.

No code was changed by the diagnosis (the instrumentation was removed; the
working tree is back to `05ec8997a5`). The fix approach (1, 2, or 3) is a
decision for the workstream owner: it touches the starting point, which is
delicate (it affects the PRESSING stage and the step-16 fix that depends on the
current start).

## Point 1 fix (2026-12-29): Option 1 — the ill-conditioning guard — implemented;
## it clears ROLLING step 1, and step 2 is measured to be problem-limited

**The fix (Option 1, uncommitted).** An ill-conditioning guard at both
`du = A^-1 (B_t^T rt - res)` sites (`InteriorPointContactExtendedModel::startingState`
and `buildRestartStartingState`): after the solve, `du` is declared
ill-conditioned if any component is non-finite or `‖du‖_inf > 1e8 * ‖rhs‖_inf`
(a ratio only an essentially singular `A` reaches; well-conditioned cases are
O(1)), and in that case `du = 0`. A zero `du` is a valid strictly feasible
start — `du` is an SOCCP unknown driven to equilibrium during the iteration,
the cone blocks are untouched. Verified: fast tier 295/295, the ANM /
Resolution / Contact / Extended unit tests pass, PRESSING amplification
untouched (0.06-0.81, the guard never fires there).

**Effect on the repro.** ROLLING step 1 now converges (outer Newton
‖r‖ 100 -> 4e-6, order ~0.70) — the failure moved from step 1 to step 2,
confirming the garbage start was the root cause of the step-1 failure.

**Step 2 measured (instrumentation run, probes removed; log
`/DISK2/tmp/ssnp157-step2.log`). Step 2 is problem-limited, not start-limited.**
The `du` amplification probe shows the guard fires at step 2 on *every*
resolution — the Mehrotra start (amplification 2.6e10-1.4e11) and all three ANM
restart variants (1.9e10-3.7e11) — so every scope-2 resolution at step 2 begins
from the same clean `du = 0` start that step 1 converged from. Yet the step-2
resolution does not converge: Mehrotra stalls, and the ANM from the clean start
behaves healthily (coefficients `x_1 ~ 2`, `x_N ~ 1e-10`, `amax ~ 0.5`, no
divergence) but crawls — tau falls only 101 -> 63 over ~54 steps, the residual
floors at ~32, and it freezes (stuck detection). The scope-2 error
("best state retained" = the ANM fallback ran and all restart variants failed)
carries through.

**Consequence for the fix plan.** Option 3 (coupled-system start) is *also* a
start fix; step 2's start is already clean, so Option 3 cannot clear step 2.
Step 2 is the weak tangential mode (belt held by friction alone, now with
developed sliding) making the coupled SOCCP hard — the same class as the
scope-1 ROLLING divergence. The remaining fix directions are weak-mode ones:
a trust-region bound on the friction-driven structural correction, staggered
resolution, barrier-equation rescaling, or accepting the limitation (and
settling the 1e-10 tolerance-policy question). Option 1 is a verified,
standalone improvement (it fixed step 1) and is ready to commit.

## Point 1 (cont.): ROLLING step 2 is a hard weak-mode/drag configuration —
## block-level diagnosis + BC test; accepted as a limitation (2026-12-29)

With the Option 1 guard committed (`c5e4d62a07`), ROLLING step 1 converges but
step 2 still fails. Diagnosed with two rounds of temporary instrumentation
(both removed; the working tree is back to the committed state). Logs:
`/DISK2/tmp/ssnp157-blk.log` (block breakdown), `/DISK2/tmp/ssnp157-bc.log`
(BC test).

**Block-level diagnosis.** The Mehrotra stopping test splits the residual into
three blocks (`InteriorPointContactModel::stoppingBlocks`): `primary` (the
structural equilibrium `A du - B_t^T rt + res`), `comp` (the cone
complementarity `jprod(wt, rt)`), `nonsmooth` (the auxiliary `s - ell(wt)`).
The frozen step-2 solve sits at `primary = 4.904e+01` (frozen over 180+
iterations), `comp = 9.397e-01`, `nonsmooth = 2.399e-01`, `tau = 5.244e-01`.
So the stuck block is the **structural equilibrium (the weak horizontal
mode), not the friction complementarity**. The iteration is a Mehrotra limit
cycle (tau and stop frozen, the cone determinant 2-cycles) from the clean
`du = 0` start — not an overshoot.

**Step 1 vs step 2.** Six scope-2 solves in ROLLING step 1 all converge (final
stop 1.2e-10 ... 2.6e-9) from the same `du = 0` start where step 2 froze
(stop = 49 after the full 200 iterations). The start is therefore not the
discriminator — step 2's configuration drives the iteration into the limit
cycle. This also retires Option 3 (the coupled-system start): a start cannot
fix a limit-cycle stall that an identical start survived in step 1.

**BC test.** Restoring the horizontal Dirichlet boundary condition (attribute
2, component 0 — the PRESSING condition — in ROLLING, gated behind
`SSNP157_BC_IN_ROLLING` in the uncommitted repro test) turns the outer Newton
from divergent (`||r||` 98 -> 115) to slowly convergent (`||r||` 96 -> 88,
ratio 0.92/iter), but the scope-2 resolution still does not reach 1e-10 and
step 2 fails against the 30-iteration cap. The BC improves the conditioning
but does not remove the difficulty: the obstacle is the ROLLING drag physics,
not the missing boundary condition alone.

**Verdict: a known limitation, not a cheap bug.** Step 2 is a hard
weak-mode/drag configuration — the rotating roller drags the belt (slip ~ 3.6,
cf. the scope-1 diagnosis above) and the friction-driven correction is
amplified by the free tangential mode. It is the same class as the root-caused
scope-1 ROLLING divergence. The equilibrium is *approachable* (the BC turns
divergence into slow convergence — "hard/ill-conditioned", not "no static
solution"), but the IPM coupled route converges too slowly to reach the 1e-10
inner tolerance, and the ANM fallback's full-diagonal LM regularization
(already in place) also crawls (residual floors at ~ 32 and freezes). The
weak-mode fix directions (trust-region bound / staggered resolution / barrier
rescaling) remain unimplemented solver-design work with uncertain payoff.

**The resolution for friction-dominated free belts is the augmented-Lagrangian
route** (friction enters as structural loads, not coupled unknowns — the weak
mode is never excited by the friction law; established in the scope-1
diagnosis above). A direct verification (the plain-Coulomb / AL mode of
SSNP157 ROLLING) was run to confirm; result recorded below.

**AL-route verification (confirmation).** SSNP157 in the plain-Coulomb
(augmented-Lagrangian) mode -- no `MFEM_MGIS_IPM_FRICTION` /
`MFEM_MGIS_IPM_CONTACT` -- converges completely: all 30 PRESSING + 60 ROLLING
steps, the final Newton residual 5.3e-10, and the benchmark check passes
(DX(A) = -176.26 mm against the -175 mm reference, relative error 0.0072 <
0.015; log `/DISK2/tmp/ssnp157-al.log`, EXIT=0). This confirms the difficulty
is specific to the IPM coupled route and that the augmented-Lagrangian route
is the correct resolution for the friction-dominated free belt: the physics
is sound (the AL route reaches the reference), so the IPM coupled route's
weak-mode stall is a limitation of that route, not of the problem.

**Disposition.** Step 2 is accepted as a known limitation of the IPM coupled
route (scope 2) on friction-dominated free belts under drag. No solver
surgery is undertaken (the weak-mode fix directions remain open solver-design
work). The Option 1 guard (`c5e4d62a07`) stands as the improvement it is: it
fixed the ROLLING step-1 garbage start. The repro test
(`tests/SSNP157RollerOnRubberTest.cxx`, uncommitted) carries the
`SSNP157_BC_IN_ROLLING` diagnostic gate used for the BC test above.

## Verification pass (2026-12-29): coding guidelines, debug-build sanity, AddressSanitizer audit

A verification pass after the low-severity fixes (56f09e383a, 61d0ff3cd8)
covers the three checks requested for the PR.

**Coding guidelines.** The changed files are clang-format clean; the doxygen
additions follow the rules (lowercase after the command, no \brief duplicating
the \return); no new inline virtual functions; the accessors removed with the
vestigial scope-1 state (frictionForces, warmStart) had no other src/ callers.
The pre-existing -Wshadow warnings in InteriorPointContactModel.hxx (method
parameters shadowing the members) are unrelated to these changes.

**Debug-build sanity.** A full Debug build (assertions enabled) ran the fast
tier: 293/295. The two failures -- RigidBodyFrictionNonRegressionTestLMP
(segfault) and RigidBodyFrictionReferenceTestEliminationP (timeout) -- are
parallel-execution artifacts: under `ctest -j8` several `mpirun -n 3` tests
oversubscribe the 8 cores, and the slow debug build pushed them into an
OpenMPI shared-memory-transport crash / starvation. Both pass in isolation
(3.6 s and 2.1 s). The library is sound in the debug build.

**AddressSanitizer audit of the interior-point features.** The library and
tests were built with -fsanitize=address and the seven serial interior-point
tests run with leak detection: memory-corruption errors (overflow,
use-after-free, double-free) 0; leaks or errors tracing into the library
(src/) 0; all seven tests pass under ASAN. The only IPM-adjacent leak was a
144-byte leak in test code (InteriorPointContactExtendedTest.cxx:210), fixed
in c04e291277: the block-diagonal HypreParMatrix constructor copies the
diagonal (CopyCSR, ownership flag false) and does not delete it, so the test's
heap allocation leaked; a stack matrix fixes it. The remaining leak reports
are PMIX/OpenMPI runtime allocations (present on every MPI-initialized
process; third-party). The parallel interior-point test was not run under
ASAN (ASAN+MPI deadlocks / per-rank noise); its library code is shared with
the serial route.

**Build-environment note (not a code issue).** The ASAN tree needed
`-Wl,--as-needed` at link time: spack's OpenMPI 5.0 dropped libmpi_cxx, so
the ASAN link pulled the system's incompatible C++-bindings library (the
debug / release links already dropped it via the default --as-needed). This
affects only the throwaway ASAN build tree, not the repository.

## ANM continuation fixes (2026-12-29): audit findings 11, 12.1-12.3 and 13

The last fixable group of the deep audit II (the ANM continuation) is
implemented in `src/InteriorPointContactANM.cxx` and committed
(`cfcb3b8572`), after the user chose to fix findings 11/12/13 before the
PR update:

- **Finding B.3.6 (root finding)**: `findTauRoot` sampled the step (100
  points, as in the siconos `anm_find_root`), bisected the FIRST sign
  change of the barrier (the whole-bracket bisection landed on an
  arbitrary root when the series crossed zero several times), polished it
  with five Newton steps on the series derivative, and rejected a root
  pushed to or beyond the step magnitude. The continuation triggers the
  root finding on a cone exit of the step point as well as on the negative
  barrier (the siconos trigger).
- **Finding B.3.10.1 (direction restoration)**: the history entries carry
  the path direction (the initial entry carries the initial `-1.0`, as in
  the siconos stack at `gfc3d_ipm_anm.c:1521/1529`) and the roll-back
  restores it (`:1791`).
- **Finding B.3.10.2 (`sinceRollBack`)**: reset at every roll-back
  execution (monotony, feasibility, negative barrier), incremented only
  when the step is accepted.
- **Finding B.3.10.3 (refinement strictness)**: the roll-back accepts a
  history point only when its fixed-tau refinement succeeds; a failed
  refinement pops further back (up to `anm_roll_back_max`).
- **Finding B.3.9 (hard stop)**: a relative state change below 1e-20 ends
  the continuation at once and returns the best point (the paper's
  Algorithm 3, siconos flag 7), instead of counting stalled steps.

Verification: clang-format clean; the header doxygen updated to the new
root-finding contract; library + tests rebuilt; the 8 InteriorPoint tests
pass; the fast tier re-run at **295/295** (`-j8`, release). The SSNP157
repro is unchanged (ROLLING step 2, the accepted weak-mode/drag limitation
— the AL route remains its resolution, verified). `tests/CMakeLists.txt`
stays out of the commit (the stress-tier IPM registrations remain
uncommitted).

Findings 10, 12.4, 12.5, 16, 17, 18 remain flagged-unchanged (audit "no
action recommended" or spec/policy decisions), as does the tolerance-policy
question. PR #611 was updated to record the completed fixes, the
verification pass and the remaining open items.

## Code hygiene audit (2026-12-29): long functions, complexity, duplication

Scripted audit of the branch's library code (the 43 changed `src/` +
`include/` files; test code out of scope). Report:
`/DISK2/tmp/audit-code-hygiene.md`; measurement scripts (function
extraction + complexity proxies, exact + fuzzy duplication, master-vs-HEAD
attribution) in `/DISK2/tmp/hygiene_*.py`. Every attribution was verified
against `origin/master` content, not the diff text.

**The findings that matter:**

1. **The serial/parallel `residual` clone (new)**:
   `InteriorPointContactExtendedModel::residual` and
   `InteriorPointContactParallelModel::residual` are the same function
   (ratio 0.92; differences: class name, `A.Width()` vs
   `reduced.NumRows()`, `A.Mult` vs `reduced.Mult`). Factor through the
   shared model seam (operator-parameterized or a private virtual hook).
2. **`InteriorPointContactANMContinuation::run` (349 lines, 65 branches,
   new)** — the only 300+ line function the branch introduces; five
   self-contained phases (Pade extension, root finding, progress/hard
   stop, roll-back, monotony) extract as private methods, pure move,
   pinned by the ANM tests + the SSNP157 repro.
3. **The barrier-series derivative is implemented twice (new)**:
   `findTauRoot`'s `tauOfDer` lambda and the inline loop in `run` compute
   the same derivative; one static helper.
4. **`runANMFallback`'s two success blocks** (continuation vs polish
   outcomes): six identical lines each, a local lambda removes the pair.
5. **The branch grew pre-existing functions** (measured master -> HEAD):
   `computeNewtonCorrection` 132 -> 254 (the scope-2 dispatch, extractable),
   `parseFrictionModel` 186 -> 285, `addFrictionContribution` 104 -> 182,
   `updateFrictionState` 247 -> 320, `assembleCoupledSystemParallel` 461 ->
   505, `computeContactReaction` 93 -> 149, `buildConstraintData` 53 -> 110.
   `RigidBodyUnilateralContact.cxx` is now 4262 lines.
6. **Pre-existing, not introduced here**: the `checkTrueOutwardBoundaries`
   triplication (three constraint families, ratios 0.99-1.00, all on
   master); `diagnoseMultiplierRowDependence` (depth 10, worst nesting in
   the repo, unchanged); `build` 660/120 and `computePrediction` 648/83
   (untouched). The PR's stale figure for `solveConstrainedProblem` (~331)
   corrected: 442 on master, 461 here.

Checked and NOT duplication: the two IPM row builders and the
friction/no-friction coupled assembly (similar skeletons, different
bodies). No code was changed by this audit.

## Code hygiene fixes (2026-12-29): the recommended order, executed locally

The four fixable items of the code hygiene audit
(`/DISK2/tmp/audit-code-hygiene.md`, resolution status appended) are
implemented in four local commits (nothing pushed), each verified before
the next:

- `97f493de4c` — the barrier-series derivative deduplicated
  (`tauSeriesDerivative` static helper, used by `findTauRoot` and the
  flatness check; the two implementations were verified term-by-term
  equivalent, the step producing exactly N coefficients) and the two
  success blocks of `runANMFallback` sharing the `accept` lambda;
- `39458854c9` — `InteriorPointContactANMContinuation::run` split into
  seven private methods over a private `PathState`/`PathPoint` pair
  (the `InteriorPointContactANMPade` private-section pattern): 349 -> 128
  lines, branches 65 -> 20, depth 6 -> 4. Pure move: the SSNP157 repro is
  bit-identical (PRESSING step 16 clears, ROLLING step 2 fails at the
  same Newton iterates 98.3168 -> 115.374 with the same best-point
  report);
- `a54fe7f700` — the scope-2 dispatch of `computeNewtonCorrection`
  extracted as `computeInteriorPointCorrection` (254 -> 218 lines);
- `88a1f1b701` — the serial/parallel `residual` clone removed: the block
  residual is the protected static `InteriorPointContactModel::
  residualExtended` on the shared seam (parameterized by the structural
  operator), both models are thin wrappers; the output sizing stays with
  the wrappers (`stateSize` of each route), so the semantics are exact.

D.2 (the `RigidBodyUnilateralContact` router) skipped by design (its
condition was further file growth). Deferred as before: C.2 (the
pre-existing boundary-check triplication) and the pre-existing giants.

Verification per commit: the 8 InteriorPoint tests; D.1 and D.3 also the
SSNP157 repro (bit-identical) and the full fast tier (295/295 twice);
C.1 the two-rank agreement test + the repro. Fuzzy re-scan: the
`residual` pair is gone, only the pre-existing `checkTrueOutwardBoundaries`
family remains flagged. Recorded, not fixed: the 15 pre-existing
clang-format violations of `ConstrainedNewtonSolver.cxx` at HEAD and the
`aff;;` double semicolon (`InteriorPointContactModel.hxx:503`).

## IPM vs AL benchmark campaign (2026-12-29): the comparison and the failures

The performance comparison requested for the PR (all working variants,
sequential and parallel), run serially (`ctest -j1`, release binaries of
the branch). Report: `/DISK2/tmp/bench-ipm-al-report.md` (architecture
assessment + results + triage); logs: `/DISK2/tmp/bench-ipm-al-campaign*.log`,
`/DISK2/tmp/ssnp-fineipm*.log`, `/DISK2/tmp/cast3m-ipmp-rerun.log`.

**Cast3M Coulomb3D (17^3 grid, 8 steps):** AL sequential 85.0 s / AL two
ranks 68.7 s; IPM friction sequential 1086.4 s (**12.8x AL**) / IPM
friction two ranks FAILED (373.5 s, non-convergence at t = 1.5); IPM
contact sequential 128.3 s (1.5x AL) / IPM contact two ranks **56.7 s
(faster than AL parallel)**. The scope-2 route is cost-competitive (the
driver converges quadratically, one shared factorization per Mehrotra
iteration; the earlier 1426 s record predates the FE-scale optimizations);
the scope-1 barrier homotopy is the performance outlier.

**SSNP157:** AL coarse 11.7 s / AL fine 132.1 s. The interior point
variants on the fine mesh: scope 1 FAILED (ROLLING step 2/240,
non-finite residual), scope 2 FAILED (ROLLING step 5/240, same mode);
the pressing stage passes in both modes. The step counters are the
per-stage counters (`SSNP157RollerOnRubberTest.cxx:246`: the rolling
stage runs 240 steps on the fine mesh): the failures are the weak-mode
rolling regime, as the coarse limitation, with a different failure mode
(a non-finite correction instead of the frozen solve).

**The two parallel SSNP157 registrations were broken** (uncommitted
CMakeLists): the shared parameter bundle carries `--parallel 0
--linearsolver 2` and the variants appended their own `--parallel 1
--linearsolver 6` — "Option --parallel provided multiple times", the
tests refused in 2-4 s. Fixed in the working tree (a parallel parameter
variable without the sequential linear choices; the file stays out of
the commits). The re-runs: scope 1 two ranks failed identically to the
sequential run (ROLLING step 2, 356.8 s — the rolling difficulty is not
parallel-specific); scope 2 two ranks **crashed deterministically in
1.6 s: `MPI_ERR_TRUNCATE` on an `MPI_Allreduce` over MPI_COMM_WORLD** —
a genuine parallel defect of the scope-2 path on this benchmark (the
Cast3M scope-2 parallel passes, so it is configuration-specific). To
triage.

**Cast3MCoulomb3DTestIPMP (scope 1, two ranks) failed** (373.5 s,
non-convergence at t = 1.5, mid-shear): code-path analysis says none of
the branch's recent changes reaches the scope-1 parallel path (the
scope-2 dispatch branch does not execute; the residual/ANM/dedup changes
are scope-2 files); the last recorded passing run (2007 iterations, exit
0) predates several merges and the full stress re-run was pending —
likely pre-existing. Isolated re-run: **reproduced** (349.9 s, same
t = 1.5 failure, 1154 Newton iterations at sublinear orders 0.29-0.57
before the death). Attribution pending bisection (the code-path

**Documentation** (committed): the four layers carry the interior point
resolution — the user guide (the Method table + the two declarations),
the theory manual (the paper and siconos as bibliography entries; the
stale route descriptions corrected; the new "Path following, restarts
and the endgame" section), the developer guide (the new
`interior_point_contact.rst` page), the tests (the nine unit-test entries
+ the Cast3M/SSNP157 variants). The SSNP157 statements were corrected
twice as the campaign data arrived (the fine-mesh failures are rolling-
stage, not early pressing). The docs build is clean.

**Open items:** the Cast3M IPMP failure attribution (isolated re-run +
bisection if it reproduces); the SSNP157 scope-2 parallel MPI defect;
the fine-mesh rolling non-finite-correction mode (both scopes).

## The parallel interior point MPI defect: root-caused and fixed (2026-12-29)

The SSNP157 fine-mesh two-rank scope-2 run crashed deterministically in
1.6 s with `MPI_ERR_TRUNCATE` on an `MPI_Allreduce` over the job
communicator (the campaign failure #239; the registration bug of the
variant — the duplicate `--parallel` — was fixed first in the working
tree, revealing the real defect).

**Root cause (instrumented, then removed):** a process owning no local
contact candidate row bailed out before the collectives while the other
process entered them. Measured on the coarse mesh: rank 0 `n_loc = 0`,
rank 1 `n_loc = 54` (the roller contact is localized; the Cast3M contact
spans the whole floor, which is why the benchmark never showed it). The
zero-node process failed at `buildInteriorPointContactRows` (`n <= 0`
guard) — before the model constructor's `n_global` Allreduce and the
driver's reductions; the other process called them → mismatched
collectives → abort. The parallel branch of `resolveInteriorPointContact`
stated the correct intent ("a process without a local contact row runs
the driver with zero local nodes: the collectives are called uniformly")
but the two guards contradicted it.

**Fix (`fd53e771ff`):** both guards accept the zero node count (empty
rows; the driver runs with empty cone blocks — the parallel model was
already zero-node ready: scalar reductions, the barrier normalized by the
global node count, the fraction-to-the-boundary 1 on empty blocks, the
coupled assembly at zero extended rows). The sequential routes are
unaffected (they handle the no-contact case earlier; the dense overload
keeps its checks). Doxygen updated on both contracts.

**Verification:** the new two-rank regression case
(`InteriorPointContactParallelTest::testZeroNodeRank`: contact localized
on the first process) converges on both processes and matches the
sequential solution to 1e-6; the SSNP157 fine parallel run is crash-free
and reaches the rolling stage, failing there exactly as the sequential
run does; 8/8 InteriorPoint tests; fast tier 295/295; the coarse
sequential repro unchanged.

**Communicator audit (user directive: never `MPI_COMM_WORLD`, the
communicator comes from the mesh/FE space):** the contact/solver/IPM
stack is fully compliant — every comm is sourced from
`getFiniteElementSpace<true>().GetComm()` / `GetComm()` of the mesh or
the Jacobian (the constraint's `comm` member, the solver's `comm`, the
enforcement's `tie_comm`, the parallel model's comm ← `A_par->GetComm()`);
the driver is communicator-agnostic by design (the seam carries no comm).
`MPI_COMM_WORLD` remains only in the intentional infrastructure: the mesh
construction (MFEM convention — the mesh is born on the job comm),
`getMPICommunicator`'s documented sequential fallback, the Profiler
(global job timing), `Config` (`MPI_Abort` + the default-communicator
rank/size helpers), and the `PartialQuadratureSpaceInformation` default
initializer (always assigned from the fespace). My triage instrumentation
had used `MPI_COMM_WORLD` twice — corrected during the audit (the driver
print removed: the seam has no comm; the constraint print used
`this->comm`), all removed before the commit.

**Open items after this fix:**

1. the rolling-stage NaN of the fine mesh (both routes: sequential step
   5, parallel step 4-5 — "the norm of the residual is not finite"): the
   weak-mode regime produces a non-finite correction; separate from the
   MPI defect (the coarse mesh fails there by limit cycle instead);
2. the latent fraction-to-the-boundary consistency in the parallel route
   (alpha computed locally per process, no reduction: harmless while the
   steps stay interior — recorded in the fix commit, not changed);
3. the Cast3M IPMP attribution (the 32-step verification run was stopped
   on request; the timeline evidence stands: the failure is probably the
   test's 32→8 step change, `b89725b48a`).
