# Progress — Issue 582: Consistent linearization of the contact constraint for the analytic rigid bodies

> Restart note for GitHub issue **#582** (`Linearize the contact constraint
> consistently for the analytic rigid bodies`), on branch
> `582-mechanics-consistent-linearization-contact-constraint`.
>
> **Current state (2026-12-25).** Five commits are on the branch:
> - `d1df1677de` — Phase 1 / contribution 1: the contact normal is evaluated
>   at the deformed position of the nodes and refreshed at each active-set
>   iteration (finite-strain hypothesis). Full suite 229/229.
> - `2edc8f0962` — Phase 2: `distanceHessian` interface on the rigid bodies +
>   circle/sphere closed-form Hessian `(I - n ⊗ n) / ρ`, verified by finite
>   difference in `RigidBodyUnilateralContactMotionTest`.
> - `ca6ba83e09` — Phase 2: `RigidBodyHandle` dispatch for `distanceHessian`.
> - `b2c7f0ea64` — progress and design notes.
> - `5318060c6b` — Phase 2 / contribution 2: the KKT plumbing of the curvature
>   term (`accumulateCurvatureHessian` hook on the constraints, assembled into
>   the (1, 1) block of the coupled system, sequential + parallel) + the
>   circle/sphere contribution + `RigidBodyUnilateralContactCurvatureTest`
>   (sequential, LM, P, LMP variants). Full suite 233/233.
> - `5c63fe3999` — Phase 2 fast follow: the signed-distance Hessian of the
>   ellipse/ellipsoid (parallel-surface shape operator, checked by finite
>   differences of the normal in the kinematics test). Full suite 233/233.
> - `91b38c1653` — Phase 3: the large-rotation test (`RigidBodyUnilateralContact
>   LargeRotationTest`, sequential + LM variants): a rotating, descending
>   elliptical indenter. Full suite 235/235.
>
>   **Review flag — inner Newton convergence in aggressive transients.** With
>   the curvature term assembled, the inner Newton iteration converges
>   linearly rather than quadratically within the transient steps, where the
>   term is comparable to the elastic tangent: the rows are rebuilt only at
>   the active-set iterations, so within a solve the residual is the
>   augmented residual of the linearized rows, whose tangent does not contain
>   the curvature term (the root of the residual, hence the solution, is
>   unaffected: coarse and fine agree to 1e-9). Control: ActiveSetTestLM
>   (general body, term not assembled, same LM machinery) converges in 2
>   iterations quadratically — the term is the cause. The effect is NOT
>   specific to the ellipse: the circle indentation test (CurvatureTestLM)
>   shows the same linear behaviour with rates 0.005–0.03 (worst block: the
>   coarse 1-step run, 0.245, ~10 iterations — at the edge of a cap of 10),
>   while the rotating ellipse reaches 0.11–0.19 and breaks the cap: the rate
>   scales with the term magnitude over the elastic tangent in the transient
>   state (lambda, rows in contact, curvature), and a circle/sphere case with
>   transients as aggressive as the rotating ellipse — e.g. a long tangential
>   slide at fixed indentation; a sphere/circle spinning about its centre is
>   axisymmetric and produces no normal rotation — would behave likewise. The
>   Hertz circle/sphere tests are unaffected by construction (small strain:
>   the term is not assembled). Sign flips and the augmented weight
>   `lambda + W f` were tested and do not remove the slowdown — it is the
>   magnitude of the consistent term versus the frozen-row residual map,
>   inherent to the two-level architecture. The test raises
>   `MaximumNumberOfIterations` to 50 (from 10) to absorb it. Options for the
>   maintainer: accept the iteration cost, or refresh the rows at each inner
>   iteration (then the exact tangent of the residual contains the term and
>   quadratic convergence is restored).
>
> **Next step:** the issue work is complete — contributions 1 and 2, the KKT
> plumbing, the circle/sphere and ellipse/ellipsoid Hessians (line/plane are
> zero by default, general bodies quasi-Newton) and the three phases of tests
> are landed; full suite 235/235. What remains is the maintainer review, with
> the inner-Newton convergence flag above, and the optional items: the
> ellipse-indentation end-to-end through the KKT plumbing (the path is
> body-independent and covered by the circle; the bodies are only exercised
> at `d = 0` in contact, where the parallel-surface factor reduces to
> `kappa`), and a documentation pass if the curvature term is kept as is.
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
- [x] Phase 1: deformed-position normal (`d1df1677de` + verification test).
- [x] Phase 2: curvature term + interface extension (`2edc8f0962`,
      `ca6ba83e09`, `5318060c6b`, `5c63fe3999`): circle/sphere and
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
- Phase 1 is committed: `d1df1677de` "Evaluate the contact normal at the
  deformed position of the nodes" (full suite 229/229).

### Phase 2 — progress log

- [committed `2edc8f0962`] Curvature interface + circle/sphere Hessian:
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
- [committed `ca6ba83e09`] `RigidBodyHandle` dispatch for `distanceHessian`
  (Point<2>/Point<3> overloads, `nullopt` for the wrong family), so the
  constraint can reach the curvature. Library builds clean; additive.
- [committed `5318060c6b`] KKT plumbing of the curvature term (the invasive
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
- [committed `5318060c6b`] Verification test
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
- [committed `5c63fe3999`] Fast follow: ellipse/ellipsoid Hessian. The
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
- [committed `91b38c1653`] Phase 3 — large-rotation case:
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

## 8. Build / test commands

```bash
cd /DISK2/tmp/mfem-mgis/build
make MFEMMGIS -j8           # static library only
make build-tests -j8        # link test executables (MUST run after lib changes)
ctest -R RigidBody --output-on-failure
```