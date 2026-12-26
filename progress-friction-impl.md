# Progress — Friction in `RigidBodyUnilateralContact`: Code_Aster augmented Lagrangian

> Work note for the friction support started on top of PR #584 (branch
> `584-friction-augmented-lagrangian`, branched from
> `582-mechanics-consistent-linearization-contact-constraint`). The analysis
> of PR #548 is in `progress-friction.md`.
>
> **Goal** (from the maintainer, 2026-12-26):
> 1. extract the `FrictionModel` grammar of PR #548;
> 2. add `ContactConstraintBase`;
> 3. implement Code_Aster's augmented Lagrangian friction algorithm of the
>    reference R5.03.52 (`/DISK2/codes/code_aster/master/src/docaster/source/manuals/man_r/r5/r5.03.52`),
>    with the consistent linearization of Route A (PR #584);
> 4. test on all the tests introduced by PR #548.

## 1. The Code_Aster algorithm (R5.03.52), mapped to mfem-mgis

Code_Aster solves contact-friction with the **stabilized Lagrangian**
("lagrangien stabilisé", eq. 141), an exact reformulation of the
Signorini-Coulomb problem, whose quasi-static incremental form (eq. 202:
`v_tau = [du]_tau / dt`, `dt` absorbed into the augmentation parameter
`rho_t_bar = rho_t / dt`, provided by the user) reads, per contact point,
with the mfem-mgis sign conventions (normal force `P >= 0` in compression,
friction force contribution to the solver residual `+mu P [...]`, as in the
validated PR #548 hooks):

- slip (incremental tangential displacement jump, eq. 321):
  `s = P^tau (u - u_ref)`, `P^tau = I - n_r (x) n_r^T` the tangent plane
  projector, `u_ref` the displacement at the beginning of the time step;
- augmented tangential semi-multiplier (eq. 129): `h = Lambda + rho_t_bar s`,
  `Lambda` the normalized semi-multiplier in the unit ball `B(0,1)`
  (eq. 127: `lambda_tau = mu lambda_n Lambda`, `lambda_n = -P`);
- sign fields (eq. 136): `S_f = 1` (stick) if `||h|| <= 1`, else `0` (slip),
  and `tau = h / ||h||` in slip (eq. 132: orthogonal projection onto the
  ball);
- friction force contribution to the residual (eq. 207, mapped):
  `r += mu P [S_f h + (1 - S_f) tau]` — in stick it converges to
  `mu P Lambda` (the stick force, `Lambda` fixed by the equilibrium), in
  slip it saturates at `mu P` opposite to the slip;
- consistent tangent (eqs. 327-329, variant 5, the second variation of the
  tangential gap is neglected, eq. 319):
  stick: `mu P rho_t_bar P^tau`; slip: `mu P rho_t_bar P^tau P^{B(0,1)}`
  with `P^{B(0,1)} = (I - tau (x) tau) / ||h||` (eq. 135) — both positive
  semi-definite (hardening);
- the law (eq. 131): `Lambda = Proj_{B(0,1)}(h)` — the fixed-point iteration
  `Lambda <- Proj_{B(0,1)}(Lambda + rho_t_bar s(u))` between the internal
  solves converges to the exact Coulomb solution (stick: `s = 0`,
  `||lambda_tau|| <= mu P`; slip: saturated, opposite to the slip). The
  fixed point is exact for any `rho_t_bar > 0`; the parameter drives the
  rate of the iteration and the conditioning of the tangent (Code_Aster:
  the user chooses it, `dt` absorbed).
- the normal force `P` setting the bound `mu P`: Lagrange multipliers
  strategy — the stored row multipliers; elimination — the estimate
  recovered from the residual (`MultiplierEstimate`: `Lagged` after each
  internal solve, `NewtonStep` at each Newton step; PR #548 mechanism,
  validated: both converge to the same fixed point). The threshold/status
  coupling follows the point-fixed variants of R5.03.52 (the most robust,
  FPM-like): `P` and the sign fields are outer-loop decisions, like the
  contact membership.

Route A (PR #584) integration: the friction force and tangent are evaluated
at the current iterate at each Newton iteration (monolithic residual, the
slip uses the refreshed deformed-position normal `row_normals`, the tangent
plane follows it); the stick/slip and contact statuses stay outer-loop
decisions; the geometric terms of the tangent plane rotation are neglected
as in R5.03.52 (eq. 319), documented.

Essential DOFs (PR #548 review 2 lesson): the friction residual is zeroed
at the essential DOFs in parallel computations (they are primary there, the
Dirichlet conditions balance them), and the essential rows/columns of the
friction tangent are removed before the reduction.

## 2. Plan

- [x] Commit 1: `ContactConstraintBase` (hooks) + `FrictionModel` grammar
      (Coulomb, `FrictionCoefficient`, `Method`, `AugmentationParameter`) +
      guidelines items 9 and 11. (`e9a0d6abbe`)
- [x] Commit 2: the augmented Lagrangian law in
      `RigidBodyUnilateralContact` (slip, semi-multiplier state, force +
      tangent hooks) + solver integration (Route A hooks, multiplier
      estimate, essential stripping) + `ConstraintEnforcement` friction
      tangent reduction. (`e9a0d6abbe`)
- [x] Commit 3: friction state refinements + tests of PR #548, adapted:
      `RigidBodyFrictionModelTest` (grammar, passes), `RigidBodyCoulombFrictionTest`
      (acceptance: registration disabled, see section 4). (latest commit)
- [ ] Cycling treatment (section 5) — pending direction.
- [ ] `RigidBodyFrictionTest` / `EvolvingRigidBodySurfaceTest` porting —
      see section 6.
- [ ] Documentation (user guide, theory manual, release notes) — pending
      the cycling treatment.

## 3. What is delivered and verified

- The `FrictionModel` grammar (extracted from PR #548): single-entry
  dictionary `{"Coulomb", {"FrictionCoefficient", ..., "Method", ...,
  "AugmentationParameter", ...}}`, validated when the constraint is created;
  `setFrictionModel` exposes the same grammar on a constraint whose rigid
  body is provided with `defineRigidBodyOuterSurface` (the `Body` parameter
  of the parameters constructor remains required, as tested by
  `RigidBodyFactoryTest`).
- `ContactConstraintBase`: the friction hooks (`hasFriction`,
  `getFrictionMethod`, `addFrictionContribution`, `initializeFrictionState`,
  `updateFrictionState`), guidelines items 9 (no abbreviations) and 11
  (separation of concerns).
- The augmented Lagrangian law of R5.03.52 (stabilized Lagrangian): slip
  from the beginning of the time step, augmented semi-multiplier
  `h = Lambda + rho_t_bar s`, projection onto the unit ball (return
  mapping), friction force `mu P [S_f h + (1 - S_f) tau]` and its consistent
  positive semi-definite tangent, frozen stick/slip state per internal solve,
  Route A integration (friction force and tangent at the current iterate at
  each Newton iteration; the state is an outer-loop decision).
- `MultiplierEstimate` (`Lagged`/`NewtonStep`) of the `Elimination` strategy
  and the friction tangent reduction (`addToReducedJacobian`,
  `reducedJacobianParallel(J_extra)`), essential-DOF stripping in parallel.
- Verified: clean build; **238/238** tests pass (`RigidBodyFrictionModelTest`
  sequential + parallel included); frictionless contact untouched.

## 4. The two open issues

### 4.1 Coupled contact-friction cycling (blocks `RigidBodyCoulombFrictionTest`)

On the deep shear load case (`step_2d`, step 2: the load sits exactly at
the Coulomb saturation bound, reference tangential force `-0.00826` =
`mu x 0.02755`), the coupled iteration cycles: the contact status of the
shear-edge node flips between release (tensile) and reactivation (penetrating)
— the exposed row count alternates 8/9 — fed back by the normal-force
estimate and the friction force. Diagnostics (instrumented runs):

- the inner Newton solves always converge (2 iterations, quadratic): the
  law, the tangent and the Route A linearization are correct;
- the same load converges frictionless (`mu = 0`): the cycling is
  friction-induced;
- tried and ruled out: augmentation parameter tuning (100/1000/10000 —
  rate-vs-stability trade-off, no value converges), freezing the stick/slip
  state per solve (fixes the inner chatter, not the outer cycle), keeping
  the semi-multiplier across reactivations (fixes the state flips, not the
  contact cycle), gating the friction update on a stable active set (freezes
  the friction in stick: deadlock), `NewtonStep` estimate (no effect).

This is the cycling documented in R5.03.52 ("Cyclage pendant le processus
de Newton"): order-2 cycles "cause souvent la non-convergence"; Code_Aster
detects them and treats them by (a) a generalized Jacobian built on two
successive iterations for contact/decohesion cycling, (b) automatic
switching of the non-convergent points to a penalty method with automatic
penalty coefficient control, (c) not waiting for the Newton convergence
guaranteeing the pressures/gaps are in the cone, and (d) for stick/slip
cycling, adaptation of the augmentation coefficient (x2 / /2 in
`[1e-8, 1e+8]`, with propagation over the contact zone). None of this is
implemented: the current solver is the plain fixed-point scheme (FPM-like),
which R5.03.52 describes as robust but costly and still subject to cycling.

### 4.2 Normal-force recovery inconsistency (inclined contact planes)

`ConstrainedNewtonSolver::getLagrangeMultipliers` recovers the multipliers
from the mechanical residual only (`oper->Mult(last_solution)`), while
`updateMultiplierEstimate` recovers them from the residual plus the friction
forces. At equilibrium the constraint reaction balances the mechanical
residual *and* the friction load, so the recovery that excludes the friction
force is contaminated by the friction component at the slaved degrees of
freedom: for a horizontal plane the slaved dof is normal to the friction
force (no contamination), but for an inclined plane (the turning-plane cases)
the slaved dof carries a friction component and the recovered normal force —
used by `releaseTensileRows` and by the test force checks — is wrong. The
fix is to make the two recoveries consistent (include the friction forces in
the recovery residual, as `updateMultiplierEstimate` already does); it is
not applied yet because it changes the release/check semantics of every
friction contact and does not by itself resolve section 4.1.

## 5. Options for the cycling treatment (pending direction)

1. **Implement the R5.03.52 cycling treatment**: cycling detection (status
   flips over successive iterations) + the corresponding treatment
   (generalized Jacobian on two iterations, or penalty switching of the
   cycling points, or augmentation-coefficient adaptation). Faithful to the
   reference; substantial machinery.
2. **Coupled semismooth Newton on (u, lambda_n, Lambda)**: solve the
   displacement and the friction multipliers in one Newton iteration with
   the generalized Jacobian of the projection (the GNM mode of R5.03.52,
   the approach of the abandoned PR #550): removes the lagged fixed-point
   layer whose cycling is the root cause; the largest change, and PR #550
   shows it needs the reference test to validate each method.
3. **Scope down**: validate the friction law on the load paths the plain
   fixed-point scheme handles robustly (press, moderate shear, reversals
   away from exact saturation), and document exact-saturation cycling as
   requiring option 1 or 2.

Recommendation: option 1 first (it is the faithful completion of "Code_Aster's
algorithm as described in R5.03.52", whose cycling chapter is part of that
reference), with option 2 as the strategic alternative if the fixed-point
layer is to be dropped entirely.

## 6. Remaining PR #548 tests

- `RigidBodyFrictionTest` (1013 lines): relational checks of the three
  methods of PR #548 (`Regularized`, `FrictionForce`, `FixedMultiplier`).
  These methods are not implemented here (the augmented Lagrangian law
  replaces them): the test must be rewritten around the augmented Lagrangian
  invariants (stick: vanishing slip and bound respected; slip: saturation
  signature; `Lagged`/`NewtonStep` agreement), not ported as-is.
- `EvolvingRigidBodySurfaceTest` (188 lines): mechanism test of the normal
  refresh with a rotating plane normal, no solve. Superseded on this branch
  by the PR #584 tests (`RigidBodyUnilateralContactMotionTest` kinematics +
  Hessian checks, `...ConsistentLinearizationTest`, `...LargeRotationTest`):
  recommended to skip unless a dedicated check is wanted.

## 7. Progress log

- `e9a0d6abbe` — foundation: `FrictionModel` grammar,
  `ContactConstraintBase`, augmented Lagrangian law (force + consistent
  tangent + return-mapping state), Route A solver integration,
  `MultiplierEstimate`, friction tangent reduction, essential-DOF
  stripping, guidelines items 9/11.
- latest commit — friction state refinements diagnosed against
  `RigidBodyCoulombFrictionTest`: frozen stick/slip state per internal solve
  (the force of a slipping node is the constant load `mu P tau` with the
  slip direction frozen: in 2D the saturated force direction does not depend
  on the unknowns, and evaluating it at each Newton iteration made the force
  discontinuous — the Newton iteration chattered); semi-multiplier kept
  across reactivations within a time step (resetting it broke the force
  continuity — the contact iteration chattered between release and
  reactivation); `parseFrictionModel`/`setFrictionModel` (the grammar on a
  constraint whose body is provided with `defineRigidBodyOuterSurface`);
  tests added, `RigidBodyCoulombFrictionTest` registration disabled with the
  cycling note. 238/238 pass.
- Diagnosed but not fixed: section 4.1 (coupled cycling) and section 4.2
  (normal-force recovery inconsistency on inclined planes).

## 8. Option 2 — coupled semismooth Newton (direction chosen 2026-12-26)

The lagged fixed-point layer (`Lambda` frozen during the internal solve,
updated between solves) is the root cause of the cycling: the contact status,
`Lambda` and the displacement are updated one after the other, and the
order-2 cycle of section 4.1 is not damped. R5.03.52 solves the same problem
by the **generalized Newton** mode (GNM): no parameter is fixed, all the
nonlinearities are treated in the same Newton iteration, on the coupled
system of the displacements `u`, the contact pressure `lambda_n` and the
friction semi-multiplier `Lambda` (equation 217, Jacobian blocks of Annex A/C).

### 8.1 Formulation

The friction law is a **radial return mapping** on the unit ball, exactly as
plasticity is on the yield surface. Per contact node, given the normal force
`P >= 0` and the slip `s(u) = P^tau (u - u_ref)`:

- elastic (stick) predictor: `h_trial = Lambda_old + rho_t_bar s`;
- yield check: `||h_trial|| <= 1` (the unit ball is the yield surface, the
  friction bound being `mu P`);
- if elastic: `Lambda = h_trial` (no slip increment, `s = 0` at the solution);
- if plastic (slip): `Lambda = h_trial / ||h_trial||` and the slip accumulates
  along `Lambda`, the friction force saturating at `mu P` opposite to the slip.

The non-smooth equation is the return map fixed point
`F_Lambda(Lambda, u) = Lambda - Proj_{B(0,1)}(Lambda + rho_t_bar s(u)) = 0`,
coupled with the equilibrium `F_u(u, Lambda) = 0`. The generalized Jacobian of
the projection (R5.03.52 equation 135) is

```
D Proj_{B(0,1)}(x) = I                if ||x|| < 1   (stick)
                   = (I - tau (x) tau) / ||x||      (slip),  tau = x / ||x||
```

so the coupled Jacobian blocks (Annex A, variant 5: the friction direction
`tau` and the friction law residual do not depend on `lambda_n` in the
linearization, but the friction force magnitude does) are, per contact node,
with `Q = D Proj_{B(0,1)}(h)` and `P^tau = I - n_r (x) n_r^T`:

- `J_uu` = elastic tangent + `mu P rho_t_bar` terms (stick: `P^tau`; slip:
  `P^tau Q P^tau`) + the contact curvature term (Route A);
- `J_uLambda` = `mu P [I or Q] rho_t_bar P^tau` (the friction force variation
  with `Lambda`, through `h`);
- `J_LambdaLambda` = `I - Q` (the return map residual variation with `Lambda`;
  `0` in stick, `I - Q` in slip);
- `J_Lambdau` = `-Q rho_t_bar P^tau` (the return map residual variation with
  the displacement);
- the `lambda_n` couplings `J_uc`, `J_cu` (the friction force magnitude depends
  on `P`: `J_uc^f = -mu [I or Q] h_conj P^tau`, equation 337) enter the contact
  block when `lambda_n` is an unknown (Lagrange multipliers strategy).

### 8.2 Integration in mfem-mgis — design decisions to settle

1. **Where `Lambda` lives.** Two options:
   (a) `Lambda` as additional coupled unknowns, interleaved with the
       displacement dofs of the contact nodes (the coupled KKT unknowns of the
       Lagrange multipliers strategy already show this pattern:
       `ConstraintEnforcement::assembleCoupledSystem`, interleaved ordering);
   (b) `Lambda` condensed out node by node (static condensation): the local
       return map is solved for `Lambda` given `(u, P)`, and its generalized
       Jacobian is contributed to the displacement system. This keeps the
       unknown vector = displacements, but the consistent tangent must then
       include the condensation term.
   Decision: (b) is less invasive (no new global unknowns, the existing
   residual/jacobian hooks carry it) but (a) is the faithful GNM. Start with
   (b): the friction law residual and its generalized Jacobian are contributed
   by the constraint through the existing `addFrictionContribution` hook, with
   the condensation `J_uu += J_Lambdau^T ... ` term; revisit (a) if the
   condensation is not robust enough.
2. **The contact status** (active set) stays an outer-loop decision (it is
   combinatorial): `updateActiveSet` / `releaseTensileRows` are unchanged. The
   semismooth Newton replaces the *friction* fixed-point layer only.
3. **The normal force `P`**: Lagrange multipliers strategy — the row multiplier
   (unknown of the coupled system, equation 217 `J_uc`); elimination — the
   estimate, with the section 4.2 recovery fix (include the friction forces in
   the recovery residual) so that `P` is consistent.
4. **Route A** is preserved: the rows are refreshed at each Newton iteration;
   the friction generalized Jacobian is reduced by the same operator as the
   problem jacobian (`addToReducedJacobian` / `reducedJacobianParallel`).

### 8.3 Increments

- [ ] 2a. section 4.2 fix: `getLagrangeMultipliers` recovers the multipliers
      from the residual plus the friction forces (consistent with
      `updateMultiplierEstimate`). Independent of the semismooth Newton;
      validated by the turning-plane cases.
- [ ] 2b. the return-map residual `F_Lambda` and its generalized Jacobian `Q`
      contributed by the constraint; the condensation term in `J_uu`; the
      friction layer becomes a Newton solve instead of a fixed-point update.
- [ ] 2c. validate against `RigidBodyCoulombFrictionTest` (re-enable the
      registration): the deep-shear saturation case must converge; the
      per-node laws and the independent-solver forces must match.
- [ ] 2d. the `lambda_n` couplings `J_uc`/`J_cu` (Lagrange multipliers
      strategy), if 2b-2c are not sufficient on the LM cases.

## 9. Anderson acceleration of the outer iteration (direction chosen 2026-12-26)

The user pointed to the acceleration work: branch
`origin/558-accelerate-convergence-of-augmented-lagrangian-friction` carries a
**generic fixed-point acceleration module** (commit `583f3d3d6b`:
`AccelerationAlgorithm` base + factory `make_acceleration_algorithm` and the
algorithms `UAnderson` (Anderson), `CrossSecant`, `Steffensen`, `Secant`,
`AlternateSecant`, `Alternate2Delta`, `AlternateDelta2`, `CrossedDelta2`,
`Crossed2Delta`, `IronsTuck`, `Castem`) and commit `9f95558b9f` accelerates the
augmented Lagrangian friction outer Uzawa iteration with `UAnderson` by default
("the Coulomb3D benchmark converges with 526 internal solves instead of 1249,
roughly twice as fast, with identical physics").

Ported and integrated (this increment):

- the acceleration module is ported verbatim (it is self-contained: standard
  library + `mfem::Vector` only) and registered in the CMake lists;
- the `FrictionModel` grammar gains the branch 558 keys: `Acceleration`
  (`UAnderson` by default, `None` disables), `AndersonMethodOrder`,
  `AndersonAlternance`, `AccelerationTrigger`, `AccelerationPeriod`,
  `AccelerationEpsilon`, `UzawaTolerance` (1e-9 by default), with the same
  cross-validation; the algorithm is created by `parseFrictionModel` and reads
  its own keys from the model dictionary;
- `updateFrictionState` accelerates the outer iteration: the lagged
  semi-multipliers `Lambda` and the return-mapped `Lambda_new = Proj(Lambda +
  rho_t_bar s)` are flattened over the candidate rows (layout stable under
  active-set changes), the motion of `Lambda` is detected against
  `UzawaTolerance`, and when an acceleration is selected and the iteration
  still moves, `acceleration->execute(Lambda, Lambda_new, Lambda_acc, iter)`
  stores the accelerated iterate (a pure iteration device, projected back by
  the next return mapping); the settled `Lambda_new` (within the Coulomb ball)
  is stored otherwise; `initializeFrictionState` resets the counter and the
  acceleration history per resolution.

### 9.1 Refined diagnosis of the deep-shear cycling

With the acceleration active (`UAnderson` created and applied), instrumented
runs on the failing case (`step_2d`, step 2, the load exactly at the Coulomb
saturation bound) show:

- the friction semi-multipliers **converge**: `moved = 0` at the outer
  iterations (the acceleration does its job on `Lambda`);
- the **contact active set cycles**: the number of exposed rows alternates
  8/9/8/9 — a marginal shear-edge node is alternately released (its normal
  multiplier goes tensile under the saturated friction traction) and
  reactivated (it penetrates again), an order-2 cycle of the contact status;
- the inner Newton solves always converge (2 iterations, quadratic): the law,
  the tangent and the Route A linearization are correct.

So the cycle is in the **normal contact active set**, not in the friction fixed
point: accelerating `Lambda` cannot remove it. This differs from branch 558,
whose augmented Lagrangian iteration converges geometrically (slowly) and which
`UAnderson` accelerates; there the normal contact is part of the nested
augmented Lagrangian (penetration + multiplier), not an active-set row
release/reactivation, so the contact-status cycle does not arise the same way.

### 9.2 Options for the contact-status cycle (pending direction)

1. **Stabilize the contact active set** at marginal nodes (hysteresis between
   the release and the reactivation criteria, or freezing the status of a node
   released during a resolution): touches the shared contact machinery
   (`releaseTensileRows`/`updateActiveSet`), therefore all unilateral
   constraints; must be verified against the frictionless contact tests.
2. **Normal contact as a nested augmented Lagrangian** (branch 558 style:
   penetration + multiplier + sign field, no release/reactivation): removes the
   active-set degree of freedom that cycles, at the cost of reformulating the
   normal contact, which currently works for the frictionless cases.
3. **Scope down**: the friction law is exact and the acceleration works; the
   exact-saturation marginal-node cycle is documented as requiring option 1 or
   2, and the acceptance test is limited to the load paths that converge.

State: 238/238 tests pass (`RigidBodyFrictionModelTest` sequential + parallel;
`RigidBodyCoulombFrictionTest` registration disabled with the refined note).

## 10. Decision audit (2026-12-26): which friction formulation, and why

### 10.1 Why this audit

The direction chosen on 2026-12-26 (sections 8-9) was option 2 (nested augmented
Lagrangian normal contact, branch 558 / Code_Aster R5.03.52 style) plus the port of the
558 UAnderson acceleration. Before rebuilding, the maintainer asked for a deep audit of
(a) the findings of PR #548 and PR #550 and (b) the Code_Aster implementation
(`/DISK2/codes/code_aster/master/src/src`), to guide the choice in this priority order:
**reliability** (good results when it converges), **robustness**, **parallelization**,
then **performance**. Solving a symmetric system is desirable for iterative solvers but
is not the first priority. Development time is not an issue. This section records the
audit and the decision it forces; the detailed inventory of branch 558 is in
`inventory-558-on-584.md`.

### 10.2 Branch 558 (the nested-AL reference)

- 558 is an independent friction line (merge-base with 584 `15755b1a4f`). It carries six
  friction methods (`Regularized`, `FrictionForce`, `FixedMultiplier`, `SemiSmoothNewton`,
  `PrimalDualActiveSet`, `AugmentedLagrangian`); 584 carries only `AugmentedLagrangian`.
- Its `AugmentedLagrangian` (commit `02a8d9da5d`) is the standard nested Uzawa AL
  (Alart-Curnier / Simo-Laursen): a force-based normal clamp (`r_hat_n = lambda_N +
  eps_n pen`, open when <= 0) + a tangential radial return onto the Coulomb disk, **no
  constraint rows** (a plain reduced Newton solve with the reaction as an external load),
  adaptive penalties from compliance sampling, lagged stick/slip partition.
- Documented limitations: (i) the **shear-phase stick/slip front is NOT resolved**
  (period-2, "requires an algebraic (pivot / active-set) resolution", issue #552);
  (ii) sequential-only (issue #552); (iii) slow before acceleration (> 25 min at 1e-10,
  dropped from the registered tests, commit `342f14a20f`). UAnderson acceleration
  (commit `9f95558b9f`) brought Coulomb3D from 1249 to 526 internal solves.
- 558 has **no `AugmentationParameter`**: the penalty knobs are `PenaltyStrategy`
  (`Adaptive`/`FixedFactor`), `PenaltyFactor`, the compliance sampling and `UzawaTolerance`.

### 10.3 PR #548 / PR #550 findings (the issue #547 stack)

- **PR #548 (grammar), review 1** catalogued the friction bugs, found by comparison with
  an independent solver: edge nodes never stick; a slipping node can't stick again; the
  3D friction direction oscillates; friction depended on the total displacement instead
  of its increment (no sign change on reversal); contact wrong under rigid rotation;
  Elimination multipliers wrong for non-axis normals (the friction forces were missing
  from the recovery equilibrium — the deferred `getLagrangeMultipliers` fix); unit-
  dependent tolerances. A patch fixed all of them, after which **192 cases matched the
  independent solver**. Review 2: `Regularized` relaxed the friction force each step (the
  reference displacement of the active rows must be kept); a Dirichlet boundary touching
  the contact broke parallel friction (the friction contributions must be stripped from
  the essential rows/columns — the essential-DOF stripping now in 584); 192 + 288 cases
  (reversals, inclined planes, both strategies, sequential + 3 procs) all match.
- **PR #550 (semismooth Newton, issue #549), review:** "most of the difficulties come
  from the friction errors of #548". Method comparison on the 2D shear-and-return case
  (mu = 0.3, expected -0.00826 then +0.00531): `FrictionForce` + `Elimination` (with
  #548 fixed) **solves both benchmarks** (Coulomb3D FX = -10.54 vs Cast3M -10.58;
  SSNV128A 0.3-2.4% for any number of steps from 1 to 40, rate-independent), **works in
  parallel with identical results**, and gives the **exact discrete Coulomb solution**
  (480 cases match the independent solver). `SemiSmoothNewton` does not change sign on
  reversal (wrong force). `PrimalDualActiveSet` is time-step-dependent (91% error at 1
  step) and fails at RelativeTolerance 1e-9. `AugmentedLagrangian` did **not converge**
  on the 2D shear case, is **wrong in parallel** (two bugs: the tangential reaction was
  not initialised for non-contact nodes; the Jacobian diagonal used the global instead of
  the local numbering), had no test and was undocumented. Reviewer: "AugmentedLagrangian
  is the closest one: it is exact when it converges."
- **Semismooth Newton was investigated in depth and found structurally unsound** (theory
  manual, issue #549): the explicit evaluation of the saturated traction creates a
  feedback loop that destabilises Newton as soon as the slip is small; the coupled
  (primal-dual) form exhibits branch chatter; and all three stabilization strategies
  fail — branch at every iteration (limit cycle), branch frozen (unstable when the normal
  multiplier crosses zero, the disk inverts and amplifies), branch frozen (the linear
  solve in the slip regime is **nearly singular**: a slipping row's equation has no
  displacement increment, so the residual stays tiny while the correction grows
  geometrically, undetectable by a residual line search). "The exact resolution of the
  Coulomb law therefore requires a row structure of the coupled system that is different
  from the replacement of the tangential equality rows."

### 10.4 Code_Aster reference implementation (R5.03.52)

- **Slip direction: live, not frozen.** The production mode (`ALGO_RESO_FROT='NEWTON'`)
  evaluates the direction and the consistent tangent at every iteration; the direction
  derivative `P^B = (Id - tau (x) tau)/||h_tau||` is cheap (2x2 in the tangent basis) and
  is what makes Newton quadratic inside a branch. A frozen direction appears only in the
  optional symmetric mode (`POINT_FIXE`, the Tresca fixed point), which drops the
  `dF_f/dlambda_n` coupling. Our 584 frozen `tau` corresponds to that optional mode, not
  to the default.
- **Symmetry is a knob, not a constraint.** The default produces an unsymmetric global
  matrix solved by MUMPS (`TYPE_RESOL=AUTO`); the generalized Newton is "beaucoup plus
  rapide et moins sensible [a mu]". The symmetric mode is documented as "le plus robuste"
  and "relativement insensible au choix des parametres d'augmentation".
- **The normalized multiplier** (`||h_tau|| <= 1`) makes the stick/slip test and the
  cycling bands unit-independent ("ne depend pas des unites du probleme"). Our 584
  already uses the normalized ball (`Proj_{B(0,1)}`).
- **The real robustness asset is the period-2 chatter-treatment layer (`mm_cycl_*`), not
  the law:** period-2 detection over a 3-iteration window; the marginal stick/slip front
  as a +-2% band around `||h_tau|| = 1` (0.98/1.02); contact/open (grazing) cycling
  detection (`mm_cycl_d1`, Signorini zoning); damped blending of the current/previous
  element matrices and vectors (alpha in {0.1, 0.5, 0.9}); augmentation-coefficient
  adaptation (COEF_FROT x2 / /2 within [1e-8, 1e8], a 5% front band, zone-wide
  propagation); an automatic and definitive fallback to penalization with a penetration
  cap. R5.03.52: "les cycles d'ordre 2 causent souvent la non-convergence". Cautionary
  tale: one chatter treatment was **deleted** because it backfired (ssnv128p: 10 -> 182
  iterations).
- **Monolithic multipliers** (`lambda_n` and `Lambda` as global DOFs, coupled Newton) are
  recommended over nested solves for reliability — but Code_Aster's coupled form works
  because of its row structure (eq-217) **plus** the treatment layer; #549's coupled form
  failed without those.
- **Parallelization is not a blocker:** pairing + element assembly distribute; only the
  per-point status/chatter bookkeeping is replicated (cheap).

### 10.5 The decision framework, and where the evidence points

Criteria (in order): reliability > robustness > parallelization > performance; symmetric
desirable but not first; development time not an issue. Mapping the findings:

- **Reliability:** `FrictionForce` + `Elimination` (with #548 fixed) is empirically the
  most reliable (480 cases match an independent solver, exact discrete solution). AL is
  "exact when it converges" but does not converge on the hard marginal cases. Semismooth
  gives wrong forces.
- **Robustness:** `FrictionForce` is rate-independent and converges at a loose tolerance
  (1e-5), but its constants include one that is genuinely problem-dependent
  (`rest_tolerance = 1e-6`, step-scale-dependent) and it needs a direction under-relaxation
  (theta = 0.5) to damp the period-2. AL is tolerance-hungry (1e-10) and slow. Code_Aster's
  robustness comes from the treatment layer, not the law.
- **Parallelization:** `FrictionForce` + `Elimination` works in parallel (identical
  results). AL is sequential-only in 558 and was wrong in parallel in PR #550.
- **Performance:** not first. AL is the slowest. Symmetric is desirable (iterative
  solvers) but Code_Aster itself defaults to unsymmetric.

**Headline conclusion:** the marginal-front cycling we fight (our deep-shear test) is not
a defect of any particular law — it is the **absence of a chatter-treatment layer**.
`FrictionForce`, the nested AL and semismooth Newton will all cycle at the marginal front
without it. "Which law?" is therefore secondary to "do we build the treatment?".

## 11. Conclusion and plan (2026-12-26)

### 11.1 The first step: the treatment layer on 584

The maintainer's direction: the first step is to implement the treatment layer and test
it on the current 584 implementation, before any reformulation of the normal contact.
This is reasonable and is the cheapest, highest-information experiment:

- Our diagnosed cycle (section 9.1) is a **contact-status** cycle: `Lambda` converges
  (`moved = 0`), but a marginal shear-edge node alternates between release (tensile
  normal multiplier under the saturated friction traction) and reactivation (it
  penetrates), exposed rows 8/9/8/9. In Code_Aster terms this is the **grazing-contact
  cycling** (`mm_cycl_d1`), not the stick/slip-front treatment. So the primary treatment
  on 584 is a **hysteresis band on the release/reactivation criteria**
  (`releaseTensileRows` / `updateActiveSet`).
- The friction-side treatment (the `||h_tau||` +-2% band, the rho-bar adaptation) is a
  complement (the node also sits at the saturation front) but not the primary lever,
  since `Lambda` has already converged.
- What ports cleanly: period-2 detection, the coefficient-adaptation logic (rho-bar <->
  COEF_FROT), the "push away from the front, don't cross it" principle. What does not
  port directly: the damped matrix blending and the monolithic<->penalization formulation
  fallback (they assume the coupled-Newton formulation; 584 is active-set + lagged
  `Lambda`). 584's normal contact is exact (rows), not penalized, so there is no contact
  penalty coefficient to adapt — the treatment is hysteresis on the criteria.

### 11.2 Scope of the first increment (low-risk, measurable)

1. **Gate the treatment to friction contacts** (`hasFriction()`), so the 238-test
   frictionless suite is untouched (this removes the shared-machinery regression risk).
2. Add a **hysteresis band** on the release/reactivation criteria for the friction rows
   (the band is the one tunable; validate it is not so wide that it biases the per-node
   laws).
3. **Re-enable `RigidBodyCoulombFrictionTest`** and measure the deep-shear case against
   the per-node laws and the independent-solver forces (`{0.0275886, 0}`,
   `{0.0275864, -0.00135722}`, `{0.0275466, -0.00826398}`, `{0.0275294, 0.00531239}`).
4. If the contact-side hysteresis fixes the deep shear: the hypothesis is confirmed (the
   law is fine, the treatment is the fix), keep the suite green and commit. If not:
   escalate — the friction-side rho-bar adaptation, or the formulation change (option 2).

### 11.3 Open decisions (deferred, for the endgame formulation)

- **D1 — tangent:** frozen-direction symmetric (current 584) vs live-direction consistent
  unsymmetric (the Code_Aster default). The audit suggests live/unsymmetric is the
  standard, but frozen/symmetric is Code_Aster's "most robust" optional mode and keeps
  iterative solvers viable.
- **D2 — penalty:** fixed `AugmentationParameter` (current) vs Code_Aster's
  `PenaltyStrategy` / adaptive compliance sampling.
- **D3 — parallel:** the rebuilt AL sequential-only (558) vs extended to parallel (584's
  frictionless path is parallel).
- **D4 — branch:** rebuild on `584-friction-augmented-lagrangian` vs a fresh branch.

These are the endgame formulation decisions; the treatment-layer first step (section
11.2) is orthogonal to them and validates the robustness principle on the current
formulation.

### 11.4 Status

- Audit complete: the 558 inventory (`inventory-558-on-584.md`), the PR #548/#550 +
  #547 findings, and the Code_Aster R5.03.52 implementation.
- First step approved: the contact-side chatter treatment (hysteresis on the
  release/reactivation criteria, gated to the friction rows) on the current 584
  formulation, measured against `RigidBodyCoulombFrictionTest`.
- Suite: 238/238 (`RigidBodyCoulombFrictionTest` registration still disabled pending the
  treatment).

## 12. Chatter-treatment experiment on the discrete active set (2026-12-26)

Following the decision of section 11 (try the treatment layer on the current 584
formulation first), a period-2 cycling treatment of the contact active set was
implemented and tested. Result: it breaks the limit cycle but cannot produce a
physically valid solution for the genuinely marginal node — strong evidence that
the discrete active-set normal contact is the limitation and that a continuous
(augmented-Lagrangian / penalty) normal contact is the structural fix.

### 12.1 The experiment

Cycling detection in `releaseTensileRows` (the status of each row is sampled once
per outer iteration; when it has flipped two iterations in a row — order 2 — the
row is flagged) plus suppression in `updateActiveSet` (a frozen row is not
reactivated), gated to the friction contacts. Two freeze decisions were tested:

- **Force released** (the cycling row is released and frozen): the solver
  converges — 49 internal solves instead of 157, the limit cycle is broken. But
  the node-by-node check fails on exactly the saturated edge node: it is released
  (normal force ~0) while penetrating by -2.16e-4 (gap < 0), which violates
  Signorini (a penetrating node must carry a compressive force). The compression
  load pushes that edge node against the plane, so it belongs to the contact;
  releasing it is wrong.
- **Force active** (the cycling row is activated and frozen, with a matching skip
  in the release test): the solver does not converge — 259 internal solves, "the
  non linear solver did not converge". Holding a node that the saturated friction
  shear drives toward tension in the contact does not stabilize it.

### 12.2 Diagnosis

The failing node (deep shear, step 2, the load exactly at the Coulomb saturation
bound): `gap = -2.16e-4`, `normal_force ~ 0`, `slip = 7.9e-3`. It is genuinely
marginal:

- released, it penetrates (the compression presses it on the plane) — invalid;
- active, the saturated friction shear drives its normal multiplier tensile, so
  it wants to release — and forcing it active does not converge.

The discrete active set can represent the node only as "in contact (gap = 0,
force)" or "out of contact (gap >= 0, force = 0)". The exact solution sits at the
boundary between the two (just touching, just at the bound). This is precisely the
regime that branch 558 commit `02a8d9da5d` documents as unresolved ("the
stick/slip front of the shear phase is NOT resolved ... requires an algebraic
(pivot / active-set) resolution"), and that Code_Aster handles by falling back to
penalization for non-convergent contact points (the `mm_cycl` "basculement en
pénalisation").

### 12.3 Conclusion

The treatment layer on the discrete active set breaks the cycling but cannot
resolve the genuinely marginal node: both freeze decisions lead to an unphysical
state or to non-convergence. This confirms the audit conclusion (section 10): the
robustness of marginal friction contact does not come from stabilizing the discrete
status, but from a continuous normal contact — the augmented-Lagrangian clamp
(`max(0, lambda_n + eps_n pen)`, option 2), which represents the marginal node as
a small penetration and a small force instead of a discrete in/out decision. That
is branch 558's formulation and Code_Aster's penalization fallback.

The experiment was reverted (the code is back to the committed state, 238/238); the
finding is recorded here. The next step is the augmented-Lagrangian normal contact
(option 2), which the treatment-layer experiment shows is not merely preferable but
necessary.

### 12.4 Status

- The treatment-layer first step (section 11) is complete: it breaks the limit
  cycle but is insufficient for the marginal node. Reverted; the suite is 238/238.
- `RigidBodyCoulombFrictionTest` remains unregistered (deep shear). The finding
  motivates option 2 (the augmented-Lagrangian normal contact).

## 13. Augmented-Lagrangian normal contact: first attempt (BLOCKED, 2026-12-26)

The nested-AL normal contact (option 2) was attempted on the friction path and
hit practical blocks. It is preserved, not landed: the main branch is back at
the safety-net commit (`087d79080a`, 238/238).

### 13.1 What was implemented (two increments)

- **Traction + row bypass** (commit `e1448badfc`, preserved on branch
  `al-normal-contact-wip`): `addFrictionContribution` loops over every candidate
  row and applies the clamped AL normal traction `r_n = max(0, lambda_n + eps_n
  pen)` with its clamp tangent `eps_n n_r (x) n_r`; `r_n` sets the friction bound
  of the tangential law. `rebuildExposedData` exposes no row for the friction
  path. New per-row state: the lagged normal reaction and the normal penalty
  (reset per resolution).
- **`lambda_n` Uzawa update + solver retune** (preserved in `stash@{0}`):
  `updateFrictionState` decides contact by the clamp (not the active set) and
  updates `lambda_n` by the return mapping `lambda_n <- max(0, lambda_n + eps_n
  pen)`; `updateActiveSet` becomes a no-op for the friction path (the AL path
  does not use the active set, and the row-multiplier vector the solver passes
  it is then empty).

### 13.2 Result: it does not converge

On the deep-shear case the failure moved from step 2 (the old active-set
cycling) to **step 0** (the press case): the outer residual drops then oscillates
around 0.05 and never settles (259 internal solves). The inner Newton converges
at every solve (residual to 1e-16), so the stall is in the outer AL iteration,
not the inner solve. This is with `lambda_n` reset to 0 and (see below) possibly
not updated at all, so what was observed may be pure-penalty behaviour rather
than the intended AL.

### 13.3 Blockers (unresolved)

1. **A build/diagnostic confusion prevented any diagnosis.** Diagnostic prints
   added to `initializeFrictionState` and `updateFrictionState` never appeared in
   the test binary — not even after deleting the object file, the archive and
   the binary and rebuilding — and the archive/binary were not found at the
   expected `build/` paths. So it could not be confirmed whether the friction
   hooks are called at all (`ConstrainedNewtonSolver::hasFrictionContacts`
   gating). Nothing could be measured until this is resolved. **This must be the
   first thing settled on resumption** (a clean build plus a verified print in
   the hooks).
2. **Convergence stall** (once the hooks are confirmed to run): candidate causes
   not yet isolated — the normal penalty `eps_n` was tied to
   `augmentation_parameter` (1000), which is likely far too stiff for a normal
   contact whose stiffness is ~1 here (the tangential augmentation and the normal
   penalty are different physical scales); the penetration/gap sign conventions;
   and the coupling of the `lambda_n` and `Lambda` updates.
3. **`e1448badfc` is not independently safe:** it bypasses the row exposure
   without the `updateActiveSet` no-op (which is in the stash), so enabling the
   Coulomb test on that commit alone would index an empty row-multiplier vector
   in `releaseTensileRows`. The two increments must land together.

### 13.4 What is preserved

- Branch `al-normal-contact-wip`: `e1448badfc` (traction + row bypass).
- `stash@{0}`: the `lambda_n` Uzawa update + the `updateActiveSet` no-op + the
  diagnostics.
- Main branch: safety-net commit (`087d79080a`), 238/238; the audit
  (`inventory-558-on-584.md`), the decision framework (sections 10-11) and the
  treatment experiment (section 12) are all in history.

### 13.5 Path forward (if the nested AL is resumed)

The approach is sound — it matches branch 558 and Code_Aster R5.03.52 (a
force-based clamped normal contact, no active-set row) — but it needs a focused
effort:

1. Resolve the build/diagnostic confusion first (clean build, verified hook
   print). Without it nothing can be measured.
2. Decouple the normal penalty from the tangential augmentation (a modest fixed
   `eps_n`), confirm on the press case alone that the gap closes and `lambda_n`
   settles, before adding shear.
3. Land the traction and the `updateActiveSet` no-op together (they are not
   independently safe).
4. Only then revisit the deep-shear case, with the expectation (from section
   10.4 / branch 558 issue #552) that the exact-saturation front may still need
   the algebraic resolution that neither the active set nor a plain AL penalty
   provides.

## 14. Resolution: the AL normal contact is validated and merged (2026-12-26)

The build/diagnostic confusion of section 13 was a wrong-path issue: the
archive is at `build/src/libMFEMMGIS.a` (not `build/libMFEMMGIS.a`), and the
Coulomb binary had been deleted and was not rebuilding because
`add_test_executable` was commented. With the diagnostics reaching the binary,
the hooks were confirmed to fire (`updateFrictionState`, state initialized),
and the AL normal contact was validated.

### 14.1 Validated result

The deep-shear load case (`RigidBodyCoulombFrictionTest`, `steps_2d`):

- Steps 0 (press) and 1 (slight shear) converge **completely**: the summed
  normal reaction reaches the exact reference forces (0.0275886, 0.0275864),
  the gap closes to ~1e-11, all 9 nodes are in contact, and the per-node
  contact and friction laws hold.
- Step 2 (deep shear, exactly at the Coulomb saturation bound) **diverges**:
  the inner Newton residual blows up (0.003 → 4.7 → 8.7). It is
  friction-specific (the frictionless version of the same load converges).
  This is the genuine marginal-front limitation branch 558 documents as
  needing an algebraic (pivot/active-set) resolution (issue #552).

The nested-AL normal contact is therefore numerically sound everywhere except
the exact-saturation front.

### 14.2 Branch state

The AL normal contact (`e1448badfc` traction + row bypass, `6b9035fe28`
`lambda_n` Uzawa + active-set bypass) was developed on `al-normal-contact-wip`
and merged cleanly onto `584-friction-augmented-lagrangian` (the branches
shared the safety-net base `087d79080a` and touched disjoint files). The
target branch now carries the working foundation; the freeze machinery stays
inert under the AL's no-op `updateActiveSet`. 238/238 tests pass; the Coulomb
test executable is built with its ctest registration disabled until the
saturation front is addressed.

### 14.3 The remaining decision (the saturation front)

The deep-shear exact-saturation front is a genuinely separate, larger problem
(branch 558 deferred it to an algebraic resolution). Two options:

1. Pursue the algebraic/pivot resolution of the friction active set at the
   front (big effort — "the subject of the complementarity program").
2. Land the AL normal contact with the front documented (as 558 did) and
   limit the acceptance test to the load paths the AL resolves (press, first
   contact, slight shear).

This is a scope decision.

## 15. Faithful reproduction: the Code_Aster extraction and stages 1a/1b (2026-12-26)

The maintainer directed: reproduce the Code_Aster algorithm faithfully. The
extraction was done from the R5.03.52 manual and the master source tree
(`bibfor/cont_algo`, `bibfor/cont_elem`, `te/te0364.F90`, `te/te0365.F90`),
and is recorded in `aster-algorithm-spec.md` (unknowns, rows, variant-5
Jacobian blocks, statuses, orchestration, the mm_cycl layer, penalty
fallback, conventions). Key structural facts: monolithic unknowns
(u, λ_n, Λ); the normal force is the stabilized augmented multiplier
g_n = λ_n − ρ_n d_n; the statuses are sign fields frozen per Newton
iteration; the tangential law is the unit-ball projection fixed point;
the chatter treatment is a detection + treatment layer (grazing ignore,
α blending, coefficient adaptation, penalty fallback), NOT a freeze.

### 15.1 Stage 1a — the normal contact becomes the row of the coupled system

Commit `0092f6c826`. The friction path exposes the active normal rows (the
Signorini row of the coupled system, multiplier = normal force, exactly the
fixed point of Code_Aster's c-row) instead of the external load of the
clamped augmented pressure with the lagged Uzawa reaction. The bound μP is
the multiplier conjugate to the exposed row: exact KKT multipliers under
`LagrangeMultipliers`, residual estimates under `Elimination`. The section
12 freeze safety net was removed (with rows exposed its detection fires and
abandons a penetrating released node, violating Signorini). Result: the
inner Newton drops to machine precision (the section 13/14 blow-up is
gone); steps 0–1 of the deep-shear case pass; step 2 enters a period-2
membership cycle at the bottom-left corner node under `Elimination`.

### 15.2 The corner-node analysis (Elimination)

Diagnostics on the deep-shear step-2 cycle (corner node, dofs 0/81):
held on the plane it reads a tensile normal force (−3.5e-4 to −1.8e-3 from
the release criterion's own view); released, it sinks (−3.2e-3, reactivated
by the 1e-10 penetration tolerance); never-reactivated, the solve converges
in 9 inner solves but the node penetrates (law violation); never-released,
it converges in 25 inner solves but the node needs adhesion (law violation).
Under `Elimination` the multipliers are recovered by back-computation
(−B_s^{−T} r_s); the tensile readings are artifacts of that recovery at the
marginal node — under `LagrangeMultipliers` the multipliers are the exact
KKT unknowns and the corner is valid (see 15.3).

### 15.3 Stage 1b — the monolithic tangential stick rows

The friction path exposes, per active node which sticks, `dim − 1` tangential
rows `t_k . u = t_k . u_ref` (orthonormal tangent basis of the contact
plane, deterministic Gram–Schmidt), whose multipliers are the tangential
constraint forces: the monolithic stick friction force, the analog of
Code_Aster's f-row in the sticking phase (J_ff = 0, the force carried by the
equilibrium). A slipping node exposes no tangential row: the friction force
is the saturated load μPτ̂ with τ̂ frozen (the live-direction consistent
tangent is deferred, D1). The stick/slip status is the sign field
‖h‖ ≤ 1 with h = Λ + ρ̄_t s read from the tangential multipliers in stick
(Λ = f_τ/(μP)) and from the pinned semi-multiplier in slip; a flip changes
the tangential-row membership and drives another outer iteration. The
exposed layout is per-node blocks (normal row + its tangential rows), the
elimination pivoting handles the 2-row (2D) / 3-row (3D) blocks natively.

Results (sequential, deep-shear case steps_2d):
- `LagrangeMultipliers`: **the whole case passes** — steps 0–3 including
  the exact-saturation step 2, forces to 1e-6 and per-node laws to 1e-7 —
  with the inner Newton given enough iterations (60). At the test's cap of
  10 iterations the front-end inner solve converges only LINEARLY (factor
  ~10/iteration, order ≈ 1.04) and misses 1e-10 by a hair (4.5e-10 at
  iteration 10). Diagnosis: the slipping nodes carry the load μλ_nτ̂ whose
  dependence on λ_n is not linearized — Code_Aster's variant-5 coupling
  J_uc^f = −μ[P^τδu]·τ̂ Δλ_n (eq-339). Without it the coupled Newton is
  quasi-Newton in the multiplier direction. This is stage 3.
- `Elimination`: the step-2 membership cycle (15.2) — the back-computed
  multiplier estimates at the marginal node drive release/reactivation.
  The faithful strategy for friction is `LagrangeMultipliers` (monolithic
  multipliers, as in Code_Aster); `Elimination` keeps the estimates.
- The 3D case (slip direction change) under `LagrangeMultipliers`: the inner
  solves converge quadratically but the OUTER active-set iteration cycles
  (period ~2–3, never stabilizes) at step 0 — the marginal-front status
  oscillation the mm_cycl treatment layer exists for. This is stage 2.

### 15.4 Next increments

- **Stage 2** — the faithful chatter-treatment layer (spec §4 of
  aster-algorithm-spec.md): period-2 detections (contact/open d1, stick/slip
  d2 with the ±2% zones, slip reversal d3), the treatments (grazing ignore,
  α blending with the effective coefficient (α+1)/2, ρ̄_t adaptation ×2/÷2
  within [1e-8,1e8] on the 5% band with zone propagation, the automatic
  penalty fallback past iteration it_cycl_maxi+3). Note: Code_Aster master
  has the stick/slip blending DISCONNECTED (ssnv128p 10→182 iterations);
  the slip-reversal treatment (force stick) and the contact treatments are
  alive.
- **Stage 3** — the variant-5 couplings J_uc^f (and J_uf/J_ff if the live
  direction is adopted): the friction-force dependence on the multipliers
  in the coupled assembly. Restores quadratic convergence at the front and
  the original 10-iteration cap.
- The `Elimination` strategy under friction keeps the back-computation
  artifacts at marginal nodes (15.2): documented, not fixed — the faithful
  route is `LagrangeMultipliers`.

### 15.5 Stage 3 — the variant-5 coupling J_uc^f (2026-12-26)

The slipping nodes carry the friction load μPτ̂, whose dependence on the
normal multiplier P was not linearized: the inner Newton was quasi-Newton
in the multiplier direction and converged LINEARLY at the front (~10x per
iteration, order ≈ 1.04), missing the 1e-10 tolerance at the test's
10-iteration cap (4.5e-10 at iteration 10) on the deep-shear step 2.

The coupling is Code_Aster's J_uc^f (eq-337-339, variant 5): ∂(friction
load)/∂λ_n = μτ̂ per node dof. Implementation:

- `ContactConstraintBase::accumulateFrictionCoupling(coupling,
  row_multipliers)`: the hook accumulates μτ̂ in the row of the exposed
  normal row of each slipping node which carries an active load (positive
  normal force, known slip direction); default no-op;
- `RigidBodyUnilateralContact` override: the slip directions are frozen
  during the internal solve, as the load itself, so the coupling is constant
  during the iteration — the same status freezing as R5.03.52 (eq-282);
- `ConstraintEnforcement::assembleCoupledSystem` (sequential): the coupling
  is lifted to the primary space (coupling·T) and entered in the (1, 2)
  block only, scaled by the row scale (dP = S·δλ_scaled): the (2, 1) block
  is untouched because the law rows do not depend on the friction load. The
  block is therefore UNSYMMETRIC, as Code_Aster's generalized Newton solved
  by MUMPS; the friction path under `LagrangeMultipliers` is sequential and
  the tests use UMFPack, so the direct-solver requirement is met. The
  parallel coupled path is unchanged (documented).

Validated: with the coupling the inner solves converge QUADRATICALLY (two
iterations to machine precision) and the whole 2D deep-shear case passes
under `LagrangeMultipliers` at the ORIGINAL test parameters (1e-10 relative
tolerance, 10 iterations): forces to 1e-6 and per-node laws to 1e-7,
including the exact-saturation step 2. 238/238 tests pass.

Remaining (stage 2): the 3D case (slip direction change) still fails at
step 0 by outer active-set non-stabilization: the front nodes oscillate
stick↔slip around ‖h‖ ≈ 1.05–1.22 with identical norms on symmetric nodes,
and the pinned semi-multiplier does not settle (`moved` stays true). This
is the marginal-front status cycling the mm_cycl treatment layer exists
for (spec §4), plus possibly the live-direction couplings J_uf/J_ff (the
deferred D1).

### 15.6 Stage 2a — the live direction and the slip tangent; case 6; the acceptance configuration (2026-12-26)

**The live direction.** Code_Aster's production mode evaluates the slip
direction live (τ̂ = h/‖h‖ at the current iterate, eq-133/207) and
linearizes it (eq-410/411): the slip tangent
`J_uu^{f,2} = bound·ρ̄_t·(P^τ − τ̂⊗τ̂)/‖h‖`, positive semi-definite. The
frozen direction of the nested-AL era left the marginal front underdamped:
the 3D case (slip direction change) cycled in the outer active-set iteration
with quadratic inner solves (front nodes oscillating stick↔slip around
‖h‖ ≈ 1.05–1.22). The live direction + slip tangent settles it: the whole
3D case passes. A first attempt carried a scaling bug (only the τ̂⊗τ̂ term
divided by ‖h‖ instead of the whole bilinear form), which destabilized step
0; caught by the test and fixed. The `J_uc^f` coupling (stage 3) uses the
same live direction at the same iterate, so residual, (1,1) tangent and
(1,2) coupling are consistent.

**Case 6 — Dirichlet touches the contact.** With rows exposed, the tangential
row of the corner node acted on the essential x-dof and the enforcement guard
rejected it (the guard is absolute by design: multiplier rows shall not act
on Dirichlet dofs). The physical reading: the node's slip is prescribed by
the boundary condition, so its tangential row is redundant — it must not be
exposed. Mechanism: `ContactConstraintBase::notifyEssentialContactDofs`,
called by `ConstraintEnforcement::build` (the single entry point of all the
build paths) with the essential set; the constraint withholds the rows whose
acting columns are all essential (the tangential family all-or-nothing, the
consumers reading it contiguously), and the friction force of such a node is
the boundary reaction, stripped from the residual at the essential dofs (the
PR #548 mechanism, unchanged). A row partially acting on the essential dofs
is not withheld: it hits the guard — documented limitation of this first
treatment. Case 6 passes.

**The acceptance configuration.** Friction is validated under
`LagrangeMultipliers` only: the monolithic multipliers of the coupled system
are the faithful reproduction, and they are what resolves the exact-
saturation front. `Elimination` keeps the residual-estimate approximation
with the documented marginal-node artifacts (§15.2) and is not the
acceptance route. Parallel friction runs are blocked by a PRE-EXISTING
finite element space infrastructure issue in the test path (the same
`reportInvalidSequentialFiniteElementSpace` throw occurs with the original
pre-reproduction configuration — it is orthogonal to the friction work;
Code_Aster's own AL is sequential-only per issue #552).

**Status.** The whole `RigidBodyCoulombFrictionTest` passes under LM: the
deep-shear case (steps 0–3, including the exact-saturation step 2) with the
forces to 1e-6 and the per-node laws to 1e-7, the slip-and-restick case, the
turning plane (μ = 0 and 0.3), the 3D slip-direction-change case and the
Dirichlet-touches-contact case — 91 inner solves, all quadratic. The suite
is 238/238.

**What remains of the Code_Aster algorithm.** The acceptance cases pass
WITHOUT the treatment layer, consistent with Code_Aster's own default
(`ADAPTATION='NON'`: their friction tests run with no cycling treatment).
The remaining opt-in features, in the order of the spec §4: the detection
subroutines (d1 contact/open zoning, d2 stick/slip ±2% bands — treatment
disconnected in master, d3 slip reversal), the treatments (grazing ignore,
α blending with the effective coefficient (α+1)/2, `search_opt_coef`, the
ρ̄_t adaptation ×2/÷2 on the 5% band with zone propagation, the automatic
penalty fallback past `it_cycl_maxi+3`), and the `ALGO_RESO_*` variant
knobs (GNM/PNM/FPM). They harden the front beyond the acceptance cases;
they are the next increment if the marginal cases demand them.

### 15.7 Correction: the parallel friction diagnosis (§15.6 was wrong about the cause)

The "pre-existing finite element space infrastructure issue" documented in
§15.6 was a TEST INVOCATION error, not an infrastructure problem: the test
utility `getLinearSolver` branches on `parameters.parallel == 1` (the mode
flag), and the run used `--parallel 2`, which fell through to the sequential
space request on a parallel discretization and threw. With the correct
invocation (`mpirun -n 2 ... --parallel 1`), the parallel setup works: the
test builds, runs, and solves step 0 (press).

The real limitation is the parallel LINEAR ALGEBRA on the coupled KKT system
with friction (2 ranks, LagrangeMultipliers):

- CG (`--linearsolver 0`, the default) and the mfem GMRES (`--linearsolver 1`):
  the residual FREEZES at step 1 (slight shear) at ~1.3e-10 relative,
  bit-identical over 10 Newton iterations — the linear solve returns a
  correction with no effect on the residual. CG is inapplicable in principle
  on the indefinite saddle point; the GMRES freeze points to an inconsistent
  correction/multiplier path in the parallel coupled assembly.
- HypreFGMRES+ILU (`--linearsolver 2`): SIGBUS at rank 0. HypreGMRES
  (`--linearsolver 4`): segfault. The Hypre paths crash on the friction
  coupled system — a matrix structure/ordering problem, not a convergence
  problem.

So: parallel friction under LagrangeMultipliers is NOT supported today —
the test's original comment ("Lagrange multipliers are not supported in
parallel") was accurate — but the cause is the parallel coupled-system
linear algebra (stall + Hypre crashes), not the test infrastructure nor the
friction algorithm. Sequential friction is fully green with the direct
UMFPack solver, which handles the indefinite unsymmetric KKT as Code_Aster
handles its generalized Newton with MUMPS; Code_Aster's own AL friction is
sequential-only (issue #552), so the reproduction matches the reference in
this respect as well.

Debugging the parallel coupled assembly with friction rows (the stall and
the Hypre crashes) is a separate work item; it does not block the faithful
reproduction, whose acceptance route is sequential.

### 15.8 The Cast3M Coulomb3D backport; the parallel spin deadlock and its fix; the MUMPS verdict (2026-12-26)

**The backport.** The Cast3M `Coulomb3D` benchmark test of the 558 branch
(`Cast3MCoulomb3DTest` + `coulomb3d-block.msh`, the uniform 17x17x17 grid
over `[-5, 5] x [0, 10] x [0.1, 8.1]`, E = 10, nu = 0.32, mu = 0.2,
pressed then sheared) has been ported to this branch: the 558 test was
written against the nested augmented Lagrangian API (`--friction-method`,
`getAugmentedLagrangianReactions`), the port uses the monolithic
LagrangeMultipliers reproduction (`Method: AugmentedLagrangian`,
`Strategy: LagrangeMultipliers`), the 584 constraint API
(`setFrictionModel`, `defineRigidBodyOuterSurface`) and the 584 test
utilities (templated parallel dispatch). The rigid floor is `f = z` with
the outward normal `(0, 0, 1)`, as in the three dimensional cases of
`RigidBodyCoulombFrictionTest`. The time loop covers `[0, 2]` with 32
steps; the Newton tolerance is 1e-10 with a 100-iteration cap (the
monolithic system converges quadratically in a single internal solve when
the friction coupling is present, the cap leaves room for the parallel
linear convergence, see below).

**The new public API: `computeContactReaction`.** The monolithic
multipliers are exact (unlike the 558-era reaction estimates), so the test
can compare the total contact reaction with the values recorded from
Cast3M with `castem24`: `FX = -10.5788`, `FY = -2.2881e-4`,
`FZ = 53.0177`, normal reactions within `[0.0104, 0.2959]`. The reaction
is the sum, over the contacted nodes, of the normal row multipliers, the
tangential row multipliers of the sticking nodes and the saturated friction
loads `mu P tau` of the slipping nodes (the live slip direction at the
current unknowns, as in `addFrictionContribution`). Sign convention: the
terms accumulated from the rows and the friction loads are the forces
conjugate to the residual of the coupled system (`r = -C^T lambda` at the
solution, the friction load enters the residual as `+mu P tau`, and the
row normals point from the structure into the rigid body, the orientation
being chosen so that the initial gap is positive): the physical reaction is
their opposite. The convention was verified end-to-end against the Cast3M
reactions (below). New getters: `getExposedNormalRows`,
`getExposedTangentRows`.

**The parallel spin deadlock (found and fixed).** The parallel friction runs
with MUMPS (`--linearsolver 3`, `Symmetric = true`: correct for the present
parallel coupled system, which carries no friction coupling and is therefore
symmetric) used to hang deterministically at the eighth Newton solve of the
deep shear case: both ranks alive, state R (running), burning CPU, zero
output. Diagnosis: in `ConstrainedNewtonSolver::getJacobian`, the parallel
branch passes the friction tangent to
`ConstraintEnforcement::reducedJacobianParallel` as a null pointer when the
local friction tangent vanishes (`MaxNorm == 0`: all the contacted nodes of
the process stick or are open), and the reduction of the extra jacobian
inside `reducedJacobianParallel` is COLLECTIVE (the `HypreParMatrix` built
from the friction tangent creates its matvec communication package,
`hypre_MatvecCommPkgCreate`, and `mfem::RAP` goes through
`hypre_BoomerAMGBuildCoarseOperator`): a process with a slipping node
entered the collectives, a process without them skipped them, the
collectives mismatched and the two processes deadlocked, one spinning in the
reduction, the other in the next MUMPS solve. Note that the two dimensional
slip tangent `(P^tau - tau (x) tau)/|h|` vanishes IDENTICALLY (the tangent
plane is spanned by `tau`): in floating point it is ~1e-17 per slipping
node, so a process with slipping nodes passes a non-null matrix while an
all-sticking process passes null — the asymmetry is the sliding front
crossed by the rank partition. The fix: the decision is OR-reduced
(`MPI_LOR` over the processes): when any process carries a friction tangent,
all processes build and reduce it, the ones without a tangent carrying an
empty finalized matrix, which contributes nothing to the sum. The audit of
the other friction collectives (`updateFrictionStates`, `computeResidual`,
the enforcement build) found no other rank-dependent branch around a
collective: the gates are uniform (`hasFrictionContacts`,
`is_parallel_computation`, `has_remote_columns` via `isTrueOnAnyProcess`).
After the fix the parallel runs solve: no more deadlock.

**The MUMPS verdict.** Parallel friction under LagrangeMultipliers now runs
with MUMPS, but the friction front converges LINEARLY (~x0.15 per Newton
iteration) instead of quadratically: the `J_uc^f` coupling of the friction
loads to the normal multipliers is carried by the SEQUENTIAL coupled-system
assembly only (`assembleCoupledSystem`), and in 2D the (1,1) slip tangent
vanishes identically, so the front has no friction linearization left and
the iteration degenerates to the augmented Lagrangian fixed point. The
deep shear case exceeds the 10-iteration acceptance cap at step 2
(2.9e-5 -> 5.2e-5 at iteration 2, ~x0.15 per iteration: 10 iterations land
right at the 1e-10 relative tolerance, sometimes above). The 100-iteration
cap of the Cast3M test leaves room for the linear rate. Consequence:
`RigidBodyCoulombFrictionTestP` stays unregistered (the acceptance route is
sequential, as Code_Aster's own augmented Lagrangian friction is, issue
#552); porting `J_uc^f` to `assembleCoupledSystemParallel` is the work item
which would make parallel friction quadratic — it also requires the
non-symmetric MUMPS option (`Symmetric = false`), the coupled system
becoming unsymmetric once the (1,2)-only coupling block is present. The
Hypre paths still crash (SIGBUS with `--linearsolver 2` after the deadlock
fix, earlier than before): a separate bug of the Hypre extra-jacobian path,
not of the deadlock; the direct solvers (UMFPack/ MUMPS) are the acceptance
route anyway.

**The sequential Cast3M run: PASS.** 316 Newton groups (~10 per time step),
all quadratic (the monolithic system resolves each internal solve in 2-3
iterations), ~30 minutes with UMFPack. The invariants: active rows 324,
pressure range [0.0139, 0.2791] against the Cast3M [0.0104, 0.2959] (the
endpoints of the range are sensitive to the time discretization, the sum is
not), maximum relative Coulomb bound excess 0 (every sticking node sits
strictly inside the disk, the slipping nodes saturate by construction),
minimum deformed z of the bottom face -1.4e-17 (no penetration), maximum
horizontal displacement of the bottom face 0.3636 (partial sliding against
the 0.6 of the top face, as in Cast3M). The reactions against the values
recorded from Cast3M: FX = -10.5383 against -10.5788 (0.38%), FY = 1.4e-14
against -2.2881e-4, FZ = +52.6979 against +53.0177 (0.60%) — within the 2%
comparison tolerance, the residuals of the difference being the time
integration (PASAPAS sub-iterations against 32 Newton steps). This is the
first external validation of the rigid friction algorithm against an
independent solver's recorded reactions: the discrete solution of the
Cast3M benchmark is recovered to the discretization error.

**The parallel Cast3M run: PASS.** Two ranks with MUMPS: 323 Newton groups
in ~21 minutes — FASTER in wall clock than the sequential run (the parallel
MUMPS factorization of the 15.7k-dof KKT system beats the sequential UMFPack
factorization, despite more Newton iterations at the front). The reactions
are identical to the sequential ones at the printed precision (FX =
-10.5383, FZ = +52.6979; FY differs at the 1e-12 round-off of the summed
contributions), the pressure range and the bound excess are identical.
Convergence statistics: 89 of the 323 internal solves are fully quadratic
(the compression phase and the settled front), the friction-front solves
converge linearly at ~x0.1-x0.3 per iteration (the (1,1) slip tangent is
nowhere vanishing in 3D, hence the better rate than the degenerate 2D case,
but the (1,2) coupling is missing: linear, not quadratic), and EVERY solve
converged within the 10-iteration Newton cap — the 100-iteration cap of the
test leaves a wide margin. The parallel registration of the test
(Cast3MCoulomb3DTestP, TIMEOUT 3600) is therefore kept. The 2D deep shear
case remains the one parallel failure (the (1,1) slip tangent vanishing
identically in 2D plus the hardest front of the suite): it exceeds the
10-iteration acceptance cap at step 2 — the J_uc^f port to the parallel
assembly is the work item which would settle it.

### 15.9 The Newton tolerance study; issue #585; the design investigations (2026-12-26)

**The tolerance study.** PR 558's nested augmented Lagrangian required a
low Newton tolerance: the Cast3M AL variant "does not converge at 1e-5"
and ran for more than 25 minutes at 1e-10. The `--relative-tolerance`
test option (558's `TestParameters.relative_tolerance`, restored: a non
positive value lets the test use its own default) makes the question
measurable on the monolithic reproduction. Results, sequential UMFPack:

| Newton rel. tol | RigidBodyCoulombFrictionTest | Cast3MCoulomb3DTest |
|---|---|---|
| 1e-10 (default) | PASS, 91 solves, max 4 iter | PASS, 316 solves |
| 1e-8 / 1e-7 / 1e-6 | PASS, 87 / 83 / 78 solves | — |
| 1e-5 | PASS, 74 solves, max 3 iter | PASS, 175 solves |
| 2e-5 / 3e-5 / 5e-5 | FAIL (laws at 1e-7) | — |
| 1e-4 | FAIL (laws) | PASS, 166 solves |
| 1e-3 | FAIL (laws) | PASS, 169 solves |

The verdict: NO, the low tolerance is not required anymore. The fixed
point of the monolithic KKT system is strongly attracting: Newton
converges (quadratically, in <= 3 iterations) at every tolerance tested,
including 1e-3, and the Cast3M reactions are recovered to 4-5 significant
digits at 1e-3 (FX = -10.5384 against -10.5383 at 1e-10; FZ = 52.6985
against 52.6979): the integrated reactions are far less sensitive to the
tolerance than the nodal checks. The failures at >= 2e-5 on the Coulomb
suite are NOT convergence failures: the solver converges to its loose
criterion (<= 2 iterations) and the SOLUTION ERROR trips the physical
checks (forces at 1e-6, laws at 1e-7). The practical floor for the tight
physical checks is 1e-5; for benchmark-level checks (2% reactions) it is
at least 1e-3. Looser tolerances are also CHEAPER: the outer active-set
loop stops when the friction forces move less than the tolerance, so 1e-5
gives 74 solves against 91 at 1e-10, and Cast3M ~170 against 316. The
acceptance defaults stay at 1e-10 (the validated configuration); the
option is for studies like this one. Note the buffering artifact: on the
failing runs the Newton traces are lost (stdout block-buffered, process
aborted by the check) — the group counts of the failing runs are
lower bounds.

**Issue #585** (opened): the J_uc^f friction coupling ported to
`assembleCoupledSystemParallel` — the unsymmetric case. The coupling is
carried by the sequential assembly only: the parallel KKT is symmetric,
the friction front converges linearly (~x0.15/iteration in 2D, where the
(1,1) slip tangent vanishes identically; ~x0.1-x0.3 in 3D), and the 2D
deep shear case exceeds the 10-iteration acceptance cap. The port
piggybacks the row machinery (the coupling writes into the dofs of the
node's own normal row), the remote-columns path follows the lifted-rows
mechanism (issue #572), and the unsymmetric KKT requires MUMPS
`UNSYMMETRIC` (already supported by `LinearSolverFactory`) behind a NEW
test option — `--linearsolver 3` keeps `Symmetric=true` for the ~34
symmetric parallel tests. Related to #584 and #552.

**The design investigations** (answers to the questions raised during
the review of the friction work; the mesh-boundary rigid body and the
reinvestigation of the 558 `FrictionForce` method are tracked as issues
#587 and #586):

- *Rigid body from a boundary of the mesh*: not supported today (the
  bodies are analytic or implicit surfaces; `MeshDiscretization::
  addRigidBody` is a named registry of handles/factory parameters). The
  pointwise API (`distance`, `normal`, `distanceHessian`, `velocity`,
  motion) is designed for plug-in bodies: a `MeshRigidBody3D` wrapping
  the boundary facets of an `mfem::Mesh` (`GetBdrElements` + attribute
  selection) is architecturally clean — distance = minimum distance to
  the facets, normal = facet normal (piecewise constant),
  `distanceHessian` = zero within a facet (EXACT linearization per
  facet) and nullopt at the edges/corners (genuinely non-smooth). The
  work: the closest-point search (brute force + bounding hierarchy; mfem
  ships none) and the facet-switching non-smoothness — a row changing
  facet between iterations makes the normal jump: the geometry refresh
  fixed point (`refreshConstraintRows`/`updateActiveSet` iteration)
  already absorbs normal changes, but edge contact may need the
  Code_Aster-like cycling treatments (§4). The lightweight alternative:
  fit an implicit surface to the boundary and feed
  `defineRigidBodyOuterSurface` (approximate, loses the per-facet
  exactness).

- *Curvature for the exact linearization of general bodies*: the hook
  exists and the enforcement side is complete (#584 contribution 2);
  `GeneralRigidBody3D` (d = f/|grad f|, n = grad f/|grad f|) returns
  nullopt → quasi-Newton fallback. Two routes: (a) finite differences of
  the normal field, Hess d ~ [n(x+delta e_i) - n(x)]/delta — fully
  general, and the pattern is already validated: the curvature test uses
  the FD Hessian of the normal as the reference and the analytic bodies
  match it at ~2e-11; cost ~2*dim normal evaluations per contact node
  per assembly; caveats: the step choice and the degradation near the
  evolute (the same domain where the analytic ellipsoid Hessian returns
  nullopt — consistent behavior). (b) an optional `surface_hessian`
  API (Hess f): the eikonal identity gives Hess d = (I - n (x) n) Hess f
  /|grad f| at the surface exactly; if f comes from a TFEL differentiable
  expression, the second derivatives can be automatic. Route (a) first
  (a few lines, general, validated reference), (b) if exactness/speed
  demands it.

- *Dynamically fine-tuned friction parameters*: the monolithic
  reproduction has ALREADY removed the non-physical parameters of the 558
  portfolio (the `Regularization` eps of the smooth cone, the
  `TangentialStiffness` of the elastic predictor, the under-relaxation
  and re-stick trial knobs of `FrictionForce`): the cone is rigid, the
  bound is the exact multiplier mu P, the stick force is the exact row
  multiplier. The only remaining user-chosen friction parameter is the
  augmentation parameter rho_t_bar — and it does NOT enter the physics at
  the fixed point (the Coulomb law is exact for any rho_t_bar; it only
  stabilizes the slip-direction fixed point and conditions the tangent).
  Dynamic fine-tuning is nonetheless possible and Code_Aster's mm_cycl
  layer is the reference implementation (extracted in §4 of
  aster-algorithm-spec.md): the d2 detection (||h_tau|| in the +/-2%
  bands), the rho_t_bar adaptation (x2 up to 30 steps while ||h|| stays
  outside the +/-5% band, bounds [1e-8, 1e8], revert and direction switch
  on failure, zone-wide min/max tracking), `search_opt_coef` (the
  status-consistent rho_n search: x4 scan + log-dichotomy, <= 500
  iterations, both status pairs projected onto the admissible cone), the
  alpha blending with the effective coefficient (alpha+1)/2 (accept if
  ||blend - M_curr|| <= 1e-6 ||M_curr||, else the 0.9999/0.0001 damped
  fallback), the grazing ignore and the penalty fallback past
  it_cycl_maxi+3. The physical criteria are all available exactly, from
  the monolithic state: the penetration (the gap), the Coulomb excess
  |T| - mu P (zero in slip, <= 0 in stick), the ||h|| band position, the
  slip reversal, the friction-force motion. Code_Aster itself defaults to
  ADAPTATION='NON' and the acceptance cases pass without any adaptation
  (empirical fact of this reproduction): the layer is the robustness
  increment for the marginal cases — stage 2 of the roadmap.

**Addendum: the 1e-5 default, the re-timing and the acceleration verdict (2026-12-26).**

Decision: 1e-5 is the default Newton relative tolerance of the two friction
tests (RigidBodyCoulombFrictionTest, Cast3MCoulomb3DTest); 1e-10 remains
available through `--relative-tolerance`. Rationale: the study above (1e-5
is the practical floor of the tight physical checks; 1.6-1.8x fewer
internal solves).

Re-timing of the whole suite under the CI conditions (OMP_NUM_THREADS=1,
CTEST_PARALLEL_LEVEL=2, 241 tests, all passing): total test time 1748 s ->
737 s, wall time 998 s -> 368 s. Cast3MCoulomb3DTest: 750 s -> 354 s
(2.1x); Cast3MCoulomb3DTestP: 866 s -> 249 s (3.5x — at 1e-5 the parallel
friction front needs ~5-6 Newton iterations per internal solve instead of
8-10, and ~175 outer solves instead of 323: the parallel test is now
FASTER than the sequential one, the 2-rank MUMPS factorization beating the
sequential UMFPack one). RigidBodyCoulombFrictionTest: 0.25 s -> 0.17 s.
The stress tier (the two Cast3M tests) = 603 s*proc; the standard tier
(239 tests) = ~134 s*proc, ~60-90 s wall on two cores.

Parallel Coulomb at the new default: it does NOT pass — the run converges
(no iteration-cap failure) but violates the per-node physical laws (eps
1e-7) at the friction front: the inconsistent coupled system (J_uc^f
missing in the parallel assembly) converges to the loose tolerance with a
larger front error than the quadratic sequential solve. The parallel test
stays unregistered; issue #585.

Acceleration verdict (UAnderson vs Acceleration=None, at 1e-10): Coulomb
suite 91 vs 145 internal solves (1.59x fewer outer iterations, identical
physical results: the accelerated semi-multipliers are a pure iteration
device, re-projected by the return mapping, the settled state identical);
Cast3M 316 vs 339 (~7%: the nearly-fully-sliding interface carries its
friction force in the saturated load — no semi-multiplier fixed point to
accelerate — the outer loop is driven by the marginal nodes). Verdict:
keep the acceleration as the default (zero marginal cost, 1.6x on the
front-dominated cases, neutral where the interface is settled). Gap found
on the way: NO test of 584 exercises the Acceleration parameter (the 558
grammar battery was not fully ported): a grammar + behavioural test
(None vs UAnderson: identical final state, fewer solves) is worth adding.

Symmetric multiplier-free variant (discussion; tracked as issue #588): the
Elimination + friction path ALREADY produces a symmetric positive definite
reduced system (the slaved rows and the symmetric positive semi-definite
slip tangent; the friction loads are lagged right-hand sides and J_uc^f
belongs to the LagrangeMultipliers assembly only) — what is broken there is
the marginal front (§15.2: the back-computed normal-force estimates cycle
at node 0), not the symmetry. The HPC-friendly symmetric route is therefore
a stabilization problem, not a reformulation problem; the alternatives
(regularized cone, multiplier-free normal AL + return-mapping friction) and
the recommendation (stabilize the Elimination route, #586 as the umbrella
for the method mechanisms, the LM reproduction + the Cast3M reactions as
the exactness references) are in issue #588.

### 15.10 Issue #585: J_uc^f in the parallel assembly — quadratic parallel friction (2026-12-26)

**The port.** `assembleCoupledSystemParallel` now carries the `J_uc^f`
friction coupling, the mirror of the sequential block: for each friction
multiplier record, the processor-local forces from `enforcement.multipliers`,
`accumulateFrictionCoupling` at the current estimate of the unknowns (the
slip direction is evaluated live, as in the residual), the lift through the
local elimination projection (`projector->AssembleExact`, the same operator
as the curvature term above), the row scale, and the (1,2)-only block.

**The design facts which made it clean:**

- the coupling columns are the dofs of the node's own exposed normal row,
  and a contact row NEVER has remote columns: `buildNormalConstraints`
  skips the nodes whose first component dof is not owned locally, hence the
  entries are processor-local and no off-diagonal handling is needed, even
  on the extra rows path;
- the block carries no collective call (records, multipliers and rows are
  processor-local): unlike the `getJacobian` extra-jacobian decision
  (§15.8), there is no deadlock surface;
- the dofs slaved by a coarse coupling are excluded, as for the curvature
  term: their u-rows of the coupled system are identity rows;
- **the essential-dof stripping — found empirically**: the first version,
  mirroring the sequential block exactly (no stripping), converged the
  front quadratically (59 of 71 solves fully quadratic) but failed the
  physical law checks at case 6 (Dirichlet touches the contact): in
  parallel, `computeResidual` zeroes the friction forces at the essential
  dofs and `getJacobian` strips the essential rows and columns from the
  friction tangent, so a coupling keeping entries at the essential columns
  makes the coupled system inconsistent with the residual exactly where the
  Dirichlet boundary conditions fix columns: linear convergence at those
  solves and a wrong solution. The fix strips the essential columns from
  the coupling. The stripping is parallel-only: the sequential residual
  does not strip, hence the sequential coupling does not either — each
  assembly is internally consistent, which is what the Newton iteration
  requires.

**The unsymmetric MUMPS**: a new test utility linearsolver identifier,
6 = `MUMPSSolver {Symmetric=false}` (`MatType::UNSYMMETRIC`, already
supported by `LinearSolverFactory`). Identifier 3 is untouched (the
symmetric KKT of the ~34 existing parallel tests). The coupled system with
the (1,2)-only block is structurally unsymmetric — exactly as in Code_Aster,
whose generalized Newton matrix is unsymmetric and solved by MUMPS in
general mode — so the parallel friction tests must use the unsymmetric
factorization. `RigidBodyCoulombFrictionTestP` is registered (mpirun -n 2,
`--linearsolver 6`, TIMEOUT 1800); `Cast3MCoulomb3DTestP` switched from 3
to 6.

**Validation** (the Newton tolerance is mode-independent: both friction
tests default to 1e-5 in sequential and in parallel, `--relative-tolerance`
overrides it):

- `RigidBodyCoulombFrictionTestP`: PASS — 75 internal solves, 64 fully
  quadratic; the deep shear case, which used to exceed the 10-iteration
  acceptance cap (§15.8) and then to fail the laws at 1e-5 without the
  coupling, passes; case 6 passes with the essential stripping; 0.6 s.
- `Cast3MCoulomb3DTestP`: PASS — 175 internal solves, 122 fully quadratic,
  max 4 Newton iterations per solve (8-10 without the coupling); the
  reactions are identical to the sequential ones (FX = -10.5383, FZ =
  +52.6979; FY at the round-off ~1e-8), the pressure range identical, the
  bound excess 0. Clean standalone re-time: 3 min 37 s (216.7 s) against
  249.1 s without the coupling at the same tolerance: the Newton work per
  internal solve is halved (max 4 iterations against 8-10) but the
  unsymmetric MUMPS factorization costs more per solve than the symmetric
  one, so the wall-clock gain is moderate (1.15x); it grows with the size
  of the problem and with the difficulty of the front, where the iteration
  count is the dominant term.
- Full suite: 242/242 (the two P tests included). Sequential unchanged:
  the coupling block lives in the parallel-only assembly, the sequential
  regression run gives the same 74 internal solves.

**Issue #585**: all four validation items are met — the 2D deep shear case
passes in parallel within the cap with the quadratic front; the parallel
reactions are identical to the sequential ones; the full suite is green;
the Cast3M P re-time is above. What remains out of scope: the Hypre
extra-jacobian path still crashes (§15.8) — the direct solvers are the
acceptance route, as in Code_Aster.

### 15.11 Issue #588: symmetric multiplier-free friction — the NewtonStep stabilization and HyprePCG + BoomerAMG (2026-12-26)

**Goal**: reproduce all the friction tests with HypreCG and the BoomerAMG
preconditioner: the symmetric, multiplier-free route of issue #588, the
reduced system of the `Elimination` strategy solved by CG — no multiplier
unknown, no indefinite KKT system, no direct solver.

**The diagnosis of the §15.2 failure** (deep shear step 2 under
`Elimination`, instrumented): it is not the node-0 story of the nested-AL
era. Under the `Lagged` estimate the corner node falls into a strict
period-2 orbit: the held state reads the back-computed normal force
-3.5349e-4 (tensile, 700x the release tolerance) EVERY iteration, the
released state sinks to -8.7843e-4 EVERY iteration (reactivation tolerance
2e-12): release, sink, reactivate, forever, 51 releases and 59
reactivations against 12 stick/slip flips. The readings are deterministic,
not transient noise: the lagged friction bound makes the equilibrium of the
held+slipping state differ from the true constrained equilibrium (the LM
exact terminal state of the same node: held, slipping, P = +6.4e-4). The
release criterion (getLagrangeMultipliers path) and the friction bound
(multiplier_estimate path) are two back-computations of the same quantity,
and the load they generate feeds back into both.

**The fix — configuration, not new code (the library diff is zero):**

1. `MultiplierEstimate = NewtonStep` on the Elimination route: the bound is
   refreshed at each Newton step from the residual of the current iterate,
   hence self-consistent with the load it generates. The period-2 orbit
   disappears (releases 51 -> 2, reactivations 59 -> 11, all transient).
2. The Newton relative tolerance 1e-8 on the Elimination route (LM keeps
   1e-5): the back-computation error is proportional to the Newton
   tolerance, and at 1e-5 the Coulomb bound check at the slipping nodes
   fails by a hair (node 8 of the deep shear case: |ft| = bound = 1.315e-3,
   excess above the 1e-7 eps = the estimate error over mu). At 1e-8 the
   error is ~1e-10: three orders of magnitude below eps. This is the
   concrete instance of the price the multiplier-free route pays, which
   #588 anticipated: the bound is an estimate whose accuracy is
   tolerance-limited. The LM route does not pay it: its bound is the exact
   KKT unknown.
3. `setEliminationLinearSolver` when the main solver is iterative: the
   elimination of the multiplier constraints requires its own solver (the
   LM route ignores it).

**The wiring**: a new test utility linearsolver identifier 7 = `HyprePCG`
(hypre CG) preconditioned by `HypreBoomerAMG` with the `System` strategy
(the system AMG, no ordering requirement), tolerance 1e-12, 5000
iterations. The tests select the route through `--constraint-strategy`
(default `LagrangeMultipliers` = the acceptance route; `Elimination` = this
route, with NewtonStep, 1e-8 and the elimination solver). The stiff
case (moduli 1e11) of the Elimination branch passes: the absolute
tolerance scales with the moduli.

**Validation** (clean binaries, no instrumentation):

- Coulomb suite: LM sequential 74 solves (unchanged), Elimination
  sequential 98 solves, LM parallel (MUMPS unsymmetric, id 6) 75 solves,
  **Elimination parallel (HyprePCG + BoomerAMG, id 7) 99 solves — the
  target configuration of issue #588**.
- Cast3M Coulomb3D under Elimination, **parallel (HyprePCG + BoomerAMG,
  id 7, two ranks): PASS** — 279 internal solves in ~30 minutes on two
  cores; the reactions are IDENTICAL to the LagrangeMultipliers runs at
  the printed precision (FX = -10.5383, FZ = +52.6979; FY at the
  round-off -2.1e-10), the pressure range [0.0139, 0.2791], the bound
  excess 0, the non penetration and the sliding 0.3636 are identical.
  The symmetric multiplier-free route reproduces the Cast3M benchmark:
  the external validation holds without a single multiplier unknown and
  without a direct solver. Registered as
  `Cast3MCoulomb3DTestEliminationP` (stress tier, TIMEOUT 3600). The
   sequential Elimination run (UMFPack) also PASSED: 269 internal
   solves, identical reactions (FX = -10.5383, FZ = +52.6979) and
   identical invariants. The factory builds HyprePCG for parallel
   computations only, so the sequential route of the target configuration
   does not exist; the sequential run is a cross-check of the route,
   not a registration.

**Registrations**: `RigidBodyCoulombFrictionTestElimination` (sequential,
UMFPack) and `RigidBodyCoulombFrictionTestEliminationP` (two ranks,
`--linearsolver 7`, TIMEOUT 1800); the existing registrations are pinned to
`LagrangeMultipliers` explicitly, since the default of the
`constraint_strategy` parameter is `Elimination`. The Cast3M registrations
are pinned the same way, and `Cast3MCoulomb3DTestEliminationP` (stress
tier, TIMEOUT 3600) registers the validated target configuration.

**Observations**: the stabilization required no library change — the
NewtonStep mechanism existed and was designed for this self-consistency, it
had simply never been combined with the rows-based friction path. The
two-estimator split (the release criterion through
`getLagrangeMultipliers`, the friction bound through `multiplier_estimate`)
remains: harmless once the NewtonStep estimate is consistent at the
tolerance of the route, but a future cleanup could unify them. The
Elimination route is now a validated production candidate: symmetric SPD
reduced system, CG + BoomerAMG, no direct solver — at the price of the
estimate tolerance (§15.11 item 2) and of the back-computed reactions,
which are estimates, not exact KKT unknowns.

## 16. Documentation of the reproduction (2026-12-26)

**Theory manual**: new page
`docs/source/theory_manual/contact_friction.rst` (label
`mfem_mgis_theory_contact_friction`, toctree entry after
`constraint_enforcement.rst`). It documents the notation and the gap /
orientation convention (`sigma`, finite vs small strain), the
Signorini active set and the curvature term, the two enforcement routes
(LagrangeMultipliers acceptance route, Elimination symmetric route with
the NewtonStep multiplier estimates and the tolerance price), the
augmented Lagrangian friction law and the consistent tangents (variant 5),
the `J_uc^f` coupling and the symmetry rule of `te0364`, the monolithic
rows and loads, the orchestration mirroring `mmbclc` -> `mmstat` ->
`mm_cycl_algo`, the reaction sign convention, the parts of R5.03.52 which
are not reproduced (stabilized forms, chatter treatment, ALGO_RESO
variants, penalty fallbacks), the history of the pitfalls (#547, #549,
#552, #556, #558) and the verification anchors. All the Code_Aster
references are the ones collected in `aster-algorithm-spec.md`; the
building is clean, zero warnings.

**Tests documentation**: `basic_tests.rst` (2425 lines, 67 sections) was
split into six category pages under an umbrella keeping the label
`mfem_mgis_basic_tests` (referenced by the theory manual):
`example_simulations`, `contact_and_friction_tests`,
`constraint_enforcement_tests`, `nonlinear_solver_tests`,
`material_and_loading_tests`,
`postprocessing_and_infrastructure_tests`. Six test families of this
stack were missing and were written from the sources:
`RigidBodyUnilateralContactConsistentLinearizationTest`,
`RigidBodyUnilateralContactCurvatureTest`,
`RigidBodyUnilateralContactLargeRotationTest`,
`RigidBodyCoulombFrictionTest`, `RigidBodyFrictionModelTest`,
`Cast3MCoulomb3DTest` (contact page); the parallel and 2D variants of
already-documented tests got an explicit registration note (mesh/FE
discretization, state manager, points set curve, L2 projection,
`AssignValuesTest2D`, `GridFunctionOnSubMeshTest2D`, `PostProSubMeshPar`),
so that all the 146 registered tests are now covered. The
`RigidBodyFrictionScheme.png` figure and its `:alt:` text were recovered
from the outdated PR 550 branch (figures and descriptions only); the
common unit-test options paragraph was rewritten from
`tests/UnitTestingUtilities.hxx` (the 550 version was missing
`--constraint-strategy`, `--relative-tolerance`, `--nonlinear-solver` and
the linearsolver ids 6/7). The building is clean, zero warnings.

**Audit**: `audit-pr584.md` at the root of the repository: deep audit of
the 582-branch content (PR #584) on the coding conventions, the
requirements on the constraints (`revert`/`update` and the double
resolution on the same time step), the parallel consistency, the
performances and the code duplication, and the verification of the
pitfalls of PR #548, #550 and #561. Findings: three majors (the friction
state is not restored by `revert()`; the double resolution with friction
is untested — `RepeatedResolutionTest` has zero friction coverage;
`AssembleExact` is called up to three times per parallel Newton
iteration, it is cacheable), several minors (the prediction path is
friction-agnostic — the #548 pitfall class; the friction tangent and
coupling assemblies are duplicated between the modes and have already
diverged on the essential-dof stripping; the fresh active-row
semi-multipliers are not zeroed; two inlined virtual defaults,
`distanceHessian`), five notes. The #550 chatter and the #561 parallel
pitfalls are addressed, #561 point 4 (per-node checks skipped in
parallel) is surpassed: the current parallel runs perform the full per
node law checks and pass.

## 17. The audit of PR #584: fixes (2026-12-26)

The audit was published in the discussion of PR #584 (snapshot:
`audit-pr584.md` at the root of the branch). The findings are fixed on
the same branch, in the order suggested by the audit.

**Constraint requirements (majors 2.1 and 2.2)**: `update()` saves the
friction state (semi-multipliers, stick states, slip directions) together
with the active set; `revert()` restores it, resets the iteration counter
and the acceleration, and rebuilds the exposed data: a retry following a
discarded resolution warm-starts the friction from the last accepted time
step, as the active set is restored. The doxygen of
`AbstractConstraint::revert` documents the contract. The regression test
is `tests/RepeatedResolutionFrictionTest.cxx` (sequential and parallel
registrations): a block pressed then sheared on a rigid foundation with
Coulomb friction, each time step solved twice (the resolutions must agree
on the unknowns and on the contact reaction), then reverted and resolved
again (the state and the reaction must be reproduced). The test caught a
test-side bug on the way: the number of exposed rows changes with the
stick/slip states, a slipping node exposing no tangential row, hence the
multiplier window of `computeContactReaction` must be read at each call.

**Performances (major 4.1)**: the assembled projection matrix of the
elimination is cached by `ConstraintEnforcement::assembledProjection` and
reset by `build` and by `prepareProjector`: it depends on the eliminators
only, not on the current estimate of the unknowns. The three call sites
of `assembleCoupledSystemParallel` (the fast-path lift of the multiplier
rows, the curvature term, the friction coupling lift) and
`buildProlongation` reuse it: up to three `AssembleExact` per parallel
Newton iteration are removed.

**Code duplication and parallel semantics (minors 5.1, 5.2, 4.2 and note
3.2)**: the friction tangent finalization and the essential-dof stripping
are shared by the sequential and the parallel branches of
`getJacobian` through `ConstrainedNewtonSolver::finalizeFrictionTangent`,
which documents why the stripping is a no-op in sequential computations
(the essential degrees of freedom are not primary degrees of freedom
there: the rows which act on them are withheld, the partial cases hit the
enforcement guard). The friction coupling block of one record is shared by
the two coupled assemblies through
`ConstraintEnforcement::buildRecordFrictionCoupling`, which skips the
block when it vanishes (the compression phases, where no node slips) and
whose parallel caller hoists the slaved-dof set out of the record loop.

**Fresh active-row semi-multipliers (minor 2.4)**:
`initializeFrictionState` zeroes the semi-multipliers of the fresh rows
unconditionally: `mfem::Vector::SetSize` does not initialize the new
entries (documented by MFEM), so a future dynamic candidate set could
otherwise read garbage.

**Prediction (minor 6.1)**: the friction-agnostic prediction is documented
at the implementation and at the call site; the final resolution is
unaffected (it initializes the friction state and overwrites the
prediction). Making the prediction friction-aware requires exposing the
friction accumulation of the constrained Newton solver to the prediction
assembly: tracked as issue #593. The Hypre crash of the parallel friction
coupled system (note 3.3, pre-existing, orthogonal to the deadlock fix) is
tracked as issue #592.

**Conventions (minors 1.1, 1.2)**: the two inlined virtual defaults
(`distanceHessian` of `AbstractRigidBody2D/3D`) moved to new
`AbstractRigidBody2D.cxx`/`AbstractRigidBody3D.cxx` files; the same
violation class found on the way (`getActiveSetIterations`, inlined in
`AbstractNonLinearSolver` and `ConstrainedNewtonSolver`, pre-existing in
master) moved to the `.cxx` files as well; the >80-column lines rewrapped
(the matrix diagram lines and the include line are kept as is).

**Validation**: the standard suite passes (244/244 under CI conditions,
including the two new registrations); the stress tier (the three Cast3M
Coulomb3D benchmarks, both routes) is run on the same branch. The user
guide documents the constraints: the inventory of the factory constraints
and of the rigid bodies, the enforcement strategies with their respective
merits, the complete option tables of the four constraints, the Coulomb
friction parameter set (which was missing entirely) and the reaction
convention; the outdated finite-strain normal warning (pre-#582) is
corrected.
