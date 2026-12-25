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
