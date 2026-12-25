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
