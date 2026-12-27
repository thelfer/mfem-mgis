# Investigation: issue #586 — the FrictionForce method beyond the ad hoc parameters

> Investigation note for GitHub issue **#586** (*Reinvestigate the 558
> FrictionForce method on the monolithic row architecture*), on branch
> `586-frictionforce-beyond-ad-hoc-parameters`, based on
> `582-mechanics-consistent-linearization-contact-constraint`.
>
> **Goal of the investigation**: find the way to overcome the dependency of
> the FrictionForce method on non-physical ad hoc parameters — the review
> verdict which triggered the reinvestigation (issue #586, background item
> 1). The deliverable of question 1 of the issue is the mapping of the 558
> mechanisms onto their counterparts of the monolithic architecture; this
> note is that mapping, plus the diagnosis of *why* the ad hoc parameters
> existed and *what removes them*.

## 1. Verdict

The non-physical parameters of the 558 FrictionForce method are not a
property of the force-as-load carrier: they are the stabilizers of its
**lag-only update law**. Every one of them damps, probes or iterates a
fixed point that the lagged force never settles at the marginal nodes (the
shear front, the first-contact step where the normal force and the slip
vanish together). The way out is the one the maintainer verdict on issue
#594 states: *FrictionForce must mean projected, accelerated force update,
not lagged force*.

The monolithic architecture of this branch already carries that update
law — the augmented Lagrangian dual update

```
h = Lambda + rho_t_bar s,      Lambda <- Proj_{B(0,1)}(h)
```

with the fixed-point acceleration applied to the semi-multipliers *before*
the projection (the accelerated iterates are affine combinations which may
leave the Coulomb ball and are re-projected by the return mapping of the
next update — the "accelerate, then project" structure of the
Crossed-Secant paper). Under this law the state of each node is read from
the dual iterate itself, self-consistent at the iteration level, and the
non-physical parameter set is **empty by construction**: the only parameter
of the friction law is the augmentation parameter `rho_t_bar`, which does
not enter the physics at the fixed point (Coulomb's law is exact for any
`rho_t_bar > 0`; it is a convergence knob, and the Crossed-Secant
acceleration renders the convergence parameter-unbounded).

The mapping of section 3 shows that the monolithic path **subsumes every
mechanism** of the 558 FrictionForce method: nothing of the lagged method
survives as an algorithm; what survives is its carrier (the saturated
friction force as an external load for the slipping nodes), with the update
law replaced. Section 9 records the scope decision drawn from this:
FrictionForce is not revived as an alternative `Method` of the `Coulomb`
model — the name survives only as the force-as-load carrier of the splitting
route of issue #594.

## 2. What the 558 FrictionForce method was, and why it needed ad hoc parameters

Source: branch `origin/558-accelerate-convergence-of-augmented-lagrangian-
friction`, commit range `97b12142bf` (method) .. `e83af3064f` (tip);
`RigidBodyUnilateralContact::updateFrictionState` (the lagged force and the
direction), `::addFrictionContribution` (the force as a lagged external
load, no tangent), `::prepareFrictionTrial` / `::resolveFrictionTrial` (the
re-stick trial machinery).

### 2.1 The mechanism

- **stick**: the tangential rows lock the tangential displacement of the
  contacted nodes; the reaction of these rows is the friction traction;
- **stick to slip**: the norm of the tangential reaction (the multiplier of
  the tangential rows of the last internal solve) exceeds the Coulomb bound
  `mu * lambda_N`, `lambda_N` the normal multiplier of the same solve; the
  tangential rows are removed and the node enters the slip regime;
- **slip**: the saturated traction `mu * lambda_N` antiparallel to the slip
  direction is applied as a nodal force, **lagged across the internal
  solves** (constant load, no tangent); the active-set loop iterates while
  the force moves, within `force_tolerance = 1e-6` (relative);
- **direction**: the slip direction follows the slip increment over the time
  step (measured with respect to the predictor state), updated by an
  **under-relaxed blend** toward the increment direction,
  `direction_relaxation = 0.5`;
- **re-stick**: a slipping node whose slip increment vanishes
  (`rest_tolerance = 1e-6`) is probed by an **elastic predictor trial**: a
  dedicated solve with its tangential rows re-exposed, locked at the
  reference state; if the tie reaction of the trial falls within the Coulomb
  bound, the node sticks again.

  Code-state note: issue #586 and the inventory attribute this trial to the
  FrictionForce record (it is the re-stick answer of the lagged portfolio).
  In the final state of the 558 branch the trial machinery
  (`prepareFrictionTrial` / `resolveFrictionTrial`, run by
  `ConstrainedNewtonSolver::runElasticPredictorTrial` before the active-set
  loop) is implemented for `SemiSmoothNewton` with the `Eliminated`
  treatment and for the refinement phase of `PrimalDualActiveSet`, while
  the FrictionForce transition itself is irreversible within a time step —
  the time-step-boundary re-stick variant was tried and reverted
  (`682bd44cbb`, `6c55683fc0`), the bound test and the re-stick rule
  disagreeing on the same nodes. The mapping of section 3 retires the
  mechanism whichever side of the portfolio carries it: the degeneracy of
  the branch decision at the kinetic fixed point is removed by the update
  law, not by the probe.

### 2.2 The non-physical parameter set

| Parameter | Value | Role | Physical meaning |
|---|---|---|---|
| `direction_relaxation` | 0.5 | under-relaxed blend of the slip direction | none |
| `rest_tolerance` | 1e-6 | rest criterion gating the re-stick probe | none |
| `force_tolerance` | 1e-6 | fixed-point tolerance on the lagged force | none |
| `slip_increment_tolerance` | 1e-12 | degenerate-increment guard on the direction | none |
| the trial itself | — | dedicated probe solve per probed node | none |

None of these is a physical quantity of the problem (no regularization
`eps`, no tangential stiffness — contrast the `Regularized` and
`PrimalDualActiveSet` methods); they are numerical tuning of a fixed point
which the lagged force does not settle. This is the review verdict which
triggered the reinvestigation.

### 2.3 Why each parameter exists — the diagnosis of the lag-only law

The common root cause is the one recorded in the history of the
reproduction (theory manual, *History of the pitfalls*): **at the marginal
nodes the equilibrium of the held+slipping state built on the lagged force
differs from the true constrained equilibrium**, and the lag-only update
has no mechanism to self-correct it. Each parameter is a local patch of
that mechanism:

- the **direction blend** damps the period-2 orbit of the raw slip-increment
  direction (damping factor `|1 - 2 theta| < 1`): the raw increment mixes
  the physical slip with the transient of the solver itself, the direction
  flips from one active-set iteration to the next, and the friction force
  oscillates around the predictor state (commit `c20b9e044d`);
- the **re-stick trial** exists because the branch test is *degenerate on
  the mixed-state solve*: at the kinetic fixed point the elastic force
  balances the saturated friction force exactly, hence the tie reaction
  sits exactly at the friction bound and the stick/slip branch cannot be
  decided from that solve (commit `c0dfc5581e`); a dedicated probe solve is
  required, gated by the rest criterion (`b1537c5301`), and the probe answer
  itself sits at the bound for the marginal nodes — the rate consistency of
  the marginal re-stick decisions was left as the remaining work of issue
  #551;
- the **force tolerance** iterates the lagged force to a fixed point which,
  at the marginal front, is a limit cycle rather than a point: the 3D
  Coulomb3D benchmark settles into a **period-2 oscillation** failing at the
  first-contact step where the normal force and the slip vanish together
  (issues #549/#552), and the shear-phase stick/slip front was *not
  resolved at all*: "the internal Newton locks into a period-2 which is
  robust to every penalty and tangent lever tested" (commit `02a8d9da5d`,
  full map in issue #552).

The parameters therefore do not cure the disease; they only make the
symptoms rarer. That is why the record on 558 is: best of the rigid-method
portfolio (Cast3M Coulomb3D within 0.4%, SSNV128A, 192 + 288 cases against
the independent solver), yet disqualified by its parameter set and by the
two documented period-2 regimes.

## 3. Subsumption audit (issue #586, question 1): the mapping

Each mechanism of the 558 FrictionForce method, mapped onto its counterpart
of this branch (references are to the current tree unless stated).

| 558 FrictionForce mechanism | Counterpart on this branch | Status |
|---|---|---|
| stick by tangential rows | the monolithic tangential stick rows `t_k . u = t_k . u_ref`, the friction force is the tangential constraint force, not a load (stage 1b, commit `ed03956929`; `RigidBodyUnilateralContact::rebuildExposedData`, theory manual *Monolithic friction: rows and loads*) | **subsumed, exact**: the status is read from the tangential multipliers of the coupled system, `Lambda = T / (mu P)`, not lagged |
| slip = lagged saturated traction `mu * lambda_N` (estimate of the previous solve) | the saturated load `mu P tau` with the **exact** KKT multiplier `P` of the exposed normal row (LagrangeMultipliers route) or the NewtonStep back-computed estimate refreshed at each Newton step (Elimination route), `RigidBodyUnilateralContact::addFrictionContribution` | **subsumed**: the lag of the bound is removed by the exact multiplier; the load-dependence of the bound on the multiplier is linearized by the coupling `J_uc^f` (`accumulateFrictionCoupling`, stage 3, commit `1dc9c0cfd4`), which the lagged method had no equivalent of |
| under-relaxed direction blend (`direction_relaxation = 0.5`) | the **live** slip direction `tau = h / |h|`, `h = Lambda + rho_t_bar s`, evaluated at the current estimate of the unknowns (the production mode of R5.03.52, eq-133/207; stage 2a, commit `18d1c1e7ac`), with its consistent **positive semi-definite slip tangent** `mu P rho_t_bar (P^tau - tau (x) tau) / |h|` (eq-410/411) | **subsumed**: the direction is no longer a fixed-point variable iterated to a settlement; it is a smooth function of the dual iterate and of the slip, and the slip tangent gives the Newton iteration its quadratic convergence inside the slip branch — this is what settles the marginal fronts instead of damping them |
| re-stick by elastic predictor trial (dedicated probe solve, rest criterion) | the projection update `Lambda <- Proj_{B(0,1)}(h)`: the stick/slip state is decided at the active-set iteration by `|h| <= 1` read on the dual iterate (`updateFrictionState`), the statuses frozen during the internal solve | **subsumed**: the degeneracy that forced the probe (the tie reaction sitting exactly at the bound on the mixed-state solve) is removed by the augmentation term: `h - s = Lambda` and the branch test on `h` is regular; the dual iterate carries the state self-consistently, no probe solve, no rest criterion |
| lagged-force fixed point (`force_tolerance = 1e-6`) | the augmented Lagrangian dual update `Lambda <- Proj(h)` with the outer Uzawa iteration on `UzawaTolerance` (1e-9) and the fixed-point acceleration of the semi-multiplier sequence (`Acceleration` parameter, UAnderson by default, `CrossSecant` among the 11 registered algorithms) | **subsumed**: the iterated quantity is the dual iterate, not the force; the acceleration is a pure iteration device, the accelerated semi-multipliers being re-projected by the return mapping of the next update |
| shared-node handling (nodes shared with a boundary element of another attribute slip) | the essential-dof withholding of `RigidBodyUnilateralContact::notifyEssentialContactDofs` / `rebuildExposedData` | **kept as is** (the constraint machinery, method-independent) |
| degenerate-increment guard (`slip_increment_tolerance = 1e-12`) | none needed: the direction is live, the degenerate set `h = 0` is measure-zero and skipped for that evaluation (`addFrictionContribution`) | **retired** |

The mapping is total: every mechanism of the 558 method has its counterpart
in the monolithic path, and the non-physical parameter set is empty on the
counterpart side. What the monolithic path adds on top of the 558 mechanism
set is exactly what removes the parameters: the exact bound (no lagged
estimate), the live direction with the consistent slip tangent (no
direction variable to damp), the projection update (no state to probe), the
coupling `J_uc^f` (no bound/load inconsistency at the front).

## 4. The way out: projected, accelerated force update

### 4.1 The update law

The carrier of the 558 method — the saturated friction force as an external
load — is kept. Its update law is replaced by the genuine dual update of
the augmented Lagrangian friction law, which the library already
implements in `RigidBodyUnilateralContact::updateFrictionState`:

1. the augmented semi-multiplier `h = Lambda + rho_t_bar s` is assembled
   from the dual iterate `Lambda` (read from the tangential multipliers of
   the coupled system in stick, stored in slip) and the slip `s` of the
   solution of the last internal solve;
2. the state is decided on `h`: the node sticks when `|h| <= 1`, slips
   otherwise; a flip rebuilds the exposed data (the tangential rows of the
   node);
3. the dual iterate is updated by the projection `Lambda <- Proj(h)`;
4. the sequence of dual iterates is accelerated *before* the projection:
   the accelerated iterate is an affine combination which may leave the
   Coulomb ball and is re-projected by the return mapping of the next
   update — the accelerate-then-project structure of Koliesnikova &
   Ramière (CAMWA 223, 2026, 165-190), the library carrying the method as
   `CrossSecantAcceleration` (the vector secant of Ramière & Helfer 2015,
   also known as dynamic Aitken relaxation), one of the 11 algorithms of
   the acceleration factory;
5. the friction force seen by the solver is read from the dual state: the
   saturated load `mu P tau` of the slipping nodes, the tangential
   constraint force of the sticking nodes.

(The grammar exposes the acceleration as the `Acceleration` key of the
`Coulomb` model, UAnderson by default, `None` disabling it; the trigger,
the period and the degeneracy scale are the `AccelerationTrigger`,
`AccelerationPeriod` and `AccelerationEpsilon` keys.)

### 4.2 Why this removes each ad hoc parameter

- **the direction blend** dies because the direction stops being an
  iterate: `tau = h/|h|` is a function of the dual iterate and of the slip
  at the current estimate, differentiated by the Newton iteration through
  the slip tangent. The period-2 it damped was the orbit of the *direction
  as a fixed-point variable*; with the live direction the only iteration
  left is the dual one, and its fixed point is the Coulomb solution;
- **the re-stick trial** dies because the state is read from the dual
  iterate: `|h| <= 1` is a regular test on `h = Lambda + rho_t_bar s`, and
  the projection update carries the node across the front without a
  dedicated probe solve. The rate-independence defect of the trial (issue
  #551, the marginal re-stick decisions at the bound) has no counterpart:
  the stick/slip partition at the fixed point is the Coulomb partition;
- **the lagged-force tolerance** dies because the iterated quantity is no
  longer the force: the outer iteration is on the dual iterate, monitored
  by `UzawaTolerance`, and the force is a read-out of the state. The
  convergence is geometric away from the front and is carried by the
  acceleration at the front;
- **the parameter range** dies because the fixed point is exact for any
  `rho_t_bar > 0` (the augmentation parameter sets the rate of the
  iteration, not the solution — the standard augmented Lagrangian property,
  exact for the Coulomb law by the projection) and the Crossed-Secant
  acceleration is parameter-unbounded beyond the classical Uzawa bounds
  (the contribution of the paper). The remaining parameters are iteration
  devices: `AccelerationTrigger`, `AccelerationPeriod`,
  `AccelerationEpsilon`, `UzawaTolerance` — convergence knobs of the outer
  loop, not physics, and none of them enters the force law.

### 4.3 What this does not remove

The honest residual of the investigation: the parameter-unboundedness of
the Crossed-Secant acceleration is proven for the *frictionless* Uzawa
splitting (the paper's scope; friction and nonlinear materials are left as
future work by the authors). On the friction side the claim rests on the
empirical record of this branch (section 5) and on the structure of the
update law (the projection is a contraction onto the admissible set; the
acceleration acts on the smooth operator before it). The augmentation
parameter remains a *convergence* knob whose optimal value depends on the
contact compliance — the adaptive-penalty compliance sampling of 558
(inventory section 2.2) is the documented way to free it, and the
interaction with the adaptive layer is question 4 of the issue (section 7).

## 5. Failure-mode revalidation (issue #586, question 2)

### 5.1 The documented failures on the monolithic path

- **the 3D period-2 at the first-contact step** (the lagged force settling
  into an orbit where the normal force and the slip vanish together): dead,
  by construction — the bound is the exact KKT multiplier of the normal row
  under LagrangeMultipliers, there is no lagged estimate to orbit; the
  Cast3M Coulomb3D backport (`Cast3MCoulomb3DTest`, +P) recovers the
  reactions recorded from Cast3M within 0.4-0.6%, identically in the four
  configurations (LM and Elimination routes, sequential and parallel);
- **the shear-phase stick/slip front** ("robust to every penalty and
  tangent lever tested" on 558): settled by the live direction with the
  consistent slip tangent and the coupling `J_uc^f` (stage 2a/3): the deep
  shear load case of `RigidBodyCoulombFrictionTest` — sitting exactly at
  the Coulomb saturation bound, the case which used to cycle the contact
  active set — is resolved, 2 to 4 Newton iterations per internal solve at
  the front;
- **the indeterminate bound test**: the bound test is `|h| <= 1` on the
  augmented semi-multiplier, a regular test at the front (section 4.2);
  the statuses are frozen during the internal solve and decided at the
  active-set iterations, as in the reference algorithm.

### 5.2 Empirical state on this branch (verified 2026-12-27)

The friction suite of this branch, rebuilt and run on
`586-frictionforce-beyond-ad-hoc-parameters` (based on 582):

| Test | Route | Result |
|---|---|---|
| `RigidBodyFrictionModelTest` | grammar | PASSED |
| `RigidBodyCoulombFrictionTest` | LagrangeMultipliers | PASSED |
| `RigidBodyCoulombFrictionTestElimination` | Elimination | PASSED |
| `RepeatedResolutionFrictionTest` (+P) | LM | PASSED |

### 5.3 What remains to be validated: the 558 relational battery

The relational battery of the 558 `RigidBodyFrictionTest` (five lagged
rigid methods; entirely reference-free) is directly portable and is the
remaining empirical work of question 2:

- the interface slip is at most 0.5x the frictionless slip (the friction
  engages);
- the mu-inversion slip ratio is in [1.2, 4.0] (the bound is set by the
  normal multiplier: halving mu doubles the slip in stick);
- the saturation slope (slip increment over drive increment) is in
  [0.7, 1.3] (the force saturates at the bound in slip);
- the tie-slip agreement is 1e-8 (the prescribed-slip tie reproduces the
  frictional slip);
- the exact Coulomb-bound excess is <= 1e-10 (the solution sits exactly at
  the bound in slip).

Run against the monolithic path under LagrangeMultipliers and Elimination
alike, it is the reference-free check that the parameter-free update law
reproduces the *relations* the lagged method was validated on. The
hard-coded code_aster `SSNV128A` reference (5 bottom nodes, code_aster's
own 5% tolerance) is the external companion on the friction side of the
Cast3M backport.

## 6. Value as an alternative path under Elimination (question 3)

On 558, FrictionForce was the method which worked under Elimination
(Cast3M within 0.4%, SSNV128A), and the reinvestigation asks whether the
558 mechanisms (re-stick trial, direction blend) can stabilize the
Elimination + friction path of this branch, or whether Elimination +
friction must remain documented legacy.

The answer of the monolithic path: **neither**. The Elimination route does
not need the 558 mechanisms, and it does not inherit their disease, because
the two documented Elimination artifacts are cured by the architecture
rather than by a probe:

- the node-0 membership cycle at the deep-shear step 2 (the marginal-node
  artifact of the lagged multiplier estimate, §15.2 of the reproduction
  worklog, removed from the repository but recorded in the commit history):
  the lagged refresh cadence of the Elimination estimate was **removed** —
  the estimate is back-computed from the residual
  at each Newton step (the NewtonStep method,
  `ConstrainedNewtonSolver::backComputeMultipliers` at each step), hence
  self-consistent with the load it generates; the theory manual records the
  period-2 orbit of the lagged cadence as the reason;
- the accuracy of the estimate is proportional to the Newton tolerance:
  the route requires the tighter 1e-8 tolerance (documented), the price of
  the multiplier-free symmetric route.

`RigidBodyCoulombFrictionTestElimination` (+P, HyprePCG + BoomerAMG) is
green on this branch (section 5.2), and the sequential Cast3M Elimination
cross-check of the reproduction passed with identical reactions (269
solves, §15.11 of the worklog history). The 558 re-stick trial and
direction blend have no role to play here: they are not ported, and the
portfolio question 5 answers accordingly (section 8).

## 7. Interaction with the adaptive layer (question 4)

Wherever a lagged path survives — the splitting route of issue #594 is the
case in point, its primal solve carrying the forces as explicit loads
refreshed between solves — its knobs become candidates for **dynamic
fine-tuning on physical criteria**, instead of user-chosen non-physical
values. The criteria are already instrumented by the friction machinery:

- the penetration of the candidate rows (the gap error of the geometry
  iteration);
- the exact Coulomb excess `|T| - mu P` (the bound diagnostic, commit
  `994cb585fd`);
- the `||h||` stick/slip bands (the reference algorithm's chatter
  detections: grazing contact, stick/slip band, slip reversal — spec
  section 4, the `mm_cycl` layer of Code_Aster);
- the slip reversal (the direction of the slip increment against the
  accumulated slip).

The reproduction deliberately does not reproduce the Code_Aster treatments
(theory manual, *What is not reproduced*: status freezing, matrix blending,
the adaptation of `rho_t_bar` by factors of two within a band): the
acceptance cases pass without any adaptation, and the layer is the
robustness increment for the marginal cases. On the parameter-free update
law of section 4, such an adaptation would tune `rho_t_bar` (a pure
convergence knob) from the physical criteria above — which is legitimate —
instead of tuning the update law itself, which is what the 558 ad hoc
parameters did.

## 8. Scope decision for the rest of the portfolio (question 5)

- **`FixedMultiplier`** (Dirichlet on the multiplier fixed to the saturated
  traction, LM-only on 558): **retire**. It shares the update law of
  FrictionForce — the lagged saturated traction refreshed by the active-set
  loop — hence the same disease and the same parameter set; its carrier
  (the force entering through `M^T lambda` instead of the external load)
  adds nothing the projection update does not carry exactly. Documented as
  history.
- **`PrimalDualActiveSet`** (elastic-plastic predictor with
  `TangentialStiffness`, primal-dual refinement, staged hold): **retire as
  a method, keep the scenario**. Its elastic predictor is the same
  information the projection delivers (the trial traction projected onto
  the disk is the return map); its refinement phase is the active-set
  iteration on the dual state, which the monolithic path already runs; its
  `TangentialStiffness` is exactly the kind of non-physical parameter this
  investigation retires. The staged-hold *scenario* (the load-unload-hold
  rate-independence check of its test) is kept as a test scenario for the
  monolithic path. Documented as history.
- **`SemiSmoothNewton`** (complementarity recast, generalized Jacobian):
  **retire**. The branch chatter is documented (issues #549/#550): the
  statuses are not stable production material; cured by freezing the
  statuses during the internal solve and deciding them at the active-set
  iterations, as in the reference algorithm — which is the monolithic
  design. Documented as history.
- **`Regularized`** (smooth cone, `eps`): **not a production route**, the
  regularization parameter is physical-looking but the law only approximates
  the Coulomb cone (the exact cone recovered in the limit `eps -> 0`). Kept
  as the documented bibliography reference of the smooth formulations; the
  relational battery of section 5.3 is the check the exact routes must pass.
- **`AugmentedLagrangian`**: the method of this branch, and the only one
  the grammar accepts (`Method` key, `RigidBodyUnilateralContact::
  parseFrictionModel`): the projected, accelerated force update of section
  4, which is what "FrictionForce" must mean per the issue #594 verdict
  (section 9 records the scope decision on the name).

## 9. The scope of the name: FrictionForce is not an alternative to the AL method

Decision recorded on 2026-12-27 (issue #586): the `Method` grammar of the
`Coulomb` model keeps `AugmentedLagrangian` as the only friction resolution
method; **FrictionForce is not revived as an alternative method**.

- **As a method, the name has no sound and distinct content.** The
  non-lagged FrictionForce — the projected, accelerated force update the
  #594 verdict says the name should mean — *is* the augmented Lagrangian
  friction law itself (the dual update of section 4): there is no
  algorithmic gap between the two. The lagged FrictionForce is the retired
  diseased method (section 2): re-admitting it would re-open the
  non-physical parameter surface this investigation emptied and re-introduce
  the period-2 mechanism. Two entries would be either the same fixed point
  under two names or a strictly worse algorithm. And the AL method already
  *is* force-as-load on the slip side (the saturated load of the slipping
  nodes, no tangential rows) while being exact on the stick side (the
  tangential rows carry the friction force as a constraint force, not as an
  iterate): it strictly dominates the pure force carrier as a resolution
  method.
- **The one sense in which the name survives** is the force-as-load
  *carrier* of the splitting route of issue #594, where the genuinely new
  content is the architecture — the frozen primal tangent, the constant
  stiffness with its reused factorization, the normal contact force as a
  dual variable, the stall safeguard — not a second friction law: the loop
  driving the split primal solve is the AL dual update of section 4.
  "FrictionForce" names that carrier/interface, per the #594 verdict, not a
  value of the `Method` key.

Grammar consequence: `Method: FrictionForce` stays rejected
(`RigidBodyUnilateralContact::parseFrictionModel`; the rejection is asserted
by `RigidBodyFrictionModelTest`).

## 10. Connection with issue #594 and the work items

The force-as-load carrier is the natural carrier of the constant-stiffness
splitting of issue #594 (its primal solve uses the structural stiffness,
the forces enter as explicit loads: the primal side of the
displacement-force splitting). The update law of section 4 is the friction
side of that splitting; what is still missing for the carrier to implement
the splitting route (issue #594, verdict comment):

1. the **normal contact force as a dual variable** with the projection onto
   the non-negative orthant — the FrictionForce sibling the mechanism never
   had (it covers the tangential side only);
2. the **frozen-tangent policy** and the **stall safeguard** falling back to
   the monolithic route (freezing the tangent drops the curvature and the
   slip tangent information; the acceleration must carry the inner
   convergence);
3. the **parallel discipline** (OR-reduced global decisions, essential-dof
   stripping of the forces), which already exists in the friction machinery.

The monolithic route remains the acceptance and validation route; the
splitting route becomes the HPC route (the paper's own conclusion: the
splitting pays off when the saddle-point solve is the bottleneck).

Recommended sequence for the issue #586 follow-up, in priority order
(reliability > robustness > parallelization > performance):

1. port the 558 relational battery against the monolithic path, both routes
   (section 5.3) — the reference-free validation of the parameter-free
   update law;
2. port the `CodeAsterSSNV128A` external reference (the friction companion
   of the Cast3M backport), stress tier;
3. run the battery under the `CrossSecant` acceleration and over a range of
   `AugmentationParameter` values: the empirical signature of the
   parameter-free law is the solution invariance at the fixed point and the
   parameter-unbounded convergence of section 4.3;
4. the splitting-route work items above, tracked by issue #594.

## 11. References

- issue #586 (this investigation), issue #594 (the constant-stiffness
  splitting, the force-as-load verdict), issue #587, issues #547/#549/#550/
  #552/#556/#558 (the history of the friction reproduction), issue #551
  (the rate consistency of the marginal re-stick decisions), issue #595
  (the row-direction tangent term), issue #596 (the monotone line search);
- `aster-algorithm-spec.md` (the source-verified extraction of the Code_Aster
  R5.03.52 algorithm), `comparison-crossed-secant-paper.md` (the comparison
  of the Crossed-Secant paper with the frictionless contact implementation);
- the inventory of the 558 branch (`inventory-558-on-584.md`, sections 2.1,
  2.5, 2.6 — historical, on the `584-friction-augmented-lagrangian` branch
  history, commit `6e4ce21550`);
- Koliesnikova & Ramière, *Parameter-unbounded convergence of Crossed-Secant
  accelerated Uzawa and penalty-splitted algorithms for frictionless
  contact*, Computers & Mathematics with Applications 223 (2026) 165-190;
- Ramière & Helfer, *Iterative residual-based vector methods to accelerate
  fixed point iterations*, CAMWA 70(9) (2015) 2210-2226;
- theory manual, :ref:`Unilateral contact and Coulomb friction
  <mfem_mgis_theory_contact_friction>` (the exact routes and the history of
  the pitfalls).