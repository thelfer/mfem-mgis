# Deep audit of the RigidBodyContact code

Audit of the code related to the rigid-body unilateral contact as a whole, on
the branch `593-friction-aware-prediction` (based on
`582-mechanics-consistent-linearization-contact-constraint`):

- the contact constraint: `RigidBodyUnilateralContact`
  (`src/RigidBodyUnilateralContact.cxx`, 2659 lines;
  `include/MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx`, 950 lines)
  and its friction interface `ContactConstraintBase`;
- the rigid bodies: `src/Constraints/RigidBody/` (analytic bodies, general
  bodies defined by an implicit surface, motions, handle, factory) and the
  closest-point helper `ClosestPointOnEllipsoid.hxx`;
- the friction machinery: the accumulation and the bound fill (now shared,
  `src/FrictionAccumulation.cxx`, issue #593), the active-set and friction
  state updates, the friction tangent and the `J_uc^f` coupling, in
  `ConstrainedNewtonSolver`, `ConstraintEnforcement` and the prediction
  `computePrediction`.

Focus areas, as in the audit of PR #584 (`audit-pr584.md`): respect of the
coding conventions; requirements on the constraints (correct behaviour
regarding `revert`/`update`, double resolution on the same time step);
parallel consistency; performances; code duplication; and correctness of the
friction law and of its integration in the solver, the enforcement and the
prediction.

Severity scale: **blocker** (must fix before merge), **major** (should fix),
**minor** (worth fixing), **note** (observation, no action required).

## 1. Correctness of the friction bound layout

### 1.1 The Lagrange-multipliers friction bound ignores the extra rows — major, latent

`fillConstraintFrictionMultipliers`
(`src/FrictionAccumulation.cxx`, lifted verbatim from
`ConstrainedNewtonSolver` by the fix of issue #593) reads the multipliers of
the constraints enforced by Lagrange multipliers at
`enforcement.multipliers[multiplier_row_offset + j]`, where
`multiplier_row_offset` is recomputed by `addFrictionContributions` as the
sum of the constraint matrix heights of the preceding Lagrange-multipliers
constraints.

`ConstraintEnforcement::build` stacks, per Lagrange-multipliers constraint,
`getConstraintMatrix().Height() + n_extra` rows, `n_extra` being the number
of extra rows owned by the process (the tie rows synthesised from the coarse
couplings and the global rows supplied by
`AbstractConstraint::getGlobalRows`, issue #572): the extra rows shift the
rows of the following constraints, and the records of
`ConstraintEnforcement::multiplier_records` carry the exact row offsets. The
recomputed offset therefore disagrees with the layout of
`ConstraintEnforcement::multipliers` whenever a preceding
Lagrange-multipliers constraint owns an extra row on the process.

The two consumers of the multipliers disagree: `backComputeMultipliers`
advances its offset past the extra rows of each constraint (the loop over
`ConstraintEnforcement::extra_rows`), while the friction bound does not.

Reachability: the extra rows exist only for constraints which provide
`getCoarseRow` (`UniformNormalDisplacementConstraint`) or `getGlobalRows`
(the tests). `RigidBodyUnilateralContact` provides neither, and the friction
bound matters for the friction contacts only: the bug requires a problem
mixing a Lagrange-multipliers constraint owning extra rows with a friction
contact which follows it, in parallel computations, on the process owning
the tie row. No test covers this mix. When it triggers, the friction bound
reads another constraint's multipliers: the friction loads are silently
wrong.

**Recommendation**: derive the row offset of a contact constraint from
`ConstraintEnforcement::multiplier_records` (which holds the exact offset
per constraint) instead of recomputing it, or document the assumption that
no Lagrange-multipliers constraint owning extra rows precedes a friction
contact.

## 2. Contract and implementation of the friction state

### 2.1 `updateFrictionState` ignores the documented tolerances — minor

The base contract (`ContactConstraintBase::updateFrictionState`) documents
`force_tolerance` ("the forces smaller than this value are not significant")
and `slip_tolerance` ("the slips smaller than this value are not
significant"). `RigidBodyUnilateralContact::updateFrictionState` leaves both
parameters unnamed: the motion of the semi-multipliers is detected against
the Uzawa tolerance of the friction model, and the significance of the
normal force is a hard `normal_force <= 0` test. Either implement the
documented tolerances or align the documentation with the implementation.

### 2.2 `initializeFrictionState`: the documentation pointer — note

The documentation of `RigidBodyUnilateralContact::initializeFrictionState`
says that "the friction entries of the essential degrees of freedom are
removed by the solver, see
`ConstrainedNewtonSolver::addFrictionContributions`". The stripping is
actually done by `ConstrainedNewtonSolver::computeResidual` (the residual
is zeroed at the essential degrees of freedom in parallel computations) and
by `ConstrainedNewtonSolver::finalizeFrictionTangent` (the rows and columns
of the friction tangent), not by `addFrictionContributions`. Minor
documentation pointer.

### 2.3 The friction state after `revert` — note

`revert` restores the friction state saved by the last `update` (semi-
multipliers, stick states, slip directions) and the active set, but
`row_reference_displacements` keeps the value set by the
`initializeFrictionState` of the discarded resolution. The discarded and the
retry resolutions share the beginning-of-step state, so the reference is the
current `u0` and the slip seen by a prediction running between the `revert`
and the next initialization vanishes: the friction loads read by the
prediction are then `mu P tau(Lambda_restored)`, the restored semi-
multipliers with a zero slip. The solver re-initializes the friction state
immediately after, and the prediction is an initial guess only: the impact
is limited to the predictor (issue #593: the prediction reads the carried-
over state). Worth a sentence in the documentation of `revert`.

### 2.4 Double resolution and re-entrancy — no finding

The friction state is step-scoped: `update` saves the active set, the semi-
multipliers, the stick states and the slip directions; `revert` restores
them and rebuilds the exposed data. Solving the same time step twice
reproduces the unknowns, the multipliers and the contact reaction
(`RepeatedResolutionFrictionTest`, sequential and parallel): the second
resolution re-initializes the friction state from the beginning-of-step
state, and the warm-started semi-multipliers of the active nodes do not
bias it. The friction force read by the user lies within the Coulomb bound
(the return-mapped semi-multipliers are stored once the iteration has
settled).

## 3. Parallel consistency

### 3.1 The collectives of the friction machinery — no finding

The discipline is systematic and was checked at every friction entry point:

- the decision to reduce and add the friction tangent in
  `ConstraintEnforcement::reducedJacobianParallel` is OR-reduced
  (`ConstrainedNewtonSolver::getJacobian`, and the prediction
  `computePrediction` after the fix of issue #593): a process whose friction
  tangent vanishes carries an empty matrix, which contributes nothing to the
  sum. The deadlock which used to freeze the parallel runs at the first
  asymmetric friction state cannot recur: the same reduction guards the
  prediction;
- the failure of the friction accumulation is synchronized in the prediction
  (`isTrueOnAllProcesses`), else the failing process would return while the
  others enter the collective assembly;
- the active-set stability (`changed`, `failed`) and the friction motion are
  OR-reduced (`ConstrainedNewtonSolver::solveConstrainedProblem`);
- the candidate rows are built identically on all the processes, and the
  status of `setRigidBody` is synchronized;
- the friction forces and the tangent are stripped from the essential
  degrees of freedom in parallel computations (the residual is zeroed there,
  the Dirichlet boundary conditions balancing them), as in
  `ConstrainedNewtonSolver::computeResidual` and
  `ConstraintEnforcement::assembleCoupledSystemParallel`; the lateral
  boundary case of `RigidBodyCoulombFrictionTest` checks it.

### 3.2 The essential degrees of freedom of the contact rows — note

`rebuildExposedData` withholds the rows wholly determined by the Dirichlet
boundary conditions, all-or-nothing per node: "A row partially acting on the
essential degrees of freedom is not withheld: it hits the enforcement guard,
a documented limitation of this first treatment". The guard rejects the
build with an error instead of silently dropping the row: acceptable, but
the partial case is a user trap at the corner of a constrained boundary. A
finer treatment (withholding the partial columns, as the friction coupling
does) would remove the trap.

## 4. Performances

### 4.1 The closest point of the ellipse and of the ellipsoid — note

`computeClosestPointOnEllipsoid`
(`src/Constraints/RigidBody/ClosestPointOnEllipsoid.hxx`) bisects the
bracket of the secular equation until the midpoint stops changing, i.e. to
the machine precision, at each call of `distance`, `normal` and
`distanceHessian`: per contact node, per active-set iteration, per Newton
iteration, for the ellipse and the ellipsoid bodies. A relative tolerance
on the bracket (say 1e-14) would cut the number of iterations without a
measurable loss of accuracy. The analytic bodies (line, circle, plane,
sphere) are closed-form; the general bodies pay the user function cost.

### 4.2 The essential-degree-of-freedom test of `rebuildExposedData` — note

`is_essential` is a `std::find` over `contact_essential_dofs`, called for
each column of each candidate row when the essential set is non-empty:
quadratic in the size of the contact boundary times the number of Dirichlet
degrees of freedom, at each rebuild (active-set iterations and stick/slip
changes, not at each Newton iteration). A sorted vector with a binary
search, or a boolean vector over the degrees of freedom, would make it
linear.

### 4.3 The friction tangent of the prediction — note

The prediction builds an `N x N` sparse matrix for the friction tangent at
each prediction of a frictional problem, even when no node slips (the matrix
is then empty and the OR-reduced decision skips its reduction and addition).
The constrained Newton solver does the same at each Newton iteration: the
cost is the accumulation of the tangent of the slipping nodes only, which is
proportional to the slipping contact. Acceptable.

## 5. Robustness and degenerate cases

### 5.1 The vanishing normals — no finding

The normal of the rigid body outer surface vanishes at the centre of the
body (deep indentation: the indenter centre crosses a candidate point):
`buildCandidateRows` rejects the build with an error, while
`refreshContactNormals` and `refreshRowGeometry` keep the stored normal (the
row remains geometrically valid and the gap, evaluated at the deformed
position, still decides the membership, issue #595). The analytic bodies
return a null normal at the centre, which the consumers detect; the general
bodies return NaN, which the consumers detect through the finite checks. The
tangential basis is built from the least-aligned coordinate axis
(`computeTangentBasis`), hence non-degenerate for a unit normal.

### 5.2 The degenerate augmented semi-multiplier — no finding

The friction force is skipped when `h = Lambda + rho s` vanishes (no
direction, no force), in `addFrictionContribution`,
`accumulateFrictionCoupling` and `computeContactReaction` alike. The status
decision `|h| <= 1` is made at the active-set iterations and frozen during
the internal solves, which removes the branch chatter of the semismooth
Newton (the history of the reproduction records the diagnosis, issue #595
and `audit-pr584.md` 6.2).

### 5.3 `EllipsoidRigidBody3D::normal` and `EllipseRigidBody2D::normal` — note

Both divide the gradient of the implicit function by its norm without
checking it, while `distanceHessian` guards `n_norm > 0`. The closest point
of a positive-semi-axes ellipsoid cannot vanish, so the guard of
`distanceHessian` is defensive: align `normal` with it, or drop the
defensive guard everywhere. The consumers detect a non-finite normal
downstream (the L5 pattern), hence the impact is nil.

### 5.4 `GeneralRigidBody::distance` divides by the norm of the user
gradient — note

If the user surface gradient vanishes, the division yields inf/NaN, which
the consumers catch ("the signed distance to the rigid body outer surface is
not finite"): the message does not identify the vanishing gradient. Consider
a dedicated message or a guard in the general bodies.

## 6. The prediction integration (issue #593) — self-audit of the fix

The fix lifts the friction accumulation of the constrained Newton solver
into a shared helper (`MFEMMGIS/Constraints/FrictionAccumulation.hxx`:
`addFrictionContributions`, `backComputeMultipliers`,
`finalizeFrictionTangent`) and makes the prediction friction-aware: the
saturated loads of the slipping nodes enter the prediction residual, the
consistent friction tangent enters the prediction stiffness, in both
strategy branches and in sequential and parallel computations.

- **Faithful lift**: the solver keeps its exact behaviour (the members
  became thin adapters; the accumulation, the bound fill and the recovery
  are the shared implementations). The full standard suite passes
  (244/244), the friction tests pass in sequential and parallel, under both
  strategies.
- **Solver discipline followed**: the friction loads enter the residual
  before the augmented multiplier term; the essential degrees of freedom are
  zeroed in parallel computations; the tangent is finalized, stripped from
  the essential degrees of freedom in parallel computations, reduced with
  the elimination operator and added to the reduced jacobian; the
  "any tangent" decision is OR-reduced; the failure of the accumulation is
  synchronized. No collective can mismatch, and no early return skips a
  collective.
- **Bound sources**: the Lagrange-multipliers route reads the warm-started
  `ConstraintEnforcement::multipliers` (preserved across the builds, issue
  #572); the elimination route back-computes the estimate from the raw
  prediction residual, the estimate of the solver belonging to the previous
  resolution and not being available at prediction time. Both conventions
  match the ones of the solver (the normal forces conjugate to the exposed
  rows).
- **State consistency** (the design decision of issue #593): the prediction
  uses the friction state carried over from the previous resolution (mixed
  stick/slip, slip measured from the reference state of the previous
  resolution), while the final solver re-initializes it to all-stick with
  warm-started semi-multipliers. The difference is documented as part of the
  predictor's error estimate, in the code and in the theory manual.
- **The `J_uc^f` coupling of the prediction** is evaluated at the null
  solution (sequential) or at the particular solution (parallel), while the
  loads and the tangent are evaluated at the beginning of the time step: the
  off-diagonal block of the coupled prediction system is an approximation of
  the coupling direction, which affects the conditioning of the coupled
  linear solve only, not the residual nor the final solution. Pre-existing
  behaviour, consistent between the prediction and the resolution up to the
  evaluation point; see 6.1.

### 6.1 The evaluation point of the `J_uc^f` coupling of the prediction — note

`ConstraintEnforcement::assembleCoupledSystem` builds the friction coupling
at the estimate passed by the caller: the sequential prediction passes the
null solution, the parallel prediction passes the particular solution, the
solver passes the current iterate. The slip direction of the off-diagonal
block is therefore evaluated at different points in the three cases. The
block carries no residual: the impact is limited to the conditioning of the
coupled linear solve. Normalizing the sequential and parallel predictions on
the beginning-of-step state would remove the inconsistency.

## 7. Coding conventions

- **Column limit**: the RigidBodyContact code is clean, except the temporary
  debug instrumentation of 3.1 (the only line above 80 columns outside the
  include lines) — see 8.1.
- **Inlined virtual functions**: compliant. The virtuals of
  `ContactConstraintBase` and of `RigidBodyUnilateralContact` are
  declaration-only in the headers; the `distanceHessian` defaults of
  `AbstractRigidBody2D`/`AbstractRigidBody3D` moved to the `.cxx` files
  (commit c50f1ca6be, audit of PR #584 finding 1.1).
- **Doxygen**: compliant. The broken `\brief` of
  `ConstrainedNewtonSolver::multiplier_estimate` (a duplicated section
  mid-sentence) was fixed by the issue #593 change.
- **Dual mode** (non-throwing for the problem machinery, throwing for the
  factories and constructors), `ParametersValidator`, commit-on-success:
  systematically applied; the A33/A34 findings of the audit of PR #584 are
  addressed (the candidates, the gaps and the normals are built into locals
  and committed on success only; the allocation failures are caught and
  registered).

## 8. Maintenance

### 8.1 The temporary debug instrumentation — note

`updateActiveSet` and `refreshRowGeometry` carry the instrumentation of
issue #595 (`MFEM_MGIS_CONTACT_DEBUG`), marked "temporary": it is the only
code above the column limit in the constraint and it prints to `std::cerr`
bypassing the context log. Decide before the release: remove it, or promote
it to a documented diagnostic gated by the verbosity level of the context.

### 8.2 Code duplication — note

The 2D and 3D branches of the geometry code (`buildCandidateRows`,
`refreshContactNormals`, `refreshRowGeometry`, `accumulateCurvatureHessian`)
are parallel by dimension, as in the rest of the library (the two rigid body
families are deliberately disjoint, no templated base). The friction code is
dimension-generic. The duplication is acceptable and consistent with the
house style; a templated dimension helper would be a larger refactor.

## 9. Verification

- Full standard suite: 244/244 (sequential and parallel), including the
  friction tests extended by the issue #593 fix: each Coulomb friction case
  is run twice, with the default prediction and with the friction-aware
  prediction, and the two runs must agree on the unknowns at every time
  step, the contact and friction laws being checked at each contacted node
  in both runs.
- Stress tier: the Cast3M Coulomb3D reproductions pass — sequential
  (LagrangeMultipliers, UMFPack), two ranks (LagrangeMultipliers,
  unsymmetric MUMPS) and two ranks (Elimination, HyprePCG preconditioned
  by BoomerAMG).
- The friction law itself is checked against the independent non linear
  Gauss-Seidel solver of `RigidBodyCoulombFrictionTest` (the forces of the
  deep shear, slip-and-restick, turning plane and slip-direction change
  cases), against the analytic Hertz solutions
  (`RigidBodyUnilateralContactHertzTest` 2D/3D), against the curvature and
  the consistent linearization references
  (`RigidBodyUnilateralContactCurvatureTest`,
  `RigidBodyUnilateralContactConsistentLinearizationTest`) and against the
  Cast3M reproduction (`Cast3MCoulomb3DTest`).

## Summary table

| #   | Finding                                          | Severity        |
|-----|--------------------------------------------------|-----------------|
| 1.1 | The Lagrange-multipliers friction bound ignores the extra rows | major, latent |
| 2.1 | `updateFrictionState` ignores the documented tolerances | minor        |
| 2.2 | `initializeFrictionState`: the documentation pointer | note         |
| 2.3 | The friction state after `revert`                 | note            |
| 3.2 | The partial essential rows hit the enforcement guard | note         |
| 4.1 | The closest point of the ellipse/ellipsoid bisects to the machine precision | note |
| 4.2 | The essential-degree-of-freedom test of `rebuildExposedData` is quadratic | note |
| 5.3 | `normal` of the ellipse/ellipsoid lacks the defensive guard | note  |
| 5.4 | `GeneralRigidBody::distance` divides by the user gradient norm | note |
| 6.1 | The evaluation point of the `J_uc^f` coupling of the prediction | note |
| 8.1 | The temporary debug instrumentation               | note            |
| 8.2 | The 2D/3D duplication of the geometry code        | note            |

## Resolutions

All the findings were addressed on the branch `593-friction-aware-prediction`,
after the fix of issue #593:

- **1.1 (fixed)**: the row offset of a constraint enforced by Lagrange
  multipliers is read from `ConstraintEnforcement::multiplier_records`, which
  carries the exact offsets and accounts for the extra rows owned by the
  process; a constraint without record sees a zero bound. The recomputed
  offset, which ignored the extra rows, is gone.
- **2.1 (fixed)**: the documentation is aligned with the implementation: the
  base contract states that the tolerances are guidance and that an
  implementation may decide the significance with its own criteria, and
  `RigidBodyUnilateralContact::updateFrictionState` documents that it detects
  the motion of the semi-multipliers against the Uzawa tolerance and decides
  the significance of the normal force by its sign.
- **2.2 (fixed)**: the documentation pointer of `initializeFrictionState`
  names `ConstrainedNewtonSolver::computeResidual` and
  `ConstrainedNewtonSolver::finalizeFrictionTangent`, where the friction
  entries of the essential degrees of freedom are actually removed.
- **2.3 (fixed)**: the documentation of `RigidBodyUnilateralContact::revert`
  records that the reference displacements are not restored and describes the
  friction state seen by a prediction running between the `revert` and the
  next initialization.
- **3.2 (deferred, documented)**: the enforcement guard is a safe error which
  names the constraint, the row and the degree of freedom; the finer
  treatment, withholding the essential columns of a partially essential row,
  would change the row, the right-hand side and the multiplier accounting and
  requires its own validation, so it is deferred. The limitation is now
  documented at the class level.
- **4.1 (fixed)**: the bisection of the closest point stops at a relative
  tolerance of 1e-14 on the bracket, which is negligible compared to the
  tolerances of the contact constraint.
- **4.2 (fixed)**: the essential degrees of freedom are sorted once per
  rebuild and the test is a binary search.
- **5.3 (fixed)**: `normal` of the ellipse and of the ellipsoid returns a null
  vector when the gradient vanishes, as the circle and the sphere do; the
  consumers detect it.
- **5.4 (fixed)**: the distance and the normal of the general bodies return
  NaN when the gradient of the implicit function vanishes, instead of relying
  on the IEEE division, and the NOTE documents it.
- **6.1 (fixed)**: `assembleCoupledSystem` and `assembleCoupledSystemParallel`
  take an optional coupling estimate at which the slip direction of the
  friction coupling is evaluated; the prediction passes the beginning of the
  time step, where its friction loads are evaluated, and the solver keeps the
  default, the current iterate. The stale claim that only the sequential
  coupled system carries the coupling was removed.
- **8.1 (fixed, kept)**: issue #595 being an open work item, the diagnostic is
  kept: it is documented at both sites, gated by the
  `MFEM_MGIS_CONTACT_DEBUG` environment variable and off by default, and the
  line above the column limit was wrapped.
- **8.2 (no action)**: as concluded by the audit, the 2D/3D duplication of the
  geometry code is acceptable and consistent with the house style; a templated
  dimension helper would be a larger refactor.

The standard suite passes (244/244) and the Cast3M Coulomb3D stress tests pass
after these changes.