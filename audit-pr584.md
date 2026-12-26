# Deep audit of the 582 branch (PR #584, including the merged PR #590 and #591)

Audit of the work carried by `582-mechanics-consistent-linearization-contact-constraint`
against `master` (41 commits, 69 files): the consistent linearization of the
contact constraint for analytic rigid bodies (issue #582 / PR #584), the
faithful reproduction of the Code_Aster R5.03.52 contact-friction algorithm
(PR #590), the parallel `J_uc^f` port (issue #585) and the symmetric
multiplier-free route (issue #588 / PR #591).

Focus areas, as requested: respect of the coding conventions; requirements on
the constraints (correct behaviour regarding `revert`/`update`, double
resolution on the same time step); parallel consistency; performances; code
duplication; and verification that the pitfalls of the outdated PR #548, #550
and #561 are addressed, when meaningful.

Severity scale: **blocker** (must fix before merge), **major** (should fix),
**minor** (worth fixing), **note** (observation, no action required).

## 1. Coding conventions

### 1.1 Inlined virtual functions — minor

`AGENTS.md`: "Never inline a virtual function; only its declaration belongs
in the header, the definition goes in the `.cxx` file". Two virtuals
introduced by the stack carry their default body inline in the header:

- `AbstractRigidBody2D::distanceHessian` (include/MFEMMGIS/Constraints/RigidBody/AbstractRigidBody2D.hxx:56);
- `AbstractRigidBody3D::distanceHessian` (include/MFEMMGIS/Constraints/RigidBody/AbstractRigidBody3D.hxx:61).

Both are the trivial `return std::nullopt` defaults. The new virtuals of
`ContactConstraintBase` (`addFrictionContribution`, `initializeFrictionState`,
`updateFrictionState`, `accumulateFrictionCoupling`,
`notifyEssentialContactDofs`, …) and of `RigidBodyUnilateralContact` are all
declaration-only in the header, definitions in the `.cxx` files: compliant.
**Recommendation**: move the two `distanceHessian` defaults to the
corresponding `.cxx` files.

### 1.2 Column limit — minor, mostly pre-existing

A dozen lines exceed the 80-column limit in the stack-touched files
(`RigidBodyUnilateralContact.cxx`: 927; `ConstrainedNewtonSolver.cxx`: 298,
1030; `ConstraintEnforcement.cxx`: 1650, 1907, 2059;
`RigidBodyUnilateralContact.hxx`: 22, 229, 283, 406). Blame shows the
majority pre-date the stack; the stack-era ones are comments. The project
formatter covers `*xx` files only (`clang-format -i $(find . -name "*xx")`),
so the `.cxx` lines are outside its scope but inside the convention.
**Recommendation**: rewrap at the next pass over each file; no urgency.

### 1.3 Doxygen — compliant (positive note)

The new public APIs (`computeContactReaction`, `getExposedNormalRows`,
`getExposedTangentRows`, `notifyEssentialContactDofs`,
`accumulateFrictionCoupling`, the friction model accessors) follow the
house rules: lowercase after a command, no `\brief` duplicating the
description or the `\return`, `\see`/`\warning`/`\note` used consistently,
sign conventions documented at the point of use (the reaction sign
convention is derived in the implementation comment and validated against
the Cast3M reactions).

## 2. Requirements on the constraints

### 2.1 `revert()` does not restore the friction state — major

`RigidBodyUnilateralContact::revert()` (src/RigidBodyUnilateralContact.cxx)
restores the active set at the beginning of the time step, drops the row
gaps and the cached time, and rebuilds the exposed data — with the H3 audit
comment: "updateActiveSet is monotone and would otherwise carry the rows
activated by an overshoot into the retry". The same argument applies verbatim
to the friction state, which is step-scoped and is NOT restored:
`row_semi_multipliers` (the semi-multipliers Λ), `sticking_rows`,
`row_slip_directions`, `al_outer_iteration` and the acceleration state.
`update()` correspondingly saves only `active_rows`, so the pair is
internally coherent (revert restores exactly what update saved), but the
strict retry equivalence the revert contract exists for is not guaranteed
for friction: after a reverted overshoot, the retry warm-starts the
semi-multipliers from the unconverged iterate of the discarded resolution.

Safety argument (why this is major and not a blocker): the next resolution
calls `initializeFrictionState(u0)`, which re-initializes the reference
displacements from the beginning-of-step solution `u0` (identical across
retries), resets `al_outer_iteration` and the acceleration, resets
`sticking_rows` to stick, and zeroes the semi-multipliers of the non-contact
nodes; the contact nodes keep Λ as a documented warm start. The augmented
Lagrangian fixed point does not depend on the warm start in principle — but
at marginal nodes (the deep-shear front, the exact-saturation cases) the
status basin reached from a polluted Λ is not provably the same. The
observed behaviour is correct on the whole acceptance suite (revert +
sub-stepping are exercised by `UnilateralRevertSubSteppingTest`, friction-free).

**Recommendation**: extend `update()`/`revert()` to save and restore the
friction state (Λ, sticking, slip directions, iteration counter,
acceleration), or document in `revert()` why keeping it is safe, and add a
regression test (see 2.2).

### 2.2 Double resolution on the same time step: friction is untested — major

`RepeatedResolutionTest` solves each time step twice but contains **zero**
friction coverage: the re-entrancy of the friction path is by construction
only. The construction is sound: `initializeFrictionStates` is called at
the beginning of each resolution with `u0` = the beginning-of-step state
(`ConstrainedNewtonSolver.cxx:893`: `b.Size() == this->Height() ? b : x`),
hence identical reference displacements, reset iteration counters and
acceleration, Λ warm-started for the contact nodes; the fixed point of the
outer loop (membership + friction forces motion) is reached again, and the
tests would converge identically. But "by construction" is not "by test":
nothing in the suite resolves a frictional time step twice and compares the
results.

**Recommendation**: extend `RepeatedResolutionTest` with a frictional case
(or a dedicated test): solve a frictional time step twice, compare the
displacements, the multipliers and `computeContactReaction` — bit-identical
or within the linear solver tolerance. This also closes the loop on 2.1:
with the friction state saved/restored by `revert`, the double-resolution
test becomes the guard.

### 2.3 `initializeFrictionState` warm start across steps — note

The semi-multipliers of the contact nodes are kept across time steps
("a good initial guess of the friction state of the new time step", header
documentation of `updateFrictionState`), which departs from R5.03.52 where
the multipliers are TOTAL quantities reset at the beginning of each time
step (manual eq-232/233, specification §1). The departure is deliberate,
documented and benign: the non-contact nodes are zeroed (the NCON phase of
R5.03.52: `λ_n = 0` ⇒ friction released, `Λ ← 0` — consistent), and the
fixed point within a step is independent of the warm start away from the
marginal nodes. **No action**; keep the documentation accurate if 2.1 is
implemented (the revert case is the one that matters).

### 2.4 Uninitialized semi-multipliers for fresh active rows — minor

`initializeFrictionState` does `row_semi_multipliers[r].SetSize(dim)` for
every candidate row; `mfem::Vector::SetSize` does not zero the new entries.
For a row which is active at the call and whose vector is fresh (just
resized), Λ would be garbage: only the non-active rows are explicitly
zeroed. Today this is unreachable: the candidate matrix height is fixed at
construction (the rows never appear mid-program), and at the first call all
rows are inactive (the active set is built during the resolutions), so
every fresh vector is zeroed. It is one allocation away from being a real
bug (e.g. a future dynamic candidate set). **Recommendation**: zero the
semi-multipliers of the fresh entries unconditionally (one line), or assert
the invariant.

## 3. Parallel consistency

### 3.1 The friction path carries no rank-dependent collective — positive note

Complete inventory of the MPI surface of the stack:

- the 11 `MPI_*`/`isTrueOn*` sites of `RigidBodyUnilateralContact.cxx` are
  all gated by compile-time (`if constexpr (parallel)`) or by the uniform
  `comm != MPI_COMM_NULL` test: boundary attribute check, degeneracy
  check, failure propagation, the `umax` reduction and the gap-error
  synchronization of `updateActiveSet`;
- the friction machinery — `addFrictionContribution` (residual and
  tangent), `accumulateFrictionCoupling`, `updateFrictionState`,
  `releaseTensileRows`, the essential-dof stripping — is
  processor-local: rows, multipliers and records are local, and the
  membership decisions are local by design (each rank exposes its own
  rows); the outer loop stability is synchronized by the solver through
  `isTrueOnAnyProcess` (`ConstrainedNewtonSolver.cxx:1136` region);
- the one rank-dependent decision around collectives introduced by the
  stack — the reduction of the friction tangent in `getJacobian` — is
  OR-reduced (`6a8fae4a2a`: the spin deadlock, §15.8 of the worklog);
- the `J_uc^f` coupling block of `assembleCoupledSystemParallel` carries no
  collective call at all (records, multipliers, coupling matrix and lift
  are local), and contact rows never have remote columns
  (`buildNormalConstraints` skips the nodes whose first component dof is
  not owned locally), so no off-diagonal emission was needed — the
  processor-locality requirement of PR #561 is respected by construction
  and still checked in `ConstraintEnforcement::build`
  (src/ConstraintEnforcement.cxx:370-380).

### 3.2 Essential-dof friction handling differs between the modes — note

In parallel computations, the friction residual is zeroed at the essential
degrees of freedom (`ConstrainedNewtonSolver::computeResidual`) and the
essential rows and columns are stripped from the friction tangent
(`getJacobian`) and from the `J_uc^f` coupling (the `assembleCoupledSystemParallel`
block). In sequential computations none of these strips are applied: the
friction entries at the essential dofs remain in the residual and in the
tangent. Each mode is internally consistent (residual ↔ jacobian), and the
Dirichlet-touches-contact case passes in both; but the two modes are not
numerically identical at the essential contact dofs, and no test asserts
the cross-mode agreement there. **Recommendation**: either unify the
stripping semantics (the sequential primary space excludes the essential
dofs anyway, so stripping there would be a no-op at the solved dofs —
worth checking) or assert the case-6 equivalence between the modes in the
test.

### 3.3 The Hypre extra-jacobian path still crashes — note (pre-existing, documented)

`--linearsolver 2`/`4` in parallel crash (SIGBUS) on the friction coupled
system (§15.8): a separate bug of the Hypre path, orthogonal to the
deadlock fix. The direct solvers (UMFPack/ MUMPS) are the acceptance
route, as in Code_Aster. **Recommendation**: keep out of the acceptance
registrations (they are); track separately if the iterative route matters.

## 4. Performances

### 4.1 `AssembleExact` up to three times per Newton iteration — major

`assembleCoupledSystemParallel` calls `projector->AssembleExact()` at
lines 1622 (the fast-path lift of the multiplier rows), 1761 (the
curvature term) and 1828 (the off-diagonal entries), i.e. up to three
sparse projection matrices per coupled assembly, hence per Newton
iteration of a parallel resolution. The projection depends on the
enforcement structure only, not on the current estimate of the unknowns:
it is cacheable per build, exactly as the sequential route caches
`lifting_map` (built once in `build()`). On the Cast3M parallel run
(~250 internal solves), this is redundant work on the critical path of
every Newton iteration. **Recommendation**: cache the assembled
projection in the enforcement (built by `build`/`buildTieMatrices`, reset
with them) and use it at the three sites; verify the coarse-coupling
invalidation path.

### 4.2 The friction coupling block rebuilds per assembly — minor

The `J_uc^f` block (sequential and parallel) per assembly call per friction
record: a forces vector, the coupling `SparseMatrix` + `Finalize`, the
lift `Mult(coupling, lifting_map)`, and a `std::set<int>` for the slaved
dofs (the essential set is hoisted out of the record loop in the parallel
block). During the compression phases, where no node slips, all of this
produces an empty coupling. **Recommendation**: a single cheap pass over
the records detecting a slipping node with a positive normal force, and
skip the whole block when there is none; hoist the slaved set out of the
record loop. The `Mult` lift is sparse × sparse with ≤ dim entries per
row: not the dominant cost, but the allocations are.

### 4.3 Per-Newton geometry refresh — note (inherent)

Under the finite strain hypothesis, `refreshConstraintRows` refreshes the
distances, the normals and the candidate rows at each Newton iteration
(issue #582, consistent linearization): O(n_contact × body query) per
iteration, with the analytic bodies cheap and the general bodies user
functions. This is the price of the exact tangent; the fixed point of the
active-set iteration is unaffected. **No action**; the cost belongs in any
future benchmarking of curved-body contact.

### 4.4 Measured costs of the stack-era features — note

From the validation runs (two cores, OMP=1): Cast3M parallel with the
`J_uc^f` coupling: 279 internal solves, ≤ 4 Newton iterations each, ~30
min (HyprePCG+BoomerAMG) against ~21 min (MUMPS unsymmetric, LM route) and
~12.5 min sequential (UMFPack, LM route). The unsymmetric MUMPS
factorization is the per-solve cost driver; the coupling halved the
Newton work. The Elimination route trades solve cost for the SPD
iterative route (CG+AMG): its value is scalability, not these runtimes.

## 5. Code duplication

### 5.1 The friction tangent assembly is duplicated between the modes — minor

`ConstrainedNewtonSolver::getJacobian`: the parallel branch (lines
~1296-1338) and the sequential branch (~1339-1365) each assemble the
friction tangent into a work matrix and hand it to the enforcement, with
divergent essential-dof stripping (see 3.2) and divergent OR-reduction
(the parallel branch only). Two copies of the same policy, free to drift —
they already have (3.2). **Recommendation**: a single helper collecting
the friction tangent (and the stripping policy as an explicit parameter
until 3.2 is unified), called by both branches.

### 5.2 The friction coupling blocks are duplicated between the modes — minor

`assembleCoupledSystem` and `assembleCoupledSystemParallel` each carry the
record loop + `accumulateFrictionCoupling` + lift + row scale + (1,2)-only
addition. The matrix targets differ (SparseMatrix vs D + off-diagonal
entries), so full unification is not possible, but the policy (which nodes
contribute, which columns are dropped, the scale) is duplicated and must
stay in sync — the essential-stripping divergence of 3.2 shows the risk.
**Recommendation**: a shared helper emitting (row, column, value) triples
before the matrix-type-specific placement.

### 5.3 Two back-computation paths for the physical normal forces — note

Under `Elimination`, the friction bound reads `multiplier_estimate`
(`fillConstraintFrictionMultipliers`: estimate × row norm, refreshed at
each Newton step by the `NewtonStep` method) while the release criterion
reads the vector from `getLagrangeMultipliers` (back-computed
`-B_s^{-T} r_s` at the active-set iterations). Two estimates of the same
quantity, refreshed at different cadences: harmless under `NewtonStep`
(§15.11: the orbit disappeared), but a latent inconsistency.
**Recommendation**: unify on the NewtonStep estimate for both decisions,
or document the split.

## 6. Verification of the pitfalls of PR #548, #550 and #561

### 6.1 PR #548 — "a friction contact cannot be solved silently as a frictionless one" — ADDRESSED, one residue

#548 established the `FrictionModel` grammar and the explicit rejection of
friction by the enforcement. The residue of that principle — never solve
something silently without friction — holds on every resolution path:
`hasFrictionContacts()` gates the friction machinery in the residual, the
jacobian and the state updates of `ConstrainedNewtonSolver`, and the
grammar is covered by `RigidBodyFrictionModelTest` (sequential and
parallel). **The residue**: `computePrediction`
(NonLinearEvolutionProblemImplementation.cxx:106-601) contains no friction
handling whatsoever: the prediction of a frictional problem runs without
friction loads and without initializing the friction state. The final
resolution is unaffected (it initializes the friction state itself and
overwrites the prediction), but the predictor quality and the time-step
error estimate fed to the sub-stepping validator
(`NonLinearEvolutionProblemImplementationBase.cxx:823`) are those of a
frictionless problem. **Recommendation**: document that the prediction is
friction-agnostic, or initialize the friction state and add the friction
loads in the prediction assembly. Severity: minor (only the prediction
path), but it is exactly the #548 pitfall class.

### 6.2 PR #550 — semismooth Newton branch chatter — ADDRESSED

#550 (complementarity recast, generalized Jacobian) was dropped for
instability: branch chatter, the indeterminate first-contact step where
the normal force and the slip vanish together. The current design removes
the three ingredients of the chatter: the statuses are evaluated before
the internal solve and frozen during it (R5.03.52 eq-282, as in Code_Aster,
not re-evaluated inside the Newton iteration); the stick/slip decision and
the membership decisions are made at the active-set iterations on
converged solves; and the bound `μP` is the exact KKT multiplier of the
normal row (LagrangeMultipliers route), which removes the indeterminate
bound test at the first-contact step (the normal force and the slip are
then resolved by the same Newton iteration). Evidence: the deep-shear
exact-saturation step, the 3D slip-direction change and the Cast3M
benchmark all pass, with quadratic convergence at the front (the live
direction + slip tangent + `J_uc^f` being what settled the marginal
nodes, §15.3/§15.5/§15.6 of the worklog).

### 6.3 PR #561 — parallel Lagrange multipliers — ADDRESSED, with improvements

The five documented points of #561, verified against the current code:

1. **coarse couplings not enforced with the LM strategy in parallel**
   (documented limitation of #561): still true, and the friction coupling
   is consistent with it — the dofs slaved by a coarse coupling are
   excluded from the `J_uc^f` block, exactly as the curvature term
   excludes them (identity u-rows);
2. **processor-locality requirement on the LM rows** (checked in
   `build`, src/ConstraintEnforcement.cxx:370-380): the check is intact,
   and the friction rows respect it by construction (`buildNormalConstraints`
   skips the nodes whose first component dof is not owned locally); the
   friction coupling therefore needs no remote-column handling;
3. **global branching on the multiplier rows** (`isTrueOnAnyProcess`
   pattern guarding the collectives): the stack follows it everywhere —
   the 11 gated sites of the contact code (3.1), the OR-reduced
   extra-jacobian decision (the deadlock fix), and the uniform
   `hasFrictionContacts()` gates;
4. **per-node comparisons and slip-based physics checks skipped in the
   parallel variants**: surpassed — the current parallel friction runs
   perform the FULL per-node law checks (gap, pressure sign, complementarity,
   Coulomb bound, saturation) synchronized by `isTrueOnAllProcesses`, and
   they pass (the case-6 law failure at 1e-5 was caught precisely by these
   checks, which is why the essential-stripping fix was needed);
5. **prediction warm-starting the multipliers through the coupled
   assembly**: intact, and friction-agnostic as in 6.1 (same residue).

## 7. Summary

| # | area | severity | one-liner |
|---|------|----------|-----------|
| 2.1 | constraints | major | `revert()` does not restore the friction state |
| 2.2 | constraints | major | double resolution with friction is untested |
| 4.1 | performances | major | `AssembleExact` ×3 per parallel Newton iteration |
| 6.1 | pitfalls #548 | minor | prediction is friction-agnostic |
| 2.4 | constraints | minor | fresh active-row semi-multipliers not zeroed |
| 5.1 | duplication | minor | friction tangent assembly duplicated, already divergent |
| 5.2 | duplication | minor | friction coupling blocks duplicated |
| 4.2 | performances | minor | coupling block rebuilds per assembly, no empty skip |
| 1.1 | conventions | minor | two inlined virtual defaults (`distanceHessian`) |
| 1.2 | conventions | minor | a few >80-column lines, mostly pre-existing |
| 3.2 | parallel | note | essential-dof friction semantics differ between modes |
| 3.3 | parallel | note | Hypre path crashes (pre-existing, out of acceptance) |
| 5.3 | duplication | note | two back-computation paths for the normal forces |
| 2.3 | constraints | note | Λ warm start across steps (deliberate, documented) |
| 4.3/4.4 | performances | note | inherent costs, measured references |

Positive notes: the parallel surface of the stack is clean (3.1); the
#550 and #561 pitfalls are addressed, #561 point 4 surpassed (6.2/6.3);
the doxygen of the new APIs is compliant (1.3); the fix of the #585
deadlock and of the essential-stripping inconsistency are exactly in the
spirit of the #561 global-branching discipline.

Suggested action order: 2.1 + 2.2 together (save/restore the friction
state in `update`/`revert`, and the double-resolution friction test that
guards it), then 4.1 (cache the projection), then the minor items in one
pass (2.4, 5.1, 5.2, 4.2, 6.1 documentation, 1.1, 1.2).