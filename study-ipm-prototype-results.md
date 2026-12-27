# Phase 0 results: the SOCCP driver prototype

> Evidence of the Phase 0 validation (section 7 note 3 of
> `study-ipm-friction-contact.md`): the standalone prototype
> `study-ipm-prototype.py` implements the Mehrotra interior point method of
> the paper (hal-05551912, Algorithm 1) on the reduced SOCCP fixed by
> `ipm-soccp-spec.md`, and the validation suite of section 6 of the study
> note. Run: `python3 study-ipm-prototype.py` (numpy only). Result:
> **13/13 tests passed**.

## 1. What is implemented

- the Jordan algebra of the Lorentz cones (appendix A of the paper): the
  product, the arrow matrices, the determinants;
- the reduced system `W rt + q + E s = wt`, `s = ell(wt)`, `wt ∘ rt = 0`,
  `(wt, rt) in K^2` in the rescaled variables (the `P_mu` change of
  variables: the cones are the standard Lorentz cones, `mu = 1`), its
  Jacobian (the paper, equation (35), reduced);
- the Mehrotra predictor-corrector iteration (Algorithm 1): the barrier
  `tau <- wt^T rt / n`, the predictor gate on the non-smooth residual, the
  affine step, the centering parameter `sigma = 0.998 min(1, (tau_a/tau)^beta)`
  with `beta = max(1, eta2 alpha_a^2)` or `eta3`, the corrector (equation
  (37)), the fraction-to-the-boundary rule with the `gamma` update, the
  stopping test (equation (38)); the paper's parameters as defaults
  (`eta1 = 1e-10`, `eta2 = 3`, `eta3 = 1`, `gamma1 = 0.9`, `gamma2 = 0.09`,
  `c1 = 1`, `c2 = 0.5`, `gamma = 0.99`, step floor `1e-11`);
- the paper's starting point `wt_i = rt_i = (1.0, 0.1, ..., 0.1)`,
  `s_i = |w_t_i|`.

## 2. Validation results

### 2.1 The constructed-solution law check (the acceptance criterion)

Seven problems, one to three contact nodes, `d = 2` and `d = 3`, the three
states and the combinations (stick, slip, take-off, stick+slip,
slip+take-off, mixed 3 nodes, 2D stick+slip): the problem is built so that a
prescribed state combination is an exact solution of the SOCCP
(`q = wt* - W rt* - E s*`), and the IPM must recover it. All seven pass:
convergence to the 1e-10/1e-11 tolerance in 6 to 11 iterations from the
paper's starting point, distance to the constructed solution below 3e-9,
the disjunctive law of the paper (equation (15)) checked node by node at
the output (cone memberships, the vanishing Jordan product, the auxiliary
variable, the clearance), and the states found match the intended states.
This is the acceptance criterion of the specification, section 8: the
interior point solution reproduces the disjunctive law node by node, as
the augmented Lagrangian fixed point does.

### 2.2 The brute-force state enumeration reference (n = 1, d = 2)

The five candidate solutions of the specification (take-off; stick with
`wt = 0`; stick with `rt = 0`; the two slip directions), each solved
linearly and checked for feasibility: one feasible candidate (slip), and
the IPM solution matches it at 2.7e-12. The combinatorial problem the paper
solves without enumerating is resolved by the path following at the same
answer.

### 2.3 The convergence rate (measured, honest)

The equilibrium block (`W` dense, small): exact to machine precision in 2
to 3 iterations (the linear solve is exact). The complementarity and the
non-smooth blocks dominate: the residual tail decreases geometrically,
local rate ~1e-2 to ~1e-1 per iteration, empirical order ~1.00
(**linear, not superlinear**) on the tested problems, from the paper's
starting point to 1e-14 in 10 to 11 iterations. The `sigma` heuristic
settles to `sigma ~ 0` (the pure affine regime) in the tail, and the
predictor gate fires once per problem (full centering at iteration 2, as
designed). The paper is explicit that the algorithm is heuristic ("There
is no proof or guarantee of convergence of this algorithm") and that Mehrotra
"remains within a neighborhood that may be very rough around the central
path": the measured linear rate is consistent with this reading. The
paper's cure for high accuracy is the refinement (Newton iterations at the
ANM endpoint: "After only four iterations, the total residual error at the
final solution is less than 1e-15"), which is the Phase 3 item.

### 2.4 The path geometry (the states emerge, they are not decided)

Per node, along the path: the boundary ratio `|rt_T| / rt_0` (0 inside the
cone, 1 on the boundary) and the normal force `P`:

- the sticking node: ratio 0.141 -> 0.500 (the constructed interior
  position), `P` settles at the constructed value: the stick state emerges
  from the interior of the cone;
- the slipping node: ratio 0.141 -> 1.0000: the reaction approaches the
  cone boundary continuously, the slip state emerges from the path;
- the take-off node: `P`: 1.000 -> 9.6e-16: the force goes to zero along
  the path, the take-off emerges from the barrier, never decided
  combinatorially.

`tau` is monotone on the stick+slip problem (1.02 -> 4.0e-15) and
**non-monotone on the slip+take-off problem** (a mild increase 0.361 ->
0.397 at iteration 3): the paper's failure mode 2 (the central path is not
monotonically parameterized by `tau`) shows up even on a two-node
constructed problem, in miniature. The driver tolerates it (it does not
enforce a strict decrease of `tau`, unlike the predictor-corrector scheme
that fails on the paper's large examples); the IPM-ANM continuation is the
cure at scale (Phase 3).

### 2.5 The mu rescaling mapping

A physical slip problem (`P = 2`, `mu = 0.3`, slip `(0.5, 0.1)`, `d = 3`),
resolved on the rescaled problem (`mu = 1` cone) and mapped back: the
saturation `|T| = mu P` is exact (0.600000 vs 0.600000), the friction force
is opposite to the slip, the scalar complementarity
`(gamma + mu |sigma|) P + sigma . T = 0` holds at 2.6e-13. The `P_mu`
bookkeeping the Phase 1 integration must reproduce is validated.

## 3. Findings carried to Phase 1

1. the driver is faithful to Algorithm 1 and reproduces the disjunctive
   law; the acceptance criterion of the specification is met on the
   constructed problems;
2. the local convergence is linear at rate ~1e-2 with the paper's `sigma`
   heuristics on these problems: Phase 1 must measure the rate on the
   condensed problems of `RigidBodyCoulombFrictionTest` (the Gauss-Seidel
   cross-check of the study note, not yet done: it requires the condensed
   data of the C++ test) and decide whether the `sigma` rule needs tuning
   or whether the Newton refinement of the paper (Phase 3) is the answer
   for the tight tolerances;
3. the non-monotone `tau` appears at n = 2: the Phase 1 integration must
   not enforce monotonicity, and the Phase 3 continuation is not optional
   for the front-dominated cases;
4. the brute-force reference confirms the solution set can carry several
   feasible states on degenerate data (the stick alternative outside the
   cone on the tested instance): the Phase 1 validation must check the law
   at the output (as here), not a prescribed state, when the data is
   degenerate.

## 4. Reading

The prototype answers the Phase 0 question of the study note: the Mehrotra
interior point method of the paper, instantiated on the incremental SOCCP
of the specification, resolves the frictional contact complementarity
without combinatorial decisions, at the exact Coulomb solution, in about
ten iterations from a dimensionless starting point. What remains is the
integration (Phase 1: the extended system on the Lagrange multipliers
route plumbing, the physical starting point, the Gauss-Seidel cross-check)
and the robustness layer (Phase 3: the IPM-ANM continuation).