# Comparison: Crossed-Secant accelerated Uzawa and penalty-splitted algorithms for frictionless contact (Koliesnikova & Ramière, CAMWA 223, 2026, 165-190) against the frictionless contact implementation of mfem-mgis

Reference: D. Koliesnikova, I. Ramière, *Parameter-unbounded convergence of
Crossed-Secant accelerated Uzawa and penalty-splitted algorithms for
frictionless contact*, Computers & Mathematics with Applications 223 (2026)
165-190. The paper is saved in the bibliography collection at
`~/codes/mfem-mgis/bibliography/friction/`. Its reference [48] (the
Crossed-Secant method) is I. Ramière, T. Helfer, *Iterative residual-based
vector methods to accelerate fixed point iterations*, CAMWA 70(9), 2015: the
vector secant acceleration implemented by this library as
`CrossSecantAcceleration` ("the vector secant acceleration of Ramière, also
known as dynamic Aitken relaxation").

This comparison is made against the frictionless contact of the
`RigidBodyUnilateralContact` constraint (no `FrictionModel`), described in
the theory manual, :ref:`mfem_mgis_theory_contact_friction` and
:ref:`mfem_mgis_theory_constraint_enforcement`.

## 1. What the paper proposes

The discrete problem is the Signorini complementarity system
(K U + B^T λ = F_ext, B U ≤ D, λ ⊙ (B U − D) = 0) for two deformable bodies
in frictionless contact, small strains, linear elasticity, node-to-node and
node-to-surface pairings.

The solution is a two-step fixed-point splitting (Algorithm 1 of the paper):

1. **solve step**: K U_i = F_ext − B^T λ_{i−1}, the *standard stiffness
   matrix*, constant during the iterations: its factorization is computed
   once and reused, only the right-hand side changes, no specialized
   preconditioner is needed;
2. **update step**: λ_i = Π_{ℝ+} ∘ G(λ_{i−1}, U_i), the projection onto the
   non-negative orthant being included in the update: the projected dual
   iterate identifies the active set at each iteration, hence *no active-set
   loop* is required.

The dual update G depends on the formulation: the projected gradient step of
the Uzawa algorithm for the Lagrange multiplier formulation (augmentation
parameter ρ, classical convergence range), or the penalty operator splitting
λ_P = max(0, k_N (B U − D)) for the penalty formulation (penalty parameter
k_N). Both classical schemes converge slowly and only within a narrow range
of their parameter.

The contribution is the **Crossed-Secant acceleration** (Ramière & Helfer
2015) applied to the smooth operator G *before* the projection: the
accelerated iterates may leave the admissible set and are re-projected, which
the paper stresses as appropriate for constrained problems. The accelerated
scheme converges at machine precision *independently of the parameter value*
(beyond the classical Uzawa bounds, and for very large penalty parameters),
faster than the accelerated projected gradient (FISTA-like, Kanno 2020) and
than the Anderson acceleration (Huang & Cheng 2022) with adaptive restart.
Numerical evidence: 3D frictionless contact problems, multi-domain parallel
runs in Cast3M; the Uzawa splitting reduces the saddle-point solution time by
a factor of about 20 (the penalty splitting by 2 to 3), the saddle-point
solution being about two orders of magnitude more expensive than a single
stiffness solve. Friction and nonlinear materials are explicitly left as
future work.

## 2. What mfem-mgis implements for frictionless contact

The `RigidBodyUnilateralContact` constraint without friction model describes
the unilateral contact of an elastic boundary on a rigid body outer surface
(analytic bodies of the factory or implicit surfaces): Signorini conditions
at the contacted nodes, gap measured at the deformed position of the nodes
under the finite strain hypothesis (default) with the curvature term of the
consistent linearization, or at the reference position under the small strain
hypothesis. The candidate rows are node-local by construction, hence
parallel-friendly without coarse couplings.

The contact condition is handled by an **explicit active-set method**
(`updateActiveSet` / `releaseTensileRows`): the candidate rows are exposed to
the solver as equalities for the active set, the membership being decided at
the active-set iterations from the tension of the carried force and the
penetration of the gap, with tolerance guards and stagnation fallbacks. The
complementarity is exact at the fixed point of the active-set iteration: the
nodes of the active set lie on the outer surface (gap zero) and the released
rows carry no force.

The enforcement is **exact, not iterative on the forces**, and offers two
routes:

- `Elimination` (default): the active rows are slaved, the reduced system has
  no multiplier unknown and stays symmetric positive definite (CG +
  BoomerAMG available); the contact forces are recovered a posteriori;
- `LagrangeMultipliers`: the active rows are the rows of the coupled
  Karush-Kuhn-Tucker system and the multipliers are its exact unknowns; the
  system is indefinite and requires a direct solver.

The inner resolution is a Newton iteration (quadratic convergence) on the
reduced or coupled system; the active-set loop stops when the membership
stabilizes. For frictionless contact there is **no augmentation or penalty
parameter at all**: the only parameters are the elimination pivot tolerance,
the nonlinear tolerances and `MaximumActiveSetIterations`. There is no dual
fixed-point iteration on the contact forces, hence no projection loop and no
parameter range to control.

The paper's acceleration family is present in this library for the *friction*
path: the outer Uzawa iteration of the augmented Lagrangian friction law
accepts the `Acceleration` parameter, whose valid values include `CrossSecant`
(the Ramière vector secant, `CrossSecantAcceleration.cxx`), `UAnderson`,
`Steffensen`, …; and the accelerated semi-multipliers, which are affine
combinations that may leave the Coulomb ball, are re-projected by the return
mapping of the next update — the same "accelerate, then project" principle
the paper establishes for the contact forces.

## 3. Point-by-point comparison

| Aspect | Paper (splitting + acceleration) | mfem-mgis (exact enforcement) |
|---|---|---|
| Contact condition | Projection Π_{ℝ+} inside the dual update; the active set emerges from λ = 0 | Explicit active-set method; membership decided combinatorially, rows exposed as equalities |
| Linear system solved | Standard stiffness K only, constant, factorization reused | `Elimination`: reduced SPD system, re-assembled when the active set changes; `LagrangeMultipliers`: full saddle-point KKT (what the paper avoids) |
| Parameters | ρ (Uzawa) or k_N (penalty), classical convergence bounds removed by Crossed-Secant | None for frictionless contact (exact rows); parameter-unboundedness is structurally moot |
| Convergence | Linear fixed-point, accelerated to machine precision, parameter-independent | Quadratic Newton on the equilibrium + finite active-set iterations |
| Exactness | Uzawa: exact in the limit; penalty: approximate (k_N) | Exact multipliers (LM route) or exact slaving (Elimination route) |
| Active-set iterations | None (projection identifies the set) | Explicit loop with tolerance guards and stagnation fallbacks |
| HPC story | Only stiffness solves + factorization reuse → multi-domain strong scaling; the saddle-point is the bottleneck | `Elimination` route: no saddle-point, SPD reduced system, CG + BoomerAMG; LM route: direct solver for the indefinite KKT |
| Finite strains / curvature | Small strains, linear elasticity | Finite strains (default) with deformed gap and curvature term; small strain option |
| Contact pairing | Two deformable bodies, node-to-node and node-to-surface | Elastic boundary on a rigid body outer surface (analytic or implicit), node-local rows |
| Friction | Left as future work | Reproduced and validated (Code_Aster R5.03.52, augmented Lagrangian + Uzawa loop + acceleration) |

## 4. Reading

The two approaches answer different questions. The paper optimizes the
* economics of the solve* at large scale: keep the standard stiffness matrix,
reuse its factorization, iterate on the forces with an accelerated projected
update. This library optimizes the *exactness of the enforcement*: the
complementarity is resolved exactly at the fixed point (active-set equalities
and exact multipliers or exact slaving), at the price of re-assembling the
system when the active set changes and, on the Lagrange multipliers route, of
solving the saddle-point system the paper attacks.

The consequences for this implementation:

- The paper's central contribution (parameter-unbounded convergence) has no
  counterpart to improve here for frictionless contact: we have no
  augmentation or penalty parameter to free. Its acceleration machinery is
  already in the library, for the friction Uzawa loop, where a dual fixed
  point does exist; the "accelerate then project" structure of the paper is
  the one of the friction loop (re-projection of the semi-multipliers).
- The paper's solve-step economics (constant matrix, factorization reuse)
  are the argument of a future third enforcement strategy for frictionless
  contact — an Uzawa splitting with Crossed-Secant applied before the
  projection, Algorithm 1 of the paper — which would avoid the re-assembly of
  the reduced system at each active-set iteration of the `Elimination` route
  and the saddle-point of the `LagrangeMultipliers` route. The pieces exist
  in the library (the acceleration algorithms including `CrossSecant`, the
  projection/re-projection machinery of the friction loop, the node-local
  rows); such a strategy would be an addition, not a replacement: the exact
  routes remain the acceptance routes (reliability first).
- The paper's penalty splitting confirms a deliberate choice of this library:
  no penalty contact formulation is implemented (the exact rows replace it);
  the paper itself frames the penalty as approximate and conditioning-limited,
  its contribution being to make it usable at large k_N.
- The paper's scope (frictionless, small strains, linear, two deformable
  bodies) is strictly included in what this library covers (finite strains,
  curvature, rigid-body outer surfaces, friction); its multi-domain parallel
  insight (factorization reuse across splitting iterations) matches the
  scalability story of the `Elimination` route (SPD reduced system, iterative
  solvers).

## 5. Actionable notes

- This direction is tracked as issue #594 (constant-stiffness contact splitting:
  accelerated quasi-Newton resolution of the unilateral constraint, the
  force-as-load route of the FrictionForce history combined with the splitting of
  the paper);
- Cite the paper in the theory manual, frictionless contact section, as the
  reference of the iterative splitting alternative and of the Crossed-Secant
  lineage already used by the friction acceleration (the library's
  `CrossSecantAcceleration` is the method of its reference [48]).
- If a frictionless Uzawa-splitting strategy is ever added (very large
  multi-contact problems, factorization reuse), Algorithm 1 of the paper with
  the Crossed-Secant acceleration applied before the projection is the
  reference; the projection-after-acceleration step is mandatory (the
  accelerated iterates leave the admissible set).
- The paper's out-of-range results (ρ = 1e18 behaving like the penalty
  parameter) are a warning for the friction Uzawa loop at marginal nodes: the
  `CrossSecant` acceleration option is already exposed for exactly this
  regime, and the tolerance study of the reproduction (§15.9-§15.11 of
  `progress-friction-impl.md`) plays the same role on the friction side.