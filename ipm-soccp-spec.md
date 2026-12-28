# Specification: the incremental SOCCP of the frictional contact constraint

> Prerequisite specification of issue #599 (interior point alternative to the
> augmented Lagrangian friction resolution), following the pattern of
> `aster-algorithm-spec.md`: where the documentation and the sources
> disagree, the sources win. The reference of the algorithm is V. Acary,
> P. Armand, H. M. Nguyen, *Solving contact problems with Coulomb friction
> using an interior point algorithm and path following techniques*, CMAME 461
> Part C, 2026, 119227 (hal-05551912), the study note is
> `study-ipm-friction-contact.md`. This document fixes the formulation the
> Phase 0 prototype implements and the Phase 1 integration must match.

## 1. Scope

The specification covers the **incremental quasi-static** frictional contact
problem at the Newton level of the constrained Newton solver: the linearized
equilibrium of the structure coupled to the Signorini and Coulomb laws at the
contacted nodes, the slip being measured from the beginning of the time step
(the library's convention). It does not cover the dynamics, the impact laws
and the velocity-level Moreau viability of the paper (sections 2.1-2.2 of
the paper): the quasi-static reduction is section 3 below.

The paper's formulation is at the velocity level. The reduction to the
incremental setting is the standard one of the linear discrete Coulomb
problem (the paper's references [5]-[6]: Acary & Cadoux 2013; Acary, Cadoux,
Lemaréchal & Malick 2011): the velocity-level normal complementarity
`0 <= u_N perp r_N >= 0` becomes the displacement-level Signorini condition
`0 <= g perp P >= 0` on the gap, and the velocity-level Coulomb inclusion
`-u_T in N_D(mu r_N)(r_T)` becomes the same inclusion on the slip increment
`-s in N_D(mu P)(T)`. The cone structure, the de Saxcé modification and the
Jordan algebra are unchanged: the interior point machinery applies verbatim.

## 2. Conventions fixed from the sources

### 2.1 The library conventions (src/RigidBodyUnilateralContact.cxx)

- the contact normal `n_r,i` points **from the structure into the rigid
  body** (the orientation of `buildCandidateRows` makes the initial gap
  positive); the constraint row of the node is `h_i n_r,i . u_i <= h_i
  g_i(t, u_i)`, the gap `g_i` being measured at the deformed position of the
  node under the finite strain hypothesis (branch 582: the rows are refreshed
  at each Newton iteration, `refreshConstraintRows`, so the linearized row
  is the tangent of the continuous constraint);
- the normal contact force `P_i >= 0` is the **compression** force, in
  physical units: the multiplier of the exposed normal row times the row
  norm (`computeContactReaction`: "the physical force carried by a row is
  its multiplier multiplied by the norm of the row"); a row is released when
  the force it carries is tensile (`P_i < -tol`);
- the slip is the tangential component, with respect to the contact normal,
  of the displacement since the beginning of the time step:
  `s_i = P^tau (u_i - u_ref,i)`, `P^tau = I - n_r,i ⊗ n_r,i`, expressed in
  the tangent basis `(t_1, t_2)` (`computeSlip`, `updateFrictionState`);
- the augmented semi-multiplier is `h_i = Lambda_i + rho_t_bar s_i` in the
  tangent basis; the status is stick when `|h_i| <= 1`, slip otherwise;
  for a sticking node `Lambda` is read from the tangential row multipliers
  (`h[k] = forces[exposed_t + k] / (mu P)`: the tangential constraint force
  divided by the Coulomb bound), for a slipping node it is the stored
  semi-multiplier projected on the tangent basis;
- the friction force of a slipping node is the **saturated load**
  `mu P_i tau_i`, `tau_i = h_i / |h_i|`, which enters the residual as
  `+mu P tau` (`addFrictionContribution`); the physical friction force of
  the rigid body on the structure is the opposite of the accumulated
  conjugate force (`computeContactReaction`): `T_i = -mu P_i tau_i`, i.e.
  **opposite to the slip** (`s_i` parallel to `tau_i` at the slip fixed
  point: `s` parallel to `h`, see the fixed-point analysis of section 3.3);
- the semi-multiplier update is the projection onto the unit ball,
  `Lambda <- Proj_B(0,1)(h)`, the fixed point of the augmented Lagrangian
  iteration; the outer iteration is accelerated (UAnderson by default).

### 2.2 The paper conventions (hal-05551912)

- the reaction `r_i = (r_i0, r̄_i)` lives in the Coulomb cone
  `K_mu = {(p, t) : |t| <= mu p}` (dimension `d` = 2 in 2D, 3 in 3D; the
  normal component `r_i0 = P >= 0` is the compression, the tangential
  component `r̄_i = T` the friction force, equation (9));
- the kinematic vector `u_i = (u_i0, ū_i)` is the relative velocity at the
  contact point in the contact frame (equation (4)); the de Saxcé-Feng
  modification is `Phi(u)_i = (mu |ū_i|, 0, ..., 0)^T` (section 2.1,
  equation (16)-(17)): the unified law is
  `K_mu ni r ⊥ u + Phi(u) in K_mu*`, `K_mu* = {(z_0, z̄) : mu |z̄| <= z_0}`;
- the `P_mu` change of variables (`P_mu` block diagonal, blocks
  `diag(1, mu_i, ..., mu_i)`: `u <- P_mu u`, `H <- P_mu H`, `w <- P_mu w`,
  `r <- P_mu^-1 r`) sets all the friction coefficients to one: the cones
  become the self-dual Lorentz cones `K = {(x_0, x̄) : |x̄| <= x_0}` and the
  complementarity is the Jordan product `u ∘ r = 0` (appendix A:
  `x ∘ y = (x_0 y_0 + x̄·ȳ, x_0 ȳ + y_0 x̄)`, arrow matrices `Arw`,
  determinants `det(x) = x_0^2 - |x̄|^2`, inverses, quadratic representations
  `Q_x`);
- the auxiliary variable `s_i = ell(u)_i = |ū_i|` decouples the non-smooth
  norm from the Jordan product, `E` the block diagonal matrix of the blocks
  `(1, 0, ..., 0)^T`: the model is (equation (22))
  `M v + f = H^T r`, `H v + w + E s = u`, `s = ell(u)`, `u ∘ r = 0`,
  `(u, r) in K^2`, reduced to (equation (24)) `W r + q + E s = u`,
  `s = ell(u)`, `u ∘ r = 0`, `(u, r) in K^2` with `W = H M^-1 H^T`,
  `q = w - H M^-1 f`.

## 3. The incremental SOCCP

### 3.1 The problem

At a Newton iterate of the constrained Newton solver, with the current
estimate `u_k` of the displacements, the tangent stiffness `A` (the
linearization of the equilibrium, symmetric positive definite on the
constrained subspace for the elastic materials), the residual
`res = f_ext - f_int(u_k)`, the candidate rows of the contacted nodes
(normal rows `h_i n_r,i`, tangent rows `t_k` of the node basis), the gaps
`g_i = g_i(t, u_k)` (row right-hand sides, refreshed) and the reference
displacements `u_ref,i` (beginning of the time step,
`initializeFrictionState`), the incremental contact-friction problem is:

find the displacement correction `du` and, per candidate node `i`, the
reaction `r_i = (P_i, T_i)` and the slip `s_i`, such that

1. **equilibrium**: `A du = res - sum_i (P_i n_r,i h_i-scaling - T_i)` —
   the contact actions of the rigid body on the structure: the normal
   reaction `P_i >= 0` along `-n_r,i` (the node is pushed away from the
   body), the friction `T_i` opposite to the slip;
2. **kinematics**: the clearance `gamma_i = g_i - (row direction) . du >= 0`
   (the linearized non-penetration: the clearance at `u_k` minus the
   displacement along the normal) and the slip increment
   `sigma_i = s_i(u_k + du) - s_i(u_k)` (the slip since the beginning of
   the time step is linear in `u`: the slip of the SOCCP is the total slip
   `s_i(u_k + du)` measured from `u_ref,i`, the increment relative to `u_k`
   being the correction);
3. **complementarity** (per node, section 3.2): the Signorini condition on
   `(gamma_i, P_i)` and the incremental Coulomb law on `(s_i, T_i)`, in the
   unified de Saxcé form.

### 3.2 The unified complementarity (the SOCCP)

Work in the rescaled variables of the paper (`P_mu` change of variables,
all cones are the standard Lorentz cones, `mu = 1`):

- rescaled reaction: `rt_i = (P_i, T_i / mu) in K` (cone:
  `|T_i / mu| <= P_i`, i.e. `|T_i| <= mu P_i`: the Coulomb bound);
- rescaled kinematic vector: `ut_i = (gamma_i, mu sigma_i)`;
- de Saxcé term: `wt_i = ut_i + E_i s_i`, `s_i = |mu sigma_i| = mu |sigma_i|`
  (the auxiliary variable: the norm of the tangential part of `ut`, the
  non-smooth term `s = ell(u)`);
- **complementarity**: `wt_i ∘ rt_i = 0` (Jordan product), with
  `(wt_i, rt_i)` in the interior of the cones for the barrier iterations.

In the physical variables (no rescaling), the Jordan product reads, per
node, the two component equations:

- **scalar part**: `(gamma_i + mu |sigma_i|) P_i + sigma_i . T_i = 0`;
- **vector part**: `(gamma_i + mu |sigma_i|) T_i + mu^2 P_i sigma_i = 0`;
- **cone**: `|T_i| <= mu P_i`, `P_i >= 0`, `gamma_i >= 0`.

### 3.3 Equivalence with the three-state law

The complementarity of section 3.2 encodes exactly the disjunctive law of
the paper (equation (15)) and of the library (section 2.1), contact closed
(`gamma_i = 0`, i.e. the node on the outer surface):

- **stick** (`sigma_i = 0`, `|T_i| <= mu P_i`, `P_i >= 0`): the scalar part
  is `0 = 0`, the vector part is `0 = 0`; the cone is the Coulomb bound.
  In the library this is the node whose tangential rows are exposed (the
  slip vanishes) and whose tangential multipliers carry the friction force
  (`T_i` = the tangential row force, `|T_i| <= mu P_i` the bound read from
  the normal multiplier);
- **slip** (`|T_i| = mu P_i`, `T_i = -mu P_i sigma_i / |sigma_i|`,
  `P_i > 0`): the scalar part: `mu |sigma| P - mu P |sigma| = 0`; the
  vector part: `mu |sigma| (-mu P sigma/|sigma|) + mu^2 P sigma = 0`. The
  rescaled reaction is on the cone boundary, `rt_T = -P sigma/|sigma|`
  antiparallel to the rescaled slip (the paper: `ū_i = alpha r̄_i`,
  `alpha < 0`). In the library this is the slipping node: the saturated
  load `mu P_i tau_i` enters the residual with `tau_i = h_i/|h_i|` parallel
  to `sigma_i` at the fixed point of the projection iteration
  (`Lambda = Proj(h)`, `h = Lambda + rho sigma` forces `sigma` parallel to
  `h` at the fixed point: `sigma` parallel to `Lambda` parallel to `tau`),
  so the physical friction force `T_i = -mu P_i tau_i` is opposite to the
  slip, as required by Coulomb;
- **take-off** (`P_i = 0`, hence `T_i = 0`, `gamma_i >= 0`): both parts are
  `0 = 0`; the dual cone membership `wt_i in K*` reads
  `mu |sigma_i| <= gamma_i + mu |sigma_i|`, i.e. `gamma_i >= 0`: the node
  is clear of the body. In the library this is the released row.

The Moreau maximum dissipation principle (the paper, equation (14)) is the
slip branch: `T_i` maximizes `-z . sigma_i` over the disk `|z| <= mu P_i`,
i.e. `T_i = -mu P_i sigma_i / |sigma_i|`.

### 3.4 The linearized system (Newton level)

Eliminating `du` between the equilibrium and the kinematics gives the
reaction-only (reduced) form of the paper (equation (24)), in the rescaled
variables, with `wt` the modified kinematic vector (`wt = ut + E s`):

`W rt + q_t + E s = wt`, with `W = B_t A^-1 B_t^T` (the Schur complement:
the flexibility of the structure at the contact points, `B_t` the rescaled
row matrix: the normal rows carrying the unit contact normal reversed, the
normal pointing from the rigid body into the structure, the tangent rows
scaled by `mu_i`), `q_t = P_mu (w_t + B A^-1 res)` (the gap-driven term,
section 3.5), `s = ell(wt)` (`s_i = |mu sigma_i|`), `wt ∘ rt = 0`,
`(wt, rt) in K^2`.

The extended form (the paper, equation (22)/(34), the form the implementation
uses to keep the sparsity of `A` and `B`) is the coupled system

`A du - B_t^T rt = -res`, `B_t du + w_t + E s = wt`, `s = ell(wt)`,
`wt ∘ rt = tau e` (barrier), `(wt, rt)` in the interior of the cones,

whose Jacobian (the paper, equation (35)) is

```
[  A      -B_t^T     0     0  ]
[ -B_t      0        I    -E  ]
[  0        U        R     0  ]
[  0        0       -L     I  ]
```

with `U = Arw(wt)` and `R = Arw(rt)` the block-diagonal arrow matrices of
the Jordan product (the `nd x nd` blocks), `L` the `n x nd` block-diagonal
matrix of the blocks `(0, w_t_i / |w_t_i|)` (the semi-smooth derivative of
`ell` at the modified vector: the tangential block is `mu sigma_i / |mu
sigma_i| = sigma_i / |sigma_i|`, regularized as the paper: exact zeros of
`sigma` are rare), and `E` the injection of `s` in the normal components.
The friction coupling `J_u^f` of the augmented Lagrangian route and the
consistent slip tangent have no counterpart here: the dependence of the
friction force on the normal force is structural in the `(U, R)` blocks.

### 3.5 The gap-driven kinematic term (the RR-7727 construction)

The paper's reference [5] (V. Acary, F. Cadoux, *Applications of an
existence result for the Coulomb friction problem*, RR-7727, INRIA 2011)
gives the incremental form of the position-level Coulomb problem: with the
gap `g(t) = H(t) q(t) + b(t)` (equation (23)) and the backward Euler
problem (equation (26)), the modified incremental gap (equation (27))

```
g̃_{k+1} = g_{k+1} - (I - e_k e_k^T) g_k
```

turns the position-level law `C_g` (Definition 5) into the velocity-level
cone on `g̃_{k+1}` (equation (28)), with `w = b(t_{k+1}) - (I - e_k e_k^T)
g_k` the gap-driven term of the kinematic relation `H v + w = u`.

**Reading of the projection.** The report prints the projector of (27) as
`e_k^T e_k`; read literally (inner product of the unit normal with itself)
it degenerates to the scalar 1. Definition 1 defines the tangential part of
`x` as `x_T = x - (x . e) e = (I - e e^T) x`, and the sentence preceding
(27) ("writing the Coulomb law at the position level in an incremental way
on the tangential part") requires the tangent plane projection: the term is
the outer product `e_k e_k^T`, `(I - e_k e_k^T) g_k` being the tangential
part of the previous gap. With `e` frozen within the increment this gives
`g̃_N = g_{k+1,N}` (the projection annihilates the normal part of `g_k`)
and `g̃_T = g_{k+1,T} - g_{k,T}`: stick (`g̃ = 0`) is the vanishing of the
tangential slip with respect to the previous gap, sliding makes `r_T`
antiparallel to `g̃_T`, take-off (`g̃_N >= 0`) the current gap open --
exactly the incremental form of `C_g`. The "contact status selection"
reading (subtract `g_k` only on the rows of a given status) is excluded:
the status of the step is a consequence of the law, not an input to it.

**Transcription to the library.** The gap input of the kinematic term is the
physical gap at the current estimate, recovered from the stored row gaps as
`(row . u - row_gaps) / (h sigma)`: the refreshed row gaps store
`row . u - h sigma d` (the row action at the same estimate) and the frozen
ones (small strain hypothesis) `-h sigma d`, the linearized gap at the
current estimate in both cases. The library solves for the displacement
correction `du` at a Newton iterate, the slip being measured from the
beginning of the time step (`initializeFrictionState`, `computeSlip`): the
stick reference `(I - e_k e_k^T) g_k` (the tangential position at the
reference) is encoded by that measurement, the total slip
`sigma_i(u) = P^tau (u_i - u_ref,i)` being `g_T(u) - g_T(u_ref)`. At the
Newton iterate, with `g_i` the gap and `sigma_i^k` the slip at the current
estimate, the clearance and the slip at the corrected displacement are
`gamma_i(du) = g_i - n_r,i . du_i` and `sigma_i(du) = sigma_i^k + t_k .
du_i`. The kinematic equation `B_t du + w_t + E s = wt` (`wt = ut + E s`)
reproduces them if and only if

```
w_t_i = (g_i, mu_i sigma_i . t_1, mu_i sigma_i . t_2, ...)
```

i.e. the normal block is the rigid body bias `b(t_{k+1})` (the normal part
of the previous gap projected out) and the tangential block is `mu` times
the current tangential gap minus the stick reference, rescaled like the
tangential rows by the paper's `P_mu` change of variables. At the first
Newton iterate of a time step the slip is reset (`sigma^k = 0`) and `w_t`
reduces to the normal block; during the iteration, and under the
carry-over of the friction state, it tracks the slip.

**The normal row sign.** The paper's equilibrium `M v + f = H^T r` with `r`
in the Coulomb cone (`r_N = P >= 0`, the compression) makes the contact
action of the body on the structure `H^T r`; the library's contact action
is `-P_i n_r,i + T_i` (`n_r,i` pointing from the structure into the body,
`row_normals`). Hence the normal rows of `B_t` (=`H`) carry `−n_r,i`, the
normal pointing from the rigid body into the structure, and `B_t^T rt =
−P n + Σ_j T_j t_j`; the tangential rows `+mu t_k` are unchanged. The
B4a.2 first cut carried `+n_r,i`, which contradicts both this equilibrium
and the kinematic equation above: corrected with this increment.

**Updated Lagrangian note.** RR-7727 projects with `e_k` (the normal at the
slip reference) but evaluates the cone at `e_{k+1}`; the library projects
the slip with the tangent basis of the current estimate (the rows and the
normals are refreshed at each Newton iteration, branch 582). Within an
increment this is the standard approximation; the B4a.4 end-to-end run
locks the residual effect. Implemented by
`RigidBodyUnilateralContact::buildInteriorPointContactRows` (the `slips`
argument), validated by `InteriorPointContactRowsTest`.

## 4. The Mehrotra interior point iteration

Instantiation of the paper's Algorithm 1 on the system of section 3.4
(extended form; the reduced form is the same with `W` dense):

1. **stopping test** (the paper, equation (38)): the max of
   `|A du - B_t^T rt + res|_inf`, `|B_t du + w_t + E s - wt|_inf`,
   `|s - ell(wt)|_inf`, `max_i |wt_i ∘ rt_i|` (the Jordan product norm);
   the algorithm also fails on a step length below `1e-11`;
2. **barrier**: `tau <- wt^T rt / n` (the duality gap; `n` the number of
   candidate nodes; at the barrier iterates `wt ∘ rt = tau e`, so
   `wt^T rt` is the sum of the scalar parts of the Jordan products);
3. **predictor gate**: if `|s - ell(wt)|^2 >= c1 |wt ∘ rt|^2` (the paper,
   step 3: the non-smooth residual stalls against the complementarity),
   skip the predictor: `sigma <- 0.998`, no affine correction;
4. **affine step**: solve the Jacobian system with the right-hand side
   `-G(du, rt, wt, s)` (the residual of the barrier system with `tau = 0`
   for the complementarity block); the fraction-to-the-boundary step length
   `alpha_a` (the greatest `alpha` in `(0, 1]` keeping
   `(rt, wt) + alpha (drt, dwt)` in the cones); `tau_a <- (wt + alpha_a
   dwt)^T (rt + alpha_a drt) / n`;
5. **centering**: `beta <- max(1, eta2 alpha_a^2)` if `tau > eta1`, else
   `beta <- eta3`; `sigma <- 0.998 min(1, (tau_a/tau)^beta)`; if
   `sigma >= c2`, cancel the affine correction (`dwt ∘ drt <- 0`);
6. **corrector**: solve the same Jacobian with the right-hand side
   `-G + (0, 0, -dwt ∘ drt + sigma tau e, 0)^T` (the paper, equation
   (37)); the fraction-to-the-boundary step length `alpha` (the greatest
   `alpha` keeping `(rt, wt) + alpha (drt, dwt)` in
   `(1 - gamma)(rt, wt) + K`, the fraction-to-the-boundary rule);
7. **update**: `gamma <- gamma1 + alpha gamma2`;
   `(du, rt, ut, s) <- (du, rt, ut, s) + alpha (d du, drt, dut, ds)`.

The parameters of the paper (section 5): `eta1 = 1e-10`, `eta2 = 3`,
`eta3 = 1`, `gamma1 = 0.9`, `gamma2 = 0.09`, `c1 = 1`, `c2 = 0.5`,
`gamma = 0.99` initially; the tolerances between `1e-3` and `1e-14`. The
Jordan algebra primitives are those of the paper's appendix A, per cone of
dimension `d` (`d = 2` in 2D, `d = 3` in 3D): the arrow matrix
`Arw(x) = [[x_0, x̄^T], [x̄, x_0 I]]`, the product
`x ∘ y = (x_0 y_0 + x̄·ȳ, x_0 ȳ + y_0 x̄)`, the determinant
`det(x) = x_0^2 - |x̄|^2`, the inverse `x^-1 = det(x)^-1 (x_0, -x̄)` (the
reflexion `R = diag(1, -1, ..., -1)`), the quadratic representation
`Q_x = 2 x x^T - det(x) R`.

## 5. The starting point

The paper starts from `wt_i = rt_i = (1.0, 0.1, ..., 0.1)^T` (dimensionless,
strictly interior: `|0.1...| < 1`), `s_i = |w_t_i|`, `du = M^-1 (B_t^T rt -
res-ish)`. In the library's physical units the starting point must be built
from the current state (the study note, risk 2):

- the normal forces: `P_i` from the previous time step's multipliers (the
  friction state carry-over of `initializeFrictionState`) or a characteris-
  tic force scale (the row weights `h_i` times a typical traction), strictly
  positive;
- the semi-multipliers: `Lambda_i` carried over from the previous step,
  re-interiorized: `T_i = mu P_i Lambda_i` with `|Lambda_i| < 1` strictly
  (the return mapping of the AL state is the natural interior point: the
  library stores the projected semi-multipliers, within the unit ball by
  construction, the boundary case `|Lambda| = 1` being re-interiorized by a
  factor `(1 - epsilon)`);
- the slips: reset at the beginning of the step (`sigma_i = 0`), hence
  `ut_i = (gamma_i, 0)`; the strict interiority of the normal component
  requires `gamma_i > 0` or the barrier... the take-off nodes start with
  `gamma_i > 0` (clearance) and `P_i` small but positive (the barrier keeps
  `P_i > 0` until `tau -> 0`: the path brings the force to zero, the status
  is never decided combinatorially);
- the kinematic vector: `ut_i = (gamma_i, mu sigma_i)` with the slips reset
  at the beginning of the step (`sigma_i = 0`, hence `wt_i = (gamma_i, 0)`),
  `gamma_i` the refreshed clearance at `u_k` (strictly positive for the open
  nodes; for the active nodes the row is an equality at the solution:
  `gamma_i = 0` at the end, but the barrier iterates stay strictly
  interior: the starting `gamma_i` is the clearance at `u_k`, positive
  except at the nodes already on the surface, which start at
  `gamma_i = epsilon_scale`);
- `du = A^-1 (res - B_t^T rt)` (the paper: `v = M^-1 (H^T r - f)`).

The Slater diagnostic (the paper, equation (25): the optimum of
`maximize t` subject to `B_t du + w_t - t e = wt`, `t <= 1`, `wt in K` is
`1` if and only if the Slater hypothesis holds) is implemented as a
diagnostic of the resolution: a failure signals the strictly feasible set
is empty (the friction coefficients too large for the configuration), which
no interior point method can resolve.

## 6. Phase 0 validation protocol

The prototype (standalone, no mfem-mgis integration) implements sections
3-5 on the reduced form (dense `W`, the subproblems of the paper are small)
and is validated on:

1. **manufactured problems with known solutions**: one to four contact
   points, small linear systems, the three states and the transitions
   (stick at the bound, slip, take-off, stick-to-slip flip), the reference
   solutions by brute-force enumeration of the state combinations (the
   combinatorial problem the paper solves without enumerating);
2. **the Gauss-Seidel cross-check**: the condensed problems of
   `RigidBodyCoulombFrictionTest` (the reference forces of the test are
   given by a non-linear Gauss-Seidel algorithm on the condensed problem —
   the same solver family as the paper's NSGS reference): the same
   equilibrium/kinematics data, the IPM solution matched against the
   Gauss-Seidel solution;
3. **the convergence order**: the Mehrotra iteration is superlinear near
   the solution (the paper: the semi-smooth Newton step gives at least
   superlinear convergence): the residual history per iteration is recorded
   and the order measured;
4. **the path geometry**: the states emerge from the path (the cone
   membership of `(rt_i, ut_i)` along the iterations): the take-off/stick/
   slip sequence of a transition problem is recorded and compared with the
   brute-force reference.

## 7. Open points for the Phase 1 integration

- the residual-side signs of section 3.1 item 1 (the equilibrium
  `A du = res - sum_i (P_i n_r,i - T_i)` in the library's
  `A x + C^T lambda = f` convention, the friction load entering the
  residual as `+mu P tau`): the row side is fixed by section 3.5 (the
  normal rows carry `-n_r,i`, `w_t = (g_i, mu_i sigma_i^k)`, so that the
  extended system of section 3.4 reproduces section 3.1); what remains is
  the transcription of `res` into the solver residual convention
  (`r = f_int - f_ext - F_contact`, `x <- x - c`), to be fixed against the
  code at the implementation of the wiring (B4a.3/B4a.4), the mathematical
  content of sections 3.2-3.4 being convention-free;
- the row scaling: the library's rows are scaled by the node scale `h_i`
  (the row norms); the rescaling `P_mu` of the tangential rows composes
  with it (the tangent rows scaled by `mu_i h_i`);
- the finite strain hypothesis: the gaps and the normals are refreshed at
  each Newton iteration (`refreshConstraintRows`, branch 582): the SOCCP
  data (`w_t`, `B_t`, the residuals) are rebuilt at each refresh, the path
  following restarts from the current state (the outer Newton loop
  re-linearizes, the paper's "linearization if needed");
- the essential degrees of freedom: a candidate row wholly determined by
  the Dirichlet boundary conditions is withheld (the library's rule): the
  node carries no reaction unknown, its friction force is the boundary
  reaction;
- the parallel: the cone blocks are node-local, hence processor-local; the
  extended system is assembled on the Lagrange multipliers route plumbing
  (UMFPack sequential, MUMPS parallel); the Elimination route is not
  available under the IPM resolution (the study note, risk 6);
- the friction-aware prediction (issue #593) and the chatter layer: the
  prediction would read the path state at the current `tau` (or the AL
  state under the hybrid switch); the chatter detections become
  observations of the path geometry (the study note, risk 7).

## 8. Reading

The specification is the contract between the paper and the library: the
formulation of section 3 is the augmented Lagrangian law of section 2.1 in
the conic variables of section 2.2 — the same fixed point, the same three
states, the same Coulomb bound, resolved by path following instead of by
projection. The equivalence of section 3.3 is the acceptance criterion of
the implementation: the interior point solution must reproduce the
disjunctive law of the paper (equation (15)) node by node, as the augmented
Lagrangian fixed point does.
## 9. Phase 1 design: the friction-only resolution (scope 1)

> Design fixed during the Phase 1 implementation. It refines the scope 1
> description of the study note (`study-ipm-friction-contact.md`, section
> 4.1), which predated the derivation below: with the normal rows exact,
> the tangential object of the interior point method is a **ball section
> of the cone**, not a Lorentz cone, and the Mehrotra predictor-corrector
> of the paper does not apply verbatim. The faithful scope 1 scheme is the
> log-barrier homotopy on the same central path; the full Mehrotra
> machinery is recovered at scope 2 (section 4), where the normal
> complementarity is a variable of the system.

### 9.1 The tangential system at the Newton level

With the contact statuses frozen (the active-set loop of the constrained
Newton solver), the normal rows exact (the active nodes carry the equality
`h_i n_r,i . u_i = h_i g_i`, the normal forces `P_i >= 0` read from the
multipliers), and the friction resolved monolithically, the unknowns of
the resolution are the displacement correction and the friction forces
`T_i` of the active nodes (physical units, in the tangent basis, the force
the rigid body exerts on the structure). With `r_0` the residual without
the friction loads (the solver convention: `r = f_int - f_ext - F_contact`,
the Newton correction `c = J^-1 r`, `x <- x - c`, the friction load
entering `r` as `+mu P tau = -T`, see `addFrictionContribution`):

- **equilibrium**: `A du + sum_i T_i = r_0` (`A` the structural tangent
  condensed by the normal rows);
- **kinematics**: the slip of the active node `i` at the corrected
  displacement: `sigma_i(du) = sigma_i^k + S_i du` (`sigma_i^k` the slip
  at the current estimate, `S_i` the tangential projection rows, the slip
  being measured from the beginning of the time step);
- **perturbed Coulomb law** (the log barrier of the ball `D(c_i)`,
  `c_i = mu P_i` the cone radius frozen at the current normal force):
  `sigma_i(du) + mu_b g(T_i) = 0`, `g(T) = 2 T / (c^2 - |T|^2)` (the
  gradient of `-log(c^2 - |T|^2)` up to the factor 2), with
  `|T_i| < c_i` at every iterate;
- the nodes with `P_i <= 0` carry no friction (`c_i = 0`, `T_i = 0`,
  excluded from the system), as in the augmented Lagrangian law.

The system is square and smooth at fixed `mu_b > 0`: the Newton matrix is

```
[ A   D ]       D the load distribution (identity blocks)
[ S  mu_b H ]   H = dg/dT = 2 [(c^2 - |T|^2) I + 2 T T^T] / (c^2 - |T|^2)^2
```

`A` symmetric positive definite and `H` symmetric positive definite at
`|T| < c`: the coupled matrix is the saddle-point structure of the Lagrange
multipliers route (indefinite, direct solver), the friction forces playing
the role of the multiplier unknowns. The tangential rows of the augmented
Lagrangian route (the stick rows), the saturated loads, the consistent
slip tangent `J_u^f` and the coupling `J_u^c` have no counterpart here:
the Coulomb law is the barrier equation, the stick/slip states are the
limit `mu_b -> 0+` of the path (`sigma_i -> 0` with `|T_i| < c_i`: stick;
`|T_i| -> c_i` with `sigma_i` opposite: slip).

### 9.2 The barrier homotopy (the scope 1 algorithm)

At each call (the active-set iteration, in place of the augmented
Lagrangian state update):

1. **start**: `T_i` warm-started from the previous state, re-interiorized
   (`|T_i| <= (1 - eps) c_i`), `sigma_i` at the current estimate,
   `mu_b^0 = theta max_i c_i^2` (`theta ~ 1e-1`: the barrier term
   comparable to the slip scale at the start);
2. **Newton** at fixed `mu_b`: the coupled system above, with the
   fraction-to-the-boundary rule on the balls (the greatest step keeping
   `|T_i + alpha dT_i| <= c_i`, the boundary reached at most at the
   fraction `1 - eps_frac`);
3. **schedule**: `mu_b <- kappa mu_b` (`kappa ~ 1e-1`), back to 2;
4. **stop**: the barrier equations and the equilibrium residual below the
   tolerances and `mu_b <= mu_min` (the target precision of the paper's
   regime: `mu_min ~ 1e-12` in the units of `c^2`).

The path `mu_b -> 0+` is the central path of section 3 restricted to the
tangential section: at `mu_b > 0` the solution is the unique perturbed
equilibrium (the system is strictly monotone: `A` and `mu_b H` positive
definite), and its limit is the Coulomb solution of section 3.3. The
convergence of the homotopy is the classical barrier-method one (linear
in `mu_b`, the Newton iterations quadratic at fixed `mu_b`); the Mehrotra
acceleration of the paper (section 4) requires the cone structure, where
the complementarity system is smooth at `tau = 0`: it is the scope 2
algorithm (section 4), not the scope 1 algorithm.

### 9.3 The integration points (increment 2)

- the driver is called by the constrained Newton solver at the active-set
  iterations of the friction constraints whose friction model selects the
  interior point resolution (the `Resolution` option of the `Coulomb`
  model dictionary, section 4.4 of the study note), in place of
  `ContactConstraintBase::updateFrictionState`;
- the friction forces `T_i` of the active nodes enter the residual as the
  saturated loads of the augmented Lagrangian route do (`addFrictionContribution`
  becomes the load assembly of the driver state), and the friction tangent
  is the barrier Hessian `mu_b H` of section 9.1 (the `J_u^f` coupling
  disappears: the barrier equation couples `T` and `sigma` directly);
- the normal forces `P_i` (the cone radii) are read from the multipliers
  of the coupled system as today, refreshed at the active-set iterations;
- the Elimination route: the driver system is indefinite (the barrier
  Hessian block), hence the interior point resolution requires the
  Lagrange multipliers route (the study note, risk 6);
- the friction-aware prediction (issue #593) reads the driver state
  (`T_i`, the statuses) at the current `mu_b`;
- the states are saved and restored by `revert`/`update` as the
  semi-multipliers are today.

### 9.4 The validation of the design (increment 1)

The standalone driver (no solver integration) is validated on the
manufactured problems with known solutions, the acceptance criterion being
the disjunctive law of section 3.3 at the output:

- the 1D spring case: one active node, the tangential stiffness `k`, the
  equilibrium `k sigma = r_0 - T` (the slip from the reference), the
  stick solution `sigma = 0`, `T = r_0` (valid for `|r_0| <= c`), the slip
  solution `|T| = c`, `sigma = (r_0 - T)/k` opposite to `T`: the homotopy
  must recover both, the state being decided by `|r_0|` against `c`;
- the multi-node coupled cases (2D and 3D tangent bases): the stick/slip/
  mixed states, the friction forces opposite to the slips at the
  saturation, the complementarity `(gamma + mu |sigma|) P + sigma . T = 0`
  at `gamma = 0` (the active nodes);
- the cone radius refresh: the states following the normal forces
  refreshed between the runs (the friction bound self-consistency).

### 9.5 Increment B2: the extended assembly and the orchestration

> Design of the solver integration (issue #599), fixed from the sources:
> the sequential Lagrange multipliers route. The parallel route (the
> HypreParMatrix + MUMPS assembly with the friction blocks, the interleaved
> ordering) is deferred, as in the study note (phase 3).

#### 9.5.1 The extended coupled system

With `nT = n_active n_t` friction unknowns per interior point constraint,
the coupled system of `ConstraintEnforcement::assembleCoupledSystem`
extends from `(Np + R)^2` to `(Np + R + nT)^2`:

```
[ A_pp + B^T W B + T^T H T,   B^T S,             E           ] [du_p]   [-r_p              ]
[ S B,                        0,                 0           ] [dlam] = [S (d~ - B u_p)     ]
[ S_ipm,                      0,                 mu_b H(T)   ] [dT  ] [-(sigma(u) + mu_b g(T))]
```

- `E`, the dependence of the structural residual on the friction forces:
  the load `-T_spatial` enters the residual exactly as the saturated load
  enters the augmented Lagrangian route (`addFrictionContribution`), but as
  a function of the `T` unknowns instead of the frozen statuses. The
  block is (1,2)-only, like the `J_u^f` coupling of the variant 5
  linearization: its assembly follows the same pattern
  (`buildRecordFrictionCoupling` -> the constraint hook, lifted to the
  primary space, scaled by the row scale);
- `S_ipm`, the slip rows: the tangential basis rows of the active nodes
  (`row_normals`, `computeTangentBasis`, `row_dofs`,
  `row_reference_displacements`: `sigma_i = t_k . (u_i - u_ref,i)`), the
  constraint's row machinery;
- `mu_b H(T)`, the barrier Hessian: the block diagonal of
  `InteriorPointFriction::barrierHessian` (symmetric positive definite);
- the friction tangent `J_u^f`, the coupling `J_u^c` and the stick rows
  have no counterpart under this mode: the barrier equation replaces them.

#### 9.5.2 The constraint and enforcement API

The enforcement keeps the multiplier records; the constraint exposes the
friction unknowns through new optional hooks of `ContactConstraintBase`
(default: no friction unknown, the augmented Lagrangian route unchanged):

- `hasInteriorPointFriction() -> bool`;
- `buildInteriorPointFrictionRows(ctx, u, rows) -> bool`: the `S_ipm` rows
  (`nT x Height`, lifted to the primary dofs);
- `buildInteriorPointFrictionLoads(ctx, u, loads) -> bool`: the `E` block
  (`Height x nT`);
- `interiorPointFriction() -> InteriorPointFriction*`: the component (the
  barrier parameter, the Hessian, the barrier residual, the ball step
  bound, the schedule).

A new enforcement method `assembleCoupledSystemWithFriction` (sequential)
assembles the extended system: `assembleCoupledSystem` plus the friction
rows, columns and right-hand side. The solver's sequential branch of
`computeNewtonCorrection` dispatches to it when any constraint carries
interior point friction; the `T` corrections update the friction state
along with the multipliers (`T <- T - c_T`).

#### 9.5.3 The orchestration: the schedule drives the active-set loop

Under this mode, the active-set loop of `solveConstrainedProblem` becomes
the schedule loop of the homotopy:

1. the internal Newton solve iterates on the extended system at fixed
   `mu_b`: each Newton step drives the equilibrium and the barrier
   equations `sigma + mu_b g(T) = 0` together (the monolithic character of
   the method: the friction forces and the displacements are corrected in
   the same solve);
2. `updateFrictionStates` (interior point mode): the cone radii are
   refreshed from the current multipliers (`c_i = mu P_i`,
   `setConeRadii`: re-interiorization against the refreshed balls, zeroed
   inactive nodes, centered new ones), then `advanceSchedule`
   (`mu_b <- kappa mu_b`): when the schedule is not done,
   `friction_moved = true` drives another internal solve at the new
   barrier; when it is done, the friction has settled;
3. the contact membership updates (`releaseTensileRows`,
   `updateActiveSet`) are unchanged: the normal membership remains
   combinatorial under scope 1;
4. the resolution converges when the schedule is done, the active set is
   stable and the residual is within the tolerances: the barrier equations
   converge at each internal solve (the Newton iteration is quadratic at
   fixed `mu_b`, the scope 1 results), and the path follows
   `mu_b -> 0+`.

#### 9.5.4 The rejections, the state and the prediction

- the interior point mode requires the Lagrange multipliers strategy in a
  sequential computation: the Elimination strategy and the parallel
  computations are rejected at the build of the constraint data with an
  explicit message (the extended system is indefinite: the barrier Hessian
  block, as any interior point system);
- the component state (the radii, `T`, `mu_b`) is saved and restored by
  `revert`/`update`, as the semi-multipliers are;
- the friction-aware prediction (issue #593) reads the loads `-T_spatial`
  at the current state: the prediction machinery already handles the
  friction loads, the state being the barrier state instead of the
  projected semi-multipliers.

#### 9.5.5 The validation

The battery of the study note, section 6: `RigidBodyCoulombFrictionTest`
(the interior point mode against the augmented Lagrangian reference
forces, node by node), `Cast3MCoulomb3DTest` (the reactions within
0.4-0.6%), the #586 battery; plus the comparison of the iteration counts
and of the tolerance regimes against the augmented Lagrangian route on the
front-dominated cases, and the exact cases of the scope 1 prototype as
grammar and unit anchors (already in `InteriorPointFrictionTest`).

### 9.6 Implementation notes (the wiring invariants)

The sequential wiring landed with three invariants that the parallel route
(phase 3) shall carry, each root-caused on the `RigidBodyCoulombFrictionTest`
deep shear case:

1. **the anchor of the schedule**: the initial barrier `mu_b^0` is the
   largest of three anchors: the complementarity product `|sigma| c` (the
   Mehrotra gap at the start), the scale anchor `c max(1, |sigma|)`
   (self-conditioning in physical units, `c << 1`, where the barrier
   Hessian is `~ 2/c >> 1`), and the conditioning anchor
   `barrier_stiffness c^2 / 2` (`barrier_stiffness = 1e3`: the barrier
   Hessian at the center of the balls is `theta barrier_stiffness`, the
   coupled system is well-conditioned at the first Newton step when the
   radii are of order one). A weakly conditioned start makes the first
   Newton step overshoot the balls (the linearization is nearly tangent
   to the root), pin the forces at the machine-precision margin, and turn
   the Newton iteration into a crawling sequence (the residual descends
   by halving for dozens of iterations): this was root-caused on the unit
   test world (radii of order one), where the scale anchor does not
   self-condition. The FE computations keep the empirically validated
   scale anchor; a second-order sensitivity of the terminal state was
   observed at the marginal stick/slip front nodes of the slip-then-stick
   case (a factor two in `mu_b^0` moved the terminal drift across the
   acceptance threshold of one node): the path selection at the front is
   delicate, as the paper's central-path theory predicts (the trajectory
   is not unique), and the terminal polish (Phase 3, the hybrid switch)
   is the answer at the front-dominated cases;
2. **the Hessian blocks follow the extension order**: the `n_t x n_t` block
   of an active candidate row is added at the extension offsets
   `(j n_t + k1, j n_t + k2)`, j the extension index of the row: copying
   the intra-block offsets alone collapses every block into the first
   friction unknown, the remaining rows carry a zero `(3, 3)` block, and
   the friction corrections of those rows are unconstrained by their own
   equation (the solve distributes the barrier equation residual as if the
   Hessian were the identity);
3. **the friction state has a single owner**: the constraint holds the live
   friction forces; the component is stateless with respect to them (its
   barrier residual, Hessian and ball bound take the state as a parameter).
   The re-interiorization against the refreshed cone radii shall be applied
   to the live state (`interiorizeForces`), at every refresh of the radii:
   when the normal forces decrease between the active-set iterations, the
   radii shrink below the carried-over forces, and the barrier law, singular
   outside the balls, fails the assembly, which becomes singular and
   propagates NaNs. The same applies to the restoration of the saved state
   (`revert`).

The ball fraction-to-the-boundary rule is applied at the scatter of the
friction corrections (`addInteriorPointFrictionCorrections`): the coupled
Newton iteration carries no step-length control, and the primary and
multiplier corrections are applied in full, the friction block being limited
by the component ball bound. This is the transplantation of the
fraction-to-the-boundary rule of the interior point method into the
correction application point of the solver; the self-damping of the barrier
Hessian near the boundary (`mu H ~ 1/(c - |T|)`) keeps the limited steps
from stalling the Newton iteration.

Implementation note (the C++ driver, `InteriorPointContact`): the affine
step and the corrector step share the same Jacobian; the linear solver
must preserve it. The in-place Gaussian elimination of the first port
destroyed the Jacobian for the corrector and stalled the path at the
first step (root-caused against the prototype: the prototype's solver is
non-destructive). The future sparse wiring shall carry the same
invariant: one factorization per iteration, shared by the predictor and
the corrector — which is what the paper does with SuperLU.

## 10. Stage 2: the extended sparse assembly

> Design recorded at the end of the reduced route (B4a.4) and implemented
> (`2cbc1313d8`) behind the linear model seam of the driver: the iteration
> of `InteriorPointContact::solve` is the skeleton of Algorithm 1, the
> linear algebra underneath is the model's (`InteriorPointContactModel`:
> `InteriorPointContactReducedModel` — the condensed route, unchanged — and
> `InteriorPointContactExtendedModel` — the sparse coupled system below).
> The solver wiring of the extended route is not done: the solver resolves
> the contact-friction problem through the reduced route
> (`InteriorPointContactResolution`). The extended system of the paper
> (equation (34)/(35)) keeps
> the sparsity of `A` and `B_t`, at the price of the indefinite coupled
> system. The reduced dense Schur route (sections 3.4, 3.5) solves the same
> problem and is the staged-first route; this section fixes what the extended
> route shall carry when it is scheduled.

- **Unknowns**: the displacement correction `du`, the reactions `rt` (one
  block of `d` entries per candidate node), the modified kinematic vectors
  `wt` (same layout) and the auxiliary variables `s` (one per node) — the
  system of section 3.4 in its extended form, without condensation:
  `A du - B_t^T rt = -res`, `B_t du + w_t + E s = wt`, `s = ell(wt)`,
  `wt (.) rt = tau e`, `(wt, rt)` in the interior of the cones.
- **Plumbing**: the same as the scope 1 friction unknowns (section 9.5):
  the unknowns follow the multiplier rows of the sequential Lagrange
  multipliers route (the extended coupled system of
  `ConstraintEnforcement::assembleCoupledSystemWithFriction`), the Jordan
  blocks `(U, R)` and the `s` rows entering the coupled matrix; the
  elimination route and the parallel computations are rejected until the
  parallel coupled assembly carries them (the friction blocks are not wired
  in parallel yet).
- **Linear algebra invariant** (section 9.6): one factorization per Mehrotra
  iteration, shared by the predictor and the corrector steps (the paper:
  SuperLU); the in-place elimination of the first port destroyed the Jacobian
  and stalled the path — the solver must preserve it.
- **Driver reuse**: the Jordan primitives, the stopping test, the predictor
  gate, the centering exponent and the fraction-to-the-boundary rules are
  those of `InteriorPointContact` (section 4); the extended route changes
  the linear solve only, not the iteration.
- **Starting point**: the physical starting point of section 5 (the paper's
  dimensionless point is scale-free in the cone variables but the reaction
  scale is physical); warm-start across Newton iterations is a phase 3 item
  (the hybrid switch of the paper's conclusion).
- **Validation**: the same battery as the reduced route
  (`InteriorPointContactResolutionTest`, `InteriorPointContactTest`,
  `RigidBodyUnilateralContactInteriorPointContactTest`), plus the
  redundant-constraint cases of the study note (the rank-deficient `H` of
  the paper, section 2.3) and the Cast3M `Coulomb3D` benchmark with a scope
  2 mode switch in `Cast3MCoulomb3DTest`.
- **Expected benefit**: the condensation cost `nd` solves of `A` plus the
  dense `nd x nd` Schur complement (moderate node counts) is replaced by
  one sparse factorization of the coupled system per iteration; the
  benefit grows with the number of contact nodes and shrinks with the
  cone dimension coupling.
- **Implementation status** (`2cbc1313d8`, extended route wired by
  `f894a5a9d6`): the seam and both models are implemented and validated
  (`InteriorPointContactExtendedTest`: the two routes converge to the same
  solution blocks on the manufactured stick, slip and take-off states in 2D
  and 3D, and the displacement correction of the extended route is the free
  equilibrium correction at the reactions; the shared-Jacobian invariant is
  carried by the cached factorization, reset by `beginIteration`). The
  solver resolves through the extended route by default
  (`InteriorPointContactResolution::Route::extended`); the reduced route
  remains the validation reference (`Route::reduced`).

### 10.1 Parallel support (design, not implemented)

The IPM resolutions (scope 1 and scope 2) are rejected in parallel
computations (`ConstrainedNewtonSolver::buildConstraintData`). Two designs
are recorded for the increment that removes the rejection:

- **(a) parallel reduced route** (recommended first): the condensation
  solves the `nd` right-hand sides of `B_t A^-1` with the parallel solver
  (MUMPS on the reduced jacobian, factorization shared), `W` is replicated
  (all-gather of `B_t`, dense `nd x nd`), the Mehrotra elimination is
  replicated per rank, and the displacement correction is one more
  right-hand side. Cost: `nd` MUMPS back-substitutions per Newton iteration
  plus the replicated dense work. Obstacles: the right-hand side vectors of
  rows with remote columns (the tie matrices, issue #572), the parallel
  vector layout of `ContactSchurReduction::reduce` (the mfem solver Mult
  with a hypre parcsr matrix exists), the all-gather of `W`. Effort: one to
  two sessions.
- **(b) parallel extended assembly** (the paper's method): the interleaved
  partitioning of `assembleCoupledSystemParallel` extended with the
  `(rt, wt, s)` unknowns (node-local blocks interleaved per owning process,
  as the multiplier rows), the `[A, -B_t^T]` coupling with an off-diagonal
  column map for the remote contact columns (the tie-matrix machinery), the
  Jordan blocks `U`, `R`, `L` and `E` as node-local dense blocks inside the
  parallel CSR, solved by MUMPS unsymmetric (linearsolver 6), the collective
  decisions (factorization and tangent decisions OR-reduced) following the
  A10/A21 pattern. Obstacles: the interleaving and parcsr construction of
  `assembleCoupledSystemParallel` is specialized to the multiplier rows
  (~450 lines). Effort: three to four sessions.

Recommendation, corrected after reading the parallel assembly in
depth: **(b) is the parallel route; (a) stays the sequential validation
route.** The reduced route needs the explicit condensed
`W = B_t A^-1 B_t^T`, and an entry `W[d owned by p, j owned by q]` is a
solution value at a dof owned by another rank: a parallel solve on `q`
materializes only `q`'s own rows, and the rhs that would produce `p`'s
rows (`A x = B_t^T e_j`) lives on `q`. Explicit `W` therefore does not
parallelize without a cross-rank exchange of solve entries (tie-like
communication per Newton iteration) or a matrix-free driver variant (Krylov
inside the Mehrotra iteration, one inner `A` solve per `W` application) —
neither is a thin wiring. The coupled system of (b) parallelizes natively:
the cross-rank couplings (`A`'s own off-diagonal blocks, and the `B_t^T`
entries between a rank's primary dofs and another rank's contact rows) are
parcsr off-diagonal blocks with column maps — the pattern
`assembleCoupledSystemParallel` already implements — the Jordan blocks
`U`, `R`, `L`, `E` are node-local and land in the interleaved diagonal
range (as the multiplier rows do), and the solve is MUMPS unsymmetric
(linearsolver 6). Block decomposition of the parallel extended system, in
the interleaved ordering `[p's primary dofs][p's (rt, wt, s) of p's
contact nodes]`:
- diagonal blocks: `A`'s local rows (local primary columns), `B_t`'s local
  rows (local primary columns and own-node `(rt, wt, s)` columns), `-I`,
  `E`, `R`, `U`, `-L`, `I`;
- off-diagonal blocks with column map (global numbering): `A`'s remote
  primary columns (existing pattern) and the `B_t^T` entries `(d owned by
  p, rt_i owned by q)`, plus their transposes;
- the right-hand side blocks are local; the driver's stopping norms and
  barrier reduce inside the model (collectives called uniformly).
Validation: a two-rank run of a small contact-friction problem agrees with
the sequential run on the same mesh (the parallel and sequential scopes
must give the same solution), then the Cast3M parallel scope 2 run.
The reduced route keeps its sequential-only rejection (its dense Schur
complement is replicated and needs no communication).
