# Study: an interior point alternative to the augmented Lagrangian friction resolution

Reference: V. Acary, P. Armand, H. M. Nguyen, *Solving contact problems with
Coulomb friction using an interior point algorithm and path following
techniques*, Computer Methods in Applied Mechanics and Engineering 461 (Part
C), 2026, 119227. HAL: `hal-05551912v2`. The paper is saved in the
bibliography collection at `~/codes/mfem-mgis/bibliography/friction/p.pdf`.

This study considers an alternative to the augmented Lagrangian (AL)
resolution of the Coulomb friction of the `RigidBodyUnilateralContact`
constraint, as implemented on the branch
`582-mechanics-consistent-linearization-contact-constraint` and described in
the theory manual, :ref:`mfem_mgis_theory_contact_friction`. It follows the
pattern of `comparison-crossed-secant-paper.md`: what the paper proposes,
what the library implements, the mapping between the two formulations, the
design options, the risks, and the actionable plan.

## 1. What the paper proposes

### 1.1 The problem as a second-order cone complementarity problem

The discrete unilateral contact with Coulomb friction, after time and space
discretization (and linearization if needed), is written as the matrix system
(equations (20)-(21) of the paper):

.. math::

   M v + f = H^T r, \qquad H v + w = u, \qquad K \ni r \perp u + \Phi(u)
   \in K^*,

where :math:`M` is symmetric positive definite (the inertia operator of the
linearized system), :math:`H \in \mathbb{R}^{nd \times m}` the contact
configuration matrix relating the local contact variables
:math:`(u, r) \in \mathbb{R}^{nd}` (relative velocities and reaction forces at
the :math:`n` contact points) to the generalized variables :math:`(v, f, w)`,
and :math:`K = \prod_i K_{\mu_i}` the product of the Coulomb cones
:math:`K_{\mu_i} = \{r_i = (r_{i,0}, \bar r_i^T)^T : \|\bar r_i\| \le
\mu_i r_{i,0}\}`. The function
:math:`\Phi(u)_i = (\mu_i \|\bar u_i\|, 0, 0)^T` is the de Saxcé-Feng
modification which folds the non-associated character of the Coulomb rule
into a single normal cone inclusion (the modified velocity
:math:`u + \Phi(u)`), following De Saxcé & Feng (1998). The three contact
states (take-off :math:`r_i = 0`, sticking :math:`u_i = 0`, sliding
:math:`r_i \in \mathrm{bd}\, K_{\mu_i}` with :math:`\bar u_i = \alpha
\bar r_i`, :math:`\alpha < 0`) are hidden behind the complementarity
:math:`r \perp u + \Phi(u)`: identifying them is a combinatorial problem,
which is the root of the difficulty of the discrete frictional contact
problem, all the more so as :math:`H` is rank-deficient (redundant
constraints): the set of solutions for the reactions is then not finite, and
semi-smooth Newton methods (Alart-Curnier) lose robustness.

With :math:`W = H M^{-1} H^T` and :math:`q = w - H M^{-1} f`, the system
reduces to the reaction-only form (equations (23)-(24)):

.. math::

   W r + q + E s = u, \qquad s = \ell(u), \qquad u \circ r = 0, \qquad
   (u, r) \in K^2,

where :math:`E` injects the slip norms :math:`s_i = \|\bar u_i\|` in the
normal components of :math:`u` (the de Saxcé term), :math:`\circ` is the
Jordan product of the Euclidean Jordan algebra attached to the Lorentz cones
(appendix A of the paper: :math:`u \circ r = 0` is equivalent to the
orthogonality :math:`u^T r = 0` on the cone), and :math:`\ell(u) =
(\|\bar u_1\|, \ldots, \|\bar u_n\|)^T` collects the non-smooth terms. The
slater hypothesis (assumption 1: there exists :math:`v` with
:math:`Hv + w \in \mathrm{int}\, K`) guarantees the existence of a solution
and the boundedness of the solution set (lemma 1); it is sensitive to the
friction coefficients.

### 1.2 The Mehrotra interior point method (algorithm 1)

The complementarity is perturbed by a barrier parameter :math:`\tau > 0`
(:math:`u \circ r = \tau e`, :math:`e` the unit of the Jordan algebra) and
the perturbed system is solved by a primal-dual interior point method
inspired by Mehrotra's predictor-corrector, each iteration embedding a
semi-smooth Newton step for the non-smooth equation :math:`s = \ell(u)`:

1. :math:`\tau \leftarrow u^T r / n` (the duality gap);
2. if the residual of the non-smooth equation is not small enough with
   respect to the complementarity residual, skip the predictor: a full
   centering step is applied;
3. otherwise compute the affine scaling step (Newton on the perturbed system
   with :math:`\tau = 0`), the fraction-to-the-boundary step length
   :math:`\alpha_a`, the affine duality gap :math:`\tau_a`, and the
   centering parameter :math:`\sigma = 0.998 \min(1, (\tau_a/\tau)^\beta)`
   with the Mehrotra heuristic :math:`\beta = \max(1, \eta_2 \alpha_a^2)` if
   :math:`\tau > \eta_1`, else :math:`\beta = \eta_3`;
4. compute the corrector direction from equation (37), the right-hand side
   being :math:`-G(v, r, u, s) + (0, 0, -d u_a \circ d r_a + \sigma\tau e,
   0)^T` (the affine-scaling correction plus the centering term), take the
   fraction-to-the-boundary step (parameter :math:`\gamma`), and update the
   iterate.

The iterates :math:`(r, u)` are kept strictly inside the cones at all times
(the Jacobian (35) has the block-diagonal Jordan blocks
:math:`U = A_{rw}(u)`, :math:`R = A_{rw}(r)` and the semi-smooth block
:math:`L = \partial \|\bar u\| / \partial \bar u`, regularized as
:math:`\bar u / \|\bar u\|` since exact zeros of :math:`\bar u` are rare).
The stopping test (38) is the max of the four residual blocks; the algorithm
also fails on a step length below :math:`10^{-11}`. The paper's parameters:
:math:`\eta_1 = 10^{-10}`, :math:`\eta_2 = 3`, :math:`\eta_3 = 1`,
:math:`\gamma_1 = 0.9`, :math:`\gamma_2 = 0.09`, :math:`c_1 = 1`,
:math:`c_2 = 0.5`, :math:`\gamma = 0.99` initially; the starting point
:math:`u_i = r_i = (1.0, 0.1, 0.1)^T`, :math:`s_i = \|\bar u_i\|`,
:math:`v = M^{-1}(H^T r - f)`; tolerances between :math:`10^{-3}` and
:math:`10^{-14}`. The extended system (not reduced) is solved by sparse LU
(SuperLU): the non-singularity of the Jacobian is not guaranteed, and its
conditioning grows near the solution; the paper tried several
regularizations without improvement.

### 1.3 The central path: existence and analyticity

Theoretical contribution (section 4): under the slater hypothesis, for every
:math:`\tau > 0` the perturbed system has a solution (Brouwer fixed point on
the map :math:`F_\tau(s) = \ell(u(\tau, s))`, the relaxed SOCP being convex
for fixed :math:`s`), the curve of solutions is bounded on :math:`(0,
\bar\tau]`, and every accumulation point as :math:`\tau \to 0^+` solves the
original problem; moreover the central path is analytic (curve selection
lemma on the semi-algebraic solution set). This gives an alternative proof
of the existence of solutions of the discrete Coulomb friction problem
(already proved in Acary et al. 2011) and justifies the path-following
algorithm.

### 1.4 The failures and the IPM-ANM continuation (algorithm 3)

On the Frictional Contact LIBrary (FCLIB) collection (1027 discrete 3D
frictional contact problems, up to 5840K contacts, mostly granular and
rigid-body systems with redundant constraints), the Mehrotra IPM outperforms
the first-order references (ADMM and the non-smooth Gauss-Seidel NSGS) in
accuracy and robustness, but fails on a number of problems for two reasons:

1. the central path grazes the boundary of a cone far from the solution,
   while its limit point is at zero or inside the cone (the Mehrotra
   predictor drives the iterates to the wrong state: a 4-contact problem
   stalls at residual :math:`0.5 \times 10^{-9}` with a basic conservative
   centering strategy converging to :math:`10^{-18}` on the same problem);
2. the central path is not monotonically parameterized by :math:`\tau`:
   :math:`\tau` increases along portions of the path, which the strict
   decrease enforced by the predictor-corrector cannot follow.

The remedy is a path-following continuation by the Asymptotic Numerical
Method (ANM): the system is written :math:`\Psi(x, \tau) = G(x) - \tau F = 0`
with :math:`G(x) = Ax + b + Q(x, x)` (linear + constant + bilinear: the only
nonlinearities are the Jordan products, and the non-smooth equation is
recast as :math:`s \bullet s = \ell(u) \bullet \ell(u)` to remove the
non-differentiability at 0), and the solution branch is developed as a Taylor
series in an arc-length-like parameter :math:`a` (:math:`N \approx 25`
terms, one LU factorization per step, :math:`N` linear solves with the same
matrix), the radius of convergence estimated as
:math:`a_{max} = (tol \|x_1\| / \|x_N\|)^{1/(N-1)}`, with scaling
resynchronization, direction changes when :math:`\tau'(a)` changes sign,
root-finding when :math:`\tau(a)` crosses zero, and roll-back plus a few
guarded Newton iterations when a step is rejected. The combined IPM-ANM
never fails on a problem the IPM solves, and solves more than two thirds of
the problems with more than 1000 contacts at tolerance :math:`10^{-12}`
(the IPM: 5%); it is the only option at tight tolerance for large problems.
The authors' practical recommendation: first-order methods are competitive
above :math:`10^{-3}`, the IPM is the right tool between :math:`10^{-4}` and
:math:`10^{-6}`, and the IPM-ANM is required below; hybridizing (IPM while
:math:`\tau` decreases freely, ANM at turning points) is left as future work.

## 2. What mfem-mgis implements for frictional contact

On branch `582-mechanics-consistent-linearization-contact-constraint`, the
`RigidBodyUnilateralContact` constraint enforces the Signorini conditions at
the contacted nodes of an elastic boundary by an explicit active-set method
(the candidate rows exposed as equalities, the membership decided from the
tension of the carried force and the penetration of the gap), on two
enforcement routes: `LagrangeMultipliers` (the rows of the coupled KKT
system, the contact pressures as exact multipliers — the acceptance route of
the Code_Aster R5.03.52 reproduction) and `Elimination` (the rows slaved, the
reduced system symmetric positive definite, CG + BoomerAMG — the HPC route,
with back-computed force estimates).

The Coulomb friction is the augmented Lagrangian law: the slip
:math:`\mathbf{s}_i` is the tangential displacement since the beginning of
the time step, the friction semi-multiplier :math:`\boldsymbol{\Lambda}_i`
(tangential, lagged across the internal solves) and the augmented
semi-multiplier :math:`\mathbf{h}_i = \boldsymbol{\Lambda}_i + \rho_{\bar t}
\mathbf{s}_i` decide the status (stick when :math:`\|\mathbf{h}_i\| \le 1`),
the statuses are frozen during the internal Newton solve and flipped at the
active-set iterations, the semi-multiplier is updated by the projection onto
the unit ball (the fixed point of the AL iteration), a sticking node exposes
its tangential rows (the friction force is the row multiplier, read live), a
slipping node carries the saturated load :math:`\mu P_i \boldsymbol{\tau}_i`
with the live direction and the consistent slip tangent, plus the coupling
:math:`J_u^f` of the friction load to the normal multiplier (the variant-5
linearization, which makes the coupled KKT system unsymmetric). The outer
Uzawa-type iteration accepts an acceleration (`UAnderson` by default,
`CrossSecant`, `Steffensen`, ...).

The failure modes of this machinery are documented in the theory manual
(history of the pitfalls) and tracked as issues: the shear-phase
stick/slip front of the nested AL "locked into a period-2 which is robust to
every penalty and tangent lever tested" (cured by the monolithic KKT route,
but the tolerance sensitivity remains: 1e-5 on the LM route, 1e-8 on the
Elimination route, the nested AL of PR #558 requiring 1e-10); the
tolerance-proportional error of the back-computed force estimates; the
chatter of the marginal nodes (the lagged estimate reading a tensile normal
force every iteration); the deep-indentation domain of definition (issues
#594, #595, #596). All of these are combinatorial-state or fixed-point
tolerance artifacts: the status of each node (open/stick/slip) is decided
discretely, at isolated iterates, from quantities (forces, slips) which are
themselves only known at the iteration tolerance.

## 3. The mapping between the two formulations

### 3.1 Symbol by symbol

The paper assumes linear (or linearized) dynamics or quasi-statics — section
2.2 states the matrix system (20) is "sufficiently generic to represent the
equilibrium equations of a large number of linearised dynamic or quasi-static
systems, even though with nonlinear constitutive equations". The Newton
iteration of the constrained Newton solver is exactly such a linearization:
at each Newton iterate, the equilibrium is :math:`A\, \Delta u + B^T r =
res` (:math:`A` the tangent stiffness, :math:`B` the constraint rows,
:math:`res` the residual), and the contact kinematics are the gap and slip
increments. The correspondence is:

| Paper | mfem-mgis (Newton level, LM route) |
|---|---|
| :math:`M` (SPD inertia) | the tangent stiffness :math:`A` (SPD for elastic materials; indefinite under plasticity or instability — see risks) |
| :math:`H` (contact configuration matrix) | the constraint row matrix :math:`B`: the node-local rows :math:`h_i\, \mathbf{n}_{r,i} \cdot \mathbf{u}_i` and the tangent rows :math:`\mathbf{t}_k \cdot \mathbf{u}_i` |
| :math:`r_i = (r_{i,0}, \bar r_i)` (reaction in the contact frame) | the contact actions at node :math:`i`: :math:`r_{i,0} = P_i` the normal force (the multiplier of the exposed normal row), :math:`\bar r_i = \mathbf{T}_i` the friction force |
| :math:`v` (generalized velocity) | the displacement correction :math:`\Delta u` (Newton increment) |
| :math:`f`, :math:`w` | the residual :math:`res = f_{ext} - f_{int}` and the gap terms :math:`g_i(t, u_i)` |
| :math:`W = H M^{-1} H^T` | the Schur complement :math:`B A^{-1} B^T`: the flexibility of the structure at the contact points (the "influence matrix" of the contact forces) |
| :math:`q = w - H M^{-1} f` | :math:`B A^{-1} res + w`: the gap-driven term |
| :math:`u_i` (relative velocity, modified by :math:`\Phi`) | the incremental relative displacement at node :math:`i`: the normal component plays the role of the gap closure (the velocity-level Signorini :math:`0 \le u_N \perp r_N \ge 0` becomes the displacement-level :math:`g_i \ge 0 \perp P_i \ge 0`, the same one-dimensional cone :math:`\mathbb{R}_+`), the tangential component :math:`\bar u_i` the slip increment :math:`\Delta \mathbf{s}_i` since the beginning of the time step (the incremental Coulomb law :math:`-\Delta \mathbf{s}_i \in N_{D(\mu P_i)}(\mathbf{T}_i)` is the inclusion (12) of the paper with the velocity replaced by the slip increment) |
| :math:`s_i = \|\bar u_i\|`, :math:`E s` | :math:`\|\Delta \mathbf{s}_i\|` and its injection in the normal component (the de Saxcé term :math:`\Phi(u) = (\mu \|\Delta \mathbf{s}_i\|, 0, 0)^T`; in the AL law the analogous object is the return direction :math:`\boldsymbol{\tau}_i = \mathbf{h}_i / \|\mathbf{h}_i\|`) |
| :math:`K_{\mu_i} = \{(P, T): \|T\| \le \mu P\}` | the Coulomb bound of the AL law: the unit ball :math:`\|\boldsymbol{\Lambda}_i\| \le 1` for the semi-multiplier, the friction force being :math:`\mathbf{T}_i = \mu P_i \boldsymbol{\Lambda}_i` (the semi-multiplier is the cone rescaled by the normal force, :math:`\boldsymbol{\Lambda} = \bar r / (\mu r_0)`; the paper's :math:`P_\mu` change of variables is a distinct normalization setting all :math:`\mu_i = 1`, :math:`\bar r \leftarrow \bar r / \mu_i`) |
| :math:`u \circ r = \tau e` (barrier) | nothing: the AL law replaces the complementarity by the projection fixed point :math:`\boldsymbol{\Lambda} \leftarrow \mathrm{Proj}_{B(0,1)}(\mathbf{h})` |
| the three states (take-off, stick, slip) | the active-set membership (open/active) and the stick/slip status, decided combinatorially at the active-set iterations |
| :math:`\tau \to 0^+` (path following) | the AL iteration count (the projection loop, accelerated, at the `UzawaTolerance`) |

The reduced form (24) reads, in the mfem-mgis variables and up to the sign
conventions fixed by the specification (risk 3 below), at a Newton iterate:
find the contact reactions :math:`r = (P_i, \mathbf{T}_i)_i` such that the
relative displacements :math:`u = W r + q + E s` (with
:math:`W = B A^{-1} B^T`, :math:`q = w + B A^{-1} res`,
:math:`s_i = \|\bar u_i\|`) satisfy the cone complementarity
:math:`(u, r) \in K^2`, :math:`u \circ r = 0`. The unknown
of the paper's problem is the reaction vector :math:`r` — the contact and
friction forces — the displacements and the relative displacements being
eliminated by :math:`M`: this is exactly the force-as-load view of the
friction path, monolithic instead of split.

### 3.2 What the interior point method replaces

The IPM does not replace the finite element resolution: the outer Newton
loop for the nonlinear materials and the finite strains, the time stepping,
the row machinery (node-local rows, tangent bases, essential degrees of
freedom, the curvature Hessian of the consistent linearization of branch
582) are untouched. What it replaces is the **contact-friction state
resolution layer**:

- the active-set combinatorics for the contact status
  (`updateActiveSet`, `releaseTensileRows`): the open/stick/slip states
  emerge continuously from the path (:math:`r_i \to 0`: take-off;
  :math:`u_i = 0` with :math:`r_i` inside the cone: sticking;
  :math:`r_i` on the cone boundary with :math:`\bar u_i \parallel -\bar r_i`:
  sliding), instead of being decided at isolated iterates from the tension
  and the penetration;
- the AL friction fixed point (`updateFrictionState`: the projection onto the
  unit ball, the status flips, the acceleration, the `AugmentationParameter`
  :math:`\rho_{\bar t}` and the `UzawaTolerance`): the friction state is the
  point of the central path at the current :math:`\tau`, resolved by
  predictor-corrector iterations with quadratic convergence;
- the coupling :math:`J_u^f` and the consistent slip tangent: the dependence
  of the friction load on the normal multiplier is structural in the Jordan
  product block :math:`(U, R)` of the barrier system — the unsymmetric
  (1,2)-only coupling block and its assembly disappear;
- the chatter treatments of the marginal nodes (the period-2 orbits, the
  stagnation fallbacks): the path approaches the cone boundary smoothly, the
  state is never "decided" twice.

## 4. Design options

### 4.1 Scope 1: the friction-only interior point method (contained step)

Keep the active-set machinery for the contact status (the normal membership
remains combinatorial, the normal rows exposed as equalities, the normal
forces :math:`P_i` read from the multipliers as today), and replace only the
friction state resolution by an IPM on the tangential cones: the unknowns
are the friction forces :math:`\mathbf{T}_i` and the slip increments
:math:`\Delta \mathbf{s}_i` of the active nodes, the cone radii :math:`\mu
P_i` frozen at the current normal forces, the equilibrium coupling through
:math:`B^T (\mathbf{0}, \mathbf{T}_i)` and the kinematics through
:math:`B \Delta u`. The Mehrotra iteration solves the barrier-perturbed
system with the Jordan blocks of the tangential cones (two-dimensional
Lorentz cones in 2D, three-dimensional in 3D), the semi-smooth Newton step
for :math:`s_i = \|\Delta \mathbf{s}_i\|`, and the fraction-to-the-boundary
rule. The AL loop (projection, flips, acceleration, :math:`\rho_{\bar t}`,
`UzawaTolerance`) is replaced by the path following at :math:`\tau \to 0`.

This scope addresses directly the documented failure modes of the friction
path (the period-2 lock of the shear front, the tolerance sensitivity, the
chatter of the marginal nodes) while keeping the validated contact machinery
and the acceptance routes intact. The tangential SOCCP is coupled to the
equilibrium (the friction forces are loads), so the IPM solve is a small
global solve on the extended system, not a node-local one — but the row
blocks are node-local, hence processor-local, compatible with the parallel
constraint machinery.

### 4.2 Scope 2: the full contact-friction SOCCP (the paper's method)

Replace both state-resolution layers by the paper's algorithm: one Mehrotra
path-following on the full system (22)/(34), the unknowns being
:math:`(\Delta u, r, u, s)` (equivalently the coupled KKT system of the LM
route extended by the Jordan product rows and the :math:`s` rows). The
active-set loop disappears; the extended system is assembled on the LM route
plumbing (the indefinite direct solver: UMFPack sequential, MUMPS parallel),
the Elimination route being incompatible (the barrier system is indefinite
and its conditioning grows as :math:`\tau \to 0`; CG + BoomerAMG does not
apply). The IPM runs inside each Newton iteration of the nonlinear solver
(the linearization of the paper's section 2.2), to an inner tolerance; the
outer Newton loop re-linearizes the materials and the geometry and re-runs
the path following.

Scope 1 is a strict subset of the machinery of scope 2 (the same driver,
fewer cones and rows): building the SOCCP driver once serves both. The
recommendation is scope 1 first, then scope 2 as a research direction.

### 4.3 The IPM-ANM continuation (phase 3)

The ANM continuation of the paper (algorithm 3) is the robustness layer for
the non-monotone central paths and the cone-grazing failures: the series
expansion of the branch :math:`a \mapsto (x(a), \tau(a))`, one factorization
per step, the radius estimate, the roll-back plus Newton refinement. In
mfem-mgis this is a new continuation driver on top of the SOCCP driver: the
bilinear structure :math:`G(x) = Ax + b + Q(x, x)` holds exactly (the only
nonlinearities are the Jordan products, the non-smooth equation recast as
:math:`s \bullet s = \ell(u) \bullet \ell(u)`). The paper's conclusion
recommends hybridizing (IPM while :math:`\tau` decreases freely, ANM at
turning points), which maps here to a switch between the IPM driver and the
AL driver (or between IPM and IPM-ANM) on the detection of a monotony change
of :math:`\tau`.

### 4.4 Parameters

What disappears with the IPM resolution: `AugmentationParameter`
(:math:`\rho_{\bar t}`), `UzawaTolerance`, `Acceleration` (the acceleration
machinery remains for the frictionless splitting direction, issue #594, and
for any AL residual route). What is new: the barrier schedule
(:math:`\tau_0`, the update rule :math:`\tau \leftarrow u^T r / n`), the
stopping tolerance (the paper's regime :math:`10^{-4}` to :math:`10^{-12}`),
the Mehrotra heuristics (:math:`\eta_1, \eta_2, \eta_3, \gamma_1, \gamma_2,
c_1, c_2`, the paper's values as defaults), the fraction-to-the-boundary
parameter :math:`\gamma`, the maximum step length failure (:math:`10^{-11}`),
and for the ANM phase: the expansion degree :math:`N` (20 to 30),
:math:`tol_{ANM}`, :math:`\tau_{max}`, the scaling :math:`\kappa`. The
proposal is a resolution option of the `Coulomb` friction model dictionary
(the `Strategy` parameter of the constraint being untouched), e.g.:

.. code-block:: cpp

   {"FrictionModel", dict{{"Coulomb", dict{{"FrictionCoefficient", 0.7},
     {"Resolution", dict{{"InteriorPoint", dict{{"Tolerance", 1e-10}}}}}}}}}

with the AL law remaining the default (the acceptance route, reliability
first — the same principle as the exact routes of the contact).

## 5. Risks and open points

1. **Conditioning.** The barrier Jacobian (35) is ill-conditioned as
   :math:`\tau \to 0` and near the cone boundaries; the paper reports no
   successful regularization. Mitigations: the direct solver with pivoting
   (the LM route plumbing), the tolerance regime where the IPM shines
   (:math:`10^{-4}` to :math:`10^{-12}`, the AL route being tolerance-limited
   anyway), and the hybrid switch to the AL resolution for the final polish
   (the paper's own recommendation).
2. **Strict feasibility.** The IPM requires :math:`(r, u) \in \mathrm{int}
   K^2` at every iterate, and a starting point in the interior. The paper's
   starting point is dimensionless (:math:`(1.0, 0.1, 0.1)`); mfem-mgis must
   build one in physical units: the normal forces from the previous time
   step or a characteristic force scale (the row weights), the semi-multipliers
   carried over from the previous step re-interiorized (:math:`\|\boldsymbol
   {\Lambda}\| < 1` strictly), the slips reset at the beginning of the step
   (`initializeFrictionState` analog). The slater hypothesis is sensitive to
   :math:`\mu`: the strictly feasible set shrinks as :math:`\mu` grows; the
   paper gives a checkable criterion (the SOCP (25): the optimum is 1 if and
   only if the slater hypothesis holds) — worth implementing as a diagnostic.
3. **The incremental-vs-velocity formulation.** The paper is at the velocity
   level (Moreau viability, impact laws); mfem-mgis is quasi-static
   incremental (the slip is the displacement since the beginning of the time
   step). The mapping of section 3.1 is the standard one (the
   Acary-Cadoux-Lemaréchal-Malick 2011 formulation of the linear discrete
   Coulomb problem, the paper's references [5]-[6]), but the derivation note
   fixing the incremental SOCCP (signs, the role of the gap in the normal
   complementarity, the de Saxcé term on the slip increments) is a
   prerequisite of the implementation, to be written as a specification
   document like `aster-algorithm-spec.md`.
4. **The non-smooth term.** :math:`\partial \|\Delta \mathbf{s}\|` at zero
   slip: the paper regularizes as :math:`\bar u / \|\bar u\|` (exact zeros
   rare); in stick the slip vanishes exactly at the solution, so the
   regularization is active at the end of the path — the ANM recast
   (:math:`s \bullet s = \ell(u) \bullet \ell(u)`) removes it at the price of
   tracking :math:`s \ge 0`.
5. **2D.** The tangential dimension is 1: the cones are two-dimensional
   Lorentz cones :math:`\{(P, T): |T| \le \mu P\}`, the Jordan algebra
   machinery applies verbatim; the theory manual notes the slip tangent
   vanishes identically in 2D (the tangent plane is spanned by
   :math:`\boldsymbol{\tau}_i`) — the IPM has no such degeneracy (the cone
   boundary is the state), but the 2D tests must be run (the turning rigid
   plane at :math:`\mu = 0` and 0.3 of `RigidBodyCoulombFrictionTest`).
6. **Parallel.** The paper is sequential (SuperLU). The parallel LM route
   (MUMPS, interleaved ordering, processor-local rows) extends to the
   extended system: the cone blocks are node-local, hence processor-local.
   The Elimination route is not available for the IPM (documented limitation,
   as for any indefinite barrier system).
7. **Interaction with the friction-aware prediction (issue #593) and the
   chatter layer.** The prediction reads the stick/slip statuses and the
   semi-multipliers; the chatter layer (R5.03.52 specification §4) freezes
   statuses and adapts :math:`\rho_{\bar t}`. Under the IPM resolution these
   objects do not exist: the prediction would read the path state at the
   current :math:`\tau` (or the AL state if the hybrid switch is active), and
   the chatter detections (grazing, stick/slip band, slip reversal) become
   observations of the path geometry (the cone-boundary grazing of the paper)
   rather than treatments.
8. **Cost.** The IPM does a global solve per iteration on the extended
   system, against the AL loop's local projections and the internal Newton
   solves; on the settled interfaces (few active nodes, stable statuses) the
   AL route is cheaper. The paper's own recommendation frames the regime:
   the IPM pays off at tight tolerances and on the front-dominated /
   redundant-constraint cases, which are exactly the documented failure
   cases of the AL route.

## 6. Validation plan

The existing anchors of the friction reproduction (the theory manual,
"Verification anchors") are the acceptance battery for any alternative
resolution:

- `RigidBodyCoulombFrictionTest`: the contact and the friction laws checked
  at each node of the contact boundary, 2D and 3D: deep shear at the Coulomb
  saturation bound, slip and restick, turning rigid plane (:math:`\mu = 0`
  and 0.3), 3D slip-direction change, Dirichlet boundary touching the
  contact. The reference forces are given by an independent non-linear
  Gauss-Seidel solver on the condensed problem — the same solver family as
  the paper's NSGS reference, hence a direct cross-validation of the two
  implementations;
- `Cast3MCoulomb3DTest`: the Cast3M `Coulomb3D` benchmark (17x17x17 grid,
  pressed then sheared), the reactions recovered within 0.4-0.6% in the four
  configurations;
- the relational battery of the friction models (issue #586: slip bounds,
  inversion ratios, saturation slopes);
- the NAFEMS stress tests SSNP155 and SSNP157 (sliding on curved dies), when
  the friction resolution is exercised at depth.

New targets specific to the IPM:

- the tolerance sweep: the AL route is tolerance-limited (1e-5 LM, 1e-8
  Elimination); the IPM must be shown to converge to 1e-10 and below on the
  deep shear and front-dominated cases, where the AL route locks;
- the marginal-node cases: the period-2 orbits and the chatter of the
  documented pitfalls, as regression tests of the path following;
- the redundant-constraint cases: the paper's motivation (rank-deficient
  :math:`H`); in the FE setting, the over-determined contact patches and the
  grazing contacts;
- the FCLIB collection is the paper's validation set, but it is a
  rigid-body mechanics collection (discrete 3D problems, :math:`m = 6 \times`
  number of bodies): running it would require a rigid-body mechanics driver
  in mfem-mgis, out of scope; the SOCCP driver prototype (phase 0) can
  nevertheless be validated on small FCLIB subproblems extracted from the
  library, as an external check of the driver itself.

## 7. Actionable notes

1. This direction is tracked as issue #599 (the friction roadmap: the AL
   resolution is the acceptance route, the IPM is the alternative for the
   tight-tolerance and redundant-constraint regimes); cite the paper in the
   theory manual, Coulomb friction section, as the reference of the
   interior point alternative (the same pattern as the crossed-secant
   reference of the frictionless splitting direction, issue #594).
2. Write the incremental SOCCP specification (the derivation note of risk
   3: the mapping of section 3.1 fixed as a specification, the signs, the
   starting point construction, the slater diagnostic) before any code,
   following the `aster-algorithm-spec.md` pattern.
3. Phase 0 — the SOCCP driver prototype: standalone (no mfem-mgis
   integration), the Mehrotra IPM with the semi-smooth Newton step and the
   fraction-to-the-boundary rule, on the reduced form :math:`W r + q + E s =
   u` with dense :math:`W` (the subproblems of the paper are small: the
   FCLIB subproblems and the condensed problems of
   `RigidBodyCoulombFrictionTest`); validate the quadratic convergence and
   the path geometry (stick, slip, take-off, the state transitions) against
   the known Coulomb solutions; the Gauss-Seidel reference solver of the
   friction tests as the cross-check.
4. Phase 1 — scope 1 (the friction-only IPM): the resolution option of the
   `Coulomb` model, the tangential SOCCP driver inside the active-set loop
   (the friction state update becomes the IPM solve, the normal membership
   untouched), the validation battery of section 6, the iteration and
   tolerance comparison against the AL route on the front-dominated cases;
   the theory manual documents the option and the regime of the paper
   (tolerances below 1e-6).
5. Phase 2 — scope 2 (the full SOCCP): the extended system assembly on the
   LM route plumbing (the Jordan blocks, the :math:`s` rows), the
   active-set loop replaced by the path following, the starting point and
   the slater diagnostic, the validation on the full battery plus the
   redundant-constraint cases; the Elimination route documented as
   unavailable under the IPM resolution.
6. Phase 3 — the IPM-ANM continuation and the hybrid switch: the series
   driver (one factorization, :math:`N \approx 25` solves per step, the
   radius estimate, the roll-back plus Newton refinement), the monotony
   detection of :math:`\tau`, the switch IPM/IPM-ANM/AL per the paper's
   conclusion; the parallel (MUMPS) support.
7. The AL machinery is not removed at any phase: it remains the default and
   the acceptance route, and the hybrid switch of the paper's conclusion
   (IPM while :math:`\tau` decreases, ANM or AL at the turning points) makes
   the two resolutions complementary rather than competing.

## 8. Reading

The two approaches answer different questions. The paper optimizes the
*resolution of the contact-friction state problem*: a single second-order
path-following on the cone complementarity, robust and accurate under
redundant constraints and at tight tolerances, at the price of the extended
indefinite system, the strict feasibility and the conditioning. This library
optimizes the *exactness of the enforcement within the finite element
resolution*: the active-set equalities and the exact multipliers (or the
exact slaving), the friction resolved by the AL fixed point accelerated to
the tolerance of the Newton iteration. The IPM direction is an addition, not
a replacement: the exact routes remain the acceptance routes (reliability
first), and the IPM is the alternative for the regimes where the AL fixed
point is tolerance-limited — the documented failure cases of the friction
path.Phase 2 work item 3 (2026-12-27, the driver): `InteriorPointContact`, the
full reduced-SOCCP Mehrotra driver, ported line by line from the validated
Python prototype: the starting point `(1, mu, ..., mu)` of the paper, the
stopping test of equation (38), the predictor gate on the squared
non-smooth residual, the affine scaling step and the centering exponent,
the corrector with the de Saxcé affine term and the scalar complementarity
right-hand side, the fraction-to-the-boundary rule of the cone blocks and
the update of the step parameter; a singular Jacobian is a failure (the
paper tried several regularizations without improvement). The port-fidelity
finding: the affine and the corrector steps share the same Jacobian, and
the linear solver must preserve it (the first port's in-place elimination
destroyed it and stalled the path; root-caused against the prototype). The
validation of the driver: the manufactured states of the specification
(stick, slip, take-off, per node, dimensions 2 and 3), the brute-force
enumeration reference at `n = 1, d = 2`, the mu rescaling mapping in
physical units (the saturation, the opposite direction, the scalar
complementarity) and the interiority of the iterates on the trace.
