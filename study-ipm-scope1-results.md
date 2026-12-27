# Scope 1 validation results: the friction-only barrier homotopy

> Evidence of the Phase 1 design validation (issue #599, specification
> `ipm-soccp-spec.md` section 9): the prototype
> `study-ipm-scope1-prototype.py` implements the log-barrier homotopy of
> the friction-only interior point resolution and validates it on the
> manufactured problems with known solutions. Run:
> `python3 study-ipm-scope1-prototype.py` (numpy only). Result:
> **10/10 tests passed**.

## 1. What is validated

The scope 1 problem is the convex minimization

`min_du 1/2 du^T A du - r0^T du + sum_i c_i |sigma_k_i + S_i du|`

(Moreau's dissipation potential; the equilibrium `A du + sum_i T_i = r0`
with the friction forces `T_i` in the balls `D(c_i)`, `c_i = mu P_i`,
opposite to the slips), and its primal-dual log-barrier system

`E1: A du + sum_i T_i = r0`;  `E2_i: sigma_i + mu_b g(T_i) = 0`,
`g(T) = 2 T / (c^2 - |T|^2)`

solved by Newton with the fraction-to-the-boundary rule on the balls,
`mu_b <- kappa mu_b` (kappa = 0.2, mu_b^0 = 0.5 max(c) max(1, |sigma_k|),
path limit mu_b = 1e-10 max(c)^2).

## 2. Results

- **the 1D slip-forced cases** (|r0| > c: the slip is the unique feasible
  state): the homotopy recovers the exact solution (`T = -c`,
  `sigma = sigma_k + r0 + c`) to 1e-5/1e-4;
- **the radius sweep** (c = 0.5, 1.0, 1.5, 1.9, slip forced): the slip
  branch tracks `-c` exactly at every radius: the cone radius refresh (the
  normal forces read from the multipliers between the active-set
  iterations) drives the friction bound self-consistently;
- **the Newton iterations at fixed mu_b converge promptly**: the residual
  trace at the start of the schedule is `2.6 -> 2.1e-9 -> 4.4e-16` (the
  quadratic constant `e_{k+1}/e_k^2 ~ 1e2` depends on the scale of the
  second derivative; the failure mode the iteration guard watches is the
  crawl: a weakly conditioned start pins the forces at the machine
  precision margin of the balls and the residual descends by halving for
  dozens of iterations — root-caused during the C++ wiring, the schedule
  anchor is now the largest of three terms, `ipm-soccp-spec.md` section
  9.6);
- **the multi-node coupled cases** (1 to 3 active nodes, d = 2 and 3,
  mixed states, SPD coupled tangent): the law and the residuals at the
  output (the acceptance criterion, the specification section 8): all
  pass, residuals 1e-7 to 1e-9 at the path limit, the states matching the
  manufactured solution in 4 cases over 5;
- **the stick-feasible cases are non-unique** (the classical incremental
  friction non-uniqueness: stick `sigma = 0, |T| <= c` and slip
  `|T| = c, T` opposite coexist): the barrier path selects, as the central
  path of the paper selects among the accumulation points (the paper,
  theorem 3: "there is no guarantee of the uniqueness of such a
  trajectory"). The selection was observed to depend on the barrier
  schedule (the same problem selected stick at the 1e-14 floor and slip
  at the 1e-10 floor): the C++ driver must document the selection, and
  the Phase 1 validation must check the law at the output, not a
  prescribed state, on the stick-feasible cases.

## 3. Findings carried to the C++ driver

1. **the floor/margin consistency**: at the slip states the barrier
   solution sits at `c - |T| ~ mu_b / |sigma|`: the path limit and the
   fraction-to-the-boundary margin must be consistent (the margin finer
   than the floor: 1e-10 vs 1e-13 here), else the Newton iteration
   stalls at the boundary with an O(1) residual (the first run of the
   prototype stalled at 1.31 with a 1e-14 floor and a 1e-12 margin);
2. **the schedule**: mu_b^0 anchored on the scales of the problem
   (max(c) max(1, |sigma_k|)), kappa = 0.2, ~14 outer steps from 0.5 to
   the 1e-10 floor, 2 to 5 Newton iterations per step: the homotopy
   costs ~40 coupled solves on the small systems — the factorization of
   the coupled matrix changes at every schedule step (the barrier Hessian
   scales with mu_b): the Phase 1 integration must reuse the factorization
   within a schedule step (the Newton iterations) and refactorize across
   them, as the paper does for the Jacobian of equation (35);
3. **the state selection** on the stick-feasible cases (finding 2 above):
   the driver returns the path selection, the law holding node by node;
4. **the warm start**: `T = 0` (the center of the balls) is strictly
   interior for every `c_i > 0` and the homotopy converges from it in all
   the tested cases; the carry-over of `T` between the active-set
   iterations (re-interiorized) is the natural warm start of the driver.

## 4. Reading

The scope 1 design of the specification, section 9, is validated
numerically: the barrier homotopy resolves the friction-only complementarity
on the ball section of the cone, the states emerge from the path (no
combinatorial decision, no projection fixed point, no augmentation
parameter), the Newton iterations are quadratic at fixed barrier, and the
cone radius refresh drives the Coulomb bound self-consistently. What
remains for Phase 1 is the C++ port and the solver integration (the
extended assembly on the Lagrange multipliers route plumbing, the
`Resolution` option of the Coulomb model, the validation battery against
the augmented Lagrangian route on the existing anchors), and for Phase 2
the full Mehrotra machinery of the paper on the complete cone system
(the scope 2, validated at the driver level by
`study-ipm-prototype.py`, 13/13).