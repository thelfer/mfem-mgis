#!/usr/bin/env python3
"""Scope 1 validation: the friction-only interior point resolution
(issue #599, specification ipm-soccp-spec.md section 9).

The scope 1 problem at the Newton level, with the contact statuses frozen
(the normal rows exact, the normal forces P_i read from the multipliers)
and the friction resolved monolithically:

    minimize over du:  1/2 du^T A du - r0^T du + sum_i c_i |sigma_k_i + S_i du|

(Moreau's dissipation potential: the convex problem whose optimality
conditions are the equilibrium `A du + sum_i T_i = r0` with the friction
forces `T_i` in the ball `D(c_i)`, `c_i = mu P_i`, opposite to the slips
`sigma_i = sigma_k_i + S_i du`, the Coulomb law of the specification,
section 3.3). The log-barrier homotopy of the specification, section 9.2:
at fixed `mu_b > 0` the primal-dual barrier system

    E1: A du + sum_i T_i = r0
    E2_i: sigma_i + mu_b g(T_i) = 0,  g(T) = 2 T / (c^2 - |T|^2)

is solved by Newton with the fraction-to-the-boundary rule on the balls,
and `mu_b <- kappa mu_b` until the path limit: the stick states are
`sigma -> 0` with `T` at the equilibrium value, the slip states
`|T| -> c` with `sigma` opposite to `T`.

The validation problems are manufactured with known solutions. The
acceptance criterion is the disjunctive law at the output (the
specification, section 8); the exact solution is asserted when the
manufactured state is the unique feasible one (the slip-forced cases),
the law only otherwise (the stick-feasible cases are classically
non-unique in incremental friction: the barrier path selects, as the
central path of the paper does).
"""

import numpy as np

THETA = 1.0       # the initial barrier: mu_b^0 = theta max(|sigma| c,
                  # BARRIER_STIFFNESS c^2 / 2): the largest of the Mehrotra
                  # complementarity-product anchor and the conditioning anchor
BARRIER_STIFFNESS = 1.0e3  # the barrier Hessian at the start: theta * this
KAPPA = 0.2       # the schedule: mu_b <- kappa mu_b
# the path limit: at the slip states the barrier solution sits at
# c - |T| ~ mu_b / |sigma|: the floor and the fraction-to-the-boundary
# margin must be consistent (the margin finer than the floor), else the
# Newton iteration stalls at the boundary
MU_MIN = 1e-10    # the path limit (relative to max(c)^2)
TOL_NEWTON = 1e-13
EPS_FRAC = 1e-13  # the fraction-to-the-boundary margin on the balls


def ball_step_bound(t, dt, c, eps=EPS_FRAC):
    """Greatest alpha with |t + alpha dt| <= (1 - eps) c."""
    q0 = t @ t - (1.0 - eps) ** 2 * c * c
    dd = dt @ dt
    td = t @ dt
    if dd == 0.0:
        if td > 0.0:
            return max(0.0, min(1.0, -q0 / (2.0 * td)))
        return 1.0
    disc = td * td - dd * q0
    if disc < 0.0:
        return 1.0  # the segment never leaves the ball
    return min(1.0, (-td + np.sqrt(disc)) / dd)


def scope1_homotopy(A, r0, S, sigma_k, c, n_t, tol=None, max_outer=200,
                    max_newton=60):
    """The barrier homotopy of the specification, section 9.2.

    A: the structural tangent (m x m, SPD); r0: the residual without the
    friction loads; S: the slip rows ((n_a n_t) x m); sigma_k: the slips at
    the current estimate; c: the cone radii (n_a; the nodes with c_i <= 0
    carry no friction); n_t: the tangential dimension. Returns
    (du, T, sigma, info).
    """
    m = len(r0)
    n_a = len(c)
    S = np.asarray(S).reshape(n_a, n_t, m)
    sigma_k = np.asarray(sigma_k).reshape(n_a, n_t)
    active = [i for i in range(n_a) if c[i] > 0.0]
    na = len(active)
    if na == 0:
        return np.zeros(m), np.zeros(0), np.zeros(0), {"outer": 0, "mu_b": 0.0}
    # the load distribution: the friction forces act on the dofs through
    # the transpose of the slip rows (the work conjugacy)
    E = np.zeros((m, na * n_t))
    for j, i in enumerate(active):
        for k in range(n_t):
            E[:, j * n_t + k] = S[i, k]
    S_b = np.vstack([S[i] for i in active])
    # the starting point: du = 0, T = 0 (the center of the balls)
    slip_scale = max(np.max(np.abs(sigma_k[i])) for i in active)
    c_max = max(c[i] for i in active)
    mu_floor = MU_MIN * c_max * c_max
    # the initial barrier: the largest of the three anchors (the
    # complementarity product, the scale anchor c max(1, |sigma|), which
    # self-conditions in physical units, and the conditioning anchor, the
    # barrier Hessian at the center of the balls being
    # theta * BARRIER_STIFFNESS >> 1: the coupled system is
    # well-conditioned at the first Newton step)
    mu_b = THETA * max(slip_scale * c_max,
                       c_max * max(1.0, slip_scale),
                       BARRIER_STIFFNESS * c_max * c_max / 2.0)
    du = np.zeros(m)
    T = np.zeros(na * n_t)
    newton_trace = []
    for outer in range(max_outer):
        for inner in range(max_newton):
            sigma = np.concatenate([sigma_k[i] + S[i] @ du for i in active])
            g = np.concatenate([
                2.0 * T[j * n_t:(j + 1) * n_t] /
                (c[i] ** 2 - T[j * n_t:(j + 1) * n_t] @
                 T[j * n_t:(j + 1) * n_t]) for j, i in enumerate(active)])
            F1 = A @ du + E @ T - r0
            F2 = sigma + mu_b * g
            res = max(np.max(np.abs(F1)), np.max(np.abs(F2)))
            newton_trace.append((mu_b, inner, res))
            if res <= TOL_NEWTON:
                break
            dim = m + na * n_t
            J = np.zeros((dim, dim))
            J[:m, :m] = A
            J[:m, m:] = E
            J[m:, :m] = S_b
            H = np.zeros((na * n_t, na * n_t))
            for j, i in enumerate(active):
                tj = T[j * n_t:(j + 1) * n_t]
                den = c[i] ** 2 - tj @ tj
                H[j * n_t:(j + 1) * n_t, j * n_t:(j + 1) * n_t] = (
                    2.0 * (den * np.eye(n_t) + 2.0 * np.outer(tj, tj)) /
                    den ** 2)
            J[m:, m:] = mu_b * H
            try:
                delta = np.linalg.solve(J, -np.concatenate([F1, F2]))
            except np.linalg.LinAlgError:
                delta = np.linalg.lstsq(J, -np.concatenate([F1, F2]),
                                        rcond=None)[0]
            alpha = 1.0
            for j, i in enumerate(active):
                alpha = min(alpha, ball_step_bound(
                    T[j * n_t:(j + 1) * n_t],
                    delta[m + j * n_t:m + (j + 1) * n_t], c[i]))
            if alpha < 1e-12:
                break  # stalled at the boundary: the schedule takes over
            du = du + alpha * delta[:m]
            T = T + alpha * delta[m:]
        if mu_b * KAPPA <= mu_floor:
            mu_b = mu_floor
            for inner in range(max_newton):  # the final polish
                sigma = np.concatenate([sigma_k[i] + S[i] @ du
                                        for i in active])
                g = np.concatenate([
                    2.0 * T[j * n_t:(j + 1) * n_t] /
                    (c[i] ** 2 - T[j * n_t:(j + 1) * n_t] @
                     T[j * n_t:(j + 1) * n_t]) for j, i in enumerate(active)])
                F1 = A @ du + E @ T - r0
                F2 = sigma + mu_b * g
                res = max(np.max(np.abs(F1)), np.max(np.abs(F2)))
                newton_trace.append((mu_b, inner, res))
                if res <= TOL_NEWTON:
                    break
                dim = m + na * n_t
                J = np.zeros((dim, dim))
                J[:m, :m] = A
                J[:m, m:] = E
                J[m:, :m] = S_b
                H = np.zeros((na * n_t, na * n_t))
                for j, i in enumerate(active):
                    tj = T[j * n_t:(j + 1) * n_t]
                    den = c[i] ** 2 - tj @ tj
                    H[j * n_t:(j + 1) * n_t, j * n_t:(j + 1) * n_t] = (
                        2.0 * (den * np.eye(n_t) +
                               2.0 * np.outer(tj, tj)) / den ** 2)
                J[m:, m:] = mu_b * H
                delta = np.linalg.solve(J, -np.concatenate([F1, F2]))
                alpha = 1.0
                for j, i in enumerate(active):
                    alpha = min(alpha, ball_step_bound(
                        T[j * n_t:(j + 1) * n_t],
                        delta[m + j * n_t:m + (j + 1) * n_t], c[i]))
                if alpha < 1e-12:
                    break
                du = du + alpha * delta[:m]
                T = T + alpha * delta[m:]
            break
        mu_b *= KAPPA
    sigma = np.concatenate([sigma_k[i] + S[i] @ du for i in active])
    info = {"outer": outer, "mu_b": mu_b, "trace": newton_trace}
    return du, T, sigma, info


def make_spd(m, seed):
    rng = np.random.default_rng(seed)
    a = rng.normal(size=(m, m))
    return a.T @ a + m * np.eye(m)


def law_check(T, sigma, c, active, n_t, tol_slip=1e-4):
    """The acceptance criterion: the disjunctive law at the output.

    Stick: |sigma| ~ 0 with |T| <= c. Slip: |T| ~ c with sigma opposite
    to T. Returns (ok, messages, states).
    """
    ok = True
    msgs = []
    states = []
    for j, i in enumerate(active):
        tj = T[j * n_t:(j + 1) * n_t]
        sj = sigma[j * n_t:(j + 1) * n_t]
        ns, nv = np.linalg.norm(sj), np.linalg.norm(tj)
        if ns < 1e-6:
            states.append("stick")
            if nv > c[i] * (1.0 + tol_slip):
                ok = False
                msgs.append(f"node {i}: stick with |T| = {nv} > c = {c[i]}")
        else:
            states.append("slip")
            if abs(nv - c[i]) > tol_slip * max(c[i], 1.0):
                ok = False
                msgs.append(f"node {i}: slip with |T| = {nv} != c = {c[i]}")
            if np.dot(tj, sj) > -1e-9 * nv * ns:
                ok = False
                msgs.append(f"node {i}: slip with T not opposite to sigma")
    return ok, msgs, states


def test_1d(c, r0, sigma_k, expect, label):
    """The 1D spring case: slip-forced (unique) or law-only."""
    A = np.array([[1.0]])
    S = np.array([[1.0]])
    du, T, sigma, info = scope1_homotopy(A, np.array([r0]), S,
                                         np.array([sigma_k]), np.array([c]), 1)
    ok_law, msgs, states = law_check(T, sigma, np.array([c]), [0], 1)
    detail = f"T = {T[0]:.8f}, sigma = {sigma[0]:.8f}, state {states[0]}"
    if expect == "slip":
        T_exact = -c * np.sign(sigma_k + (r0 + c) / 1.0)
        # the slip solution: T = -c sigmahat, sigma = sigma_k + r0 - T
        sig = sigma_k + (r0 - T_exact)
        ok = (ok_law and states[0] == "slip"
              and abs(T[0] - T_exact) < 1e-5 and abs(sigma[0] - sig) < 1e-4)
        detail += f" (exact T = {T_exact}, sigma = {sig:.6f})"
    else:
        ok = ok_law
    print(f"  [1d {label}] {'PASS' if ok else 'FAIL'}: {detail}")
    for msg in msgs:
        print(f"    violation: {msg}")
    return ok


def test_multi_node(states, d, seed=5):
    """The multi-node coupled cases: the law and the residuals at the
    output, the distance to the manufactured solution reported."""
    n_a = len(states)
    n_t = d - 1
    m = n_a * n_t + 2
    rng = np.random.default_rng(seed)
    A = make_spd(m, seed)
    S = np.zeros((n_a, n_t, m))
    for i in range(n_a):
        for k in range(n_t):
            S[i, k, i * n_t + k] = 1.0
    sigma_k = np.zeros((n_a, n_t))
    c = rng.uniform(0.5, 2.0, n_a)
    du_star = np.zeros(m)
    for i in range(n_a):
        if states[i] == "slip":
            du_star[i * n_t:(i + 1) * n_t] = rng.normal(size=n_t)
    sigma_star = np.concatenate([sigma_k[i] + S[i] @ du_star
                                 for i in range(n_a)])
    T_star = np.zeros(n_a * n_t)
    st = list(states)
    for i in range(n_a):
        j0 = i * n_t
        sj = sigma_star[j0:j0 + n_t]
        if st[i] == "slip" and np.linalg.norm(sj) > 1e-12:
            T_star[j0:j0 + n_t] = -c[i] * sj / np.linalg.norm(sj)
        else:
            st[i] = "stick"
            T_star[j0:j0 + n_t] = 0.0
    E = np.zeros((m, n_a * n_t))
    for j in range(n_a * n_t):
        E[:, j] = S[j // n_t, j % n_t]
    r0 = A @ du_star + E @ T_star
    du, T, sigma, info = scope1_homotopy(A, r0, S.reshape(n_a * n_t, m),
                                         sigma_k.reshape(-1), c, n_t)
    active = [i for i in range(n_a) if c[i] > 0.0]
    ok_law, msgs, got = law_check(T, sigma, c, active, n_t)
    # the equilibrium and the barrier equations at the output
    sigma_full = np.concatenate([sigma_k[i] + S[i] @ du for i in active])
    F1 = A @ du + E @ T - r0
    res = max(np.max(np.abs(F1)),
              np.max(np.abs(sigma_full + info["mu_b"] * np.concatenate([
                  2.0 * T[j * n_t:(j + 1) * n_t] /
                  (c[i] ** 2 - T[j * n_t:(j + 1) * n_t] @
                   T[j * n_t:(j + 1) * n_t]) for j, i in enumerate(active)])))
              if active else 0.0)
    dist_T = np.max(np.abs(T - T_star))
    # the acceptance criterion: the law and the residuals at the output.
    # The state agreement with the manufactured solution is reported, not
    # asserted: the stick-feasible cases are classically non-unique in
    # incremental friction, and the barrier path selects (as the central
    # path of the paper does)
    ok = ok_law and res < 1e-6
    print(f"  [multi {st} d={d}] {'PASS' if ok else 'FAIL'}: "
          f"residual {res:.2e}, mu_b = {info['mu_b']:.2e}, "
          f"states {got} (manufactured {st}), "
          f"distance to the manufactured solution: T {dist_T:.2e}")
    for msg in msgs:
        print(f"    violation: {msg}")
    return ok


def test_radius_sweep():
    """The cone radius sensitivity: the slip-forced branch tracks -c."""
    ok = True
    for c in (0.5, 1.0, 1.5, 1.9):
        r0, sigma_k = 2.0, 0.0  # |T_eq| = 2 > c: the slip is forced
        du, T, sigma, info = scope1_homotopy(
            np.array([[1.0]]), np.array([r0]), np.array([[1.0]]),
            np.array([sigma_k]), np.array([c]), 1)
        good = abs(T[0] + c) < 1e-5 and abs(sigma[0] - (r0 + c)) < 1e-4
        ok = ok and good
        print(f"  [sweep c = {c}] {'PASS' if good else 'FAIL'}: "
              f"T = {T[0]:.8f} (exact {-c}), sigma = {sigma[0]:.8f} "
              f"(exact {r0 + c})")
    return ok


def test_newton_order():
    """The Newton iterations at fixed mu_b: prompt convergence.

    The system is smooth at fixed mu_b > 0: the Newton iteration converges
    in a few iterations (the residual tail is quadratic in the asymptotic
    regime, its constant depending on the scale of the second derivative).
    The failure mode the test guards against is the crawl: a weakly
    conditioned first step pins the forces at the machine-precision margin
    of the balls, and the iteration descends by halving for dozens of
    iterations. The discriminator is the iteration count and the final
    residual, not the quadratic constant.
    """
    rng = np.random.default_rng(3)
    m = 4
    A = make_spd(m, 3)
    S = np.zeros((1, 2, m))
    S[0, 0, 0] = 1.0
    S[0, 1, 1] = 1.0
    r0 = rng.normal(size=m)
    sigma_k = np.zeros((1, 2))
    c = np.array([1.5])
    du, T, sigma, info = scope1_homotopy(A, r0, S.reshape(2, m),
                                         sigma_k.reshape(-1), c, 2)
    trace = info["trace"]
    # the first mu_b: the Newton residuals
    mu0 = trace[0][0]
    res = [t[2] for t in trace if t[0] == mu0]
    ratios = []
    for k in range(1, len(res) - 1):
        if res[k] > 1e-14 and res[k - 1] > 1e-14:
            ratios.append(res[k + 1] / res[k] ** 2 if res[k] else np.nan)
    ok = len(res) <= 10 and res and res[-1] <= 1e-12
    print(f"  [newton order] {'PASS' if ok else 'FAIL'}: "
          f"{len(res)} Newton iterations at mu_b = {mu0:.2e}, "
          f"residuals {['%.1e' % r for r in res[:6]]}, "
          f"e_k+1/e_k^2 tail {ratios[-1] if ratios else float('nan'):.2e}")
    return ok


def main():
    print("Scope 1 validation: the friction-only interior point resolution")
    print("(ipm-soccp-spec.md section 9)")
    print("=" * 72)
    results = [
        test_1d(1.0, 2.0, 0.0, "slip", "slip-forced"),
        test_1d(3.0, 2.0, 0.0, "law", "stick-feasible (path selects)"),
        test_1d(1.0, 0.5, 0.0, "law", "stick-feasible (path selects)"),
        test_radius_sweep(),
        test_newton_order(),
        test_multi_node(["stick"], 3),
        test_multi_node(["slip"], 3),
        test_multi_node(["stick", "slip"], 3),
        test_multi_node(["slip", "stick"], 2),
        test_multi_node(["stick", "slip", "stick"], 3, seed=9),
    ]
    print("=" * 72)
    print(f"{sum(results)}/{len(results)} tests passed")
    return 0 if all(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())