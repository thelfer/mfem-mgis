#!/usr/bin/env python3
"""Phase 0 prototype of the interior point resolution of the frictional
contact SOCCP (issue #599, specification: ipm-soccp-spec.md).

Standalone: no mfem-mgis integration. Implements the reduced form of the
paper (hal-05551912, equations (24) and (35), Algorithm 1):

    W rt + q + E s = wt,   s = ell(wt),   wt (.) rt = 0,   (wt, rt) in K^2

in the rescaled variables of the paper (P_mu change of variables: the cones
are the standard Lorentz cones, mu = 1):

  - rt_i = (P_i, T_i / mu): the rescaled reaction, in the Coulomb cone
    K = {(x0, xbar) : |xbar| <= x0};
  - wt_i = (gamma_i + mu |sigma_i|, mu sigma_i): the modified kinematic
    vector (the de Saxce term E s injected in the normal component);
  - s_i = mu |sigma_i| = |wt_i, tangential|: the auxiliary variable;
  - the complementarity wt (.) rt = 0 is the Jordan product of the Euclidean
    Jordan algebra attached to the Lorentz cones (appendix A of the paper).

The Mehrotra predictor-corrector iteration (Algorithm 1 of the paper) with
the semi-smooth Newton step for s = ell(wt) and the fraction-to-the-boundary
rule. Validation: the constructed-solution law check (the acceptance
criterion of the specification, section 8), the brute-force state enumeration
reference (n = 1, d = 2), the convergence order, the path geometry and the
mu rescaling mapping.
"""

import numpy as np

# ---------------------------------------------------------------------------
# Jordan algebra of the Lorentz cones (appendix A of the paper)
# ---------------------------------------------------------------------------


def jprod(x, y):
    """Jordan product of two cone vectors of the same dimension."""
    out = np.empty_like(x)
    out[0] = x[0] * y[0] + x[1:] @ y[1:]
    out[1:] = x[0] * y[1:] + y[0] * x[1:]
    return out


def arw(x):
    """Arrow matrix Arw(x) of a cone vector: x (.) y = Arw(x) y."""
    d = len(x)
    m = np.zeros((d, d))
    m[0, 0] = x[0]
    m[0, 1:] = x[1:]
    m[1:, 0] = x[1:]
    m[1:, 1:] = x[0] * np.eye(d - 1)
    return m


def det(x):
    """Determinant of a cone vector: det(x) = x0^2 - |xbar|^2."""
    return x[0] * x[0] - x[1:] @ x[1:]


def in_interior(x, eps=0.0):
    """x in int(K): det(x) > 0 and x0 > 0 (strictly, up to eps)."""
    return det(x) > eps and x[0] > eps


def ell(wt, d):
    """ell(wt): the tangential norms, per node (the non-smooth terms)."""
    wt = np.asarray(wt).reshape(-1)
    n = len(wt) // d
    return np.array([np.linalg.norm(wt[i * d + 1 : (i + 1) * d]) for i in range(n)])


# ---------------------------------------------------------------------------
# The reduced SOCCP system and its Jacobian
# ---------------------------------------------------------------------------


class SoccpSystem:
    """The reduced system G(x) = 0 and its Jacobian J(x).

    x = [rt (n*d); wt (n*d); s (n)], the equations

      R1 = W rt + q + E s - wt          (n*d)
      R2 = wt (.) rt                    (n*d, Jordan product per cone)
      R3 = s - ell(wt)                  (n)

    and the Jacobian (the paper, equation (35), reduced):

      [ W    -I    E ]
      [ U     R    0 ]     U = Arw(wt), R = Arw(rt) block diagonal
      [ 0    -L    I ]     L = d ell / d wt block diagonal
    """

    def __init__(self, W, q, d):
        self.W = np.asarray(W, dtype=float)
        self.q = np.asarray(q, dtype=float)
        self.d = d
        self.n = len(q) // d

    def residual(self, x, tau=None):
        rt = x[: self.n * self.d].reshape(self.n, self.d)
        wt = x[self.n * self.d : 2 * self.n * self.d].reshape(self.n, self.d)
        s = x[2 * self.n * self.d :]
        # E s: s injected in the normal component of wt
        es = np.zeros(self.n * self.d)
        es[:: self.d] = s
        r1 = self.W @ rt.reshape(-1) + self.q + es - wt.reshape(-1)
        r2 = np.concatenate([jprod(wt[i], rt[i]) for i in range(self.n)])
        r3 = s - ell(wt, self.d)
        return r1, r2, r3

    def jacobian(self, x):
        d, n = self.d, self.n
        rt = x[: n * d].reshape(n, d)
        wt = x[n * d : 2 * n * d].reshape(n, d)
        dim = 2 * n * d + n
        J = np.zeros((dim, dim))
        J[: n * d, : n * d] = self.W  # W is the full nd x nd Schur complement
        J[: n * d, n * d : 2 * n * d] = -np.eye(n * d)
        J[: n * d, 2 * n * d :] = _es_matrix(n, d)
        for i in range(n):
            rows = slice(n * d + i * d, n * d + (i + 1) * d)
            J[rows, i * d : (i + 1) * d] = arw(wt[i])
            J[rows, n * d + i * d : n * d + (i + 1) * d] = arw(rt[i])
            # L block: d ell / d wt at the modified vector, regularized
            l = np.zeros(d)
            nrm = np.linalg.norm(wt[i, 1:])
            if nrm > 0.0:
                l[1:] = wt[i, 1:] / nrm
            J[2 * n * d + i, n * d : 2 * n * d] = 0.0
            J[2 * n * d + i, n * d + i * d : n * d + (i + 1) * d] = -l
            J[2 * n * d + i, 2 * n * d + i] = 1.0
        return J


def _es_matrix(n, d):
    m = np.zeros((n * d, n))
    for i in range(n):
        m[i * d, i] = 1.0
    return m


# ---------------------------------------------------------------------------
# Fraction to the boundary (the paper, steps 5 and 11)
# ---------------------------------------------------------------------------


def cone_step_bound(x, dx, shrink):
    """Greatest alpha in (0, 1] with shrink*x + alpha*dx in K (one cone).

    The constraints: y0 = shrink*x0 + alpha*dx0 >= 0 and
    det(y) = y0^2 - |ybar|^2 >= 0, a quadratic in alpha with positive
    constant term (x in int(K), shrink > 0).
    """
    bounds = [1.0]
    # linear constraint on the normal component
    if dx[0] < 0.0:
        bounds.append(-shrink * x[0] / dx[0])
    # quadratic: A a^2 + B a + C >= 0
    a = dx[0] * dx[0] - dx[1:] @ dx[1:]
    b = 2.0 * (shrink * x[0] * dx[0] - shrink * (x[1:] @ dx[1:]))
    c = shrink * shrink * det(x)
    if a == 0.0:
        if b < 0.0:
            bounds.append(-c / b)
    else:
        disc = b * b - 4.0 * a * c
        if disc >= 0.0:
            sq = np.sqrt(disc)
            r1 = (-b - sq) / (2.0 * a)
            r2 = (-b + sq) / (2.0 * a)
            lo, hi = min(r1, r2), max(r1, r2)
            if a > 0.0:
                # q >= 0 outside (lo, hi): the first positive root bounds
                if lo > 0.0:
                    bounds.append(lo)
                elif hi > 0.0:
                    bounds.append(hi)
            else:
                # q >= 0 inside [lo, hi] with lo < 0 < hi: hi bounds
                if hi > 0.0:
                    bounds.append(hi)
    return min(bounds)


def fraction_to_boundary(rt, wt, drt, dwt, shrink, d):
    """Step length keeping (rt, wt) + alpha (drt, dwt) in the cones."""
    rt = np.asarray(rt).reshape(-1)
    wt = np.asarray(wt).reshape(-1)
    drt = np.asarray(drt).reshape(-1)
    dwt = np.asarray(dwt).reshape(-1)
    n = len(rt) // d
    alpha = 1.0
    for i in range(n):
        for base, dbase in ((rt[i * d : (i + 1) * d], drt[i * d : (i + 1) * d]),
                            (wt[i * d : (i + 1) * d], dwt[i * d : (i + 1) * d])):
            alpha = min(alpha, cone_step_bound(base, dbase, shrink))
    return alpha


# ---------------------------------------------------------------------------
# The Mehrotra interior point method (Algorithm 1 of the paper)
# ---------------------------------------------------------------------------


class MehrotraParams:
    def __init__(self):
        self.eta1 = 1e-10
        self.eta2 = 3.0
        self.eta3 = 1.0
        self.gamma1 = 0.9
        self.gamma2 = 0.09
        self.c1 = 1.0
        self.c2 = 0.5
        self.gamma = 0.99
        self.step_floor = 1e-11


def solve_soccp(W, q, d, tol=1e-12, max_iter=200, params=None, history=False):
    """Mehrotra IPM on the reduced SOCCP. Returns (x, info)."""
    p = params or MehrotraParams()
    sys = SoccpSystem(W, q, d)
    n = sys.n
    # the paper's starting point: wt_i = rt_i = (1.0, 0.1, ..., 0.1)
    rt0 = np.tile(np.array([1.0] + [0.1] * (d - 1)), n)
    x = np.concatenate([rt0, rt0.copy(), ell(rt0, d)])
    gamma = p.gamma
    hist = []
    for it in range(max_iter):
        r1, r2, r3 = sys.residual(x)
        # stopping test (equation (38))
        comp = max(np.linalg.norm(r2[i * d : (i + 1) * d]) for i in range(n))
        stop = max(np.max(np.abs(r1)), np.max(np.abs(r3)), comp)
        if history:
            hist.append((it, stop, np.dot(x[n * d : 2 * n * d], x[: n * d]) / n))
        if stop <= tol:
            return x, {"converged": True, "iterations": it, "residual": stop,
                       "history": hist}
        tau = np.dot(x[n * d : 2 * n * d], x[: n * d]) / n
        J = sys.jacobian(x)
        aff = np.zeros(n * d)  # the affine correction dua (.) dra
        if np.linalg.norm(r3) ** 2 >= p.c1 * np.linalg.norm(r2) ** 2:
            # predictor gate: full centering (the paper, step 3)
            sigma = 0.998
        else:
            try:
                da = np.linalg.solve(J, -np.concatenate([r1, r2, r3]))
            except np.linalg.LinAlgError:
                da = np.linalg.lstsq(J, -np.concatenate([r1, r2, r3]),
                                     rcond=None)[0]
            dra = da[: n * d].reshape(n, d)
            dwt = da[n * d : 2 * n * d].reshape(n, d)
            alpha_a = fraction_to_boundary(
                x[: n * d].reshape(n, d), x[n * d : 2 * n * d].reshape(n, d),
                dra, dwt, 1.0, d)
            tau_a = np.dot(x[n * d : 2 * n * d] + alpha_a * dwt.reshape(-1),
                           x[: n * d] + alpha_a * dra.reshape(-1)) / n
            beta = max(1.0, p.eta2 * alpha_a * alpha_a) if tau > p.eta1 else p.eta3
            sigma = 0.998 * min(1.0, (tau_a / tau) ** beta)
            if sigma < p.c2:
                for i in range(n):
                    aff[i * d :(i + 1) * d] = jprod(dwt[i], dra[i])
        # corrector (equation (37))
        rhs = np.concatenate([
            -r1,
            -r2 - aff + sigma * tau * np.tile(np.eye(d)[0], n),
            -r3,
        ])
        try:
            dd = np.linalg.solve(J, rhs)
        except np.linalg.LinAlgError:
            dd = np.linalg.lstsq(J, rhs, rcond=None)[0]
        drt = dd[: n * d].reshape(n, d)
        dwt = dd[n * d : 2 * n * d].reshape(n, d)
        alpha = fraction_to_boundary(
            x[: n * d].reshape(n, d), x[n * d : 2 * n * d].reshape(n, d),
            drt, dwt, gamma, d)
        if alpha < p.step_floor:
            return x, {"converged": False, "iterations": it,
                       "residual": stop, "reason": "step length",
                       "history": hist}
        gamma = p.gamma1 + alpha * p.gamma2
        x = x + alpha * dd
    return x, {"converged": False, "iterations": max_iter, "residual": stop,
               "reason": "max iterations", "history": hist}

# ---------------------------------------------------------------------------
# Validation suite (section 6 of the study note)
# ---------------------------------------------------------------------------


def make_spd(nd, seed):
    rng = np.random.default_rng(seed)
    a = rng.normal(size=(nd, nd))
    return a.T @ a + nd * np.eye(nd)


def state_of(rt_i, wt_i, s_i, d, tol=1e-9):
    """Classify the state of a node from the solution (the disjunctive law).

    Absolute thresholds: the take-off solution is the cone apex (rt = 0),
    which the path approaches without ever reaching (the iterates are
    strictly interior), so the classification uses an absolute scale.
    """
    p, t = rt_i[0], rt_i[1:]
    if p < tol and np.linalg.norm(t) < tol:
        return "take-off"
    if np.linalg.norm(wt_i[1:]) < tol:
        return "stick"
    return "slip"


def law_check(x, d, tol=1e-7):
    """Check the disjunctive law of the paper (equation (15)) at the output.

    Returns (ok, states, violations): the acceptance criterion of the
    specification, section 8.
    """
    n = len(x) // (2 * d + 1)
    rt = x[: n * d].reshape(n, d)
    wt = x[n * d : 2 * n * d].reshape(n, d)
    s = x[2 * n * d :]
    ok = True
    states = []
    violations = []
    for i in range(n):
        p, t = rt[i][0], rt[i][1:]
        w0, m = wt[i][0], wt[i][1:]
        # cone membership (closed): |t| <= p, |m| <= w0
        if np.linalg.norm(t) > p + tol * max(p, 1.0):
            ok = False
            violations.append(f"node {i}: reaction outside the cone")
        if np.linalg.norm(m) > w0 + tol * max(w0, 1.0):
            ok = False
            violations.append(f"node {i}: kinematic vector outside the cone")
        # complementarity: the Jordan product vanishes
        jp = jprod(wt[i], rt[i])
        if np.max(np.abs(jp)) > tol * max(1.0, np.max(np.abs(wt[i])) * np.max(np.abs(rt[i]))):
            ok = False
            violations.append(f"node {i}: complementarity residual {np.max(np.abs(jp)):.2e}")
        # the auxiliary variable
        if abs(s[i] - np.linalg.norm(m)) > tol:
            ok = False
            violations.append(f"node {i}: s != |wt_T|")
        # the clearance
        g = w0 - s[i]
        if g < -tol:
            ok = False
            violations.append(f"node {i}: negative clearance {g:.2e}")
        states.append(state_of(rt[i], wt[i], s[i], d))
    return ok, states, violations


def constructed_problem(states, d, seed=7):
    """Build (W, q, x_star) so that `states` is an exact solution.

    Per node, in the rescaled variables (mu = 1 cones):
      stick:    wt = 0, s = 0, rt = (p, t) with |t| < p (contact, no slip)
      slip:     rt = (p, -p mhat), wt = (w0, w0 mhat), s = w0 (gamma = 0)
      take-off: rt = 0, wt = (w0, m), s = |m|, w0 >= |m| (gamma >= 0)
    """
    n = len(states)
    nd = n * d
    W = make_spd(nd, seed)
    rt_star = np.zeros(nd)
    wt_star = np.zeros(nd)
    s_star = np.zeros(n)
    rng = np.random.default_rng(seed + 1)
    for i, st in enumerate(states):
        sl_r = slice(i * d, (i + 1) * d)
        sl_w = slice(i * d, (i + 1) * d)  # wt_star is the wt block alone
        if st == "stick":
            p = rng.uniform(0.5, 2.0)
            t = rng.normal(size=d - 1)
            t *= 0.5 * p / max(np.linalg.norm(t), 1e-30)  # |t| = p/2 < p
            rt_star[sl_r] = np.concatenate([[p], t])
            # wt = 0, s = 0
        elif st == "slip":
            m = rng.normal(size=d - 1)
            mhat = m / np.linalg.norm(m)
            w0 = rng.uniform(0.3, 1.5)
            p = w0 * rng.uniform(0.8, 2.0)  # p free: the scalar part fixes c = p
            rt_star[sl_r] = np.concatenate([[p], -p * mhat])
            wt_star[sl_w] = np.concatenate([[w0], w0 * mhat])
            s_star[i] = w0
        else:  # take-off
            m = rng.normal(size=d - 1) * rng.uniform(0.1, 0.5)
            w0 = np.linalg.norm(m) * rng.uniform(1.2, 3.0)  # gamma > 0
            wt_star[sl_w] = np.concatenate([[w0], m])
            s_star[i] = np.linalg.norm(m)
    q = wt_star - W @ rt_star
    q[:: d] -= s_star  # E s
    return W, q, np.concatenate([rt_star, wt_star, s_star])


def test_constructed(name, states, d, tol=1e-10):
    W, q, x_star = constructed_problem(states, d)
    x, info = solve_soccp(W, q, d, tol=tol, max_iter=300, history=True)
    ok_conv = info["converged"]
    dist = np.max(np.abs(x - x_star)) if ok_conv else np.inf
    ok_law, got_states, viol = law_check(x, d)
    states_ok = ok_conv and got_states == list(states)
    passed = ok_conv and dist < 1e-6 and ok_law and states_ok
    print(f"  [{name}] states {states} (d={d}): "
          f"{'PASS' if passed else 'FAIL'} "
          f"({info['iterations']} iterations, residual {info['residual']:.2e}, "
          f"distance to the constructed solution {dist:.2e}, "
          f"states found {got_states})")
    for v in viol:
        print(f"    violation: {v}")
    return passed, info


def test_brute_force_n1(d, seed=11):
    """The n = 1, d = 2 brute-force state enumeration reference.

    The five candidate solutions of the specification (take-off; stick with
    wt_0 = 0; stick with rt = 0; slip with rt_T > 0; slip with rt_T < 0),
    each solved linearly and checked for feasibility; the IPM solution must
    match one of them.
    """
    W = make_spd(d, seed)
    q = np.array([seed * 0.1 - 1.3, 0.7])[:d] if d == 2 else None
    if q is None:
        return True, None  # the enumeration below is written for d = 2
    n = 1
    cands = []
    # take-off: rt = 0, wt = q + E s, s = |q_1|
    s0 = abs(q[1])
    wt0 = np.array([q[0] + s0, q[1]])
    if wt0[0] >= 0 and abs(wt0[1]) <= wt0[0] + 1e-12:
        cands.append(("take-off", np.array([0.0, 0.0]), wt0, np.array([s0])))
    # stick A: wt = 0, rt = -W^-1 q
    rtA = np.linalg.solve(W, -q)
    if rtA[0] >= 0 and abs(rtA[1]) <= rtA[0] + 1e-12:
        cands.append(("stick(wt=0)", rtA, np.zeros(2), np.zeros(1)))
    # stick B: rt = 0, wt = q, requires q_1 = 0, q_0 >= 0
    if abs(q[1]) < 1e-12 and q[0] >= 0:
        cands.append(("stick(rt=0)", np.zeros(2), q.copy(), np.zeros(1)))
    # slip c > 0: rt = (c, c), wt = (w0, -w0), s = w0
    #   R1: c (W[:,0] + W[:,1]) + w0 (0, 1) = -q
    M = np.column_stack([W[:, 0] + W[:, 1], np.array([0.0, 1.0])])
    try:
        cw = np.linalg.solve(M, -q)
        c, w0 = cw
        if c > 0 and w0 >= 0:
            cands.append(("slip+", np.array([c, c]), np.array([w0, -w0]), np.array([w0])))
    except np.linalg.LinAlgError:
        pass
    # slip c < 0: rt = (-c, c), wt = (w0, w0), s = w0
    #   R1: c (-W[:,0] + W[:,1]) + w0 (0, -1) = -q (w0 cancels in comp 0)
    M2 = np.column_stack([-(W[:, 0]) + W[:, 1], np.array([0.0, -1.0])])
    try:
        cw = np.linalg.solve(M2, -q)
        c, w0 = cw
        if c < 0 and w0 >= 0:
            cands.append(("slip-", np.array([-c, c]), np.array([w0, w0]), np.array([w0])))
    except np.linalg.LinAlgError:
        pass
    if not cands:
        print("  [brute n=1] FAIL: no feasible candidate (infeasible problem)")
        return False, None
    x, info = solve_soccp(W, q, 2, tol=1e-12, max_iter=300)
    best, best_dist = None, np.inf
    for st, rt, wt, s in cands:
        ref = np.concatenate([rt, wt, s])
        dist = np.max(np.abs(x - ref))
        if dist < best_dist:
            best, best_dist = (st, ref), dist
    ok = info["converged"] and best_dist < 1e-6
    print(f"  [brute n=1 d=2] {'PASS' if ok else 'FAIL'} "
          f"({len(cands)} feasible candidates: {[c[0] for c in cands]}; "
          f"IPM matches {best[0] if best else None}, distance {best_dist:.2e}, "
          f"{info['iterations']} iterations)")
    return ok, info


def test_convergence_order(states, d):
    """The residual history: the local rate of the Mehrotra iteration."""
    W, q, x_star = constructed_problem(states, d, seed=23)
    x, info = solve_soccp(W, q, d, tol=1e-14, max_iter=300, history=True)
    res = [h[1] for h in info["history"]]
    # the local rate in the tail: the ratio of consecutive residuals
    rates = [res[k + 1] / res[k] for k in range(len(res) - 2, len(res) - 1)
             if res[k] > 1e-16]
    rate = rates[-1] if rates else float("nan")
    # the order: log(res_{k+1}/res_k) / log(res_k/res_{k-1})
    orders = []
    for k in range(2, len(res) - 1):
        if res[k - 1] > 1e-16 and res[k] > 1e-16 and res[k + 1] > 1e-16:
            orders.append(np.log(res[k + 1] / res[k]) / np.log(res[k] / res[k - 1]))
    order = np.median(orders) if orders else float("nan")
    tail = [f"{r:.1e}" for r in res[-5:]]
    verdict = "superlinear" if (orders and order > 1.2) else "linear"
    print(f"  [order {states} d={d}] {'PASS' if info['converged'] else 'FAIL'}: "
          f"converged in {info['iterations']} iterations; residual tail {tail}; "
          f"local rate ~{rate:.1e}, empirical order ~{order:.2f} ({verdict})")
    return info["converged"]


def test_path_geometry(states, d):
    """The path geometry: the states emerge from the path, tau decreases."""
    W, q, x_star = constructed_problem(states, d, seed=31)
    sysm = SoccpSystem(W, q, d)
    p = MehrotraParams()
    n = len(states)
    # replay the iteration, recording the per-node cone geometry
    rt0 = np.tile(np.array([1.0] + [0.1] * (d - 1)), n)
    x = np.concatenate([rt0, rt0.copy(), ell(rt0, d)])
    gamma = p.gamma
    traj = []  # per iteration: (tau, boundary ratios |rt_T|/rt_0, rt_0)
    for it in range(300):
        r1, r2, r3 = sysm.residual(x)
        comp = max(np.linalg.norm(r2[i * d : (i + 1) * d]) for i in range(n))
        stop = max(np.max(np.abs(r1)), np.max(np.abs(r3)), comp)
        rt = x[: n * d].reshape(n, d)
        ratios = [np.linalg.norm(rt[i, 1:]) / max(rt[i, 0], 1e-300)
                  for i in range(n)]
        tau = np.dot(x[n * d : 2 * n * d], x[: n * d]) / n
        traj.append((it, tau, ratios, [rt[i, 0] for i in range(n)]))
        if stop <= 1e-13:
            break
        # one Mehrotra iteration (same as solve_soccp)
        tau_g = tau
        J = sysm.jacobian(x)
        aff = np.zeros(n * d)
        if np.linalg.norm(r3) ** 2 >= p.c1 * np.linalg.norm(r2) ** 2:
            sigma = 0.998
        else:
            da = np.linalg.solve(J, -np.concatenate([r1, r2, r3]))
            dra = da[: n * d].reshape(n, d)
            dwt = da[n * d : 2 * n * d].reshape(n, d)
            alpha_a = fraction_to_boundary(
                x[: n * d].reshape(n, d), x[n * d : 2 * n * d].reshape(n, d),
                dra, dwt, 1.0, d)
            tau_a = np.dot(x[n * d : 2 * n * d] + alpha_a * dwt.reshape(-1),
                           x[: n * d] + alpha_a * dra.reshape(-1)) / n
            beta = (max(1.0, p.eta2 * alpha_a * alpha_a) if tau_g > p.eta1
                    else p.eta3)
            sigma = 0.998 * min(1.0, (tau_a / tau_g) ** beta)
            if sigma < p.c2:
                for i in range(n):
                    aff[i * d : (i + 1) * d] = jprod(dwt[i], dra[i])
        rhs = np.concatenate([-r1,
                              -r2 - aff + sigma * tau_g * np.tile(np.eye(d)[0], n),
                              -r3])
        dd = np.linalg.solve(J, rhs)
        drt = dd[: n * d].reshape(n, d)
        dwt = dd[n * d : 2 * n * d].reshape(n, d)
        alpha = fraction_to_boundary(
            x[: n * d].reshape(n, d), x[n * d : 2 * n * d].reshape(n, d),
            drt, dwt, gamma, d)
        if alpha < p.step_floor:
            break
        gamma = p.gamma1 + alpha * p.gamma2
        x = x + alpha * dd
    taus = [t[1] for t in traj]
    mono = all(taus[k + 1] <= taus[k] * (1.0 + 1e-9) for k in range(len(taus) - 1))
    # the boundary ratio of each node: 0 inside the cone, 1 on the boundary
    # (the slip case). The ratio evolves continuously: the state emerges
    # from the path, it is never decided.
    ratio_end = [traj[-1][2][i] for i in range(n)]
    p_end = [traj[-1][3][i] for i in range(n)]
    converged = len(traj) < 300
    print(f"  [path {states} d={d}] {'PASS' if converged else 'FAIL'}: "
          f"{len(traj)} iterations, tau monotone: {mono}, "
          f"tau {taus[0]:.3e} -> {taus[-1]:.3e}")
    for i in range(n):
        print(f"    node {i} ({states[i]}): boundary ratio "
              f"{traj[0][2][i]:.3f} -> {ratio_end[i]:.4f}, "
              f"P: {traj[0][3][i]:.3f} -> {p_end[i]:.3e}")
    return converged


def test_mu_mapping():
    """The mu rescaling mapping: a physical slip problem, mu != 1.

    Physical data: P = 2, mu = 0.3, slip sigma = (0.5, 0.1) (d = 3):
    T = -mu P sigma_hat, rt = (P, T/mu), wt = (mu |sigma|, mu sigma),
    s = mu |sigma|. The IPM runs on the rescaled problem (mu = 1 cone); the
    solution is mapped back and the Coulomb law checked in physical units.
    """
    mu, P = 0.3, 2.0
    sigma = np.array([0.5, 0.1])
    shat = sigma / np.linalg.norm(sigma)
    T = -mu * P * shat
    rt_star = np.concatenate([[P], T / mu])
    wt_star = np.concatenate([[mu * np.linalg.norm(sigma)], mu * sigma])
    s_star = np.array([mu * np.linalg.norm(sigma)])
    d = 3
    W = make_spd(d, 41)
    x_star = np.concatenate([rt_star, wt_star, s_star])
    q = wt_star - W @ rt_star
    q[:: d] -= s_star
    x, info = solve_soccp(W, q, d, tol=1e-12, max_iter=300)
    rt = x[:d]
    wt = x[d : 2 * d]
    s = x[2 * d]
    # map back: T = mu rt_T; sigma = wt_T / mu; gamma = wt_0 - s
    Tb = mu * rt[1:]
    sigb = wt[1:] / mu
    gamma = wt[0] - s
    ok_conv = info["converged"]
    ok_bound = abs(np.linalg.norm(Tb) - mu * rt[0]) < 1e-7  # saturation
    ok_opp = np.dot(Tb, sigb) < 0 and np.linalg.norm(
        Tb + mu * rt[0] * sigb / np.linalg.norm(sigb)) < 1e-7  # opposite to the slip
    ok_comp = abs((gamma + mu * np.linalg.norm(sigb)) * rt[0]
                  + sigb @ Tb) < 1e-7  # scalar complementarity
    ok = ok_conv and ok_bound and ok_opp and ok_comp
    print(f"  [mu mapping d=3 mu={mu}] {'PASS' if ok else 'FAIL'}: "
          f"|T| = {np.linalg.norm(Tb):.6f} vs mu P = {mu * rt[0]:.6f}; "
          f"T.sigma = {np.dot(Tb, sigb):.2e} (opposite); "
          f"complementarity {abs((gamma + mu * np.linalg.norm(sigb)) * rt[0] + sigb @ Tb):.2e}; "
          f"{info['iterations']} iterations")
    return ok


def main():
    print("Phase 0 prototype of the interior point resolution of the")
    print("frictional contact SOCCP (issue #599, ipm-soccp-spec.md)")
    print("=" * 72)
    results = []
    print("Constructed-solution law check (the acceptance criterion):")
    results.append(test_constructed("stick", ["stick"], 3)[0])
    results.append(test_constructed("slip", ["slip"], 3)[0])
    results.append(test_constructed("take-off", ["take-off"], 3)[0])
    results.append(test_constructed("stick+slip", ["stick", "slip"], 3)[0])
    results.append(test_constructed("slip+take-off", ["slip", "take-off"], 2)[0])
    results.append(test_constructed("mixed 3 nodes", ["stick", "slip", "take-off"], 3)[0])
    results.append(test_constructed("2D stick+slip", ["stick", "slip"], 2)[0])
    print("Brute-force state enumeration reference (n = 1, d = 2):")
    results.append(test_brute_force_n1(2)[0])
    print("Convergence order:")
    results.append(test_convergence_order(["slip"], 3))
    results.append(test_convergence_order(["stick", "slip"], 2))
    print("Path geometry:")
    results.append(test_path_geometry(["stick", "slip"], 3))
    results.append(test_path_geometry(["slip", "take-off"], 3))
    print("mu rescaling mapping:")
    results.append(test_mu_mapping())
    print("=" * 72)
    n_pass = sum(results)
    print(f"{n_pass}/{len(results)} tests passed")
    return 0 if n_pass == len(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
