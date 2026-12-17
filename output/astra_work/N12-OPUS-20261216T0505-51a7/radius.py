"""Radius of information for the low-energy remainder of d(u).

Computational assistance: Claude Opus, 16 December 2026, run N12-OPUS-20261216T0505-51a7.

Setting (thesis Part II, sec:five). With a = alpha/pi, the low-energy
remainder of d(u) after P7 is

    R(u) = -a^5 * sum_{j>=0} c_{8+j} mu_j(u),
    mu_j(u) = int_0^{7/4} 2 x^{17+2j} (2-x) exp(-u x) dx,

where c_p = C_p^{1PI} and G(x) = sum_j c_{8+j} x^{2j}. The constant c_8 = C8
is known exactly. The information class used by four_points.py is the box
|c_p| <= H_p (forest_coefficients.coefficient), together with exact values
G(x_i) at chosen nodes.

For a node set X the radius of information is

    r_u(X) = sup { sum_{j>=1} g_j mu_j(u) : |g_j| <= H_{8+j},
                   sum_{j>=1} g_j x_i^{2j} = 0 for every x_i in X }.

Since the class is a balanced box (after removing the exact constant term),
G0 +/- g with G0 = C8 are both admissible whenever g is, and they give
identical data at every node. Every algorithm that uses only these data
therefore errs by at least sum_j g_j mu_j on one of them (Smolyak). The
minimum over weights w of

    Phi(w) = sum_{j>=1} H_{8+j} |mu_j(u) - sum_i w_i x_i^{2j}|

is the dual of the same linear programme, so Phi(w) >= r_u for every w.

What this script certifies, all in Arb (python-flint) or exact rationals:
  * a lower bound: an explicit rational vector g, truncated at j <= J,
    which satisfies the node equations exactly and the box exactly;
  * an upper bound: Phi_J(w) for an explicit rational w, plus a rigorous
    tail for j > J (same convolution bound as five_points.py, with |w_i|).
Floating point (scipy HiGHS) is used only to find candidates.
"""
from fractions import Fraction as Q
import hashlib
import json
import sys
from pathlib import Path

sys.set_int_max_str_digits(0)

import numpy as np
from scipy.optimize import linprog
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "research/o4_handoff_2026-12-11"))
from five_points import CUT, moment                        # noqa: E402
from forest_coefficients import ALPHA, ball, coefficient, series_tail  # noqa: E402

J = 216          # coefficients c_9 .. c_{8+J} carried explicitly (as five_points.py)
ALLOC = arb("3.05e-26")
NODES4 = ("0.721008272056845", "1.043799543948948",
          "1.3793584135048667", "1.6643687522054904")


def setup():
    ctx.prec = 2048
    thesis = json.loads((ROOT / "output/data/e4_budget_window.json").read_bytes())["thesis"]
    ends = {"u_minus": arb(thesis["u_minus"]), "u_plus": arb(thesis["u_plus"])}
    a5 = (ball(ALPHA) / arb.pi())**5
    H = [coefficient(8 + j) for j in range(1, J + 1)]      # exact rationals
    mu = {k: [moment(u, j) for j in range(1, J + 1)] for k, u in ends.items()}
    mu0 = {k: moment(u, 0) for k, u in ends.items()}
    return ends, a5, H, mu, mu0


def tail_bound(mu0, w, xs):
    """Upper bound on sum_{j>J} H_{8+j} |mu_j - sum_i w_i x_i^{2j}|.

    H_p <= (3040/192) binom(2p+9,9) 4^-p for every p (thesis, proof of the
    absolute-coefficient proposition); mu_j <= mu_0 (7/4)^{2j} and
    x_i^{2j} <= (7/4)^{2j}. Summing over all k >= 2(J+9) overcounts.
    """
    omitted = Q(4 * 760, 192) * series_tail(CUT / 2, 2 * (J + 9), 9) / CUT**16
    return (mu0 + sum(abs(ball(wi)) for wi in w)) * ball(omitted)


def float_lp(Hf, muf, xs_f, fixed_zero=()):
    """Primal LP in floats: max sum t_j H_j mu_j, |t_j|<=1, node equations."""
    n = len(Hf)
    c = -np.array([h * m for h, m in zip(Hf, muf)])
    scale = np.abs(c).max()
    c = c / scale
    A = np.array([[h * x**(2 * (j + 1)) for j, h in enumerate(Hf)] for x in xs_f])
    A = A / np.abs(A).max(axis=1, keepdims=True)
    bounds = [(0.0, 0.0) if j in fixed_zero else (-1.0, 1.0) for j in range(n)]
    res = linprog(c, A_eq=A, b_eq=np.zeros(len(xs_f)), bounds=bounds, method="highs")
    assert res.status == 0, res.message
    return res.x


def certify(H, mu_u, mu0_u, xs, fixed_zero=(), tail=None):
    """Return (lower, upper, details) for r_u at nodes xs (exact rationals)."""
    m = len(xs)
    Hf = [float(h) for h in H]
    muf = [float(v.mid()) for v in mu_u]
    xs_f = [float(x) for x in xs]
    t = float_lp(Hf, muf, xs_f, fixed_zero)
    free = [j for j in range(J) if j not in fixed_zero]
    # Active (non-saturated) indices: the m closest to the interior.
    order = sorted(free, key=lambda j: abs(abs(t[j]) - 1.0), reverse=True)
    active = sorted(order[:m])
    sign = [0 if j in fixed_zero else (1 if t[j] >= 0 else -1) for j in range(J)]
    # Exact primal completion: solve for the active coordinates.
    rhs = [-sum(sign[j] * H[j] * xs[i]**(2 * (j + 1)) for j in range(J) if j not in active)
           for i in range(m)]
    M = [[H[k] * xs[i]**(2 * (k + 1)) for k in active] for i in range(m)]
    tk = solve_exact(M, rhs)
    feasible = all(abs(v) <= 1 for v in tk)
    tt = [Q(s) for s in sign]
    for k, v in zip(active, tk):
        tt[k] = v
    for i in range(m):   # exact check of the node equations
        assert sum(tt[j] * H[j] * xs[i]**(2 * (j + 1)) for j in range(J)) == 0
    lower = sum(ball(tt[j] * H[j]) * mu_u[j] for j in range(J)) if feasible else None
    # Dual: weights from interpolation of mu on the active set, rationalised.
    Mw = [[float(xs[i])**(2 * (k + 1)) for i in range(m)] for k in active]
    w_f = np.linalg.solve(np.array(Mw), np.array([muf[k] for k in active]))
    w = [Q(float(v)).limit_denominator(10**40) for v in w_f]
    phi = sum(ball(H[j]) * abs(mu_u[j] - sum(ball(w[i]) * ball(xs[i])**(2 * (j + 1))
                                             for i in range(m)))
              for j in range(J) if j not in fixed_zero)
    upper = phi + (tail or tail_bound)(mu0_u, w, xs)
    exact = {"t": [str(v) for v in tt], "H_index_offset": 9}
    return lower, upper, dict(active=[a + 1 for a in active],
                              active_t=[float(v) for v in tk], feasible=feasible,
                              weights=[float(v) for v in w],
                              weights_exact=[str(v) for v in w]), exact


def solve_exact(M, b):
    n = len(b)
    A = [row[:] + [b[i]] for i, row in enumerate(M)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        A[col], A[piv] = A[piv], A[col]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col] / A[col][col]
                A[r] = [a - f * p for a, p in zip(A[r], A[col])]
    return [A[i][n] / A[i][i] for i in range(n)]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


if __name__ == "__main__":
    ends, a5, H, mu, mu0 = setup()
    xs4 = [Q(s) for s in NODES4]
    out = {"alloc": "3.05e-26", "J": J, "runs": {}}
    cases = {
        "four_nodes_calibration": xs4,
        "two_nodes": xs4[:2],
    }
    for name, xs in cases.items():
        for k in ends:
            lo, up, det, exact = certify(H, mu[k], mu0[k], xs)
            fn = HERE / f"fooling_{name}_{k}.json"
            fn.write_text(json.dumps(dict(nodes=[str(x) for x in xs], **exact)))
            det["fooling_file"] = fn.name
            det["fooling_sha256"] = sha(fn)
            rec = dict(nodes=[str(x) for x in xs],
                       a5_r_lower=(a5 * lo).str(10) if lo is not None else None,
                       a5_r_upper=(a5 * up).str(10), **det)
            if lo is not None:
                rec["kappa_upper"] = (ALLOC / (a5 * lo)).str(8)
            out["runs"][f"{name}/{k}"] = rec
            print(name, k, rec["a5_r_lower"], rec["a5_r_upper"], rec.get("kappa_upper"),
                  "active", det["active"], flush=True)
    (HERE / "radius_core.json").write_text(json.dumps(out, indent=1))
