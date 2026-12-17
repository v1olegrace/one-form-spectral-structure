"""Opus review of astra_audit_2026_12_15/P1inner/conclusion.md, first display:
Re(A - tB) >= c (1 + tau r^2), tau = 1 - t, c = min(1 - lam - 2 lam (1 + lam) d, 1 - lam^2 z^2),
lam = x/2, z = 1 + 2d, for REAL outer P and ONE simplex parameter continued to the Bernstein
ellipse of [0, 1] with rho = 2d + sqrt(1 + 4d^2).  NUMERICAL FALSIFICATION, not a proof.

Vertex: u on the ellipse, (u, 1 - u) at the masks (ml, mr) of the engine's orientations.
Triangle: collapsed square (a, b) -> (a, (1 - a) b, 1 - a - (1 - a) b); a or b on the ellipse, the
other real in [0, 1]; masks (m1, m2, m3) and (m2, m3, m4) of each orientation.
Run from the repository root:
  python research/o4_handoff_2026-12-11/opus/review_p1inner_floor.py out.json
"""
import json
import sys

import numpy as np

sys.path.insert(0, "reproducibility")
import o4_gates as g                                      # noqa: E402
import o4_two_loop_numeric as E                           # noqa: E402

rng = np.random.default_rng(20261215)
NODES = {0.721008272056845: (275, 292), 1.043799543948948: (121, 137)}
ys, _ = g.fund_rule(3)
dalitz = [ys[0], ys[4], ys[-1]]
radii = np.concatenate([[0.0], np.logspace(-2, 10, 25)])
ts = np.linspace(0, 1, 21)
thetas = np.linspace(0, 2 * np.pi, 48, endpoint=False)
grid01 = np.linspace(0, 1, 11)


def ellipse(d):
    rho = 2 * d + np.sqrt(1 + 4 * d * d)
    return (1 + np.cos(thetas + 1j * np.log(rho))) / 2


def masks():
    out_v, out_t = set(), set()
    for L1, L2, L3 in E.ORIENTATIONS:
        m1, m2, m3, m4 = 7, E._bit(L2) | E._bit(L3), E._bit(L3), 0
        out_v |= {(m1, m2), (m2, m3), (m3, m4), (m4, m1)}
        out_t |= {(m1, m2, m3), (m2, m3, m4)}
    return sorted(out_v), sorted(out_t)


def ratio(U, ps, t, r):
    """Re(A - tB) / (1 + tau r^2), U (..., k) with sum_i U_i = 1, ps list of (k,) Minkowski vectors.

    A - tB = 1 - sum u_i p_i^2 + t pbar^2 is evaluated in the cancellation-free form
    1 - tau pbar^2 - sum_{i<j} u_i u_j (p_i - p_j)^2 (identity for sum u_i = 1, complex u included):
    the naive form loses ~ r^2 eps at large r and t = 1 (first run of this script, kept in the log).
    """
    pbar = np.einsum("...i,im->...m", U, np.array(ps))
    pb2 = pbar[..., 0] ** 2 - (pbar[..., 1:] ** 2).sum(-1)
    var = 0
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            var = var + U[..., i] * U[..., j] * E.mdot(ps[i] - ps[j], ps[i] - ps[j])
    return (1 - (1 - t) * pb2 - var).real / (1 + (1 - t) * r * r)


VM, TM = masks()
report = []
for x, steps in NODES.items():
    lam = x / 2
    for step in steps:
        d = step / 500
        z = 1 + 2 * d
        c = min(1 - lam - 2 * lam * (1 + lam) * d, 1 - lam * lam * z * z)
        u = ellipse(d)
        worst = np.inf
        for y in dalitz:
            p, pols = g.dalitz_config(y)
            cfg = E.Config(p, pols)
            for r in radii:
                for _ in range(6):
                    w = rng.normal(size=4)
                    P = r * w / np.linalg.norm(w)
                    l = E.wick(P[None])[0]
                    k = {m: l + x * cfg.K[m] for m in range(8)}
                    for t in ts:
                        for ml, mr in VM:
                            U = np.stack([u, 1 - u], -1)
                            worst = min(worst, ratio(U, [k[ml], k[mr]], t, r).min())
                        for ma, mb, mc in TM:
                            ps = [k[ma], k[mb], k[mc]]
                            for b in grid01:                      # a continued, b real
                                U = np.stack([u, (1 - u) * b, (1 - u) * (1 - b)], -1)
                                worst = min(worst, ratio(U, ps, t, r).min())
                            for a in grid01:                      # b continued, a real
                                U = np.stack([a + 0 * u, (1 - a) * u, (1 - a) * (1 - u)], -1)
                                worst = min(worst, ratio(U, ps, t, r).min())
        report.append(dict(x=x, step=step, delta=d, c=c, min_ratio_over_c=worst / c, min_ReD_over_H2=worst))
        print(report[-1], flush=True)
json.dump(report, open(sys.argv[1], "w"), indent=1)
