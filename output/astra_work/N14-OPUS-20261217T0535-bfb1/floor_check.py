"""Falsification test of the inner denominator floor at x = 1 (Opus, N14, 17 December 2026).

Claim (Astra's sketch in the inner denominator proposition, completed in
N14 REPORT section 9): at real outer nodes, for one complex inner coordinate s on the ellipse with foci 0
and 1, semi-minor axis d and z = sqrt(1 + 4 d^2) < 2,
    Re D >= (1 - z/2) (1 + tau r^2),   D = 1 + sum_i u_i p_i^2 - t (sum_i u_i p_i)^2,  tau = 1 - t,
with p_i = P + K_i (Euclidean squares, complex bilinear), r = |P|, K_i the centred masks of the engine,
u = (s, 1 - s) for a vertex and u = (a, (1-a) b, (1-a)(1-b)) for a triangle, a or b complex.
The script uses the engine's own D (ball_engine `inner`: a = 1 - sum u p^2 in Minkowski components with
an imaginary time component of P).  It is a falsifier, not a proof.  Three parts:
  1. random scan of every vertex pair and triangle triple of the six loop orderings, all ten rows;
  2. local minimisation (L-BFGS-B on r, the three angles of P, the ellipse angle, the real coordinate
     and tau) started from the 24 worst random points of each set;
  3. the binding pair, masks (0, 7): its D depends on r, cos(psi), the ellipse angle and tau only, and its
     exact minimum is min(3/4 - d^2, 1 - max_r (1/4 + 2 d r)/(1 + r^2)), checked on a dense grid.

Run:  python -B output/astra_work/N14-OPUS-20261217T0535-bfb1/floor_check.py
With --route: the same test at the four abscissas of the outer route (floor 1 - lam z, lam = x/2),
written to floor_check_route.json.
"""
import json
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SIMPLEX = ROOT / "research/astra_audit_2026_12_16/simplex.json"
RNG = np.random.default_rng(20261217)
DESIGNS = (("schedule, step 151 (old floor)", Q(151, 500)), ("schedule, step 156 (old floor)", Q(156, 500)),
           ("inner_review, step 375", Q(375, 500)), ("limit check, step 430", Q(430, 500)))


def masks_of_row(y):
    y = [float(Q(v)) for v in y]
    e, f = (1 - y[0]) / 2, (1 - y[1]) / 2
    c = 1 - y[2] / (2 * e * f)
    k = [np.array([e, e, 0, 0]), np.array([f, f * c, f * np.sqrt(1 - c * c), 0])]
    k.append(np.array([1.0, 0, 0, 0]) - k[0] - k[1])
    return [np.array([0.5, 0, 0, 0]) - sum(k[h] for h in range(3) if m & (1 << h)) for m in range(8)]


def loops():
    pairs, triples = set(), set()
    for order in permutations((1, 2, 3)):
        legs = (0,) + order
        final = 1 << (legs[3] - 1)
        masks = [7, (1 << (legs[2] - 1)) | final, final, 0]
        for o in range(4):
            pairs.add((masks[o], masks[(o + 1) % 4]))
            triples.add((masks[o], masks[(o + 1) % 4], masks[(o + 2) % 4]))
    return sorted(pairs), sorted(triples)


def msq(v):
    """Minkowski square, complex bilinear, components along the last axis."""
    return v[..., 0] ** 2 - v[..., 1] ** 2 - v[..., 2] ** 2 - v[..., 3] ** 2


def ratio_params(K, idx, slot, d, X, x=1.0):
    """X columns: log r, three hyperspherical angles, ellipse angle, real coordinate, tau."""
    X = np.atleast_2d(X)
    lr, a1, a2, a3, th, xi, tau = X.T
    r = np.exp(lr)
    n = np.stack([np.cos(a1), np.sin(a1) * np.cos(a2), np.sin(a1) * np.sin(a2) * np.cos(a3),
                  np.sin(a1) * np.sin(a2) * np.sin(a3)], axis=1)
    P = np.empty((len(r), 4), complex)
    P[:, 0] = 1j * r * n[:, 0]
    P[:, 1:] = r[:, None] * n[:, 1:]
    z = np.sqrt(1 + 4 * d * d)
    s = 0.5 + 0.5 * z * np.cos(th) + 1j * d * np.sin(th)
    if len(idx) == 2:
        u = (s, 1 - s)
    else:
        a, b = (s, xi + 0j) if slot == 0 else (xi + 0j, s)
        u = (a, (1 - a) * b, (1 - a) * (1 - b))
    p = [P + x * K[i][None, :] for i in idx]
    t = 1 - tau
    A = 1 - sum(w * msq(q) for w, q in zip(u, p))
    bar = sum(w[:, None] * q for w, q in zip(u, p))
    D = A + t * msq(bar)
    return D.real / (1 + tau * r * r)


BOUNDS = [(-3, 8), (0, np.pi), (0, np.pi), (0, 2 * np.pi), (0, 2 * np.pi), (0, 1), (0, 1)]


def random_points(n):
    X = np.column_stack([RNG.uniform(lo, hi, n) for lo, hi in BOUNDS])
    X[: n // 2, 0] = np.log(RNG.uniform(0.05, 3.0, n // 2))
    X[: n // 4, 6], X[n // 4: n // 2, 6] = 0.0, 1.0
    return X


def scan(rows, d, n=20000, starts=24, x=1.0):
    pairs, triples = loops()
    worst_random, worst_local = dict(ratio=np.inf), dict(ratio=np.inf)
    for o, K in enumerate(rows):
        for idx in pairs + triples:
            for slot in ((0,) if len(idx) == 2 else (0, 1)):
                X = random_points(n)
                q = ratio_params(K, idx, slot, d, X, x)
                order = np.argsort(q)
                if q[order[0]] < worst_random["ratio"]:
                    worst_random = dict(ratio=float(q[order[0]]), row=o, masks=list(idx), complex_slot=slot)
                for i in order[:starts]:
                    res = minimize(lambda v: float(ratio_params(K, idx, slot, d, v, x)[0]), X[i], method="L-BFGS-B",
                                   bounds=BOUNDS)
                    if res.fun < worst_local["ratio"]:
                        worst_local = dict(ratio=float(res.fun), row=o, masks=list(idx), complex_slot=slot,
                                           r=float(np.exp(res.x[0])), tau=float(res.x[6]),
                                           cos_psi=float(np.cos(res.x[1])), ellipse_angle=float(res.x[4]))
    return worst_random, worst_local


def pair07(d):
    """Exact minimum of the ratio for the vertex on masks (0, 7), and a dense grid check."""
    r_star = (-0.5 + np.sqrt(0.25 + 16 * d * d)) / (4 * d)
    exact = min(0.75 - d * d, 1 - (0.25 + 2 * d * r_star) / (1 + r_star ** 2))
    z = np.sqrt(1 + 4 * d * d)
    r = np.exp(np.linspace(-3, 8, 2201))[:, None, None, None]
    cpsi = np.linspace(-1, 1, 81)[None, :, None, None]
    th = np.linspace(0, 2 * np.pi, 361)[None, None, :, None]
    tau = np.array([0.0, 1.0])[None, None, None, :]
    sig = 0.5 * z * np.cos(th) + 1j * d * np.sin(th)
    D = 0.75 + tau * r * r - 2j * tau * r * cpsi * sig + (1 - tau) * sig * sig
    grid = float((D.real / (1 + tau * r * r)).min())
    return dict(exact_minimum=float(exact), r_at_minimum=float(r_star), grid_minimum=grid)


def main():
    pts = json.loads(SIMPLEX.read_bytes())["studies"][0]["points"]
    rows = [masks_of_row(p["y"]) for p in pts]
    for K in rows:  # centred masks: |spatial| + |time| = 1/2
        for v in K:
            assert abs(np.linalg.norm(v[1:]) + abs(v[0]) - 0.5) < 1e-12
    out = dict(scope="Floating-point falsification of Re D >= (1 - z/2)(1 + tau r^2) at x = 1, all ten Dalitz rows, "
                     "every vertex pair and triangle triple of the engine's six loop orderings.",
               random_samples_per_set=20000, local_starts_per_set=24, designs=[])
    for label, dq in DESIGNS:
        d = float(dq)
        z = float(np.sqrt(1 + 4 * d * d))
        new = 1 - z / 2
        old = min((1 - 3 * d) / 2, 1 - 0.25 * (1 + 2 * d) ** 2)
        wr, wl = scan(rows, d)
        p07 = pair07(d)
        lowest = min(wr["ratio"], wl["ratio"], p07["exact_minimum"], p07["grid_minimum"])
        out["designs"].append(dict(label=label, d=str(dq), z=z, proved_floor=new, schedule_floor=old,
                                   random=wr, local=wl, pair_0_7=p07, lowest_found=lowest,
                                   holds=bool(lowest >= new), margin=lowest - new))
        print(label, f"z={z:.4f} floor={new:.4f} old={old:.4f} lowest={lowest:.5f}", wl, p07, flush=True)
    (HERE / "floor_check.json").write_text(json.dumps(out, indent=1))


def pair07_general(lam, d):
    """Exact minimum for masks (0, 7) at x = 2 lam: min(1 - lam^2 z^2, 1 - (lam^2 + lam sqrt(lam^2 + 16 d^2))/2)."""
    z2 = 1 + 4 * d * d
    return float(min(1 - lam * lam * z2, 1 - (lam * lam + lam * np.sqrt(lam * lam + 16 * d * d)) / 2))


def route():
    """The four abscissas of the outer route: P1d steps (old floor) and a stress ellipse with lam z = 0.98."""
    pts = json.loads(SIMPLEX.read_bytes())["studies"][0]["points"]
    rows = [masks_of_row(p["y"]) for p in pts]
    xs = [r["x"] for r in json.loads((ROOT / "research/astra_audit_2026_12_15/P0b/route.json").read_bytes())]
    steps = {0: 299, 1: 141, 2: 64, 3: 26}  # smallest minimizing steps of P1d/conclusion.md
    out = dict(scope="Same falsifier at the four abscissas of the outer route; floor 1 - lam z, lam = x/2.",
               random_samples_per_set=8000, local_starts_per_set=8, designs=[])
    for i, xs_ in enumerate(xs):
        x = float(xs_)
        lam = x / 2
        d_stress = float(np.sqrt((0.98 / lam) ** 2 - 1) / 2)
        for label, d in ((f"P1d step {steps[i]}", steps[i] / 500), ("stress, lam z = 0.98", d_stress)):
            z = float(np.sqrt(1 + 4 * d * d))
            floor = 1 - lam * z
            old = min(1 - lam - 2 * lam * (1 + lam) * d, 1 - lam ** 2 * (1 + 2 * d) ** 2)
            wr, wl = scan(rows, d, n=8000, starts=8, x=x)
            p07 = pair07_general(lam, d)
            lowest = min(wr["ratio"], wl["ratio"], p07)
            out["designs"].append(dict(x=xs_, label=label, d=d, z=z, proved_floor=floor, schedule_floor=old,
                                       random=wr, local=wl, pair_0_7_exact=p07, lowest_found=lowest,
                                       holds=bool(lowest >= floor - 1e-12), margin=lowest - floor))
            print(xs_, label, f"floor={floor:.5f} old={old:.5f} lowest={lowest:.5f} pair07={p07:.5f}", flush=True)
    (HERE / "floor_check_route.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    import sys
    route() if "--route" in sys.argv else main()
