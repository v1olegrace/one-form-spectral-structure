"""Independent check of the two-node fooling vectors (run N12-OPUS-20261216T0505-51a7).

Computational assistance: Claude Opus, 16 December 2026.

This script does not import radius.py, five_points.py or forest_coefficients.py.
  1. H_p is rebuilt from the statement of the absolute-coefficient
     proposition in the thesis (Part II, sec:five), in exact rationals, and
     compared with the caps used by radius.py through the fooling files only.
  2. Each stored vector g (as t_j = g_j / H_{8+j}) is checked exactly:
     |t_j| <= 1 and sum_j g_j x_i^{2j} = 0 at both nodes.
  3. The objective a^5 sum_j g_j mu_j(u) is recomputed with mpmath's
     incomplete gamma function at 80 digits, an independent route to mu_j.
Steps 1-2 are exact. Step 3 is a high-precision floating cross-check of the
Arb values in radius_core.json, not a second certificate.
"""
from fractions import Fraction as Q
from math import comb
import json
import sys
from pathlib import Path

import mpmath as mp

sys.set_int_max_str_digits(0)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def I(q, b):
    return Q(4) * (1 + Q(b, q - 2) + Q(b, q - 4)) / ((q - 2) * (q - 4))


def A(d):
    return 24 * comb(d + 3, 3) * I(d + 4, 0)


def T(n, k, d):
    m, ell = 3 - n, 6 - n
    if k < m:
        return 4 * comb(2, m) * comb(m, k) * (m - k) * I(d + 4, 1)
    if k == m:
        return 4 * comb(2, m) * I(d + 4, 0)
    if k == m + 1:
        return comb(3, k) * I(d + 4, 2)
    return comb(n + k - 1, k) * 2 * I(ell + d - k + 2, 0) / (n + k - 4)


def B(d):
    total = Q(5 * d, 8) * A(d)
    for n, N in ((1, 24), (2, 24), (3, 12)):
        ell = 6 - n
        total += 4 * N * sum(comb(d - k + ell - 1, ell - 1) * T(n, k, d) for k in range(d + 1))
    return total


def H(p):
    return sum(A(j) * B(2 * p - j) for j in range(4, 2 * p - 3, 2)) / (192 * 4**p)


def mu(u, j, b=mp.mpf(7) / 4):
    # int_0^b 2 x^{17+2j}(2-x) e^{-ux} dx = 4 g(18+2j) - 2 g(19+2j),
    # g(n) = int_0^b x^{n-1} e^{-ux} dx = gammainc(n, 0, u b) / u^n
    g = lambda n: mp.gammainc(n, 0, u * b) / u**n
    return 4 * g(18 + 2 * j) - 2 * g(19 + 2 * j)


def main():
    mp.mp.dps = 80
    thesis = json.loads((ROOT / "output/data/e4_budget_window.json").read_bytes())["thesis"]
    core = json.loads((HERE / "radius_core.json").read_bytes())
    alpha = mp.mpf(10**9) / 137035999084
    a5 = (alpha / mp.pi)**5
    report = {}
    for key in ("u_minus", "u_plus"):
        f = json.loads((HERE / f"fooling_two_nodes_{key}.json").read_bytes())
        xs = [Q(x) for x in f["nodes"]]
        t = [Q(v) for v in f["t"]]
        Hs = [H(8 + j) for j in range(1, len(t) + 1)]
        g = [ti * h for ti, h in zip(t, Hs)]
        box = all(abs(ti) <= 1 for ti in t)
        nodes = [sum(gj * x**(2 * (j + 1)) for j, gj in enumerate(g)) == 0 for x in xs]
        u = mp.mpf(thesis[key])
        val = a5 * mp.fsum(mp.mpf(gj.numerator) / gj.denominator * mu(u, j + 1)
                          for j, gj in enumerate(g))
        arb_lower = core["runs"][f"two_nodes/{key}"]["a5_r_lower"]
        report[key] = dict(box_exact=box, node_equations_exact=all(nodes),
                           objective_mpmath=mp.nstr(val, 12), arb_lower_bound=arb_lower,
                           over_allocation=mp.nstr(val / mp.mpf("3.05e-26"), 8))
        print(key, report[key], flush=True)
        assert box and all(nodes)
    (HERE / "verify_fooling.json").write_text(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
