"""Opus check of the Dalitz-degree premise behind the degree-14 rule (simplex.py, one_loop.dalitz).

Premise: the polarization-summed interference coefficient C_p(y) of x^(2p) is a polynomial of degree
at most p in the Dalitz variables, because the summed Taylor tensors are transverse in all four legs
(the qq/q^2 part of the massive-vector polarization sum then drops) and every scalar product of the
three photon momenta is linear in y.  The two-loop tensors are not available componentwise, so the
same structure is tested on the one-loop square
    D_p(y) = sum over the 12 even tuples of sum_{j+k=p} J1_{2j}(y) J1_{2k}(y)
built from Astra's exact one-loop matrices (one_loop.py, read only).  Along a line y(s) in the
triangle, the (p+1)-th finite difference must vanish for every p; the p-th generally does not.
Bose symmetry of D_p is tested at a scalene point and its six permutations.

Run from the repository root:
  python -B output/astra_work/N14-OPUS-20261217T0535-bfb1/degree_check.py
"""
import json
import sys
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "research/astra_audit_2026_12_16"))
import one_loop as OL  # noqa: E402

LIMIT = 15          # orders j = 2..15 of J1, so p = j + k up to 17 with both factors present
P_MAX = 17


def components(y):
    """Order-by-order J1 values per even tuple at unit scale: {key: [J1_{2j} for j = 2..LIMIT]}."""
    t, axes, signs = OL.frame([arb(v.numerator) / v.denominator for v in y])
    out = {key: [] for key in OL.EVEN}
    for keys, den, exponents, mat in OL.matrices(LIMIT, ctx.prec):
        from flint import arb_mat
        mono = arb_mat([[t[0] ** a * t[1] ** b * t[2] ** c] for a, b, c in exponents])
        col = mat * mono
        sums = {key: col[i, 0] / den for i, key in enumerate(keys)}
        for key in OL.EVEN:
            axis = axes[key[0]]
            f = arb(1)
            for sign, pol in zip(signs, key[1:]):
                if pol == 1:
                    f *= sign
            idx = tuple(1 - pol for pol in key[1:])
            out[key].append(f * sum(axis[mu] * sums.get((mu,) + idx, 0) for mu in range(4)))
    return out


def dp(comp, p):
    total = arb(0)
    for key in OL.EVEN:
        c = comp[key]
        for j in range(2, p - 1):
            k = p - j
            if 2 <= j <= LIMIT and 2 <= k <= LIMIT:
                total += c[j - 2] * c[k - 2]
    return total


def main():
    ctx.prec = 320
    ya, yb = [Q(3, 10), Q(1, 2), Q(1, 5)], [Q(1, 8), Q(1, 4), Q(5, 8)]
    h = Q(1, 23)
    line = [[a + (b - a) * h * i for a, b in zip(ya, yb)] for i in range(P_MAX + 2)]
    assert all(min(y) > 0 and sum(y) == 1 for y in line)
    values = [components(y) for y in line]
    rows = []
    for p in range(4, P_MAX + 1):
        seq = [dp(c, p) for c in values]
        scale = max(float(abs(v).lower()) for v in seq)

        def diff(order):
            cur = seq[:order + 1]
            for _ in range(order):
                cur = [b - a for a, b in zip(cur, cur[1:])]
            return cur[0]
        top, lower = diff(p + 1), diff(p)
        rows.append(dict(p=p, scale=f"{scale:.5e}", diff_p_plus_1=top.str(5), diff_p=lower.str(5),
                         vanishes=bool(top.contains(0)), rel_diff_p_plus_1=float(abs(top).upper()) / scale,
                         rel_diff_p_lower=float(abs(lower).lower()) / scale))
    ys = [Q(1, 5), Q(3, 10), Q(1, 2)]
    sym = []
    for p in (8, 12, 16):
        vals = [dp(components(list(perm)), p) for perm in permutations(ys)]
        spread = max(float(abs(v - vals[0]).upper()) for v in vals) / float(abs(vals[0]).lower())
        sym.append(dict(p=p, relative_spread_upper=spread))
    out = dict(scope="One-loop square as a structural test of the degree premise; not a two-loop computation.",
               line=[[str(v) for v in ya], [str(v) for v in yb], str(h)], degree=rows, bose_symmetry=sym)
    (HERE / "degree_check.json").write_text(json.dumps(out, indent=1))
    for r in rows:
        print(r["p"], r["vanishes"], f"{r['rel_diff_p_plus_1']:.2e}", f"{r['rel_diff_p_lower']:.2e}")
    print(sym)


if __name__ == "__main__":
    main()
