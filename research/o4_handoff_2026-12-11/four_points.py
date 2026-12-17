"""Four common density values suffice conditionally once C8 is known.

The integrated quantity is still the full signed remainder after P7.
The constant term of G is integrated analytically. The other monomials
are bounded using the subtracted Euclidean representation in Part II.
"""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb, ctx
from five_points import ALPHA, ROOT, STOP, ball, coefficient, error_bound, moment, numerical, p7

# Decimal rationals proposed by reweighted least squares, then checked
# with a separate absolute sum of moment defects and an infinite tail.
X = ("0.721008272056845", "1.043799543948948", "1.3793584135048667", "1.6643687522054904")
WEIGHTS = (
    ("0.6215101699457449", "0.33379134292742696", "0.024448062796674344", "0.000567574376419179"),
    ("0.6126747428667239", "0.3268612519187308", "0.023789201951796176", "0.0005487326915335608"),
)
TOL = Q(7, 100000)
DATA = ROOT/"output/data"


def validate(inputs=None):
    c8 = ball(Q(json.loads((DATA/"o4_c8_exact.json").read_bytes())["C8"]))
    thesis = json.loads((DATA/"e4_budget_window.json").read_bytes())["thesis"]
    ends = [arb(thesis[k]) for k in ("u_minus", "u_plus")]
    budget = arb(thesis["margin"])/2
    pref = (ball(ALPHA)/arb.pi())**5
    reference = moment(ends[0], 0)
    nodes = [ball(Q(s)) for s in X]
    assert all(0 < x < arb(7)/4 for x in nodes)
    assert all(a < b for a, b in zip(nodes, nodes[1:]))
    coeffs = [Q(0)]+[coefficient(p) for p in range(9, STOP)]
    if inputs is not None and (not isinstance(inputs, dict) or set(inputs) != set(X)):
        raise ValueError("Supply all four x values as exact keys")
    residues = []
    for key, x in zip(X, nodes):
        print("x", key, "P7", p7(x*x).str(14), "target", (ball(TOL)*x**16).str(12))
        if inputs is not None:
            lo, hi = inputs[key]
            if not isinstance(lo, str) or not isinstance(hi, str) or Q(lo) > Q(hi):
                raise ValueError("Expected pairs of decimal strings with lower <= upper")
            residues.append((ball(Q(lo)).union(ball(Q(hi)))-p7(x*x))/x**16)
    checks = []
    for u, row in zip(ends, WEIGHTS):
        weights = [ball(Q(w)) for w in row]
        assert len(weights) == len(nodes) and all(w > 0 for w in weights)
        err, tail = error_bound(u, reference, nodes, weights, coeffs)
        correction = c8*(moment(u, 0)-reference*sum(weights))
        total = pref*(err+abs(correction)+reference*sum(weights)*ball(TOL))
        checks.append((pref*err, pref*tail, pref*correction, total))
        print("error, tail, correction inside minus sign, total",
              [v.str(12) for v in checks[-1]])
        assert total < budget
        if inputs is not None:
            value = -pref*(correction+reference*sum(w*v for w, v in zip(weights, residues)))
            interval = value+arb(0, (pref*err).abs_upper())
            print("conditional signed interval", interval.str(16))
            if not interval.abs_upper() < budget:
                raise SystemExit("Inputs do not establish the allocation.")
    if inputs is None:
        print("Conditional rule verified. Physical intervals missing.")
    return checks


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--enclosures", type=Path)
    mode.add_argument("--numerical", choices=["coarse", "medium", "base"])
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    if args.numerical:
        numerical(args.numerical, X, "four", args.workers)
    else:
        ctx.prec = 1024
        validate(json.loads(args.enclosures.read_bytes()) if args.enclosures else None)
