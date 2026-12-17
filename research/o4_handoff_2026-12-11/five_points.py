"""Five rational abscissas for the signed remainder, with a posteriori bounds.

With no options the calculation validates the rule. --enclosures expects
decimal-string pairs for F5(x_i²), keyed by the exact decimal x_i below.
--numerical uses floating point and is deliberately separate.
"""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb, ctx
from forest_coefficients import ALPHA, ROOT, ball, coefficient, gamma_weight, p7, series_tail

# Candidate decimals obtained by weighted least squares on the first 121
# powers. Only the following rational values enter the validation.
X = ("0.6078705830380285", "0.8894227843571919", "1.1864393806192308",
     "1.4790953240758293", "1.6932723824204856")
WEIGHTS = (
    ("0.3345707116977947", "0.5373511760325819", "0.12079969941255976",
     "0.007016802148894003", "0.00026161071151106226"),
    ("0.33054612542795536", "0.5278563795505897", "0.11797450564684844",
     "0.006811358612378126", "0.0002529445321500278"),
)
STOP = 224
CUT = Q(7, 4)


def moment(u, j):
    return 4*gamma_weight(18+2*j, u, ball(CUT))-2*gamma_weight(19+2*j, u, ball(CUT))


def error_bound(u, reference, nodes, weights, coeffs):
    # Every defect is taken in absolute value *after* subtracting the
    # discrete moment. The true and discrete measures are positive.
    errors = []
    for j, c in enumerate(coeffs):
        approx = reference*sum(w*x**(2*j) for x, w in zip(nodes, weights))
        errors.append(ball(c)*abs(moment(u, j)-approx))
    omitted = Q(4*760, 192)*series_tail(CUT/2, 2*STOP, 9)/CUT**16
    tail = (moment(u, 0)+reference*sum(weights))*ball(omitted)
    return sum(errors)+tail, tail


def validate(inputs=None):
    ctx.prec = 1024
    thesis = json.loads((ROOT/"output/data/e4_budget_window.json").read_bytes())["thesis"]
    ends = [arb(thesis[k]) for k in ("u_minus", "u_plus")]
    budget = arb(thesis["margin"])/2
    pref = (ball(ALPHA)/arb.pi())**5
    reference = moment(ends[0], 0)
    nodes = [ball(Q(s)) for s in X]
    assert all(0 < x < ball(CUT) for x in nodes)
    assert all(a < b for a, b in zip(nodes, nodes[1:]))
    coeffs = [coefficient(p) for p in range(8, STOP)]
    tol = arb("0.0002")
    if inputs is not None and (not isinstance(inputs, dict) or set(inputs) != set(X)):
        raise ValueError("Supply the five x values as exact keys")
    for x in nodes:
        print("x", x.str(17), "P7", p7(x*x).str(12), "target", (tol*x**16).str(12))
    for side, u in enumerate(ends):
        weights = [ball(Q(s)) for s in WEIGHTS[side]]
        assert all(w > 0 for w in weights)
        err, tail = error_bound(u, reference, nodes, weights, coeffs)
        design = pref*(err+reference*sum(weights)*tol)
        print("side", side, "error", (pref*err).str(12), "of which tail", (pref*tail).str(8),
              "sufficient total", design.str(13), "budget", budget.str(5))
        assert design < budget
        if inputs is None:
            continue
        value = arb(0)
        for key, x, w in zip(X, nodes, weights):
            lo, hi = inputs[key]
            if not isinstance(lo, str) or not isinstance(hi, str) or Q(lo) > Q(hi):
                raise ValueError("Expected decimal strings with lower <= upper")
            value -= w*(ball(Q(lo)).union(ball(Q(hi)))-p7(x*x))/x**16
        interval = pref*reference*value + arb(0, (pref*err).abs_upper())
        print("conditional signed interval", interval.str(16))
        if not interval.abs_upper() < budget:
            raise SystemExit("Physical inputs do not establish this allocation.")
    if inputs is None:
        print("Rule verified under the forest assumptions. Physical intervals missing.")


def numerical(grid, keys=X, name="five", workers=4):
    from real_axis_checks import engine, gates, mp, np
    from real_axis_checks import physical_point

    nr, na = {"coarse": (14, 6), "medium": (18, 8), "base": (24, 10)}[grid]
    nodes, weights = engine.outer_grid(nr, na, na, 2*na)
    select = (nodes[:, 2] > 0) & (nodes[:, 3] > 0)
    nodes, weights = nodes[select], weights[select]*4
    ys, wy = gates.fund_rule(3)
    dest = ROOT/"output/data"/f"o4_{name}_{grid}.json"
    rec = json.loads(dest.read_bytes()) if dest.exists() else {
        "grid": [nr, na, 16, 10], "dal": 3, "status": "NUMERICAL EVIDENCE", "nodes": {}}
    if not set(rec["nodes"]).issubset(keys) or rec["grid"] != [nr, na, 16, 10]:
        raise ValueError("Checkpoint nodes or quadrature settings changed")
    with mp.get_context("spawn").Pool(workers) as pool:
        for key in keys:
            x = float(key)
            entry = rec["nodes"].setdefault(key, {"rows": []})
            for y, w in list(zip(ys, wy))[len(entry["rows"]):]:
                val, mr = physical_point(y, x, nodes, weights, pool, workers)
                entry["rows"].append(dict(y=y.tolist(), w=float(w), integrand=val, minRe=mr))
                if len(entry["rows"]) == len(wy):
                    f = sum(v["w"]*v["integrand"] for v in entry["rows"])
                    poly = sum(float(c)*x**(2*p) for p, c in gates.EXACT_F5.items())
                    entry.update(F5=f, P7=poly, normalized=(f-poly)/x**16)
                tmp = dest.with_suffix(".tmp")
                tmp.write_text(json.dumps(rec, indent=2, allow_nan=False))
                tmp.replace(dest)
            print(grid, key, entry["normalized"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--enclosures", type=Path)
    mode.add_argument("--numerical", choices=["coarse", "medium", "base"])
    args = parser.parse_args()
    if args.numerical:
        numerical(args.numerical)
    elif args.enclosures:
        validate(json.loads(args.enclosures.read_bytes()))
    else:
        validate()
