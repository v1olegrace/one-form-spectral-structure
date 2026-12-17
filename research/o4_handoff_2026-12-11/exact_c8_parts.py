"""Exact lower-degree two-loop pieces of C8 using the existing rational projectors.

The degree-twelve two-loop amplitude is the missing fifth contribution.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

import sympy as sp
from c8_dalitz import rational_rule

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"reproducibility"))
import audit_s7_coefficient as s7


def degree12(row):
    p = tuple(map(tuple, row["p"]))
    red = s7.Reduction((-1, 1, 1, 1), 12)
    result = []
    for e in row["pols"]:
        if sum(v[3] != 0 for v in e) % 2:
            result.append("0")
            continue
        j = red.integrate_one_loop(p, tuple(map(tuple, e)))
        result.append(str(-Q(j.get(1, 0), p[0][0]**12)))
    red.branch.cache_clear()
    red.denominator.cache_clear()
    return result


def degree8_maps(rows):
    def vec(y):
        a, b, c = map(sp.Rational, y)
        e2, e3 = a*b+b*c+c*a, a*b*c
        return sp.Matrix([e2**i*e3**j for i in range(5) for j in range(3) if 2*i+3*j <= 8])
    vectors = [vec(r["y"]) for r in rows]
    transform = sp.Matrix.hstack(*vectors[:10]).inv()
    moments = sum((vec(y)*w for y, w in rational_rule()), sp.zeros(10, 1))
    weights = list(map(Q, transform*moments))
    holds = [list(map(Q, transform*v)) for v in vectors[10:]]
    return weights, holds


def j(degree):
    return lambda row, h: Q(row["J"][str(degree)][h])


def euler_heisenberg(row, h):
    return sum(factor*Q(value) for factor, value in zip(s7.EH2, row["EH"][h]))


def project(rows, maps, b, fixtures):
    a = 16-b
    target = s7.target_row(rows, a, b, maps)
    available = [c for c in s7.virtual_candidates(b) if (c["label"], b) in fixtures]
    chosen = s7.select(target, s7.onshell_candidates(b), available)
    weights = s7.exact_weights(target, chosen)
    one, two = Q(0), Q(0)
    for candidate, w in zip(chosen, weights):
        src = candidate if candidate["kind"] == "onshell" else fixtures[candidate["label"], b]
        one += w*Q(src["one"])
        two += w*Q(src["two"])
    direct = s7.interference(rows, j(a), j(b), 2, maps)
    assert one == direct
    print("degree", b, "columns", len(target), "one-loop control", one,
          "two-loop part", two, flush=True)
    return two, [{"label": c["label"], "kind": c["kind"], "weight": str(w)}
                 for c, w in zip(chosen, weights)]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--recompute", action="store_true")
    args = ap.parse_args()
    rows = json.loads(s7.ONE_LOOP_FILE.read_bytes())
    cache = ROOT/"output/data/o4_one_loop_degree12.json"
    if args.recompute or not cache.exists():
        with ProcessPoolExecutor(args.workers) as pool:
            values = list(pool.map(degree12, rows))
        record = {str(r["index"]): v for r, v in zip(rows, values)}
        if cache.exists():
            assert record == json.loads(cache.read_bytes())
        else:
            cache.write_text(json.dumps(record, indent=2))
    values = json.loads(cache.read_bytes())
    for row in rows:
        row["J"]["12"] = values[str(row["index"])]
    maps = degree8_maps(rows)
    one = sum(s7.interference(rows, j(k), j(16-k), 1, maps) for k in range(4, 13, 2))
    assert abs(float(one)/s7.SERIES[4]-1) < 2e-13
    assert s7.interference(rows, j(4), j(4), 1, maps) == s7.C0
    parts = {"12,4": s7.interference(rows, j(12), euler_heisenberg, 2, maps)}
    print("one-loop c8", one, "degree 4 two-loop part", parts["12,4"], flush=True)
    fixtures = {}
    for line in s7.FIXTURE_FILE.read_text().splitlines():
        r = json.loads(line)
        assert not r["poles"]
        if r["ward_leg"] is None:
            fixtures[r["label"], r["degree"]] = r
    projections = {}
    for degree in (6, 8, 10):
        key = f"{16-degree},{degree}"
        parts[key], projections[key] = project(rows, maps, degree, fixtures)
    total = sum(parts.values())
    output = dict(one_loop_c8=str(one), parts={k: str(v) for k, v in parts.items()},
                  partial_sum=str(total), missing="4,12", projectors=projections)
    print("exact partial sum", total, float(total), flush=True)
    (ROOT/"output/data/o4_c8_exact_parts.json").write_text(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
