"""Local Ward controls at y=(1/2,1/3,1/6), stripped amplitudes, degree 12."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from fractions import Fraction as Q

from contracted_projection import ROOT, bare_terms, one_jet, s7, vacuum


def check(leg):
    row = json.loads(s7.ONE_LOOP_FILE.read_bytes())[0]
    assert row["y"] == ["1/2", "1/3", "1/6"] and Q(row["J"]["4"][0])
    p = tuple(map(tuple, row["p"]))
    e = [tuple(v) for v in row["pols"][0]]
    if leg is not None:
        e[leg] = p[leg]
    red = vacuum.Reduction((-1, 1, 1, 1), 12)
    pols = [(tuple(e), 1)]
    one = one_jet(red, p, pols)
    terms = bare_terms(red, p, pols)
    assert terms
    two = red.integrate_two_loop(terms)
    _, ren = vacuum.mass_renormalized(one, two, 12)
    assert not any(v for k, v in ren.items() if k < 2)
    a = -Q(one.get(1, 0), p[0][0]**12)
    b = Q(ren[2], 4*p[0][0]**12)
    if leg is None:
        control = json.loads((ROOT/"output/data/o4_one_loop_degree12.json").read_bytes())
        assert a == Q(control["0"][0]) and a and b
    else:
        assert a == b == 0
    red.denominator.cache_clear()
    red.blade_trace.cache_clear()
    red.slash_left.cache_clear()
    return dict(leg=leg, one=str(a), two=str(b), poles={}, terms=len(terms))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    with ProcessPoolExecutor(args.workers) as pool:
        results = []
        for result in pool.map(check, [None, 0, 1, 2, 3]):
            print(result, flush=True)
            results.append(result)
    out = ROOT/"output/data/o4_ward_degree12.json"
    if out.exists():
        assert results == json.loads(out.read_bytes())
    else:
        out.write_text(json.dumps(results, indent=2))
