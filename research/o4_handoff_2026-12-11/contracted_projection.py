"""Contract the one-loop J4 weight before expanding the two-loop denominators.

Same Clifford algebra, tadpole jets, vacuum moments and mass counterterm as
integrate_two_loop_virtual. The external polarization sum is performed on
the unexpanded numerators, so each routing has a single denominator series.
"""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as Q
from itertools import permutations
import json
from math import lcm
import os
import time

from exact_c8_parts import ROOT, degree8_maps, s7
import integrate_two_loop_virtual as vacuum


def polarized_rows(row):
    weights = [Q(v)/n for v, n in zip(row["J"]["4"], row["norms"])]
    scale = lcm(*(v.denominator for v in weights))
    return [(tuple(map(tuple, pol)), int(scale*w))
            for pol, w in zip(row["pols"], weights) if w], scale


def denominator(red, label, offsets):
    series = {(0, 0, 0): 1}
    for offset in offsets:
        if any(offset):
            series = vacuum.merge(series, red.denominator(label, offset), red.degree)
    return series


def numerator_pair(red, order, offsets, i, j, pols):
    constant, linear = defaultdict(int), defaultdict(int)
    for e, weight in pols:
        left = red.numerator(1, vacuum.branch_factors(order, offsets, e, i, j))
        right = red.numerator(0, vacuum.branch_factors(order, offsets, e, j, i+6))
        for (n, blade, m), a in left.items():
            grade = blade.bit_count()
            multiplier = (-1)**grade*weight*a
            for (k, other, p), b in right.items():
                for add, sign in red.blade_trace(blade, other):
                    key = n+k, m+p+add
                    term = sign*b*multiplier
                    constant[key] += (4-2*grade)*term
                    linear[key] -= 2*term
    return [(n, m, c, linear[n, m]) for (n, m), c in constant.items() if c or linear[n, m]]


def bare_terms(red, momenta, pols):
    # A simultaneous reflection of both loop momenta in any coordinate
    # annihilates monomials with odd total degree in that coordinate.
    mask = sum(red.symbol(i) for i in range(red.axes))
    shift = red.axes*red.bits
    constant, linear = defaultdict(int), defaultdict(int)
    for order in vacuum.routed_orders():
        i, j = order.index("k_to_l"), order.index("l_to_k")
        offsets = vacuum.route_offsets(order, momenta, red.axes)
        num = numerator_pair(red, order, offsets, i, j, pols)
        left = denominator(red, 1, offsets[i:j])
        right = denominator(red, 0, offsets[j:]+offsets[:i])
        grouped = defaultdict(list)
        for (n, extra, powers), a in left.items():
            grouped[n, (powers >> shift) & mask].append((j-i+extra, powers, a))
        # Match the degree and the reflection parities before multiplying.
        for (k, raised, powers), b in right.items():
            nk = 6+i-j+raised
            for degree, power, c, lin in num:
                target = red.degree-degree-k
                if target < 0:
                    continue
                parity = (powers ^ power ^ (power >> shift)) & mask
                for nl, other, a in grouped.get((target, parity), ()):
                    key = nk, nl, powers+power+other
                    factor = a*b
                    if c:
                        constant[key] += c*factor
                    if lin:
                        linear[key] += lin*factor
    return {key: (constant[key], linear[key]) for key in constant.keys() | linear.keys()
            if constant[key] or linear[key]}


def one_jet(red, momenta, pols):
    result = defaultdict(Q)
    for tail in permutations((1, 2, 3)):
        order = (0, *tail)
        offsets = vacuum.route_offsets(order, momenta, red.axes)
        num = defaultdict(int)
        for e, weight in pols:
            factors = tuple(item for i, leg in enumerate(order)
                            for item in (("e", e[leg]), ("p", offsets[i])))
            for (d, blade, p), a in red.numerator(0, factors).items():
                if blade == 0:
                    num[d, p] += 4*a*weight
        for (n, extra, m), b in denominator(red, 0, offsets).items():
            for (d, p), a in num.items():
                if d+n != red.degree or not a:
                    continue
                powers = red.powers(m+p)
                jet = vacuum.tadpole_jet(4+extra, powers[:red.axes], powers[red.k_squared], red.axis_signs)
                for eps, value in jet.items():
                    result[eps] += a*b*value
    return result


def evaluate(row, degree):
    t0 = time.monotonic()
    momenta = tuple(map(tuple, row["p"]))
    pols, den = polarized_rows(row)
    red = vacuum.Reduction((-1, 1, 1, 1), degree)
    one = one_jet(red, momenta, pols)
    terms = bare_terms(red, momenta, pols)
    two = red.integrate_two_loop(terms)
    _, ren = vacuum.mass_renormalized(one, two, degree)
    assert all(v == 0 for eps, v in ren.items() if eps < 2), ren
    norm = 2304*den*momenta[0][0]**degree
    coefficient = -one.get(1, 0)/norm
    direct = sum(Q(row["J"]["4"][i])*Q(row["J"][str(degree)][i])/n
                 for i, n in enumerate(row["norms"]))/2304
    assert coefficient == direct
    red.denominator.cache_clear()
    red.blade_trace.cache_clear()
    red.slash_left.cache_clear()
    return {"index": row["index"], "degree": degree, "one": str(coefficient),
            "two": str(ren[2]/(4*norm)), "monomials": len(terms), "poles": {},
            "seconds": round(time.monotonic()-t0, 2)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, choices=[6, 8, 10, 12], default=12)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--indices", type=int, nargs="+", default=list(range(12)))
    parser.add_argument("--recompute", action="store_true",
                        help="Reintegrate the selected rows and check the stored fractions")
    args = parser.parse_args()
    rows = json.loads(s7.ONE_LOOP_FILE.read_bytes())
    data = ROOT/"output/data"
    if args.degree == 12:
        d12 = json.loads((data/"o4_one_loop_degree12.json").read_bytes())
        for row in rows:
            row["J"]["12"] = d12[str(row["index"])]
    dest = data/f"o4_contract_J4_J{args.degree}.json"
    results = json.loads(dest.read_bytes()) if dest.exists() else {}
    assert all(str(v["index"]) == k and v["degree"] == args.degree and not v["poles"]
               for k, v in results.items())
    if any(i < 0 or i >= len(rows) for i in args.indices):
        parser.error("Index outside the fixture set")
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = [pool.submit(evaluate, rows[i], args.degree)
                for i in dict.fromkeys(args.indices) if args.recompute or str(i) not in results]
        for job in as_completed(jobs):
            item = job.result()
            print(item, flush=True)
            saved = results.get(str(item["index"]))
            if saved:
                assert all(saved[k] == item[k] for k in item if k != "seconds")
                continue
            results[str(item["index"])] = item
            tmp = dest.with_suffix(".tmp")
            tmp.write_text(json.dumps(results, indent=2, sort_keys=True))
            os.replace(tmp, dest)
    if len(results) != len(rows):
        return
    weights, holds = degree8_maps(rows)
    for key in ("one", "two"):
        vals = [Q(results[str(row["index"])][key]) for row in rows]
        for i, h in enumerate(holds):
            assert sum(w*v for w, v in zip(h, vals)) == vals[len(weights)+i]
        value = sum(w*v for w, v in zip(weights, vals))
        print(key, value, float(value), flush=True)
        if args.degree == 8 and key == "two":
            assert value == s7.REGRESSION_4_8
        if args.degree == 10 and key == "two":
            assert value == Q(3360527221, 12443939020800000)
        if args.degree == 12 and key == "two":
            parts = json.loads((data/"o4_c8_exact_parts.json").read_bytes())
            total = Q(parts["partial_sum"])+value
            print("C8", total, "ratio", float(total/s7.C7_1PI))
            final = dict(parts=parts["parts"] | {"4,12": str(value)}, C8=str(total),
                         C8_over_C7=str(total/s7.C7_1PI))
            output = data/"o4_c8_exact.json"
            if output.exists():
                assert json.loads(output.read_bytes()) == final
            else:
                output.write_text(json.dumps(final, indent=2))


if __name__ == "__main__":
    main()
