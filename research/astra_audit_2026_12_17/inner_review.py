"""Check x=1 panel bounds and propose smaller orders. No amplitude code imported.

Python 3.13 and python-flint 0.9.0. From the checkout root run
python -B research/astra_audit_2026_12_17/inner_review.py
Use --save to write inner_orders.json in this directory only.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "astra_audit_2026_12_16"
UNIT = 2**52
HASHES = {
    "simplex.json": "9294fd70b1d2075411121e99a619eb381604ee400638127117149a31c4eb1653",
    "schedule.json": "5a62248d11e047ed4194812620ec478b1f1e7be86f8a9a656c78a65868b714b4",
    "timing.json": "47d1b0a38f72db822d272e0680e4680d949fad34d3d98e3f974d6f40706269ca",
}


def check(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def read(name):
    data = (SOURCE / name).read_bytes()
    check(sha256(data).hexdigest() == HASHES[name], "Recheck changed input " + name)
    return json.loads(data)


def factors(lower, step, original=False):
    """Real outer nodes only. d=step/500. The new c follows from the mask identity."""
    d = arb(step) / 500
    z = (1 + 4*d*d).sqrt()
    rho = z + 2*d
    c = 1 - z/2
    if original:
        z = 1 + 2*d
        # At x=1 the first legacy floor is always smaller for 0 <= d < 1/3.
        c = (1 - 3*d)/2
        check(1 - z*z/4 > c, "Check old floor")
    check(d > 0 and c > 0 and rho > 1, "Outside admissible ellipse")
    r = arb(lower + 1).exp()
    log_bound = ((1 + z*(1 + z)*(r + arb(1)/2)**2)/c).log() + arb.pi()/2
    b = (1 + z)/2
    w = (1 + b*b).sqrt()
    f = (1 + (1 + b)**2).sqrt()
    vertex = (2*w*w + 8*w + 2)/c + 2 + log_bound
    triangle = 8*(1 + d)*(f**3/c**2 + 4*f/c)
    common = 96*(r*r/(1 + r*r))**2
    return rho, common*16*vertex, common*8*triangle


def charge(rho, bound, order):
    return 4*bound/(rho**(2*order)*(1 - 1/rho))


def lowest(rho, bound, target):
    for n in range(1, 101):
        err = charge(rho, bound, n)
        if err < target:
            check(n == 1 or charge(rho, bound, n-1) >= target, "Ambiguous order")
            return n, err
    raise ArithmeticError("Order ceiling reached")


def design_panel(panel, step):
    lower = panel["lower"]
    old = factors(lower, panel["step_over_500"], original=True)
    new = factors(lower, step)
    fields = (("nv", "vertex"), ("nt", "triangle"))
    result = {"lower": lower, "step_over_500": step}
    for index, (nkey, name) in enumerate(fields, 1):
        target = arb(panel[name])
        recomputed = charge(old[0], old[index], panel[nkey])
        check(recomputed.overlaps(target), f"Original {name} mismatch on {lower}")
        n, err = lowest(new[0], new[index], target)
        check(n <= panel[nkey] and err < recomputed, "Charge or order grew")
        result[nkey], result[name] = n, err
    return result


def sample_check(timing, panels):
    """Check the stored comparison only. Saved floats cannot re-prove a ball gate."""
    expected = {(lo, i, bits) for lo in panels for i in range(10)
                for bits in ((144, 224) if i in (0, 9) else (144,))}
    found = {}
    for item in timing["records"]:
        lo, i, bits = key = item["panel"], item["index"], item["bits"]
        check(key in expected and key not in found, "Unexpected or duplicate timing key")
        panel = panels[lo]
        p = panel["p"] // 2
        actual = [i % panel["nr"], (i-1+lo) % p, (3*i+lo) % p, (7*i+lo) % panel["m"]]
        check(item["sample"] == actual, "Timing coordinates changed")
        integers = item["integers"]
        check(len(integers) == 12 and all(type(v) is int for v in integers), "Incomplete sample")
        radius = item["max_radius"]
        check(math.isfinite(radius) and 0 <= radius < 2**-54, "Bad recorded radius")
        found[key] = integers
    check(set(found) == expected and len(found) == 132, "Missing timing row")
    for lo in panels:
        for i in (0, 9):
            check(found[lo, i, 144] == found[lo, i, 224], "Recorded precision mismatch")


def evaluate(bits, step):
    ctx.prec = bits
    saved = read("schedule.json")[0]
    simplex = read("simplex.json")
    row = simplex["studies"][0]
    check(saved["x"] == row["x"] == "1", "Wrong physical scale")
    panels = saved["panels"]
    check([p["lower"] for p in panels] == list(range(-3, 8)), "Panel mismatch")
    sample_check(read("timing.json"), {p["lower"]: p for p in panels})
    points = row["points"]
    check(len(points) == len(simplex["rule"]) == 10, "Unexpected Dalitz count")
    mass, a1 = Fraction(), arb(0)
    for image, pt in zip(simplex["rule"], points, strict=True):
        y = tuple(map(Fraction, pt["y"]))
        check(min(y) > 0 and sum(y) == 1 and
              sorted(map(Fraction, image["y"]), reverse=True) == list(y), "Geometry mismatch")
        weight = Fraction(image["weight_per_image"]) * {2: 3, 3: 6}[len(set(y))]
        w = arb(weight.numerator)/weight.denominator
        check(weight > 0 and arb(pt["weight"]).contains(w), "Weight not enclosed")
        check(len(pt["one_loop"]) == 12, "Incomplete one-loop data")
        a1 += w * sum(abs(arb(v)) for v in pt["one_loop"])/2304
        mass += weight
    check(mass == Fraction(1, 2) and a1.overlaps(arb(row["A1"])), "Normalization mismatch")
    new = [design_panel(p, step) for p in panels]
    n = sum(p["orbits"] for p in panels)
    check(n == 141172, "Baseline count changed")
    fixed = arb(saved["low"]) + arb(saved["high"]) + arb(n)/UNIT
    fixed += sum(arb(p["radial"]) + 2*arb(p["each_polar"]) + arb(p["periodic"]) for p in panels)
    e2 = fixed + sum(p["vertex"] + p["triangle"] for p in new)
    e2_old = fixed + sum(arb(p["vertex"]) + arb(p["triangle"]) for p in panels)
    check(e2_old.overlaps(arb(saved["e2"])) and e2 < e2_old, "Two-loop bound not improved")
    rest = sum(arb(row[k]) for k in ("box_error", "degree14_rounding", "high_degree")) + arb(120)/UNIT
    check((a1*e2_old + rest).overlaps(arb(saved["density_error"])), "Old density mismatch")
    radius = a1*e2 + rest
    extra = (arb(row["absolute_two_loop"]) + e2)/(384*arb(UNIT))
    check(radius + extra < arb(saved["density_error"]), "Old center window not preserved")
    stats = {}
    for tag, aligned in (("original_orbits", False), ("four_aligned", True)):
        def work(orders):
            counts = [p["orbits"]*10 if not aligned else
                      p["nr"]*(p["p"]//2)**2*(6*(p["m"]//2) + 4*((p["m"]+3)//4))
                      for p in panels]
            return sum(c*(o["nv"] + o["nt"]**2) for c, o in zip(counts, orders, strict=True))
        stats[tag] = {"old_proxy": work(panels), "new_proxy": work(new)}
    return dict(e2=e2, direct_ball_radius=radius, optional_j1_quantization=extra,
                lower_center_direct=arb("-0.00015")+radius, upper_center_direct=arb("0.00020")-radius,
                proxy=stats, panels=new)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", action="store_true")
    args = parser.parse_args()
    step = 375
    first, final = [evaluate(bits, step) for bits in (192, 288)]
    for a, b in zip(first["panels"], final["panels"], strict=True):
        check((a["nv"], a["nt"]) == (b["nv"], b["nt"]), "Precision-dependent order")
        for key in ("vertex", "triangle"):
            check(a[key].overlaps(b[key]), "Precision-dependent charge")
    for key in ("e2", "direct_ball_radius", "optional_j1_quantization"):
        check(first[key].overlaps(final[key]), "Budget mismatch")
    result = dict(scope="Conditional inner design at x=1. No amplitude or timing measurement.",
                  bits=[192, 288], input_sha256=HASHES, **final)
    text = json.dumps(result, indent=2, default=lambda x: x.str(34)) + "\n"
    if args.save:
        (HERE/"inner_orders.json").write_text(text, encoding="utf-8", newline="\n")
    print(text, end="")


if __name__ == "__main__":
    main()
