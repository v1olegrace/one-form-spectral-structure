"""Opus test of Astra's proposed outer folds (research/astra_audit_2026_12_17/REPORT.md) at x = 1.

Claims under test, for the exact-inner two-loop integrand f_lambda(P) of ball_engine.weighted:
  conj     f(pi - psi, theta, phi)            = conj f(psi, theta, phi)       (already used, fourfold)
  plane    f(psi, pi - theta, phi)            = f(psi, theta, phi), even tuples (already used)
  antipode f(-P)                              = f(P)                            (proposed, eightfold)
  mirror   f_lambda(R_y P) = s_lambda f_{sigma lambda}(P) at aligned isosceles points y1 = y2 (proposed)
With finite inner rules (nv, nt) the two sides differ by inner quadrature error, so each claim is
tested by raising (nv, nt): a true symmetry shows a difference that falls with the order, a false
one a difference that settles at a nonzero value.  The script also times weighted() at the
'centered' and 'legacy' inner orders of the same panels.  Short engine calls only, 144 bits.

Run from the repository root:
  python -B output/astra_work/N14-OPUS-20261217T0535-bfb1/fold_check.py
"""
import json
import sys
import time
from fractions import Fraction as Q
from multiprocessing import get_context
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ASTRA16 = ROOT / "research/astra_audit_2026_12_16"
VALID = ROOT / "research/astra_audit_2026_12_15/P1validation"


def setup():
    if str(VALID) not in sys.path:
        sys.path.insert(0, str(VALID))


def rational(s):
    from flint import arb
    v = Q(s)
    return arb(v.numerator) / v.denominator


def geometry(y, lo, nr, p, m, ir, ip, it, ia):
    """Same construction as research/astra_audit_2026_12_16/timing.py, for chosen indices."""
    from flint import arb, acb
    y = list(map(rational, y))
    e, f = (1 - y[0]) / 2, (1 - y[1]) / 2
    c = 1 - y[2] / (2 * e * f)
    k = [[e, e, arb(0), arb(0)], [f, f * c, f * (1 - c ** 2).sqrt(), arb(0)]]
    k.append([int(j == 0) - k[0][j] - k[1][j] for j in range(4)])
    K = [[arb(int(j == 0)) / 2 - sum(v[j] for h, v in enumerate(k) if mask & (1 << h))
          for j in range(4)] for mask in range(8)]
    u, wu = arb.legendre_p_root(nr, ir, weight=True)
    r = (lo + (1 + u) / 2).exp()
    psi = arb.pi() * (ip + 1) / (p + 1)
    phi = arb.pi() * (2 * ia + 1) / m
    ct, wt = arb.legendre_p_root(p, it, weight=True)
    st = (1 - ct * ct).sqrt()
    P = [acb(0, r * psi.cos()), r * psi.sin() * st * phi.cos(), r * psi.sin() * st * phi.sin(), r * psi.sin() * ct]
    return P, K


def job(args):
    setup()
    from flint import arb, acb, ctx
    from finite_rule import analytic
    from ball_engine import weighted, EVEN
    ctx.prec = 144
    tag, y, (lo, nr, p, m), (ir, ip, it, ia), (nv, nt), kind = args
    if kind == "conj":
        ip = p - 1 - ip
    elif kind == "plane":
        it = p - 1 - it
    elif kind == "antipode":
        ip, it, ia = p - 1 - ip, p - 1 - it, (ia + m // 2) % m
    elif kind == "mirror":
        ia = m - 1 - ia
    P, K = geometry(y, lo, nr, p, m, ir, ip, it, ia)
    if kind == "antipode":
        P0, _ = geometry(y, lo, nr, p, m, ir, p - 1 - ip, p - 1 - it, (ia + m // 2) % m)
        assert all(acb(a + b).abs_upper() < arb("1e-35") for a, b in zip(P, P0)), "antipode is not -P"
    start = time.perf_counter()
    values = weighted(P, K, arb(1), arb(1), nv, nt, moment_rule=analytic)
    elapsed = time.perf_counter() - start
    def pack(z):
        return [z.real.mid().str(60, radius=False), z.imag.mid().str(60, radius=False),
                float(z.real.rad()), float(z.imag.rad())]
    two = {str(key): pack(values[key][1]) for key in EVEN}
    one = {str(key): pack(values[key][0]) for key in EVEN}
    return dict(tag=tag, kind=kind, orders=[nv, nt], two=two, one=one, seconds=elapsed)


def sigma(key):
    d, b1, b2, b3 = key
    return (d, b1, b3, b2), (-1 if ((d == 1) + b1 + b2 + b3) % 2 else 1)


def compare(base, other, kind):
    """Upper bound of the largest |difference| over even tuples relative to the largest |base| entry,
    for J2 and J1, together with the largest ball radius relative to the same scale."""
    from flint import arb, acb, ctx
    ctx.prec = 200

    def z(v):
        return acb(arb(v[0]), arb(v[1]))
    out = {}
    for part in ("two", "one"):
        b, o = base[part], other[part]
        scale = max(float(abs(z(v)).lower()) for v in b.values())
        worst = 0.0
        rad = max(max(v[2], v[3]) for v in list(b.values()) + list(o.values()))
        for key, v in b.items():
            if kind == "conj":
                target, w = z(v).conjugate(), z(o[key])
            elif kind == "mirror":
                k = tuple(int(t) for t in key.strip("()").split(","))
                partner, sign = sigma(k)
                target, w = z(v), sign * z(o[str(partner)])
            else:
                target, w = z(v), z(o[key])
            worst = max(worst, float(abs(w - target).upper()))
        out[part] = worst / scale
        out[part + "_radius"] = rad / scale
    return out


def main():
    simplex = json.loads((ASTRA16 / "simplex.json").read_bytes())["studies"][0]["points"]
    panels = {p["lower"]: p for p in json.loads((ASTRA16 / "schedule.json").read_bytes())[0]["panels"]}
    review = json.loads((HERE / "schedule_review.json").read_bytes())
    legacy = {r["lower"]: r["legacy"] for r in review["legacy_inner"]["panels"]}
    scalene, aligned = simplex[6]["y"], simplex[2]["y"]
    ya = [Q(v) for v in aligned]
    assert ya[1] == ya[2] != ya[0], "row 2 is not aligned"
    jobs = []
    for lo in (0, 5):
        pan = panels[lo]
        shape = (lo, pan["nr"], pan["p"], pan["m"])
        idx = (pan["nr"] // 2, 1, 1, 1)
        base_orders = (pan["nv"], pan["nt"])
        for bump in (0, 8, 16):
            orders = (base_orders[0] + bump, base_orders[1] + bump)
            for name, y, kinds in (("scalene", scalene, ("P", "conj", "plane", "antipode")),
                                   ("aligned", aligned, ("P", "antipode", "mirror"))):
                for kind in kinds:
                    jobs.append((f"{name}|l={lo}|bump={bump}", y, shape, idx, orders, kind))
    for lo in (-3, 3, 7):
        pan = panels[lo]
        shape = (lo, pan["nr"], pan["p"], pan["m"])
        for label, orders in (("centered", (pan["nv"], pan["nt"])), ("legacy", tuple(legacy[lo]))):
            for i in range(3):
                jobs.append((f"timing|l={lo}|{label}|{i}", scalene, shape, (i, 1 + i, i, 2 * i), orders, "P"))
    with get_context("spawn").Pool(10) as pool:
        results = pool.map(job, jobs, chunksize=1)
    by = {}
    for r in results:
        by.setdefault(r["tag"], {})[r["kind"]] = r
    symmetry = []
    for tag, group in by.items():
        if tag.startswith("timing"):
            continue
        base = group["P"]
        for kind, other in group.items():
            if kind == "P":
                continue
            symmetry.append(dict(case=tag, claim=kind, orders=base["orders"], **compare(base, other, kind)))
    timing = {}
    for r in results:
        if r["tag"].startswith("timing"):
            _, lo, label, _ = r["tag"].split("|")
            timing.setdefault(lo, {}).setdefault(label, []).append(r["seconds"])
    timing = {lo: {label: dict(mean_seconds=sum(v) / len(v), orders=None) for label, v in d.items()}
              for lo, d in timing.items()}
    for lo, d in timing.items():
        pan = panels[int(lo.split("=")[1])]
        d["centered"]["orders"] = [pan["nv"], pan["nt"]]
        d["legacy"]["orders"] = legacy[pan["lower"]]
        d["ratio_legacy_over_centered"] = d["legacy"]["mean_seconds"] / d["centered"]["mean_seconds"]
    out = dict(scope="Short engine calls at x = 1, 144 bits, unit weight. Not a quadrature result.",
               symmetry=symmetry, timing=timing)
    (HERE / "fold_check.json").write_text(json.dumps(out, indent=1))
    for row in symmetry:
        print(f"{row['case']:<28} {row['claim']:<9} orders={row['orders']}  J2 {row['two']:.3e} (radius {row['two_radius']:.1e})  J1 {row['one']:.3e} (radius {row['one_radius']:.1e})")
    print(json.dumps(timing, indent=1))


if __name__ == "__main__":
    main()
