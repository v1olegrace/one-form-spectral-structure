"""Independent recomputation of Astra's smaller inner orders at x = 1 (Opus, N14, 17 December 2026).

Astra's proposal: research/astra_audit_2026_12_17/inner_review.py and inner_orders.json (read only).
It keeps the centred factors of P1d/grid.py but replaces z = 1 + 2d by z = sqrt(1 + 4d^2) and the
floor min{(1 - 3d)/2, 1 - z^2/4} by 1 - z/2, on a larger ellipse d = 375/500.  The floor is proved
at x = 1 in N14 REPORT section 9 and sampled by floor_check.py.  This script does not import Astra's
code: it rebuilds the factors, the Gauss charge 4 B rho^(-2n) / (1 - 1/rho), the lowest order per
panel whose charge is below the panel's original charge, and the budget, all in Arb, then compares
with inner_orders.json.

Run from the repository root:
  python -B output/astra_work/N14-OPUS-20261217T0535-bfb1/inner_review_check.py
"""
import hashlib
import json
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
A16 = ROOT / "research/astra_audit_2026_12_16"
A17 = ROOT / "research/astra_audit_2026_12_17"
UNIT = 2 ** 52
LAM = arb(1) / 2  # x / 2 at x = 1


def factors(lower, d, floor):
    """Return rho and the vertex and triangle constants B of one unit panel [lower, lower + 1] in log r."""
    zs = (1 + 4 * d * d).sqrt()          # focal bound on sum |u_i|, one complex coordinate
    rho = zs + 2 * d                      # (rho - 1/rho)/4 = d
    if floor == "proved":
        z, c = zs, 1 - LAM * zs
    else:                                 # the schedule's original factors
        z = 1 + 2 * d
        c = min((1 - 3 * d) / 2, 1 - LAM * LAM * z * z)
    assert c > 0
    r = arb(lower + 1).exp()              # upper radius of the panel
    logcap = ((1 + z * (1 + z) * (r + LAM) ** 2) / c).log() + arb.pi() / 2
    b = LAM * (1 + z)
    w = (1 + b * b).sqrt()
    f = (1 + (1 + b) ** 2).sqrt()
    vertex = (2 * w * w + 8 * w + 2) / c + 2 + logcap
    triangle = 8 * (1 + d) * (f ** 3 / c ** 2 + 4 * f / c)
    common = 96 * (r * r / (1 + r * r)) ** 2
    bare = 1 / (1 - LAM)
    return rho, common * bare ** 4 * vertex, common * bare ** 3 * triangle


def charge(rho, B, n):
    return 4 * B / (rho ** (2 * n) * (1 - 1 / rho))


def lowest(rho, B, target):
    n = 1
    while not charge(rho, B, n) < target:
        n += 1
    assert n == 1 or not charge(rho, B, n - 1) < target
    return n, charge(rho, B, n)


def main():
    ctx.prec = 256
    sched = json.loads((A16 / "schedule.json").read_bytes())[0]
    row = json.loads((A16 / "simplex.json").read_bytes())["studies"][0]
    prop = json.loads((A17 / "inner_orders.json").read_bytes())
    panels = sched["panels"]
    out = dict(scope="Independent Arb recomputation of research/astra_audit_2026_12_17/inner_orders.json.",
               inputs={n: hashlib.sha256(p.read_bytes()).hexdigest() for n, p in
                       (("schedule.json", A16 / "schedule.json"), ("simplex.json", A16 / "simplex.json"),
                        ("inner_orders.json", A17 / "inner_orders.json"))},
               panels=[])
    fixed = arb(sched["low"]) + arb(sched["high"]) + arb(sum(p["orbits"] for p in panels)) / UNIT
    e2_new = fixed
    for p, q in zip(panels, prop["panels"], strict=True):
        assert p["lower"] == q["lower"]
        d_old = arb(p["step_over_500"]) / 500
        rho0, v0, t0 = factors(p["lower"], d_old, "original")
        old_v, old_t = charge(rho0, v0, p["nv"]), charge(rho0, t0, p["nt"])
        assert old_v.overlaps(arb(p["vertex"])) and old_t.overlaps(arb(p["triangle"])), p["lower"]
        d = arb(q["step_over_500"]) / 500
        rho, v, t = factors(p["lower"], d, "proved")
        nv, ev = lowest(rho, v, arb(p["vertex"]))
        nt, et = lowest(rho, t, arb(p["triangle"]))
        same = (nv, nt) == (q["nv"], q["nt"]) and ev.overlaps(arb(q["vertex"])) and et.overlaps(arb(q["triangle"]))
        # same panel at the original ellipse, with the proved floor only (no change of d)
        rho1, v1, t1 = factors(p["lower"], d_old, "proved")
        nv1, _ = lowest(rho1, v1, arb(p["vertex"]))
        nt1, _ = lowest(rho1, t1, arb(p["triangle"]))
        e2_new += arb(p["radial"]) + 2 * arb(p["each_polar"]) + arb(p["periodic"]) + ev + et
        out["panels"].append(dict(lower=p["lower"], schedule=[p["nv"], p["nt"]], proposal=[nv, nt],
                                  matches_inner_orders_json=same, proved_floor_at_schedule_step=[nv1, nt1],
                                  vertex=ev.str(6, radius=False), triangle=et.str(6, radius=False)))
    density = (arb(row["A1"]) * e2_new + arb(row["box_error"]) + arb(row["degree14_rounding"])
               + arb(row["high_degree"]) + arb(120) / UNIT)
    out.update(e2=e2_new.str(12, radius=False), e2_matches=e2_new.overlaps(arb(prop["e2"])),
               density_error=density.str(12, radius=False),
               density_matches=density.overlaps(arb(prop["direct_ball_radius"])),
               acceptable_centre=[(arb("-0.00015") + density).str(6, radius=False),
                                  (arb("0.00020") - density).str(6, radius=False)],
               all_panels_match=all(r["matches_inner_orders_json"] for r in out["panels"]))
    (HERE / "inner_review_check.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
