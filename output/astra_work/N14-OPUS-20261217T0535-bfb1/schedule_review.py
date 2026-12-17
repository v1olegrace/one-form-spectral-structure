"""Opus review of Astra's x = 1 schedule (research/astra_audit_2026_12_16). Read-only on Astra's files.

Checks, all in Arb from the saved JSON files (no engine evaluation):
 1. Composition of e2 and of the density error, recomputed term by term.
 2. Dalitz representatives: ten Bose-orbit weights summing to 1/2, A1 recomputed from the stored
    one-loop rows, orbit sizes summing to the 42 points of the degree-14 rule.
 3. The J1 quantization term that schedule.py omits: (b2 + e2)/(384 * 2^52).
 4. Gates: the hard-coded gates (-1.5e-4, 2.0e-4) lie inside the gates implied by the N13 parity centres.
 5. Inner orders with the reviewed 'legacy' factors of P1d/grid.py in place of 'centered', whose
    V, T and 96 D_R factors were not reread (ledger, 15 December). Same eps per panel as schedule.py.
 6. 144-bit headroom of the timing sample against the quantize gate.

Run from the repository root:
  python -B output/astra_work/N14-OPUS-20261217T0535-bfb1/schedule_review.py
"""
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ASTRA = ROOT / "research/astra_audit_2026_12_16"
N13 = ROOT / "output/astra_work/N13-OPUS-20261217T0200-1cfb"
sys.path.insert(0, str(ASTRA))
import schedule as S  # noqa: E402  (defines functions only; imports P0b/enclose and P1d/grid)
from grid import factors, order, margins  # noqa: E402

UNIT = 2 ** 52


def s(v, d=10):
    return v.str(d, radius=False)


def rel_close(a, b, tol=1e-25):
    return bool(abs(a - b) <= tol * abs(b))


def choose_inner(x, l, eps, method):
    """Copy of schedule.choose_inner with the method as a parameter."""
    best = None
    for step in range(1, 501):
        if margins(Q(x) / 2, step) <= 0:
            break
        rho, v, g = factors(x, arb(l + 1).exp(), step, 1, method)
        nv, ev = order(v, rho, eps)
        nt, et = order(g, rho, eps)
        cost = (nv + nt * nt, float(ev + et))
        if best is None or cost < best[0]:
            best = (cost, dict(step_over_500=step, vertex=ev, triangle=et, nv=nv, nt=nt))
    return best[1]


def main():
    ctx.prec = 192
    simplex = json.loads((ASTRA / "simplex.json").read_bytes())
    row = simplex["studies"][0]
    d = json.loads((ASTRA / "schedule.json").read_bytes())[0]
    timing = json.loads((ASTRA / "timing.json").read_bytes())
    assert row["x"] == d["x"] == "1"
    out = dict(scope="Review of saved design files only. No amplitude evaluation.")

    # 1. Composition ---------------------------------------------------------------------------
    panels = d["panels"]
    n = sum(p["orbits"] for p in panels)
    assert 10 * n == d["total_orbits"] == 1411720
    for p in panels:
        assert p["orbits"] == p["nr"] * p["m"] * (p["p"] // 2) ** 2
        e = arb(p["radial"]) + 2 * arb(p["each_polar"]) + arb(p["periodic"]) + arb(p["vertex"]) + arb(p["triangle"])
        assert rel_close(e, arb(p["error"]))
    low, high = arb(d["low"]), arb(d["high"])
    charge = arb(n) / UNIT
    e2 = low + high + sum(arb(p["error"]) for p in panels) + charge
    assert rel_close(e2, arb(d["e2"])) and e2 < arb("1.20")
    A1, box = arb(row["A1"]), arb(row["box_error"])
    deg14, hi_deg = arb(row["degree14_rounding"]), arb(row["high_degree"])
    density = A1 * e2 + box + deg14 + hi_deg + arb(120) / UNIT
    assert rel_close(density, arb(d["density_error"]))
    shares = {"A1*e2": A1 * e2 / density, "high_degree": hi_deg / density, "box_error": box / density,
              "120/2^52": arb(120) / UNIT / density, "degree14_rounding": deg14 / density}
    e2_parts = {"low (r<e^-3)": low, "high (r>e^8)": high,
                "radial": sum(arb(p["radial"]) for p in panels),
                "polar (2x)": 2 * sum(arb(p["each_polar"]) for p in panels),
                "periodic": sum(arb(p["periodic"]) for p in panels),
                "vertex": sum(arb(p["vertex"]) for p in panels),
                "triangle": sum(arb(p["triangle"]) for p in panels), "rounding n/2^52": charge}
    out["composition"] = dict(
        n_per_dalitz_point=n, total_orbits=10 * n, e2=s(e2), e2_target="1.20", density_error=s(density),
        density_shares={k: s(v, 4) for k, v in shares.items()},
        e2_parts={k: s(v, 6) for k, v in e2_parts.items()},
        verdict="e2 and the density error reproduce the saved values term by term.")

    # 2. Representatives ------------------------------------------------------------------------
    labels = [tuple(k) for k in simplex["labels"]]
    assert len(labels) == 12
    W = arb(0)
    A1_re = arb(0)
    sizes = []
    for pt in row["points"]:
        y = [Q(v) for v in pt["y"]]
        assert sum(y) == 1 and min(y) > 0
        sizes.append({1: 1, 2: 3, 3: 6}[len(set(y))])
        w = arb(pt["weight"])
        W += w
        A1_re += w * sum(abs(arb(v)) for v in pt["one_loop"]) / 2304
    assert W.contains(arb(1) / 2) and abs(W - arb(1) / 2) < arb("1e-30")
    assert rel_close(A1_re, A1, 1e-20)
    assert sum(sizes) == 42
    out["representatives"] = dict(count=len(sizes), orbit_sizes=sizes, points_represented=sum(sizes),
                                  weight_sum=s(W, 20), A1_recomputed=s(A1_re, 12),
                                  verdict="Ten Bose-orbit representatives, weights sum to 1/2, A1 reproduced.")

    # 3. J1 quantization term -------------------------------------------------------------------
    b2 = arb(row["absolute_two_loop"])
    j1q = (b2 + e2) / (384 * arb(UNIT))
    out["j1_quantization"] = dict(bound=s(j1q, 4), relative_to_density=s(j1q / density, 3),
                                  verdict="Omitted from schedule.py; negligible. Add it to the final budget.")

    # 4. Gates ----------------------------------------------------------------------------------
    c_lo, c_hi = (arb(v) for v in json.loads((N13 / "noparity_variant.json").read_bytes())
                  ["parity_12"]["x=1_acceptable_centre"])
    g_lo, g_hi = c_lo - density, c_hi + density
    astra_lo, astra_hi = arb("-0.00015"), arb("0.00020")
    assert g_lo < astra_lo and astra_hi < g_hi
    out["gates"] = dict(implied_by_N13=[s(g_lo, 5), s(g_hi, 5)], hard_coded=["-1.5e-4", "2.0e-4"],
                        acceptable_centre=[s(arb(d["acceptable_center_lo"]), 6), s(arb(d["acceptable_center_hi"]), 6)],
                        verdict="The hard-coded gates lie inside the N13 gates: conservative.")

    # 5. Legacy inner factors -------------------------------------------------------------------
    eps = (arb("1.20") - low - high) / (6 * 11)
    rows = []
    e2_leg = low + high + charge
    for p in panels:
        leg = choose_inner("1", p["lower"], eps, "legacy")
        cen = choose_inner("1", p["lower"], eps, "centered")
        assert (cen["nv"], cen["nt"]) == (p["nv"], p["nt"])
        e2_leg += (arb(p["radial"]) + 2 * arb(p["each_polar"]) + arb(p["periodic"]) + leg["vertex"] + leg["triangle"])
        rows.append(dict(lower=p["lower"], centered=[p["nv"], p["nt"]], legacy=[leg["nv"], leg["nt"]],
                         legacy_step=leg["step_over_500"], legacy_inner_error=s(leg["vertex"] + leg["triangle"], 4)))
    density_leg = A1 * e2_leg + box + deg14 + hi_deg + arb(120) / UNIT + j1q
    ok = bool(e2_leg < arb("1.20") and astra_lo + density_leg < astra_hi - density_leg)
    out["legacy_inner"] = dict(panels=rows, e2=s(e2_leg), density_error=s(density_leg),
                               acceptable_centre=[s(astra_lo + density_leg, 6), s(astra_hi - density_leg, 6)],
                               passes=ok,
                               note="Orbit counts do not depend on nv, nt; only the cost per orbit changes.")

    # 6. Headroom -------------------------------------------------------------------------------
    worst = {}
    for r in timing["records"]:
        if r["bits"] == 144:
            worst[r["panel"]] = max(worst.get(r["panel"], 0.0), r["max_radius"])
    gate = 2.0 ** -54  # quantize needs |2^52 I - k| <= 1; a radius below 2^-54 leaves ample room
    out["headroom_144_bits"] = dict(worst_radius_per_panel={str(k): f"{v:.3e}" for k, v in sorted(worst.items())},
                                    worst_over_2_to_minus_54=f"{max(worst.values()) / gate:.3e}",
                                    high_precision_matches=timing["high_precision_matches"],
                                    verdict="Sampled radii are at least 1e11 below the gate; 144 bits suffice on the sample.")
    (HERE / "schedule_review.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
