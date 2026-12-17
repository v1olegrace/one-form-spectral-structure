"""Regenerable partial budget of d = D/m^3, and the window rule of 9 December 2026.

The budget of Table 2 of the thesis was built by increments, each added to
the rounded intervals of the previous edition. This module evaluates every
component at any radius u = m r, so the budget can be moved. At the radii of
edition 0.7, u0 -/+ 0.01 with u0 = 20.63638512, it regresses each stage
against the value logged for it:

  edition 01   chain of audit_dalitz_and_charge.py (pair channel at one and two
               loops; three-photon six-term series with c0 k0; sub-threshold
               bound of the one-loop box; reducible pair at O(alpha^2); massive
               three-loop pair from Onishchenko's supplement) plus k_EH c1 a^5 s^5,
               the reducible three-photon factor and the reducible pair at
               O(alpha^3)                                     [4.545, 4.725] / [-7.968, -7.795]
  edition 02   + k6_rep c1 a^5 s^5                            code-pinned in audit_completed_s5.py
  edition 03   + (k6 - k6_rep) c1 a^5 s^5                     [3.961, 4.141] / [-8.546, -8.372]
               + C6_1PI a^5 s^6                               [3.832, 4.012] / [-8.673, -8.500]
  edition 0.7  + C7_1PI a^5 s^7                               [3.813, 3.994] / [-8.692, -8.518]
  (units of 1e-26; all three-photon terms integrated over 0 <= x <= 2)

Window rule of 9 December 2026 (edition 0.8 of the thesis): the centre u_c
is the root of the midpoint of the edition-0.7 budget, found by bisection
and rounded to eight decimals; the ends are u_c -/+ 0.01, the half-width of
edition 0.7. The quoted margin is the smaller of |d| at the two ends,
rounded down to two significant digits. The rule has no tuned parameter, so
anyone can rerun it; it is not a pre-registration. Every control that depends on the ends or on the margin
is recomputed: Coulomb remainder, Cauchy multiplier and the sufficient norm
of F5^1PI, positive-tail and band moments, the charge below which the
Wichmann-Kroll term fits the margin, Euclidean tolerances, and the moment
errors tolerated by the witness certificate of the control model.

The three-loop input is the supplement of Onishchenko, Natural Sci. Rev. 1
(2024), DOI 10.54546/NaturalSciRev.100102, at SUPPLEMENT_URL. It is not
redistributed: download it to data/external/ (ignored by git); its SHA-256
is checked before it is read.

Run from the repository root (about two minutes):
    python reproducibility/e4_budget_window.py
Writes output/data/e4_budget_window.json, which tests/test_e4_audits.py
compares with the thesis text.
"""

import argparse
import contextlib
import hashlib
import io
import json
import math
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp
from flint import arb, ctx

import audit_euclidean_conditioning as euclid
import audit_spectral_sign_witness as witness
import audit_threshold_remainder as thr
from audit_dalitz_and_charge import (ALPHA_DENOMINATOR, photon_s5_radiative_sensitivity,
                                     profile_interval, reducible_pair, three_loop_pair)
from audit_reducible_pair_order3 import moments as pair_order3_moments
from audit_s7_coefficient import C6_1PI, C7_1PI, radiative_shift
from audit_static_slope_budget import ROOT
from audit_three_photon_s5 import dress_spectral_polynomial
from three_photon_amplitude import profile_moments

HERE = Path(__file__).resolve().parent
ROOT_DIR = HERE.parent
SUPPLEMENT = ROOT_DIR / "data" / "external" / "onishchenko_2024_results.tar.gz"
SUPPLEMENT_URL = "https://nsr.jinr.int/en/article/9/22"
SUPPLEMENT_SHA256 = "bb0f513a33d031fc37396bd4802f11ea008d7cc44e1292043b01d2161573573d"
OUTPUT = ROOT_DIR / "output" / "data" / "e4_budget_window.json"

K_EH = F(85453, 16884)
K6_REP = F(35011, 26800)
K6 = F(177321, 26800)

HALF_WIDTH = mp.mpf(".01")
EDITION07_CENTRE = ROOT                              # "20.63638512"
# Logged values at u0 -/+ 0.01, in order: lower end, upper end.
REGRESSION = {
    "edition01": (("4.545e-26", "4.725e-26"), ("-7.968e-26", "-7.795e-26")),
    "edition02": (("4.430513028532755e-26", "4.609204431832755e-26"),
                  ("-8.08197056950506e-26", "-7.909400199905061e-26")),
    "edition03_s5": (("3.961e-26", "4.141e-26"), ("-8.546e-26", "-8.372e-26")),
    "edition03": (("3.832e-26", "4.012e-26"), ("-8.673e-26", "-8.500e-26")),
    "edition07": (("3.813e-26", "3.994e-26"), ("-8.692e-26", "-8.518e-26")),
}
# Each edition was added to the outward-rounded intervals of the previous one (rounding
# at 1e-29), so the logged intervals of edition 0.7 carry up to three roundings.
ROUNDING_SLACK = mp.mpf("3e-29")


def verify_supplement(path):
    digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    if digest != SUPPLEMENT_SHA256:
        raise ValueError(f"{path}: SHA-256 {digest} differs from the published supplement")


def load_pair3(path):
    verify_supplement(path)
    with contextlib.redirect_stdout(io.StringIO()):
        return three_loop_pair(str(path), float(ROOT), float(1/mp.mpf(ALPHA_DENOMINATOR)))


def components(u, pair3):
    """Contributions to d(u) in the order in which the editions added them."""
    with mp.workdps(56):
        alpha = 1/mp.mpf(ALPHA_DENOMINATOR)
        u = mp.mpf(u)
    with mp.workdps(32):
        m0, m1 = (sum(profile_moments(u, alpha, k, three_photon_loops=2)) for k in (0, 1))
        base = m1 - 2*m0
    box, _ = profile_interval(float(u), float(alpha), 1024)
    with mp.workdps(35):
        unit_s5 = photon_s5_radiative_sensitivity(u, alpha)[1]
        dress = dress_spectral_polynomial(u, alpha)[1]
        pair_o3 = pair_order3_moments(u, 12, 1/(mp.pi*mp.mpf(ALPHA_DENOMINATOR)))[1]
        s6 = radiative_shift(C6_1PI, 6, u)
        s7 = radiative_shift(C7_1PI, 7, u)
    frac = lambda q: mp.mpf(q.numerator)/q.denominator
    return dict(
        base=mp.mpf(base), box_low=mp.mpf(box[2]), box_high=mp.mpf(box[3]),
        reducible_pair_a2=mp.mpf(reducible_pair(float(u), float(alpha))[1]),
        pair_three_loop=mp.mpf(pair3(float(u))[1]),
        s5_k_EH=frac(K_EH)*unit_s5, three_photon_reducible=mp.mpf(dress),
        reducible_pair_a3=mp.mpf(pair_o3),
        s5_k6_rep=frac(K6_REP)*unit_s5, s5_k6_rest=frac(K6 - K6_REP)*unit_s5,
        s6_1pi=mp.mpf(s6), s7_1pi=mp.mpf(s7),
    )


def stages(c):
    """Cumulative (low, high) intervals of d after each edition."""
    common = (c["base"] + c["reducible_pair_a2"] + c["pair_three_loop"] + c["s5_k_EH"]
              + c["three_photon_reducible"] + c["reducible_pair_a3"])
    out, total = {}, common
    for name, extra in (("edition01", 0), ("edition02", c["s5_k6_rep"]),
                        ("edition03_s5", c["s5_k6_rest"]), ("edition03", c["s6_1pi"]),
                        ("edition07", c["s7_1pi"])):
        total = total + extra
        out[name] = (total + c["box_low"], total + c["box_high"])
    return out


def regress(pair3):
    """Check every stage at the edition-0.7 ends; return the largest deviation."""
    worst = mp.mpf(0)
    with mp.workdps(35):
        u0 = mp.mpf(EDITION07_CENTRE)
        for side, u in enumerate((u0 - HALF_WIDTH, u0 + HALF_WIDTH)):
            computed = stages(components(u, pair3))
            for name, logged in REGRESSION.items():
                low, high = computed[name]
                lo, hi = map(mp.mpf, logged[side])
                if name == "edition02":          # printed to full precision
                    deviation = max(abs(low - lo), abs(high - hi))
                    assert deviation < mp.mpf("1e-33"), (name, side, deviation)
                else:                            # rounded outwards
                    assert lo - mp.mpf("1e-35") <= low and high <= hi + mp.mpf("1e-35"), (name, side)
                    deviation = max(low - lo, hi - high)
                    assert deviation < ROUNDING_SLACK, (name, side, deviation)
                worst = max(worst, deviation)
                print(f"regression {name:13s} u={mp.nstr(u, 11)} "
                      f"[{mp.nstr(low, 10)}, {mp.nstr(high, 10)}] logged [{logged[side][0]}, {logged[side][1]}]",
                      flush=True)
    return worst


def midpoint(u, pair3):
    low, high = stages(components(u, pair3))["edition07"]
    return (low + high)/2


def centre(pair3, tolerance=mp.mpf("1e-10")):
    """Root of the midpoint of the edition-0.7 budget, by bisection."""
    with mp.workdps(35):
        u0 = mp.mpf(EDITION07_CENTRE)
        a, b = u0 - HALF_WIDTH, u0 + HALF_WIDTH
        fa, fb = midpoint(a, pair3), midpoint(b, pair3)
        assert fa > 0 > fb
        while b - a > tolerance:
            m = (a + b)/2
            fm = midpoint(m, pair3)
            if fm > 0:
                a = m
            else:
                b = m
        return (a + b)/2


def outward(low, high, unit=mp.mpf("1e-26"), digits=3):
    scale = 10**digits
    return (f"{math.floor(float(low/unit)*scale)/scale:.{digits}f}",
            f"{math.ceil(float(high/unit)*scale)/scale:.{digits}f}")


def two_digits_down(value, digits=2, up=False):
    """Round a positive number to `digits` significant digits, down (or up)."""
    exponent = math.floor(math.log10(float(value)))
    scale = 10**(digits - 1)
    mantissa = (math.ceil if up else math.floor)(float(value)/10**exponent*scale)/scale
    return f"{mantissa:.{digits - 1}f}e{exponent}"


def controls(u_minus, u_plus, margin):
    """Every bound of Section 15 that depends on the ends or on the margin."""
    ctx.prec = 1536
    alpha = thr.ball(thr.ALPHA)
    m = arb(margin)
    out = {}
    for name, u in (("u_minus", u_minus), ("u_plus", u_plus)):
        continuum, poles = thr.coulomb_upper(arb(u), alpha)
        out[f"coulomb_{name}"] = continuum + poles
    lower = arb(u_minus)
    circle, cutoff = arb("3.6"), arb("1.75")
    multiplier = thr.low_energy_multiplier(lower, alpha, circle, cutoff, order=8)
    out["cauchy_multiplier_from_s8"] = multiplier
    out["sufficient_M_R_1pi"] = m/2/multiplier
    gain = thr.weighted_remainder_gain(lower, alpha, circle, cutoff, 0, order=8)
    taylor = thr.ball(sum(c*F("3.6")**(4 + j) for j, c in enumerate(thr.TAYLOR_1PI)))
    out["taylor_1pi_on_circle"] = taylor
    out["sufficient_M_R_1pi_schwarz"] = m/2/gain - taylor
    out["band_B23_limit_tenth_margin"] = thr.sufficient_band_moment(lower, alpha**2, arb(1), 23, m/10)
    out["far_tail_M_limit_quarter_margin"] = thr.sufficient_far_tail_moment(lower, arb("2.65"), m/4)
    # Wichmann-Kroll term of the profile, phi_WK = -k Z^2/u^6 with k = 8 alpha^3/(45 pi):
    # d_WK = -phi' - 2 phi = Z^2 k (2/u^6 - 6/u^7), largest at the lower end.
    k = 8*alpha**3/(45*arb.pi())
    out["wichmann_kroll_d_per_Z2"] = k*(2/lower**6 - 6/lower**7)
    out["wichmann_kroll_charge_limit"] = (m/out["wichmann_kroll_d_per_Z2"]).sqrt()
    records = list(euclid.tolerances((u_minus, u_plus), (67,), 18, margin))
    for record in records[1:]:
        if "terms" in record:
            side = "u_minus" if record["u"] == u_minus else "u_plus"
            for key in ("eta_F", "eta_G", "approx_budget"):
                out[f"{key}_{side}"] = record[key]
            out[f"ambiguous_leaves_{side}"] = record["ambiguous_leaves"]
    # The witness certificate of the control model keeps its own radii; only the
    # moment errors it tolerates depend on the margin.
    precision, cap = ctx.prec, ctx.cap
    for record in witness.certificates(margin=margin):
        out[f"witness_monomial_tolerance_{record['u']}"] = record["tolerance_monomial"]
        out[f"witness_chebyshev_tolerance_{record['u']}"] = record["tolerance_chebyshev"]
    ctx.prec, ctx.cap = precision, cap
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--supplement", default=str(SUPPLEMENT),
                        help=f"Onishchenko's results.tar.gz, from {SUPPLEMENT_URL}")
    options = parser.parse_args()
    pair3 = load_pair3(options.supplement)
    worst = regress(pair3)
    print("all stages reproduce the logged intervals; largest deviation", mp.nstr(worst, 4), flush=True)

    with mp.workdps(35):
        root = centre(pair3)
        u_c = f"{float(root):.8f}"
        u_minus = f"{float(mp.mpf(u_c) - HALF_WIDTH):.8f}"
        u_plus = f"{float(mp.mpf(u_c) + HALF_WIDTH):.8f}"
        ends = {}
        for name, u in (("u_minus", u_minus), ("u_plus", u_plus)):
            c = components(u, pair3)
            low, high = stages(c)["edition07"]
            ends[name] = dict(u=u, low=low, high=high, components={k: mp.nstr(v, 12) for k, v in c.items()})
        centre_parts = components(u_c, pair3)
        low_minus, high_plus = ends["u_minus"]["low"], ends["u_plus"]["high"]
        assert low_minus > 0 > high_plus, "the recentred budget lost the sign change"
        margin_raw = min(low_minus, -high_plus)
        margin = two_digits_down(margin_raw)
        old_margin = min(mp.mpf("3.8136512e-26"), mp.mpf("8.5180776e-26"))
    print("centre u_c", u_c, "(bisection root", mp.nstr(root, 14), ")  ends", u_minus, u_plus, flush=True)
    for name in ("u_minus", "u_plus"):
        e = ends[name]
        print(name, e["u"], "d in", mp.nstr(e["low"], 10), mp.nstr(e["high"], 10),
              "rounded outwards (1e-26)", outward(e["low"], e["high"]), flush=True)
    print("smallest |d| at the ends", mp.nstr(margin_raw, 8), "-> quoted margin", margin,
          "(edition 0.7: 3.8e-26, smallest |d| 3.8136512e-26)", flush=True)

    bounds = controls(u_minus, u_plus, margin)
    for key, value in bounds.items():
        print(key, value.str(10) if hasattr(value, "str") else value, flush=True)

    display = {
        "u_c": u_c, "u_minus": u_minus, "u_plus": u_plus,
        "interval_u_minus": outward(ends["u_minus"]["low"], ends["u_minus"]["high"]),
        "interval_u_plus": outward(ends["u_plus"]["low"], ends["u_plus"]["high"]),
        "margin": margin,
        "s5_rest_shift_u_c": mp.nstr(centre_parts["s5_k6_rest"], 8),
        "s6_shift_u_c": mp.nstr(centre_parts["s6_1pi"], 8),
        "s7_shift_u_c": mp.nstr(centre_parts["s7_1pi"], 8),
        "s7_shift_u_minus": mp.nstr(mp.mpf(ends["u_minus"]["components"]["s7_1pi"]), 8),
        "s7_shift_u_plus": mp.nstr(mp.mpf(ends["u_plus"]["components"]["s7_1pi"]), 8),
        "s7_over_s6_u_c": f"{float(centre_parts['s7_1pi']/centre_parts['s6_1pi']):.3f}",
        "coulomb_u_minus": two_digits_down(bounds["coulomb_u_minus"].upper(), 4, up=True),
        "coulomb_u_plus": two_digits_down(bounds["coulomb_u_plus"].upper(), 4, up=True),
        "wichmann_kroll_d_per_Z2": two_digits_down(bounds["wichmann_kroll_d_per_Z2"].upper(), 3, up=True),
        "coulomb_ceiling": two_digits_down(max(float(bounds[f"coulomb_{s}"].upper())
                                               for s in ("u_minus", "u_plus")), 2, up=True),
        "cauchy_multiplier_from_s8": f"{float(bounds['cauchy_multiplier_from_s8'].mid()):.4g}",
        "sufficient_M_R_1pi": f"{math.floor(float(bounds['sufficient_M_R_1pi'].lower())*100)/100:.2f}",
        "band_B23_limit": two_digits_down(bounds["band_B23_limit_tenth_margin"].lower(), 3),
        "far_tail_M_limit": two_digits_down(bounds["far_tail_M_limit_quarter_margin"].lower(), 3),
        "wichmann_kroll_charge_limit": two_digits_down(bounds["wichmann_kroll_charge_limit"].lower()),
        "eta_F_u_minus": two_digits_down(bounds["eta_F_u_minus"].lower(), 4),
        "eta_G_u_minus": two_digits_down(bounds["eta_G_u_minus"].lower(), 4),
        "eta_F_u_plus": two_digits_down(bounds["eta_F_u_plus"].lower(), 4),
        "eta_G_u_plus": two_digits_down(bounds["eta_G_u_plus"].lower(), 4),
        "approx_budget": two_digits_down(max(float(bounds[f"approx_budget_{s}"].upper())
                                             for s in ("u_minus", "u_plus")), 3, up=True),
        "witness_monomial_tolerance": two_digits_down(min(
            float(v.lower()) for k, v in bounds.items() if k.startswith("witness_monomial"))),
        "witness_chebyshev_tolerance": two_digits_down(min(
            float(v.lower()) for k, v in bounds.items() if k.startswith("witness_chebyshev")), 3),
    }
    record = dict(
        rule=("centre = root of the midpoint of the edition-0.7 partial budget (bisection), "
              "rounded to 8 decimals; ends = centre -/+ 0.01; margin = min |d| at the ends, "
              "rounded down to two significant digits. Stated on 9 December 2026; no tuned "
              "parameter, half-width inherited from edition 0.7."),
        supplement=dict(url=SUPPLEMENT_URL, sha256=SUPPLEMENT_SHA256,
                        member="Data/pol3loop-onshell-Thr-extra.res"),
        edition07=dict(centre=EDITION07_CENTRE, margin="3.8e-26", smallest_abs_d=mp.nstr(old_margin, 8)),
        regression_largest_deviation=mp.nstr(worst, 4),
        bisection_root=mp.nstr(root, 14),
        ends={k: dict(u=v["u"], low=mp.nstr(v["low"], 12), high=mp.nstr(v["high"], 12),
                      components=v["components"]) for k, v in ends.items()},
        smallest_abs_d=mp.nstr(margin_raw, 12),
        controls={k: (v.str(12) if hasattr(v, "str") else v) for k, v in bounds.items()},
        thesis=display,
    )
    OUTPUT.write_text(json.dumps(record, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print("wrote", OUTPUT.relative_to(ROOT_DIR), flush=True)


if __name__ == "__main__":
    main()
