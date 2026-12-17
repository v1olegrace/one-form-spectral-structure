"""T5/P13, a design experiment of 9 December 2026: can the disc route close the low region?

Nothing here is a bound. The script decides nothing either; it maps where a rigorous
bound of the circle norm M_R (route O3) could fit the margin, and how much a majorant
may lose there.

One loop, where the density is known, calibrates two losses.
  L_maj(R)     the circle bound that the amplitude envelope of three_photon_amplitude.py
               gives, over the true norm F4(R). Two versions: with no Taylor term (the
               analogue of a pure majorant, as in route O3) and with the amplitude orders
               through lambda^22. On |s| = R the envelope tails hold in modulus; the
               Cauchy-Schwarz step uses sum_a sqrt(M_aa) R^(a/2) for the truncated
               amplitude, since |A_K(s)| is not bounded by rho_K(s) off the real axis.
  L_C(R, x_c)  the Cauchy bound of the remainder from s^8 on [0, x_c], with the true
               norm, over the true remainder.
The true norm is F4(R) when every Taylor coefficient is positive: true through s^13,
assumed beyond. F4 at s = 2.5 ... 3.8 comes from the unexpanded one-loop amplitude
(density_full, two rule levels), stored in output/data/t5_one_loop_density.json.

The projection to a^5 is [HEURISTIC]. C_4 ... C_7 of the 1PI density are exact; the
ratios k_p = C_p/c_p follow k_p = A + B sqrt(p) through p = 7 (the slopes in sqrt(p)
are 6.414, 6.404 and 6.406). Two models extend them: the sqrt law, and k_p = k_7. The
one-loop c_p are exact through s^13 (products of amplitude orders up to 22); beyond,
c_(p+1)/c_p = (1 - kappa/p)/4, with kappa fitted to the unexpanded density.

For each (R, x_c), with the estimated norm M_R^est and the multiplier of thr at u_-:
  B_ideal = M_R^est * multiplier      a Cauchy bound with the exact norm (no majorant loss);
  allowed = (margin/2) / B_ideal      the loss a rigorous majorant of M_R may afford;
  zone of L * B_ideal for L = 1, L_maj with Taylor terms, L_maj pure:
      green <= margin/2,   red >= 10 margin,   grey in between.
The region x_c < x < 2 lies outside the disc; its estimated a^5 remainder from s^8 is
reported next to each x_c, because route O3 alone leaves it open (route O3' covers it).

Run from the repository root:
    python reproducibility/t5_cauchy_scan.py              # uses the stored densities
    python reproducibility/t5_cauchy_scan.py --recompute  # about 25 min on six processes (17 min per fine point)
Writes output/data/t5_cauchy_scan.json.
"""

import argparse
import json
import math
import time
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from flint import arb, ctx
from scipy.integrate import quad

import audit_threshold_remainder as thr
import three_photon_amplitude as tpa
from audit_s7_coefficient import C6_1PI, C7_1PI
from audit_spectral_sign_witness import C0

ROOT_DIR = Path(__file__).resolve().parent.parent
WINDOW = ROOT_DIR / "output" / "data" / "e4_budget_window.json"
DENSITY = ROOT_DIR / "output" / "data" / "t5_one_loop_density.json"
OUTPUT = ROOT_DIR / "output" / "data" / "t5_cauchy_scan.json"

C_1PI = {4: C0*Fraction(1555, 153), 5: thr.C5_1PI, 6: C6_1PI, 7: C7_1PI}
DENSITY_POINTS = (2.5, 3.0, 3.3, 3.6, 3.8)
RULES = ((8, 6), (11, 8))
RADII = (2.0, 2.4, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8)
CUTOFFS = (1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.75, 1.8, 1.85, 1.9)
LAST = 20000                                   # highest power kept in the series models


# --------------------------------------------------------------------------------------
# One-loop data
# --------------------------------------------------------------------------------------

def one_loop_exact():
    """c_p of s^p, p = 4 ... 13, from the anti-diagonals of the products table."""
    matrix, order = tpa.products_matrix()
    coefficients = {}
    for a in range(4, order + 1, 2):
        for b in range(4, order + 1, 2):
            if 2*((a + b)//2) - 4 <= order:
                coefficients[(a + b)//2] = coefficients.get((a + b)//2, 0.0) + matrix[a, b]
    return dict(sorted(coefficients.items())), matrix, order


def _density_job(args):
    s, feyn, dal = args
    start = time.time()
    return dict(s=s, feyn=feyn, dal=dal, value=tpa.density_full(s, feyn, dal),
                seconds=round(time.time() - start, 1))


def recompute_densities(processes=6):
    tasks = [(s, f, d) for s in DENSITY_POINTS for f, d in RULES]
    with Pool(processes) as pool:
        rows = sorted(pool.map(_density_job, tasks), key=lambda r: (r["s"], r["feyn"]))
    DENSITY.write_text(json.dumps(dict(
        note="rho/(alpha/pi)^4 of the unexpanded one-loop amplitude, three_photon_amplitude.density_full",
        rules=RULES, rows=rows), indent=1) + "\n", encoding="utf-8")
    return rows


def true_one_loop(rows):
    """F4(s) from the finer rule, with the change from the coarser one as its uncertainty."""
    out = {}
    for s in DENSITY_POINTS:
        values = {(r["feyn"], r["dal"]): r["value"] for r in rows if r["s"] == s}
        fine, coarse = values[RULES[-1]], values[RULES[0]]
        out[s] = (fine, abs(fine - coarse))
    return out


def one_loop_series(exact, kappa):
    """log c_p for p = 4 ... LAST: exact through 13, then c_(p+1)/c_p = (1 - kappa/p)/4."""
    logc = np.full(LAST + 1, -np.inf)
    for p, v in exact.items():
        logc[p] = math.log(v)
    last = max(exact)
    steps = np.log1p(-kappa/np.arange(last, LAST)) - math.log(4)
    logc[last + 1:] = logc[last] + np.cumsum(steps)
    return logc


POWERS = np.arange(LAST + 1)


def series_value(logc, s, start=4):
    """sum_(p >= start) c_p s^p, summed in log space."""
    return float(np.sum(np.exp(logc[start:] + POWERS[start:]*math.log(s))))


def fit_kappa(exact, truth):
    """Least squares in log F4 over the unexpanded densities, by golden-section search."""
    def loss(kappa):
        c = one_loop_series(exact, kappa)
        return sum(math.log(series_value(c, s)/v)**2 for s, (v, _) in truth.items())
    lo, hi = 0.0, 3.0
    for _ in range(60):
        a, b = lo + (hi - lo)*0.382, lo + (hi - lo)*0.618
        lo, hi = (lo, b) if loss(a) < loss(b) else (a, hi)
    kappa = (lo + hi)/2
    c = one_loop_series(exact, kappa)
    residuals = {s: series_value(c, s)/v - 1 for s, (v, _) in truth.items()}
    return kappa, residuals


# --------------------------------------------------------------------------------------
# a^5 projection [HEURISTIC]
# --------------------------------------------------------------------------------------

def k_ratios():
    exact = {p: float(C_1PI[p]/Fraction(*_c(p))) for p in C_1PI}
    slopes = [(exact[p] - exact[p - 1])/(math.sqrt(p) - math.sqrt(p - 1)) for p in (5, 6, 7)]
    b = slopes[-1]
    a = exact[7] - b*math.sqrt(7)
    return exact, slopes, (a, b)


def _c(p):
    """Exact one-loop c_p for p = 4 ... 7 as (numerator, denominator)."""
    return {4: (17, 11664000), 5: (67, 97977600), 6: (128941, 576108288000),
            7: (14929, 234710784000)}[p]


def a5_series(logc, model):
    """log C_p of the a^5 1PI density: exact through s^7, then k_p c_p."""
    exact, _, (a, b) = k_ratios()
    p = np.arange(LAST + 1, dtype=float)
    if model == "sqrt":
        k = a + b*np.sqrt(np.maximum(p, 1))
    elif model == "constant":
        k = np.full(LAST + 1, exact[7])
    else:
        raise ValueError(model)
    logC = np.log(np.maximum(k, 1e-300)) + logc
    logC[:4] = -np.inf
    for q, v in C_1PI.items():
        logC[q] = math.log(v)
    return logC


# --------------------------------------------------------------------------------------
# Integrals of the remainder from s^8 against 2x (2 - x) e^(-u x)
# --------------------------------------------------------------------------------------

def remainder_integral(c, u, lower, upper):
    """Integral over [lower, upper] of 2x (2-x) e^(-ux) sum_(p>=8) c_p x^(2p)."""
    def integrand(x):
        return 2*x*(2 - x)*math.exp(-u*x)*series_value(c, x*x, start=8)
    value, error = quad(integrand, lower, upper, limit=400, epsrel=1e-9, epsabs=0)
    return value


# --------------------------------------------------------------------------------------
# Majorant losses at one loop
# --------------------------------------------------------------------------------------

def circle_bounds(R, matrix, order):
    """Rigorous circle bounds of |F4| from the amplitude envelope (see the docstring)."""
    rho_abs = sum(abs(matrix[a, b])*R**((a + b)/2)
                  for a in range(order + 1) for b in range(order + 1) if matrix[a, b])
    eps = tpa.amplitude_envelope(R, order)**2/384
    amplitude = sum(math.sqrt(matrix[a, a])*R**(a/2) for a in range(4, order + 1, 2))**2
    with_taylor = rho_abs + 2*math.sqrt(amplitude*eps) + eps
    pure = tpa.amplitude_envelope(R, 3)**2/384
    return pure, with_taylor


def zone(bound, margin):
    if bound <= margin/2:
        return "green"
    return "red" if bound >= 10*margin else "grey"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--recompute", action="store_true", help="recompute the unexpanded one-loop densities")
    options = parser.parse_args()

    window = json.loads(WINDOW.read_text(encoding="utf-8"))["thesis"]
    u, margin = float(window["u_minus"]), float(window["margin"])
    rows = recompute_densities() if options.recompute else json.loads(DENSITY.read_text(encoding="utf-8"))["rows"]
    truth = true_one_loop(rows)
    exact, matrix, order = one_loop_exact()
    kappa, residuals = fit_kappa(exact, truth)
    c = one_loop_series(exact, kappa)
    k_exact, slopes, (k_a, k_b) = k_ratios()
    print(f"one-loop c_p exact for p = {min(exact)} ... {max(exact)}; tail kappa = {kappa:.4f}")
    for s, (v, err) in truth.items():
        print(f"  F4({s}) = {v:.8e} +- {err:.1e} (rules); model/true - 1 = {residuals[s]:+.2e}")
    print("k_p = C_p/c_p:", {p: round(v, 6) for p, v in k_exact.items()},
          "slopes in sqrt(p):", [round(x, 4) for x in slopes], f"law {k_a:.4f} + {k_b:.4f} sqrt(p)")

    ctx.prec = 1536
    alpha = thr.ball(thr.ALPHA)
    a = float(thr.ALPHA)/math.pi
    ul = arb(window["u_minus"])

    def f4(R):
        return truth[R][0] if R in truth else series_value(c, R)

    one_loop = {}
    for R in RADII:
        pure, with_taylor = circle_bounds(R, matrix, order)
        norm = f4(R)
        one_loop[R] = dict(F4=norm, F4_source="unexpanded" if R in truth else "series model",
                           pure_majorant=pure, envelope_with_taylor=with_taylor,
                           L_maj_pure=pure/norm, L_maj_taylor=with_taylor/norm)
        print(f"R={R}: F4={norm:.5e} ({one_loop[R]['F4_source']}); L_maj pure {pure/norm:.3e}, "
              f"with lambda^22 terms {with_taylor/norm:.3e}")

    models = {m: a5_series(c, m) for m in ("sqrt", "constant")}
    high = {}
    for xc in CUTOFFS:
        high[xc] = {m: a**5*remainder_integral(C, u, xc, 2.0) for m, C in models.items()}
    total = {m: a**5*remainder_integral(C, u, 0.0, 2.0) for m, C in models.items()}
    print("estimated a^5 1PI remainder from s^8 on [0, 2] at u_-:",
          {m: f"{v:.3e}" for m, v in total.items()}, f"(margin {margin:.1e})")

    true_low = {xc: a**4*remainder_integral(c, u, 0.0, xc) for xc in CUTOFFS}
    grid = []
    for R in RADII:
        norm_est = {m: series_value(C, R) for m, C in models.items()}
        for xc in CUTOFFS:
            if xc*xc >= 0.97*R:
                continue
            multiplier5 = thr.low_energy_multiplier(ul, alpha, arb(str(R)), arb(str(xc)), order=8)
            m5 = float(multiplier5.upper())
            # One loop: Cauchy bound a^4 F4(R) (m5/a^5) over the true a^4 remainder on [0, x_c].
            entry = dict(R=R, x_c=xc, multiplier_a5=m5,
                         one_loop_L_C=one_loop[R]["F4"]*(m5/a)/true_low[xc],
                         high_region_estimate=high[xc])
            for m in models:
                ideal = norm_est[m]*m5
                entry[m] = dict(M_R_estimate=norm_est[m], B_ideal=ideal, allowed_loss=margin/2/ideal,
                                zone_exact_norm=zone(ideal, margin),
                                zone_envelope_with_taylor=zone(ideal*one_loop[R]["L_maj_taylor"], margin),
                                zone_pure_majorant=zone(ideal*one_loop[R]["L_maj_pure"], margin),
                                high_region_vs_half_margin=high[xc][m]/(margin/2))
            grid.append(entry)

    print("\n R    x_c   M_R^est(sqrt)  B_ideal     allowed L   L_C(1 loop)  zones (exact / env+Taylor / pure)   high [x_c,2]")
    for e in grid:
        s = e["sqrt"]
        print(f"{e['R']:4.1f} {e['x_c']:5.2f}  {s['M_R_estimate']:.4e}   {s['B_ideal']:.3e}  {s['allowed_loss']:.3e}  "
              f"{e['one_loop_L_C']:.3e}    {s['zone_exact_norm']:5s} / {s['zone_envelope_with_taylor']:5s} / "
              f"{s['zone_pure_majorant']:5s}    {e['high_region_estimate']['sqrt']:.2e}")

    record = dict(
        status="design experiment, not a bound; projections to a^5 are [HEURISTIC]",
        window=dict(u_minus=window["u_minus"], margin=window["margin"]),
        one_loop=dict(exact_coefficients={str(p): v for p, v in exact.items()}, tail_kappa=kappa,
                      model_residuals={str(s): r for s, r in residuals.items()},
                      unexpanded={str(s): dict(value=v, rule_change=e) for s, (v, e) in truth.items()},
                      circle={str(R): v for R, v in one_loop.items()}),
        k_ratios=dict(exact={str(p): v for p, v in k_exact.items()}, sqrt_slopes=slopes, law=[k_a, k_b]),
        remainder_from_s8_on_0_2=total,
        high_region={str(x): v for x, v in high.items()},
        grid=grid,
    )
    OUTPUT.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print("wrote", OUTPUT.relative_to(ROOT_DIR))


if __name__ == "__main__":
    main()
