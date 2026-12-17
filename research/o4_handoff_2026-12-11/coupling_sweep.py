"""Numerical weak-coupling sweep of the partial static budget.

Precompute spectra at physical coupling, then rescale the separate powers
of alpha. The s^8 column is a sensitivity study and is not part of P7.
"""
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"reproducibility"))
import audit_dalitz_and_charge as charge
import audit_reducible_pair_order3 as reducible
import e4_budget_window as window
import three_photon_amplitude as box
from audit_threshold_remainder import TAYLOR_1PI

ALPHA = 1/float(charge.ALPHA_DENOMINATOR)
DATA = ROOT/"output/data"


def rule(cuts, order):
    t, w = np.polynomial.legendre.leggauss(order)
    parts = [(a+(b-a)*(1+t)/2, (b-a)*w/2) for a, b in zip(cuts, cuts[1:])]
    return tuple(np.concatenate(blocks) for blocks in zip(*parts))


def pair_spectrum(order):
    # x = 2 + z^2 resolves the pair threshold. x <= 12, as for reducible O(a^3).
    z, w = rule([0, .08, .2, .45, .8, 1.4, math.sqrt(10)], order)
    x = 2+z*z
    a = mp.mpf(ALPHA)/mp.pi
    v = [mp.mpf(t)*mp.sqrt(4+mp.mpf(t)**2)/(2+mp.mpf(t)**2) for t in z]
    pi1 = [reducible.one_loop_pi(t, a) for t in v]
    one = np.array([float(p.imag/mp.pi) for p in pi1])
    two = np.array([float(box.kallen_sabry_density(t*t, ALPHA)) for t in x])
    two -= 2*np.array([float(p.real) for p in pi1])*one
    three = np.array([float(reducible.mixed_density(t, a)) for t in v])
    return x, np.array([one, two, three])*(2*x*z*z*2*z*w)


def photon_spectrum(order, c8):
    x, w = rule(np.linspace(0, 2, 9), order)
    a = ALPHA/math.pi
    matrix, degree = box.products_matrix()
    powers = x[:, None]**np.arange(degree+1)
    trunc = np.sum((powers@matrix)*powers, axis=1)
    series6 = x**8*np.polynomial.polynomial.polyval(x*x, box.SERIES)
    # Same clipped lower envelope as profile_interval, integrated at fixed nodes.
    remainder = np.array([min(charge.amplitude_l2(t, 1024),
                              box.amplitude_envelope(t*t, degree)/math.sqrt(2)) for t in x])
    eps = remainder**2/192
    err = 2*np.sqrt(np.maximum(trunc, 0)*eps)+eps
    centre = (trunc+err+np.maximum(trunc-err, 0))/2
    pi1 = np.array([float(charge_pi(t, a)) for t in x])
    p7 = sum(float(c)*x**(2*n) for n, c in enumerate(TAYLOR_1PI, 4))
    return x, np.array([a**4*centre, a**5*p7-2*pi1*a**4*series6,
                        a**5*c8*x**16, a**4*series6])*(w*2*x*(x-2))


def charge_pi(x, a):
    s = mp.mpf(x)**2
    v = mp.sqrt(4/s-1)
    return a/3*(mp.mpf(5)/3+4/s-2*(1+2/s)*v*mp.atan(1/v))


def sweep(order, pair3, c8):
    xp, pair = pair_spectrum(order)
    xg, photon = photon_spectrum(order, c8)
    result = []
    for divisor in (1, 4, 16, 64, 256, 1024, 4096):
        z = 1/divisor
        def diagnostic(u, level):
            p1, p2, p3 = pair@np.exp(-u*xp)
            g4, g5, g8, g6model = photon@np.exp(-u*xg)
            if level == 1:
                return z*p1 + z**4*g6model
            return (z*p1 + z**2*p2 + z**3*(p3+pair3(u)[1]) + z**4*g4
                    + z**5*(g5 + (g8 if level == 8 else 0)))
        roots = [brentq(diagnostic, 18., 40., args=(level,), xtol=1e-12) for level in (1, 7, 8)]
        log = math.log(divisor/ALPHA)
        result.append(dict(divisor=divisor, one_loop=roots[0], through_C7=roots[1],
                           including_C8=roots[2], shift_C8=roots[2]-roots[1],
                           asymptotic_offset=roots[1]-1.5*log-3.75*math.log(log)))
        if divisor == 1:
            anchor = json.loads(window.OUTPUT.read_bytes())["ends"]
            for side, entry in anchor.items():
                midpoint = (float(entry["low"])+float(entry["high"]))/2
                result[0]["delta_"+side] = diagnostic(float(entry["u"]), 7)-midpoint
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exact", action="store_true", help="Use the rational C8 in the floating-point sweep")
    args = parser.parse_args()
    mp.mp.dps = 35
    if args.exact:
        source = "o4_c8_exact.json"
        c8 = float(Fraction(json.loads((DATA/source).read_bytes())["C8"]))
    else:
        source = "o4_c8_18_8_12_8_fft32_r0.8.json"
        c8 = json.loads((DATA/source).read_bytes())["C4_to_C8"][-1]
    pair3 = window.load_pair3(window.SUPPLEMENT)
    coarse, fine = [sweep(order, pair3, c8) for order in (24, 48)]
    diff = max(abs(r[k]-s[k]) for r, s in zip(coarse, fine)
               for k in ("one_loop", "through_C7", "including_C8"))
    print("maximum root change", diff)
    for r in fine:
        print(r)
    assert diff < 1.e-7
    assert max(abs(fine[0]["delta_"+s]) for s in ("u_minus", "u_plus")) < 2.e-31
    assert abs(fine[0]["through_C7"]-20.63251671) < 1.e-7
    record = dict(status="NUMERICAL EVIDENCE", C8_source=source, orders=[24, 48],
                  max_change=diff, rows=fine)
    suffix = "_exact_c8" if args.exact else ""
    (DATA/f"o4_coupling_sweep{suffix}.json").write_text(json.dumps(record, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
