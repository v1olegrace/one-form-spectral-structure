"""Stress the E4 midpoint with common spectral weights. Floating-point only.

All variables are dimensionless in electron pole-mass units. The reference is
the P7 window plus the irreducible C8 monomial. No physical tail is inferred.
"""
from fractions import Fraction
from pathlib import Path
import json
import math
import re
import sys
import tarfile

import mpmath as mp
import numpy as np
from scipy.optimize import brentq
import sympy as sp
from sympy.parsing.mathematica import parse_mathematica

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / "output/data"
sys.path.insert(0, str(ROOT / "research/o4_handoff_2026-12-11"))
import coupling_sweep as baseline
from coupling_sweep import window, reducible, box, rule

OLD_INVERSE = 137.035999084
NEW_INVERSE = 137.035999177
COMPTON_PM = 0.38615926744
ALPHA = 1/OLD_INVERSE


def massive_coefficients():
    """Use the verified two-body part only. No extrapolation beyond x=3.9."""
    window.verify_supplement(window.SUPPLEMENT)
    with tarfile.open(window.SUPPLEMENT) as tar:
        raw = tar.extractfile("Data/pol3loop-onshell-Thr-extra.res").read().decode("ascii")
    body = raw.split("\n", 1)[1]
    low, marker, high = body.partition("theta[-16 + s]")
    left, sep, middle = low.partition("+ \n (((")
    assert sep and middle and marker and high.strip().startswith("+")
    expr = (left + high).replace("\\\n", "").replace(r"\[Beta]", "velocity")
    expr = re.sub(r"\bN\b", "1", expr).replace("Log[velocity]", "logvelocity")
    v, lv = sp.symbols("velocity logvelocity")
    parsed = parse_mathematica(expr).subs(sp.Function("Zeta")(3), sp.zeta(3))
    poly = sp.Poly(sp.expand(v*parsed), v, lv)
    terms = {(i, j): float(c.evalf(24)) for (i, j), c in poly.terms()}
    assert math.isclose(terms[0, 0], 8*math.pi**5/3, rel_tol=1e-14)
    assert math.isclose(terms[1, 0], -64*math.pi**3, rel_tol=1e-14)
    return terms


def shell(y):
    return np.sinh(y)/y


def uniform_ball(y):
    small = y < .03
    result = np.empty_like(y)
    z = y[small]**2
    result[small] = 1 + z*(1/10 + z*(1/280 + z*(1/15120 + z/1330560)))
    v = y[~small]
    result[~small] = 3*(v*np.cosh(v)-np.sinh(v))/v**3
    return result


def experiment(order, terms, reference, c8):
    # x=2+t^2. Split exactly at the band, the tail and both massive cuts.
    t, w = rule([0, ALPHA, .08, .2, .45, math.sqrt(.65), math.sqrt(1.9),
                 1.8, math.sqrt(10)], order)
    x = 2+t*t
    beta = t*np.sqrt(4+t*t)/x
    a = mp.mpf(ALPHA)/mp.pi
    pi1 = [reducible.one_loop_pi(mp.mpf(v), a) for v in beta]
    p1 = np.array([float(q.imag/mp.pi) for q in pi1])
    p2 = np.array([float(box.kallen_sabry_density(4/(1-mp.mpf(v)**2), ALPHA)) for v in beta])
    p2 -= 2*np.array([float(q.real) for q in pi1])*p1
    p3 = np.array([float(reducible.mixed_density(mp.mpf(v), a)) for v in beta])
    factor = w*4*x*t**3
    mass = np.array([p1,p2,p3])*factor
    def irr(degree, cutoff):
        b = np.zeros_like(beta)
        for (i,j), value in terms.items():
            if i <= degree + 1:
                b += value*beta**i*np.log(beta)**j
        return np.where(x < cutoff, b/beta, 0.)*(ALPHA/(4*math.pi))**3/math.pi*factor
    irr3 = irr(120, 3.9)
    mass[2] += irr3
    photons, g = baseline.photon_spectrum(order, c8)
    def evaluate(u, inverse=OLD_INVERSE, radius=0., shape=shell, take=8):
        ratio = OLD_INVERSE/inverse
        pair = (ratio*mass[0]+ratio**2*mass[1]+ratio**3*mass[2])*np.exp(-u*x)
        light = (ratio**4*g[0]+ratio**5*(g[1]+(g[2] if take==8 else 0)))*np.exp(-u*photons)
        if radius:
            if radius >= u or radius < 0:
                raise ValueError("Exterior condition violated")
            pair *= shape(radius*x)
            light *= shape(radius*photons)
        return pair, light
    def d(u, **kwargs):
        return sum(float(np.sum(y)) for y in evaluate(u, **kwargs))
    def root(**kwargs):
        return brentq(lambda u:d(u, **kwargs)*1e26, 20., 21., xtol=1e-13)
    u8 = root()
    p, q = evaluate(u8)
    derivative = -float(p@x+q@photons)
    phi = float(np.sum(p/(t*t))+np.sum(q/(photons-2)))
    shell_slope = -float(p@(x*x)+q@(photons*photons))/(6*derivative)
    checks = {}
    for side, entry in reference["ends"].items():
        u = float(entry["u"])
        p, q = evaluate(u)
        midpoint = (float(entry["low"])+float(entry["high"]))/2
        band = float(np.sum(p[x<2+ALPHA**2]))
        tail = float(np.sum(p[x>=2.65]))
        ref3 = float(irr3@np.exp(-u*x))
        assert abs(ref3-float(entry["components"]["pair_three_loop"])) < 1.e-34
        checks[side] = dict(u=u, p7_reference_difference=d(u,take=7)-midpoint,
            pair=float(np.sum(p)), photons=float(np.sum(q)), signed_total=d(u),
            pair_tail_2_65_to_12=tail, pair_band_2_to_2_plus_alpha2=band,
            irr3_degree_sensitivity=float((irr(64,3.9)-irr3)@np.exp(-u*x)),
            irr3_cut_sensitivity=float((irr(120,2.65)-irr3)@np.exp(-u*x)))
    upper = checks["u_plus"]["u"]
    limits = {}
    for label, shape in [("shell",shell),("ball",uniform_ball)]:
        limit = brentq(lambda r:d(upper, radius=r,shape=shape)*1e26, .001, .5)
        limits[label] = dict(radius=limit, radius_pm=limit*COMPTON_PM,
                             shift_at_0_1=root(radius=.1,shape=shape)-u8)
    updated = root(inverse=NEW_INVERSE)
    return dict(order=order, ends=checks, root_p7=root(take=7), root_p8=u8,
                radius_pm=u8*COMPTON_PM, phi_at_root=phi, d_derivative=derivative,
                gamma_derivative=derivative/phi, shell_shift_per_radius_squared=shell_slope,
                root_shift_inverse_alpha=updated-u8,
                root_shift_one_standard_uncertainty=root(inverse=NEW_INVERSE+2.1e-8)-updated,
                probes=limits)


def main():
    mp.mp.dps = 34
    terms = massive_coefficients()
    c8 = float(Fraction(json.loads((DATA/"o4_c8_exact.json").read_bytes())["C8"]))
    ref = json.loads((DATA/"e4_budget_window.json").read_bytes())
    runs = [experiment(n, terms, ref, c8) for n in (24,48,96)]
    for item in runs:
        assert abs(item["root_p8"]-20.63251183411309)<1e-7
        assert max(abs(v["p7_reference_difference"]) for v in item["ends"].values())<2e-31
    output = dict(status="NUMERICAL EVIDENCE", inverse_alpha=OLD_INVERSE,
                  comparison_inverse_alpha=NEW_INVERSE, runs=runs)
    (HERE/"spectral_stress.json").write_text(json.dumps(output,indent=2,allow_nan=False))
    print(json.dumps(runs[-1],indent=2))
    for field in ("root_p8","shell_shift_per_radius_squared","d_derivative"):
        print(field,"successive changes", [runs[i][field]-runs[i-1][field] for i in (1,2)])


if __name__ == "__main__":
    main()
