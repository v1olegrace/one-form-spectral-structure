"""Bound the leading subthreshold three-photon box and test charge projection."""

import argparse
import math
import re
import tarfile
from functools import lru_cache

import mpmath as mp
import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import brentq

from audit_static_slope_budget import ROOT, wk_laplace_moment
from three_photon_amplitude import (
    SERIES, T4_BOUND, amplitude_envelope, products_matrix, profile_moments,
)

K = 22
ALPHA_DENOMINATOR = "137.035999084"
# At unit invariant mass each difference of shifts is a subset of the photons.
# Its slash norm is at most E + |p| <= E + (1 - E) = 1.
N0_BOUND = tuple(4 * math.comb(4, j) for j in range(5))
N2_BOUND = tuple(6 * 4 * 4 * math.comb(2, j) for j in range(3))


def dalitz_factor(n):
    return math.sqrt(4 + 8 * math.log(n + 1))


@lru_cache
def moment_coefficients(count):
    """Entries are 4**n * (n!)**2 * dalitz_factor(n) / (2*n+3)!."""
    moment = 1 / 6
    values = [0.0]  # the tails use n >= 1
    for n in range(1, count + 1):
        moment *= 4 * n**2 / ((2 * n + 2) * (2 * n + 3))
        values.append(moment * dalitz_factor(n))
    return np.array(values)


def amplitude_l2(x, count):
    """One polarization bound for x=sqrt(s) in [0, 2]."""
    q = (x / 2)**2
    n = np.arange(1, count + 1)
    terms = moment_coefficients(count)[1:] * q**n
    omitted = dalitz_factor(count) * q**(count + 1) / 4
    inverse_square = np.cumsum((terms * (n + 1))[::-1])[::-1]
    inverse = np.cumsum(terms[::-1])[::-1]
    log = np.cumsum((terms / n)[::-1])[::-1]
    inverse_square += omitted * (1 + 1 / count) / (0.25 * count**0.5)
    inverse += omitted / (1.25 * count**1.5)
    log += omitted / (2.25 * count**2.5)
    bound = sum(c * x**j * inverse_square[(K - j) // 2]
                for j, c in enumerate(N0_BOUND))
    bound += sum(c * x**j * inverse[(K - j) // 2] / 2
                 for j, c in enumerate(N2_BOUND))
    bound += T4_BOUND * log[K // 2] / 4
    return 6 * bound


def profile_interval(u, alpha, count):
    """Signed change in (phi, d), relative to the six-term one-loop density."""
    matrix, order = products_matrix()
    assert order == K
    coefficients = np.zeros(2 * K + 1)
    for (a, b), weight in np.ndenumerate(matrix):
        coefficients[a + b] += weight
    series6 = np.array([float(c) for c in SERIES])
    prefactor = (alpha / math.pi)**4

    def integrand(x):
        l2 = amplitude_l2(x, count)
        if 0 < x < 2:
            l2 = min(l2, amplitude_envelope(x*x, K) / math.sqrt(2))
        eps = l2**2 / 192
        truncated = np.polynomial.polynomial.polyval(x, coefficients)
        reference = x**8 * np.polynomial.polynomial.polyval(x*x, series6)
        error = 2 * math.sqrt(max(truncated, 0) * eps) + eps
        low_phi = max(0, truncated - error) - reference
        high_phi = truncated + error - reference
        return 2 * x * math.exp(-u*x) * np.array(
            [low_phi, high_phi, (x - 2)*high_phi, (x - 2)*low_phi],
        )

    result, quad_error = quad_vec(
        integrand, 0, 2, epsabs=1e-21, epsrel=2e-9,
        points=[.25, .5, .75, 1, 1.25, 1.5, 1.75],
    )
    return result * prefactor, quad_error * prefactor


def tail_moment_limits(u, phi_margin, d_margin):
    """Bounds use M=integral_{x>=2} x^-4 dnu(x), with a nonnegative remainder."""
    # x**4 exp(-u*x) decreases on [2, infinity) for u > 2.
    phi_gain = 16 * math.exp(-2*u)
    # Maximize (x-2)*x**4*exp(-u*x) by solving 1/(x-2)+4/x=u.
    b = 2*u - 5
    y = 4 / (b + math.sqrt(b*b + 8*u))
    d_gain = y * (2+y)**4 * math.exp(-u*(2+y))
    return phi_gain, d_gain, phi_margin / phi_gain, d_margin / d_gain


def reducible_pair(u, alpha):
    """Part of the paper's dressed kernel from -2 Re(Pi_1) rho_1."""
    def integrand(delta):
        x = 2 + delta
        s = x*x
        v = math.sqrt(delta * (x + 2)) / x
        real = alpha/(3*math.pi) * (
            5/3 + 4/s - (1+2/s)*v*2*math.log(x*(1+v)/2)
        )
        rho = alpha/(3*math.pi) * (1+2/s)*v
        return -4*x*math.exp(-u*delta)*real*rho*np.array([1, delta])

    moments, _ = quad_vec(integrand, 0, math.inf, epsabs=1e-16, epsrel=1e-9)
    return math.exp(-2*u) * moments


def photon_s5_radiative_sensitivity(u, alpha):
    """Change per unit k1 multiplying the s**5 density by 1+k1*alpha/pi."""
    weight = 2 * (alpha/mp.pi)**5 * mp.mpf(SERIES[1])
    phi = weight * mp.gammainc(12, 0, 2*u) / u**12
    d = weight * mp.gammainc(13, 0, 2*u) / u**13 - 2*phi
    return phi, d


def charge_projection(phi, d, wk_phi, wk_d, phi_budget, d_budget):
    """Paired raw synthetic samples. Arbitrary Z**4, Z**6 and even drift."""
    weights = (mp.mpf(64)/45, -mp.mpf(4)/9, mp.mpf(1)/45)
    assert abs(sum(weights) - 1) < mp.eps
    for j in (2, 4):
        assert abs(sum(w * k**j for k, w in zip((1, 2, 4), weights))) < 16*mp.eps

    def project(linear, wk, b, c, z, as_float=False):
        def raw(charge):
            return charge * (linear + wk*charge**2 + b*charge**4 + c*charge**6) + mp.mpf("1e-17")
        estimate = 0
        for w, k in zip(weights, (1, 2, 4)):
            charge = k*z
            positive, negative = raw(charge), raw(-charge)
            if as_float:
                positive, negative, charge, w = map(float, (positive, negative, charge, w))
            estimate += w * (positive - negative) / (2*charge)
        return estimate

    for z in map(mp.mpf, ("0.00003", "0.001", "0.01", "0.05")):
        gain = mp.sqrt(sum((w/(k*z))**2/2 for k, w in zip((1, 2, 4), weights)))
        print("charge", mp.nstr(z, 8), "raw_gain", mp.nstr(gain, 8),
              "sigma_raw_phi", mp.nstr(phi_budget/gain, 8),
              "sigma_raw_d", mp.nstr(d_budget/gain, 8))
        for name, linear, wk in (("phi", phi, wk_phi), ("d", d, wk_d)):
            b, c = wk/10, -wk/100
            bias = 64*c*z**6
            control = project(linear, wk, b, mp.mpf(0), z) - linear
            residual = project(linear, wk, b, c, z) - linear - bias
            float_error = mp.mpf(project(linear, wk, b, c, z, as_float=True)) - linear - bias
            assert abs(control) < mp.mpf("1e-59")
            assert abs(residual) < mp.mpf("1e-59")
            print(name, "wk-only residual", mp.nstr(control, 8),
                  "Z6 bias", mp.nstr(bias, 8), "mp residual", mp.nstr(residual, 8),
                  "float64 residual", mp.nstr(float_error, 8))

    z = 0.01
    row = np.repeat(np.array([float(w)/(2*k*z) for k, w in zip((1, 2, 4), weights)]), 2)
    row[1::2] *= -1
    common = np.ones(6)
    odd = np.tile([1, -1], 3)
    covariance = np.eye(6) + 9*np.outer(common, common) + np.outer(odd, odd)
    rng = np.random.default_rng(20261203)
    samples = rng.multivariate_normal(np.zeros(6), covariance, size=100_000)
    predicted = math.sqrt(row @ covariance @ row)
    observed = (samples @ row).std(ddof=1)
    diagonal_only = math.sqrt((row**2) @ covariance.diagonal())
    assert abs(observed/predicted - 1) < 0.01
    print("correlated_fixture_gain predicted observed diagonal_only",
          *(f"{v:.8g}" for v in (predicted, observed, diagonal_only)))


def weak_coupling_scan(alpha_physical):
    """Compare the leading balance to the Uehling + six-term one-loop family."""
    c_pair = 3 / (2 * math.sqrt(math.pi))
    c_photon = 4 * (17 / 11664000) * math.factorial(9) / math.pi**4
    intercept = math.log(c_pair / c_photon)
    with mp.workdps(26):
        for divisor in (1, 16, 256, 4096):
            alpha = alpha_physical / divisor
            logarithm = -math.log(float(alpha))

            def balance(u):
                return 2*u - 7.5*math.log(u) - 3*logarithm - intercept

            def diagnostic(u):
                m0, m1 = (sum(profile_moments(u, alpha, k, pair_loops=1)) for k in (0, 1))
                return float(m1 - 2*m0)

            def equal_profiles(u):
                pair, photon = profile_moments(u, alpha, 0, pair_loops=1)
                return float(pair - photon)

            leading = brentq(balance, 10, 100)
            model = brentq(diagnostic, leading - 1, leading + 1, xtol=2e-8)
            print("alpha_divisor model_root leading_balance residual",
                  divisor, *(f"{v:.8f}" for v in (model, leading, model-leading)))
            equal = brentq(equal_profiles, model, model + 5, xtol=2e-8)
            print("equal_profiles model_gap leading_gap",
                  *(f"{v:.8f}" for v in (equal, equal-model, math.log(4*model/3)/2)))


def three_loop_pair(supplement, radius, alpha):
    """Integrate the supplement's on-shell two-particle threshold expansion."""
    import sympy as sp
    from sympy.parsing.mathematica import parse_mathematica

    with tarfile.open(supplement) as archive:
        member = archive.extractfile("Data/pol3loop-onshell-Thr-extra.res")
        lines = member.read().decode("ascii").split("\n", 1)[1]
    # The middle term is the four-particle cut, supported at x >= 4.
    low, marker, last = lines.partition("theta[-16 + s]")
    first, middle, _ = low.partition("+ \n (((")
    if not (marker and middle and last.strip().startswith("+")):
        raise ValueError("Unexpected structure in the published threshold file")
    symbolic = (first + last).replace("\\\n", "").replace(r"\[Beta]", "vel")
    symbolic = re.sub(r"\bN\b", "1", symbolic).replace("Log[vel]", "lnvel")
    tokens = set(re.findall(r"[A-Za-z]+", symbolic))
    if tokens != {"vel", "lnvel", "Pi", "Log", "Zeta"}:
        raise ValueError(f"Unexpected threshold symbols: {tokens}")
    beta, lb = sp.symbols("vel lnvel")
    parsed = parse_mathematica(symbolic).subs(sp.Function("Zeta")(3), sp.zeta(3))
    expr = sp.expand(beta * parsed)
    polynomial = sp.Poly(expr, beta, lb)
    coefficients = {order: float(value.evalf(19)) for order, value in polynomial.terms()}
    assert math.isclose(coefficients[(0, 0)], 8*math.pi**5/3, rel_tol=1e-14)
    assert math.isclose(coefficients[(1, 0)], -64*math.pi**3, rel_tol=1e-14)
    norm = (alpha/(4*math.pi))**3 / math.pi

    def moments(u, cutoff, max_degree):
        series = np.zeros((max_degree + 2, 1 + max(j for _, j in coefficients)))
        for (power, log_power), value in coefficients.items():
            if power <= max_degree + 1:
                series[power, log_power] = value

        def integrand(beta):
            delta = 2*beta**2 / (math.sqrt(1-beta**2)*(1+math.sqrt(1-beta**2)))
            beta_rho = np.polynomial.polynomial.polyval2d(beta, math.log(beta), series)
            # ds/dbeta = 8*beta/(1-beta**2)**2 cancels the explicit pole.
            weight = math.exp(-u*delta) * 8/(1-beta**2)**2
            return weight * beta_rho * np.array([1, delta])

        end = math.sqrt(1 - 4/cutoff**2)
        value, _ = quad_vec(integrand, 0, end, epsabs=1e-10, epsrel=1e-9)
        return math.exp(-2*u) * norm * value

    for cutoff, degree in ((3.9, 12), (3.9, 30), (3.9, 64), (3.0, 64), (3.5, 64), (3.9, 120)):
        print("onishchenko_cutoff beta_degree phi d", cutoff, degree,
              *(f"{v:.10e}" for v in moments(radius, cutoff, degree)))
    return lambda u: moments(u, 3.9, 120)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--three-loop-supplement", help="Onishchenko's published results.tar.gz")
    options = parser.parse_args()
    u = float(ROOT)
    mp.mp.dps = 56
    alpha = 1 / mp.mpf(ALPHA_DENOMINATOR)
    pair3 = (three_loop_pair(options.three_loop_supplement, u, float(alpha))
             if options.three_loop_supplement else None)
    base = [profile_moments(ROOT, alpha, k, three_photon_loops=2) for k in range(3)]
    phi = sum(base[0])
    d = sum(base[1]) - 2*phi
    derivative = 2*sum(base[1]) - sum(base[2])
    phi_margin = abs(base[0][1]) / 10
    d_margin = abs(derivative) / 100
    i2, i3 = (mp.mpf(wk_laplace_moment(u, k, 0.40)) for k in (2, 3))
    wk_phi = -4 * alpha**3 / mp.pi * i2
    wk_d = 8 * alpha**3 / mp.pi * (i2 - i3)
    print("model_phi", mp.nstr(phi, 12), "model_d", mp.nstr(d, 12),
          "model_d_derivative", mp.nstr(derivative, 12))
    print("phi_margin", mp.nstr(phi_margin, 12), "d_margin", mp.nstr(d_margin, 12))
    for count in (256, 1024):
        print("count", count, "L2_at_x2", f"{amplitude_l2(2, count):.10g}")
        limits, quad_error = profile_interval(u, float(alpha), count)
        print("phi_low phi_high d_low d_high", *(f"{v:.10e}" for v in limits),
              "quad_estimate", f"{quad_error:.3g}")
    print("positive_tail_phi_gain d_gain M_for_phi M_for_d",
          *(f"{v:.10e}" for v in tail_moment_limits(u, float(phi_margin), float(d_margin))))
    u_mp = mp.mpf(ROOT)
    coulomb_phi = mp.exp(-2*u_mp) * mp.pi * alpha**3 * mp.sqrt(mp.pi) / (6*mp.sqrt(u_mp))
    coulomb_d = coulomb_phi / (2*u_mp)
    print("leading_nonrelativistic_alpha3_coulomb_phi", mp.nstr(coulomb_phi, 12),
          "d", mp.nstr(coulomb_d, 12))
    print("reducible_dressed_pair_phi d", *(f"{v:.10e}" for v in reducible_pair(u, float(alpha))))
    print("unit_s5_radiative_coefficient_phi d",
          *(mp.nstr(v, 12) for v in photon_s5_radiative_sensitivity(u_mp, alpha)))
    with mp.workdps(32):
        for radius in (mp.mpf(ROOT) - mp.mpf(".01"), mp.mpf(ROOT) + mp.mpf(".01")):
            m0, m1 = (sum(profile_moments(radius, alpha, k, three_photon_loops=2))
                      for k in (0, 1))
            d_base = float(m1 - 2*m0)
            correction, _ = profile_interval(float(radius), float(alpha), 1024)
            print("radius d_with_subthreshold_box_low d_with_subthreshold_box_high",
                  mp.nstr(radius, 12),
                  *(f"{d_base + v:.10e}" for v in correction[2:]))
            dressed_d = d_base + reducible_pair(float(radius), float(alpha))[1]
            print("radius d_with_box_and_reducible_low d_with_box_and_reducible_high",
                  mp.nstr(radius, 12),
                  *(f"{dressed_d + v:.10e}" for v in correction[2:]))
            if pair3 is not None:
                updated = dressed_d + pair3(float(radius))[1]
                print("radius d_with_box_reducible_and_pair3_low high",
                      mp.nstr(radius, 12), *(f"{updated + v:.10e}" for v in correction[2:]))
    charge_projection(phi, d, wk_phi, wk_d, phi_margin, d_margin)
    weak_coupling_scan(alpha)


if __name__ == "__main__":
    main()
