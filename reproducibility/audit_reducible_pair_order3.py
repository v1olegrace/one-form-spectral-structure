"""Audit the order-alpha^3 reducible contribution to the massive static kernel.

The convention is that of Appendix A in paper/appendix.tex:
Pi = Pi_R with Pi_R(0) = 0 and Im Pi_R on the upper rim positive
at one loop. The static continuum uses rho_Pi / |1+Pi_R|**2.
The irreducible inputs are equations (27), (52)-(55) of Laporta and
Jentschura, Phys. Rev. D 109, 096020 (2024), arXiv:2403.07127.

Runs the imaginary-part check, integrates to x = 7 and x = 12,
and gives an analytic tail bound beyond x = 12. The quadrature
comparison is numerical and does not provide interval certification.
"""

import argparse

import mpmath as mp

from audit_static_slope_budget import ROOT
from three_photon_amplitude import kallen_sabry_density


def one_loop_pi(v, a):
    """Return the timelike Pi at one loop, with a = alpha/pi and v in (0, 1)."""
    log_ratio = mp.log((1-v) / (1+v)) + mp.j*mp.pi
    return a/9 * (8 - 3*v**2) + a*v/6 * (3-v**2) * log_ratio


def two_loop_pi(v, a):
    """Equation (52), upper edge of the timelike cut."""
    w = (v-1) / (v+1)
    log_ratio = mp.log(-w) + mp.j*mp.pi
    phi1 = -mp.log1p(-w) - 2*mp.log1p(w)
    phi2 = mp.polylog(2, w) + 2*mp.polylog(2, -w)
    phi3 = mp.polylog(3, w) + 2*mp.polylog(3, -w)
    quartic = (v**4 - 2*v**2 - 3) / 12
    cubic = (3*v - v**3) / 12
    term4 = quartic * (
        phi1*log_ratio**2 - 4*phi2*log_ratio + 6*phi3 + 3*mp.zeta(3)
    )
    term3 = cubic * (4*phi1*log_ratio - 4*phi2 + 3*log_ratio**2)
    term1 = (5*v - 3*v**3) * log_ratio / 8
    term2 = (7*v**4 - 22*v**2 - 33) * log_ratio**2 / 96
    constant = -13 * (v**2-1) / 24 + mp.mpf(5) / 24
    return a**2 * (term4 + term3 + term1 + term2 + constant)


def mixed_density(v, a):
    """Coefficient of order alpha^3 from dressing rho_1+rho_2."""
    pi1 = one_loop_pi(v, a)
    pi2 = two_loop_pi(v, a)
    r1, i1 = pi1.real, pi1.imag
    rho1, rho2 = i1/mp.pi, pi2.imag/mp.pi
    return -2*r1*rho2 - 2*pi2.real*rho1 + (3*r1**2-i1**2)*rho1


def moments(u, cutoff, a):
    """Compute changes to Phi/m^2 and D/m^3 up to x = sqrt(s)/m = cutoff."""
    endpoint = cutoff-2
    cuts = [0, mp.mpf(".02"), mp.mpf(".1"), mp.mpf(".5"), 1, 2, 4]
    cuts = [z for z in cuts if z < endpoint] + [endpoint]

    def integrand(delta):
        x = delta + 2
        v = mp.sqrt(delta * (delta+4)) / x
        return 2*x * mp.exp(-u*delta) * mixed_density(v, a)

    scale = mp.exp(-2*u)
    return tuple(scale * mp.quad(lambda d: d**k * integrand(d), cuts) for k in range(2))


def tail_bounds(u, cutoff, a):
    """Bounds for x >= cutoff >= 4 from majorants on Pi_1 and Pi_2.

    For x >= 4, |w| <= 1/4, |Phi_j(w)| <= 1 and
    |log(-w) + i*pi| <= 2*x. Equations (27) and (52) then give
    |Pi_1| <= 2*a*x, |Pi_2| <= 16*a^2*x^2. Inserting these bounds
    in mixed_density gives |rho_mix| <= 152*a^3*x^3/pi.
    """
    return tuple(
        304*a**3/mp.pi * mp.gammainc(5+k, u*cutoff, mp.inf) / u**(5+k)
        for k in range(2)
    )


def check_imaginary_parts(a):
    """Compare the branch in Eq. (52) with the independent Eq. (55)."""
    error = mp.mpf(0)
    for v in map(mp.mpf, (".001", ".05", ".2", ".6", ".95")):
        rho2 = kallen_sabry_density(4/(1-v**2), a*mp.pi)
        actual = two_loop_pi(v, a).imag / mp.pi
        error = max(error, abs(actual/rho2 - 1))
        expected = a*mp.pi/6 * v*(3-v**2)
        assert abs(one_loop_pi(v, a).imag/expected - 1) < 100*mp.eps
    assert error < 100*mp.eps
    return error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alpha-inverse", default="137.035999084")
    parser.add_argument("--digits", type=int, default=35)
    options = parser.parse_args()
    if options.digits < 25:
        parser.error("--digits must be at least 25")
    with mp.workdps(options.digits):
        a = 1 / (mp.pi * mp.mpf(options.alpha_inverse))
        u0 = mp.mpf(ROOT)
        print("max_relative_disagreement_im_pi2", mp.nstr(check_imaginary_parts(a), 8))
        for u in (u0-mp.mpf(".01"), u0, u0+mp.mpf(".01")):
            previous = moments(u, 7, a)
            result = moments(u, 12, a)
            discrepancy = tuple(abs(new-old) for new, old in zip(result, previous))
            bounds = tail_bounds(u, 12, a)
            assert all(err < abs(val)*mp.mpf("1e-12")
                       for err, val in zip(discrepancy, result))
            print("u", mp.nstr(u, 11), "delta_phi_d", *map(lambda x: mp.nstr(x, 16), result))
            print("cutoff_7_to_12_difference", *map(lambda x: mp.nstr(x, 6), discrepancy))
            print("analytic_tail_beyond_12", *map(lambda x: mp.nstr(x, 6), bounds))


if __name__ == "__main__":
    main()
