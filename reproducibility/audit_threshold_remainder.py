"""Interval controls for the leading Coulomb sector and conditional spectral budgets."""

from fractions import Fraction
from math import comb, factorial

import sympy as sp
from flint import arb, ctx

from audit_s7_coefficient import C6_1PI, C7_1PI
from audit_spectral_sign_witness import ALPHA, C0, ball

# Ends of the window of thesis edition 0.7 (u0 = 20.63638512). The recentred
# window of 9 December 2026 is computed by e4_budget_window.py.
LOWER_RADIUS = "20.62638512"
UPPER_RADIUS = "20.64638512"

# Taylor coefficients of a^5 s^4 .. s^7 in the 1PI density. The budget applies
# the full reducible factor to the one-loop density, so the remainder it omits
# is that of F5^1PI, and the circle norm M_R refers to F5^1PI. The dressed
# coefficients are smaller (the reducible parts are negative), so a norm of the
# dressed density would not bound the omitted 1PI tail.
C5_1PI = Fraction(19716523, 2469035520000)
TAYLOR_1PI = (C0*Fraction(1555, 153), C5_1PI, C6_1PI, C7_1PI)


def coulomb_upper(u, alpha):
    """Bound the LO Coulomb continuum beyond alpha^3 and all leading poles."""
    root_pi = arb.pi().sqrt()
    continuum = arb.pi()**3*alpha**5*(-2*u).exp()/720
    continuum *= 2*root_pi/u.sqrt()+root_pi/(2*u*u.sqrt())
    poles = alpha**6*arb(5).zeta()*(-2*u+u*alpha**2/4).exp()/4
    return continuum, poles


def gamma_weight(n, u, x):
    """Integral of t**(n-1)*exp(-u*t) from zero to x, n a positive integer."""
    t = u*x
    total = term = arb(1)
    for j in range(1, n):
        term = term*t/j
        total += term
    return factorial(n-1)*(1-(-t).exp()*total)/u**n


def low_energy_multiplier(u, alpha, circle, cutoff, count=76, order=7):
    """Coefficient multiplying max_|s|=R of |rho_a5(s)|, with a^5 removed,
    when the Taylor coefficients are known through s^(order-1)."""
    ratio = cutoff**2/circle
    assert ratio < 1

    def part(n):
        return 4*gamma_weight(2*order+2+2*n, u, cutoff)-2*gamma_weight(2*order+3+2*n, u, cutoff)

    enclosed = sum(part(n)/circle**n for n in range(count))
    tail_cap = part(0)*ratio**count/(1-ratio)
    result = arb(enclosed, tail_cap.abs_upper())
    return result*(alpha/arb.pi())**5/circle**order


def weighted_remainder_gain(u, alpha, circle, cutoff, power, order=7, count=128):
    """Gain for the circle norm of (1-s/4)^power times the Taylor remainder."""
    assert 0 < cutoff < 2 and cutoff**2 < circle < 4
    assert power >= 0 and order >= 1 and count >= 1

    def term(k):
        degree = 2*order+2*k+2
        weight = 4*gamma_weight(degree, u, cutoff)-2*gamma_weight(degree+1, u, cutoff)
        assert weight > 0
        return weight if power == 0 else weight*comb(power+k-1, k)/4**k

    if power == 0:
        integral = term(0)
    else:
        ratio = cutoff**2/4*(power+count)/(count+1)
        assert ratio < 1
        cap = (term(count)/(1-ratio)).abs_upper()/2
        integral = sum(term(k) for k in range(count))+arb(cap, cap)
    return integral*(alpha/arb.pi())**5/circle**order


def sufficient_far_tail_moment(u, cutoff, margin):
    """M = integral x^-4 dnu for a positive tail absent from the baseline."""
    assert 1/(cutoff-2)+4/cutoff < u
    gain = (cutoff-2)*cutoff**4*(-u*cutoff).exp()
    return margin/gain


def sufficient_band_moment(u, halfwidth, sigma, n, margin):
    """B_n=integral [(4+sigma)/(x^2+sigma)]^n dnu for a deleted band."""
    assert 1/halfwidth > u+2*n*(2+halfwidth)/sigma
    gains = [halfwidth*(-u*x).exp()*((x*x+sigma)/(4+sigma))**n
             for x in (2-halfwidth, 2+halfwidth)]
    gain = max(x.abs_upper() for x in gains)
    return margin/gain


def check_finite_matching():
    """Self-energy zero-momentum scheme vs on-shell, after removing alpha/(4*pi)."""
    epsilon = sp.Symbol("epsilon")
    dim = 4-2*epsilon

    def beta_integral(h):
        return (2-dim)/((1-h)*(2-h))+dim/(1-h)

    onshell, zero = beta_integral(2*epsilon), beta_integral(epsilon)
    assert sp.cancel(onshell-(3-2*epsilon)/(1-2*epsilon)) == 0
    difference = sp.limit((onshell-zero)/epsilon, epsilon, 0)
    assert difference == sp.Rational(5, 2)
    return -difference/4


def main():
    ctx.prec = 1536
    alpha = ball(ALPHA)
    for radius in (LOWER_RADIUS, UPPER_RADIUS):
        continuum, poles = coulomb_upper(arb(radius), alpha)
        print("u", radius, "Coulomb_continuum_bound", continuum.str(10),
              "Coulomb_poles_bound", poles.str(10), "combined", (continuum+poles).str(10))
        assert continuum+poles < arb("9.1e-31")
    u = arb(LOWER_RADIUS)
    multiplier = low_energy_multiplier(u, alpha, arb("3.6"), arb("1.75"))
    print("Cauchy_low_kernel_gain", multiplier.str(11),
          "sufficient_circle_norm_at_half_margin", (arb("1.9e-26")/multiplier).str(10))
    # With C7 known (audit_s7_coefficient.py) the remainder starts at s^8.
    multiplier8 = low_energy_multiplier(u, alpha, arb("3.6"), arb("1.75"), order=8)
    print("Cauchy_low_kernel_gain_from_s8", multiplier8.str(11),
          "sufficient_circle_norm_at_half_margin", (arb("1.9e-26")/multiplier8).str(10))
    assert arb("3.52") < arb("1.9e-26")/multiplier8 < arb("3.54")
    circle, cutoff = arb("3.6"), arb("1.75")
    circle_exact = Fraction("3.6")
    taylor_at_circle = ball(sum(coefficient*circle_exact**power
                                for power, coefficient in enumerate(TAYLOR_1PI, 4)))
    margin = arb("1.9e-26")
    for power in range(6):
        gain = weighted_remainder_gain(u, alpha, circle, cutoff, power, order=8)
        residual_limit = margin/gain
        print("weighted_circle_power_from_s8", power, "gain", gain.str(11),
              "sufficient_weighted_residual_norm", residual_limit.str(10))
        if power == 0:
            assert gain < multiplier8
            print("sufficient_F5_1PI_circle_norm", (residual_limit-taylor_at_circle).str(10))
    for order in (8, 9, 10):
        gain = weighted_remainder_gain(u, alpha, circle, cutoff, 0, order)
        print("first_unknown_power", order,
              "sufficient_unweighted_residual_norm", (margin/gain).str(10))
    print("conditional_band_B23_limit_for_tenth_margin",
          sufficient_band_moment(u, alpha**2, arb(1), 23, arb("3.8e-27")).str(9))
    print("conditional_far_tail_M_limit_for_quarter_margin",
          sufficient_far_tail_moment(u, arb("2.65"), arb("9.5e-27")).str(9))
    print("on_shell_minus_zero_mass_counterterm_per_alpha_over_pi",
          check_finite_matching())


if __name__ == "__main__":
    main()
