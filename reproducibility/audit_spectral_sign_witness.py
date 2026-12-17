"""Interval-verified sign witnesses using moments of z=2/(x+2)."""

import argparse
from fractions import Fraction
from functools import lru_cache
from math import comb

import mpmath as mp
from flint import arb, arb_poly, arb_series, ctx

WEIGHT = 4
PIECES = 128
TAYLOR = 36
ALPHA = Fraction(10**9, 137035999084)
C0 = Fraction(17, 11664000)
C1 = Fraction(67, 97977600)
C2 = Fraction(128941, 576108288000)
DRESSED_S5 = Fraction(3847343, 493807104000)
DRESSED_S6 = Fraction(13863701, 4938071040000)


def ball(q):
    if isinstance(q, Fraction):
        return arb(q.numerator)/q.denominator
    return arb(q)


def candidate(u, count):
    """Return exact decimal coefficients; their mathematical validity is checked later."""
    with mp.workdps(max(110, count+45)):
        r = mp.mpf(u)

        def kernel(z):
            if not z:
                return mp.mpf(0)
            x = 2/z-2
            return (x-2)*mp.exp(-r*x)/z**WEIGHT

        high_to_low = mp.chebyfit(kernel, [0, 1], count)
        return [Fraction(mp.nstr(c, mp.mp.dps-10)) for c in reversed(high_to_low)]


def rigorous_error(u, coefficients):
    """Compute a global uniform radius using local Taylor jets and Cauchy bounds."""
    polynomial = arb_poly(list(map(ball, coefficients)))
    radius = arb(0)
    r = arb(u)
    assert r > 19
    for i in range(PIECES):
        c = arb(2*i+1)/(2*PIECES)
        h = arb(1)/(2*PIECES)
        composition = polynomial(arb_poly([c, h]))
        if i < PIECES//8:
            # On z<=1/8, x>=14 and H>0 decreases monotonically in x.
            z_max = c+h
            x_min = 2/z_max-2
            error = sum(q.abs_upper() for q in composition.coeffs())
            error += (x_min-2)*(-r*x_min).exp()/z_max**WEIGHT
        else:
            z = arb_series([c, h], prec=TAYLOR)
            x = 2/z-2
            series = (x-2)*(-r*x).exp()/(z**WEIGHT)
            assert series.prec == TAYLOR
            error = sum((composition[k]-series[k]).abs_upper() for k in range(TAYLOR))
            error += sum(q.abs_upper() for q in composition.coeffs()[TAYLOR:])
            # Circle |z-c|=c/2: inversion maps it to a circle with min Re(1/z)=1/(3c/2).
            circle = c/2
            maximum = (2/(c-circle)+4)/(c-circle)**WEIGHT
            maximum *= (2*r*(1-1/(c+circle))).exp()
            ratio = h/circle
            error += maximum*ratio**TAYLOR/(1-ratio)
        upper = error.abs_upper()
        if upper > radius:
            radius = upper
    return radius


@lru_cache(maxsize=None)
def pair_moment_parts(n):
    """Rational and pi coefficients of the pair moment before alpha/(3*pi)."""
    first = 64*sum(Fraction((-1)**j*comb(n-3, j), 2*j+3) for j in range(n-2))
    dividend = [0] + [(-1)**j*comb(n-1, j) for j in range(n)]
    integral = Fraction(0)
    for degree in range(n, 1, -1):
        factor = dividend[degree]
        dividend[degree-1] -= 2*factor
        dividend[degree-2] -= factor
        integral += Fraction(factor, 2*(degree-2)+1)
    a, b = dividend[:2]
    # (a+b*t**2)/(1+t**2)**2 = b/(1+t**2)+(a-b)/(1+t**2)**2.
    rational = first + 32*(integral+Fraction(a-b, 4))
    pi_coeff = 32*(Fraction(b, 4)+Fraction(a-b, 8))
    return rational/(2**n), pi_coeff/(2**n)


@lru_cache(maxsize=None)
def photon_moment_parts(n, k):
    """Rational and log(2) coefficients for the x**(2k) spectral monomial on [0,2]."""
    rational, logarithmic = Fraction(0), 0
    for j in range(2*k+2):
        exponent = n-2*k-3+j
        factor = 2**(2*k+3)*(-1)**j*comb(2*k+1, j)
        if exponent == -1:
            logarithmic += factor
        else:
            rational += factor*(1-Fraction(1, 2)**(exponent+1))/(exponent+1)
    return rational, logarithmic


def fixture_moments(count):
    """Exact interval moments of one-loop pair + positive cutoff photon model."""
    alpha = ball(ALPHA)
    a = alpha/arb.pi()
    photon = (a**4*C0.numerator/C0.denominator + a**5*ball(C0*Fraction(1555, 153)),
              a**4*ball(C1)+a**5*ball(DRESSED_S5),
              a**4*ball(C2)+a**5*ball(DRESSED_S6))
    moments = []
    for n in range(WEIGHT, WEIGHT+count):
        rational, pi_coeff = pair_moment_parts(n)
        pair = (ball(rational)+ball(pi_coeff)*arb.pi())*a/3
        total = pair
        for k, coefficient in enumerate(photon, 4):
            rational, logarithmic = photon_moment_parts(n, k)
            total += coefficient*(ball(rational)+logarithmic*arb(2).log())
        assert total > 0
        moments.append(total)
    return moments


def direct_fixture(u):
    """Independent high-precision check, not used in the interval certificate."""
    with mp.workdps(65):
        a = mp.mpf(ALPHA.numerator)/ALPHA.denominator/mp.pi
        q = lambda x: mp.mpf(x.numerator)/x.denominator
        c = (a**4*q(C0)+a**5*q(C0*Fraction(1555, 153)),
             a**4*q(C1)+a**5*q(DRESSED_S5),
             a**4*q(C2)+a**5*q(DRESSED_S6))
        r = mp.mpf(u)
        pair = mp.quad(lambda x: 2*x*(x-2)*mp.exp(-r*x)*a/3
                       *(1+2/x**2)*mp.sqrt(1-4/x**2), [2, 2.1, 3, 5, mp.inf])
        photon = mp.quad(lambda x: 2*x*(x-2)*mp.exp(-r*x)
                         *sum(value*x**(2*k) for k, value in enumerate(c, 4)), [0, .5, 1, 2])
        return mp.nstr(pair+photon, 60)


def chebyshev_norm(coefficients):
    """Coefficient one-norm in the shifted Chebyshev basis, computed exactly."""
    shifted = [Fraction(0)]*len(coefficients)
    for power, coefficient in enumerate(coefficients):
        for degree in range(power+1):
            shifted[degree] += coefficient*Fraction(
                (2 if degree else 1)*comb(2*power, power-degree), 4**power,
            )
    return sum(abs(c) for c in shifted)


def check_euclidean_kernel():
    """Check the signed Stieltjes density of (sqrt(s)+2)**(-n)."""
    with mp.workdps(58):
        for n in (4, 5, 11):
            def weight(t):
                return -mp.im((2+mp.j*mp.sqrt(t))**(-n))/mp.pi

            nodes = [0, 1, 4, 20, mp.inf]
            assert abs(mp.quad(weight, nodes)) < mp.mpf("1e-50")
            for s in (mp.mpf("0.25"), mp.mpf(4), mp.mpf(144)):
                measured = mp.quad(lambda t: weight(t)/(s+t), nodes)
                expected = (2+mp.sqrt(s))**(-n)
                assert abs(measured/expected-1) < mp.mpf("1e-46")
    print("euclidean_kernel_checks", 12)


def certificates(radii=("20.61", "20.63"), terms=64, margin="3.8e-26"):
    """Witness intervals at the control radii, and the moment errors the margin tolerates."""
    ctx.prec = max(640, 6*terms+128)
    ctx.cap = TAYLOR
    moments = fixture_moments(terms)
    for u, positive in zip(radii, (True, False)):
        coefficients = candidate(u, terms)
        error = rigorous_error(u, coefficients)
        center = sum(ball(w)*m for w, m in zip(coefficients, moments))
        kernel_error = error*moments[0]
        bound = arb(center, kernel_error.abs_upper())
        reference = direct_fixture(u)
        assert bound.contains(arb(reference))
        assert (bound > 0) if positive else (bound < 0), bound
        condition = sum(ball(abs(w)) for w in coefficients)
        shifted = ball(chebyshev_norm(coefficients))
        # With uniform absolute errors delta in the moments, extra error is at
        # most delta*(sum |coefficients|+uniform_error), including M_0.
        yield dict(u=u, terms=terms, uniform_error=error, M0=moments[0], bound=bound,
                   reference=reference, monomial_L1=condition, chebyshev_L1=shifted,
                   tolerance_monomial=(arb(margin)-kernel_error)/(condition+error),
                   tolerance_chebyshev=(arb(margin)-kernel_error)/(shifted+error))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--terms", default=64, type=int)
    parser.add_argument("--radii", nargs=2, default=("20.61", "20.63"))
    parser.add_argument("--margin", default="3.8e-26",
                        help="margin of the partial budget; e4_budget_window.py derives the current one")
    options = parser.parse_args()
    if options.terms < 8:
        parser.error("use at least eight terms")
    ctx.prec = max(640, 6*options.terms+128)
    ctx.cap = TAYLOR
    check_euclidean_kernel()
    for c in certificates(options.radii, options.terms, options.margin):
        print("u", c["u"], "terms", c["terms"], "uniform_error", c["uniform_error"].str(8),
              "M0", c["M0"].str(8), "witness_endpoints", c["bound"].lower().str(10),
              c["bound"].upper().str(10), "direct_fixture", c["reference"][:22], flush=True)
        print("monomial_L1", c["monomial_L1"].str(8), "Chebyshev_L1", c["chebyshev_L1"].str(8),
              "moment_error_budget_monomial", c["tolerance_monomial"].str(8),
              "moment_error_budget_Chebyshev", c["tolerance_chebyshev"].str(8), flush=True)


if __name__ == "__main__":
    main()
