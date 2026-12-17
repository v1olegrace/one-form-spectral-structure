"""Certify Euclidean input error gains for the spectral sign witnesses."""

import argparse
from fractions import Fraction
from functools import lru_cache
from math import comb

from flint import acb, arb, arb_poly, ctx

from audit_spectral_sign_witness import TAYLOR, ball, candidate, fixture_moments, rigorous_error


RADII = ("20.62638512", "20.64638512")


def euclidean_polynomial(coefficients):
    """Q in W_P(t) dt = (4/pi) sqrt(v(1-v)) Q(v) dv, v=t/(t+4)."""
    polynomial = [Fraction(0)]*(len(coefficients)+1)
    for power, coefficient in enumerate(coefficients):
        n = power+4
        for h in range((n-1)//2+1):
            exponent = n-h-3
            factor = (-1)**h*comb(n, 2*h+1)*coefficient
            for k in range(exponent+1):
                polynomial[h+k] += (-1)**k*comb(exponent, k)*factor
    return polynomial


def split_midpoint(bernstein):
    """Bernstein coefficients on the two equal halves of the interval."""
    row = bernstein
    left, right = [row[0]], [row[-1]]
    while len(row) > 1:
        row = [(a+b)/2 for a, b in zip(row, row[1:])]
        left.append(row[0])
        right.append(row[-1])
    return left, list(reversed(right))


def absolute_gains(coefficients, depth):
    """Enclose both L1 norms, without treating polynomial root guesses as exact."""
    polynomial = euclidean_polynomial(coefficients)
    degree = len(polynomial)-1
    power_polynomial = arb_poly(list(map(ball, polynomial)))
    for v in (arb(1)/16, arb(1)/4, arb(1)/2, arb(15)/16):
        z = acb(1-v, -(v*(1-v)).sqrt())
        value = arb(0)
        for coefficient in reversed(coefficients):
            value = value*z+ball(coefficient)
        direct = -(z**4*value).imag/(v*(1-v)**5).sqrt()
        assert direct.overlaps(power_polynomial(v))
    bernstein = [
        ball(sum(polynomial[k]*Fraction(comb(j, k), comb(degree, k)) for k in range(j+1)))
        for j in range(degree+1)
    ]

    @lru_cache(maxsize=None)
    def definite_primitives(point):
        v = ball(point)
        root = (v*(1-v)).sqrt()
        sine_even = [v.sqrt().asin()]
        v_power = arb(1)
        for n in range(1, degree+3):
            sine_even.append(((2*n-1)*sine_even[-1]-v_power*root)/(2*n))
            v_power *= v
        values = list(map(ball, polynomial))
        return (
            8/arb.pi()*sum(q*(sine_even[k+1]-sine_even[k+2]) for k, q in enumerate(values)),
            32/arb.pi()*sum(q*sine_even[k+2] for k, q in enumerate(values)),
            8/arb.pi()*(sine_even[1]-sine_even[2]),
            32/arb.pi()*sine_even[2],
        )

    def central_binomial_ratio(n):
        return Fraction(comb(2*n, n), 4**n)

    assert sum(q*(central_binomial_ratio(k+1)-central_binomial_ratio(k+2))
               for k, q in enumerate(polynomial)) == 0
    assert 16*sum(q*central_binomial_ratio(k+2)
                  for k, q in enumerate(polynomial)) == -16*coefficients[0]

    pending = [(Fraction(0), Fraction(1), bernstein, 0)]
    gains = [arb(0), arb(0)]
    uncertain = 0
    while pending:
        lower, upper, b, level = pending.pop()
        signed = all(value >= 0 for value in b) or all(value <= 0 for value in b)
        if not signed and level < depth:
            middle = (lower+upper)/2
            left, right = split_midpoint(b)
            pending.extend(((lower, middle, left, level+1), (middle, upper, right, level+1)))
            continue
        integrals = [a-b for a, b in zip(definite_primitives(upper), definite_primitives(lower))]
        if signed:
            for j in range(2):
                gains[j] += abs(integrals[j])
        else:
            uncertain += 1
            supremum = max(value.abs_upper() for value in b)
            for j in range(2):
                half_bound = (supremum*integrals[j+2]).abs_upper()/2
                gains[j] += arb(half_bound, half_bound)
    return gains, uncertain


def tolerances(radii, terms=(67,), depth=18, margin="3.8e-26"):
    """Yield the printed records of main() as dictionaries, one per radius and term count.

    margin is the combined error allowed at each end; the far tail gets a quarter of it.
    """
    ctx.prec = max(640, 6*max(terms)+128)
    ctx.cap = TAYLOR
    (g0, f0), _ = absolute_gains([Fraction(1)], depth)
    (g0_coarse, f0_coarse), _ = absolute_gains([Fraction(1)], 0)
    assert g0_coarse.contains(g0) and f0_coarse.contains(f0)
    assert g0.overlaps(8/(3*arb.pi()))
    assert f0.overlaps(160/(3*arb.pi()))
    m0, = fixture_moments(1)
    yield dict(mass_fixture=m0, K_G_0=g0, K_F_0=f0)
    for u in radii:
        # For a residual of one sign supported on x>=cutoff, use its single
        # Euclidean datum at t=1. The radial gain decreases beyond cutoff.
        x = arb("2.65")
        radius = arb(u)
        assert 2/x+2*x/(x*x+1)+1/(x-2) < radius
        tail_gain = x*x*(x*x+1)*(x-2)*(-radius*x).exp()
        yield dict(u=u, tail_gain=tail_gain, sufficient_tail_F=arb(margin)/4/tail_gain)
        for n in terms:
            coefficients = candidate(u, n)
            error = rigorous_error(u, coefficients)
            (g, f), uncertain = absolute_gains(coefficients, depth)
            remaining = arb(margin)-error*m0
            record = dict(u=u, terms=n, eps_upper=error, approx_budget=error*m0,
                          K_G=g, K_F=f, ambiguous_leaves=uncertain)
            if remaining > 0:
                record.update(eta_G=remaining/(g+error*g0), eta_F=remaining/(f+error*f0))
            yield record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--terms", nargs="+", type=int, default=[67])
    parser.add_argument("--radii", nargs="+", default=RADII)
    parser.add_argument("--depth", type=int, default=18)
    parser.add_argument("--margin", default="3.8e-26",
                        help="combined error allowed at each end (edition 0.7: 3.8e-26)")
    options = parser.parse_args()
    if min(options.terms) < 8 or options.depth < 0:
        parser.error("use at least eight terms and a nonnegative depth")
    records = tolerances(options.radii, options.terms, options.depth, options.margin)
    head = next(records)
    print("mass_fixture", head["mass_fixture"].str(12), "K_G_0", head["K_G_0"].str(12),
          "K_F_0", head["K_F_0"].str(12), flush=True)
    for record in records:
        u = record["u"]
        if "terms" not in record:
            print("u", u, "tail_gain_at_x_2.65", record["tail_gain"].str(10),
                  "sufficient_tail_F_at_t_1", record["sufficient_tail_F"].str(10), flush=True)
            continue
        print("u", u, "terms", record["terms"], "eps_upper", record["eps_upper"].str(11),
              "approx_budget", record["approx_budget"].str(11),
              "K_G", record["K_G"].str(11), "K_F", record["K_F"].str(11),
              "ambiguous_leaves", record["ambiguous_leaves"], flush=True)
        if "eta_G" in record:
            print("conditional_eta_G_at_fixture_mass", record["eta_G"].str(10),
                  "conditional_eta_F_at_fixture_mass", record["eta_F"].str(10), flush=True)
        else:
            print("approximation_budget_exhausted", flush=True)


if __name__ == "__main__":
    main()
