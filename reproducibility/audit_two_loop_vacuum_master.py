"""Scalar and external-tensor vacuum integrals used in the E4 two-loop Taylor expansion.

The propagators are k**2 + M, l**2 + M and (k-l)**2, with M = m**2.
The Euclidean measure is d**d k d**d l / pi**d. The identities are
meromorphic in d and the indices; the numerical Schwinger checks are
restricted to convergent inputs, with no interval arithmetic.
"""

from collections import defaultdict
from functools import lru_cache

import mpmath as mp
import sympy as sp
from scipy.integrate import quad
from scipy.special import gamma


def scalar_master(a, b, c, d, mass_squared=1):
    """Evaluate the closed Gamma form at a regular convergent point."""
    a, b, c, d, mass_squared = map(mp.mpf, (a, b, c, d, mass_squared))
    h = d / 2
    return (
        mass_squared**(d - a - b - c)
        * mp.gamma(h - c) * mp.gamma(a + c - h) * mp.gamma(b + c - h)
        * mp.gamma(a + b + c - d)
        / (mp.gamma(a) * mp.gamma(b) * mp.gamma(h)
           * mp.gamma(a + b + 2*c - d))
    )


def shift_ratio(indices, d, shifts, dimension_pairs=0, mass_squared=1):
    """I(a+da,b+db,c+dc;d+2q)/I(a,b,c;d) as a rational expression."""
    a, b, c = map(sp.sympify, indices)
    d = sp.sympify(d)
    da, db, dc = shifts
    q = dimension_pairs
    h = d / 2
    rf = sp.rf
    numerator = (
        rf(h-c, q-dc) * rf(a+c-h, da+dc-q) * rf(b+c-h, db+dc-q)
        * rf(a+b+c-d, da+db+dc-2*q)
    )
    denominator = (
        rf(a, da) * rf(b, db) * rf(h, q)
        * rf(a+b+2*c-d, da+db+2*dc-2*q)
    )
    return sp.sympify(mass_squared)**(2*q-da-db-dc) * numerator / denominator


LOOP_SCALARS = sp.symbols("k_sq l_sq k_dot_l")


def propagator_terms(numerator, mass_squared):
    """Expand a loop-scalar polynomial into monomials of propagator values."""
    if numerator == 1:
        return [((0, 0, 0), sp.S.One)]
    k2, l2, dot = LOOP_SCALARS
    a_prop, b_prop, c_prop = (sp.Dummy(name) for name in ("A", "B", "C"))
    mass_squared = sp.sympify(mass_squared)
    from_propagators = {
        k2: a_prop-mass_squared,
        l2: b_prop-mass_squared,
        dot: (a_prop+b_prop-c_prop-2*mass_squared)/2,
    }
    return sp.Poly(
        sp.sympify(numerator).xreplace(from_propagators), a_prop, b_prop, c_prop,
    ).terms()


def scalar_numerator_ratio(indices, d, numerator, mass_squared=1):
    """Reduce a polynomial in LOOP_SCALARS by lowering propagator powers."""
    return sum(
        weight * shift_ratio(indices, d, tuple(-p for p in powers), mass_squared=mass_squared)
        for powers, weight in propagator_terms(numerator, mass_squared)
    )


# Powers supplied by the numerator of each covariance (without 1/(2U)).
COVARIANCE_SHIFTS = {
    (0, 0): ((0, 1, 0), (0, 0, 1)),
    (0, 1): ((0, 0, 1),),
    (1, 1): ((1, 0, 0), (0, 0, 1)),
}


def wick_shifts(insertions, dot):
    """Wick polynomial in Schwinger parameters, with U**(-rank/2) omitted.

    Each insertion (0, p) or (1, p) denotes k.p or l.p. The callable
    dot(p, q) provides the symmetric external Gram form. Return a mapping
    from powers of (t1,t2,t3) to coefficient, including the factors of 1/2.
    """
    insertions = tuple(tuple(v) for v in insertions)
    if len(insertions) % 2:
        return {}
    if any(loop not in (0, 1) for loop, _ in insertions):
        raise ValueError("loop labels must be 0 for k or 1 for l")

    @lru_cache(maxsize=None)
    def pair_all(items):
        if not items:
            return {(0, 0, 0): sp.S.One}
        loop, p = items[0]
        result = defaultdict(lambda: sp.S.Zero)
        for j, (other_loop, other_p) in enumerate(items[1:], start=1):
            coefficient = sp.sympify(dot(p, other_p)) / 2
            if coefficient == 0:
                continue
            pair = tuple(sorted((loop, other_loop)))
            for powers, weight in pair_all(items[1:j] + items[j+1:]).items():
                for increment in COVARIANCE_SHIFTS[pair]:
                    key = tuple(old + added for old, added in zip(powers, increment))
                    result[key] += weight * coefficient
        return result

    return dict(pair_all(insertions))


def tensor_ratio(indices, d, insertions, dot, mass_squared=1, *, scalar_numerator=1):
    """Integral of the external tensor numerator divided by its scalar master.

    The optional scalar_numerator multiplies the external insertions and is
    a polynomial in LOOP_SCALARS. It is reduced before the Wick index raises.
    Keep d and the shifted denominator indices symbolic until after summing
    terms if a shift meets a pole. The massless line is present in the
    original Schwinger representation. Scaleless subtopologies are separate.
    """
    insertions = tuple(insertions)
    terms = wick_shifts(insertions, dot)
    result = sp.S.Zero
    for lowering, scalar_weight in propagator_terms(scalar_numerator, mass_squared):
        lowered = tuple(index - power for index, power in zip(indices, lowering))
        for raising, tensor_weight in terms.items():
            normalization = sp.prod(sp.rf(index, change) for index, change in zip(lowered, raising))
            if normalization == 0:
                continue
            shifts = tuple(up - down for up, down in zip(raising, lowering))
            result += scalar_weight * tensor_weight * normalization * shift_ratio(
                indices, d, shifts, len(insertions)//2, mass_squared,
            )
    return result


def schwinger_numeric(a, b, c, d, mass_squared=1, pairs=0, numerator=None):
    """Integrate Schwinger ratios directly, without the factorizing beta map.

    t1=T*y, t2=T*(1-y), t3=T*z/(1-z). The radial T integration is elementary.
    For tensor checks, numerator(y,z) supplies the rescaled covariance
    numerator with its inverse determinant factors. It has no T dependence.
    """
    h = d / 2
    radial_power = a + b + c - d - pairs
    if min(a, b, c, h-c, a+c-h, b+c-h, radial_power, mass_squared) <= 0:
        raise ValueError("empty convergent radial or boundary range")
    prefactor = gamma(radial_power) / (mass_squared**radial_power * gamma(a) * gamma(b) * gamma(c))

    def outer(y):
        def inner(z):
            u = (1-z)*y*(1-y) + z
            factor = 1 if numerator is None else numerator(y, z)
            return factor * u**(-h)

        angular, _ = quad(
            inner, 0, 1, weight="alg", wvar=(c-1, h-c-1),
            epsabs=1e-10, epsrel=2e-11, limit=250,
        )
        return y**(a-1) * (1-y)**(b-1) * angular

    angular, error = quad(outer, 0, 1, epsabs=1e-10, epsrel=2e-11, limit=250)
    return prefactor * angular, prefactor * error


def check_tensor_identities():
    """Compare Wick reductions with exact rotational averages."""
    d, mass_squared = sp.symbols("d M", positive=True)
    k2, l2, k_dot_l = LOOP_SCALARS
    gram = lambda p, q: 1  # one external vector of unit length
    rotational_averages = (
        ((0, 0), 1, k2/d),
        ((0, 1), 1, k_dot_l/d),
        ((0, 0, 0, 0), 1, 3*k2**2/(d*(d+2))),
        ((0, 0, 1, 1), 1, (k2*l2 + 2*k_dot_l**2)/(d*(d+2))),
        ((0, 0, 0, 0, 1, 1), 1, (3*k2**2*l2 + 12*k2*k_dot_l**2)/(d*(d+2)*(d+4))),
        ((0, 0), k2, k2**2/d),
        ((0, 1), k_dot_l, k_dot_l**2/d),
        ((0,), 1, sp.S.Zero),
    )
    for indices in ((4, 5, 1), (4, 4, 2)):
        for loops, multiplier, average in rotational_averages:
            insertions = [(loop, "p") for loop in loops]
            wick = tensor_ratio(
                indices, d, insertions, gram, mass_squared, scalar_numerator=multiplier,
            )
            scalar = scalar_numerator_ratio(indices, d, average, mass_squared)
            assert sp.cancel(wick-scalar) == 0


def check_dimensional_poles():
    """Verify the normalized Laurent series from Gamma recurrences."""
    eps = sp.symbols("eps", positive=True)
    h = 2-eps
    raw = sp.gamma(h-1)*sp.gamma(2-h)**2*sp.gamma(3-2*h)/(sp.gamma(h)*sp.gamma(4-2*h))
    reduced = sp.gamma(eps)**2 / ((1-eps)*(2*eps-1))
    assert sp.simplify(sp.gammasimp(raw/reduced)-1) == 0
    series = sp.series(sp.exp(2*sp.EulerGamma*eps)*reduced, eps, 0, 1).removeO()
    expected = -1/eps**2 - 3/eps - 7 - sp.pi**2/6
    assert sp.expand(series-expected) == 0
    return expected


def main():
    cases = ((2, 3, 1, 3.0, 1.69), (2.5, 2, 1.25, 3.2, 0.73), (3, 2, 1, 4.0, 1.0))
    with mp.workdps(35):
        for a, b, c, d, mass_squared in cases:
            exact = scalar_master(a, b, c, d, mass_squared)
            numeric, error = schwinger_numeric(a, b, c, d, mass_squared)
            relative = abs(numeric/exact-1)
            assert relative < mp.mpf("3e-10")
            print("scalar", a, b, c, d, mass_squared,
                  "closed", mp.nstr(exact, 14), "schwinger", f"{numeric:.14g}",
                  "relative", mp.nstr(relative, 5), "outer_quad_error", f"{error:.3g}")
        a, b, c, d = 3, 3, 1, 3
        gram = lambda p, q: 1

        def covariance_cross(y, z):
            u = (1-z)*y*(1-y)+z
            return z/(2*u)

        for rank in (2, 4):
            # Fully crossed rank four check below uses (k.p)^2(l.p)^2:
            # Ckk*Cll + 2*Ckl**2.
            if rank == 2:
                covariance = covariance_cross
            else:
                def covariance(y, z):
                    u = (1-z)*y*(1-y)+z
                    kk = ((1-z)*(1-y)+z)/(2*u)
                    ll = ((1-z)*y+z)/(2*u)
                    return kk*ll + 2*covariance_cross(y, z)**2
            reduced = tensor_ratio(
                (a, b, c), d, ((0, "p"), (1, "p"))*(rank//2), gram,
            )
            exact = scalar_master(a, b, c, d) * mp.mpf(str(reduced.evalf(35)))
            numeric, _ = schwinger_numeric(a, b, c, d, pairs=rank//2, numerator=covariance)
            relative = abs(numeric/exact-1)
            assert relative < mp.mpf("3e-10")
            print("tensor_rank", rank, "closed", mp.nstr(exact, 14),
                  "schwinger", f"{numeric:.14g}", "relative", mp.nstr(relative, 5))
    check_tensor_identities()
    print("symbolic_rotational_average_checks=16")
    print("normalized_I111_Laurent", check_dimensional_poles())


if __name__ == "__main__":
    main()
