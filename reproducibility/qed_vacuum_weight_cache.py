"""Exact Laurent jets for vacuum monomials with mutually orthogonal external axes.

Set m=1 and d=4-2*epsilon. Results use the Euclidean measure d^d k d^d l/pi^d,
and are divided by the common vacuum integral I(1,1,0;d)=Gamma(1-d/2)^2.
Input numerator powers are the k-axis powers, the l-axis powers, then
(k^2,l^2,k.l). Each axis can have squared norm +1 or -1.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from math import comb, factorial, prod

ZERO_POWER = (0, 0, 0)


def _multiply(left, right):
    result = defaultdict(int)
    for powers, weight in left.items():
        for extra, factor in right.items():
            key = tuple(a + b for a, b in zip(powers, extra))
            result[key] += weight * factor
    return {key: value for key, value in result.items() if value}


def _power(terms, exponent):
    value = {ZERO_POWER: 1}
    for _ in range(exponent):
        value = _multiply(value, terms)
    return value


def _pairings(pairs):
    return factorial(2*pairs) // (2**pairs * factorial(pairs))


@lru_cache(maxsize=None)
def _single_axis(k, ell):
    """Integer Wick numerator polynomial, omitting (2 U)^(-rank/2)."""
    if (k + ell) % 2:
        return {}
    result = defaultdict(int)
    for cross in range(k % 2, min(k, ell) + 1, 2):
        left_pairs, right_pairs = (k-cross)//2, (ell-cross)//2
        multiplicity = comb(k, cross)*comb(ell, cross)*factorial(cross)
        multiplicity *= _pairings(left_pairs)*_pairings(right_pairs)
        # kk gives t2+t3, ll gives t1+t3, kl gives t3.
        for t2 in range(left_pairs+1):
            for t1 in range(right_pairs+1):
                t3 = left_pairs+right_pairs-t1-t2+cross
                result[t1, t2, t3] += multiplicity*comb(left_pairs, t2)*comb(right_pairs, t1)
    return dict(result)


@lru_cache(maxsize=None)
def _lowering(k2, ell2, dot):
    """Expand k², ell² and 2 k.ell as A−1, B−1 and A+B−C−2."""
    left = _power({(1, 0, 0): 1, ZERO_POWER: -1}, k2)
    right = _power({(0, 1, 0): 1, ZERO_POWER: -1}, ell2)
    cross = _power({(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 1): -1, ZERO_POWER: -2}, dot)
    return _multiply(_multiply(left, right), cross)


def _rising_int(start, count):
    return prod(start + i for i in range(count))


@lru_cache(maxsize=None)
def _scalar_terms(indices, powers, signs):
    """Return dimension shift, common factor, and scalar-index coefficients."""
    n = len(signs)
    k2, l2, dot = powers[-3:]
    pair_count = sum(powers[:2*n])//2
    denominator = 2**(pair_count+dot)
    wick = {ZERO_POWER: 1}
    axis_scale = 1
    for k, ell, sign in zip(powers[:n], powers[n:2*n], signs):
        if (k+ell) % 2:
            return pair_count, denominator, ()
        wick = _multiply(wick, _single_axis(k, ell))
        axis_scale *= sign**((k+ell)//2)
    terms = defaultdict(int)
    for lowering, scalar_weight in _lowering(k2, l2, dot).items():
        lowered = tuple(index-change for index, change in zip(indices, lowering))
        # If one massive line is absent, one loop has only a massless scale
        # (or no denominator). Polynomial numerator terms integrate to zero.
        if lowered[0] <= 0 or lowered[1] <= 0:
            continue
        for raising, tensor_weight in wick.items():
            normalization = prod(_rising_int(a, b) for a, b in zip(lowered, raising))
            if normalization:
                target = tuple(a+b for a, b in zip(lowered, raising))
                terms[target] += axis_scale*scalar_weight*tensor_weight*normalization
    return pair_count, denominator, tuple((key, w) for key, w in terms.items() if w)


def _add_rising_factors(factors, intercept, slope, count, sign):
    """Collect coefficients of (intercept+slope*epsilon)_count^sign."""
    if count >= 0:
        offsets = range(count)
    else:
        offsets = range(count, 0)
        sign = -sign
    for j in offsets:
        factors[intercept+j, slope] += sign


@lru_cache(maxsize=None)
def _ratio_factors(a, b, c, q):
    """Linear factors of I(a,b,c;4−2 eps+2q)/I(1,1,0;4−2 eps)."""
    factors = Counter()
    _add_rising_factors(factors, -1, 1, a+c-1-q, 1)
    _add_rising_factors(factors, -1, 1, b+c-1-q, 1)
    _add_rising_factors(factors, 2+q-c, -1, c, -1)
    _add_rising_factors(factors, a+b+c-4-2*q, 2, c, -1)
    constant = Fraction(1, factorial(a-1)*factorial(b-1))
    return constant, tuple((intercept, slope, exponent)
                           for (intercept, slope), exponent in factors.items() if exponent)


def _expand_jet(common, factors, order):
    """Laurent coefficients of a product of powers of linear factors."""
    leading_order = 0
    regular = []
    for intercept, slope, exponent in factors:
        if intercept == 0:
            leading_order += exponent
            common *= Fraction(slope)**exponent
        else:
            common *= Fraction(intercept)**exponent
            regular.append((Fraction(slope, intercept), exponent))
    if leading_order > order:
        return ()
    # f'/f = sum_j exponent_j * slope_j / (1+slope_j*epsilon).
    # This obtains the coefficients without building any symbolic quotient.
    coefficients = [Fraction(1)]
    logarithmic = []
    for n in range(1, order-leading_order+1):
        logarithmic.append(sum(exponent*rate*(-rate)**(n-1) for rate, exponent in regular))
        coefficients.append(sum(coefficients[n-j-1]*logarithmic[j] for j in range(n))/n)
    return tuple((leading_order+j, common*coefficient)
                 for j, coefficient in enumerate(coefficients) if coefficient)


@lru_cache(maxsize=None)
def _ratio_jet(a, b, c, q, order):
    common, factors = _ratio_factors(a, b, c, q)
    return _expand_jet(common, factors, order)


def _canonical(indices, powers, axis_signs):
    indices, powers = tuple(indices), tuple(powers)
    n = (len(powers)-3)//2
    signs = (1,)*n if axis_signs is None else tuple(axis_signs)
    if len(powers) < 3 or len(powers) != 2*n+3 or len(signs) != n:
        raise ValueError("powers must have one entry per axis in each loop and three loop invariants")
    if any(sign not in (1, -1) for sign in signs):
        raise ValueError("axis squared norms must be ±1")
    if any(p < 0 for p in powers):
        raise ValueError("numerator powers must be nonnegative")
    k, l = powers[:n], powers[n:2*n]
    k2, l2, dot = powers[-3:]
    a, b, c = indices

    def sort_axes(ind, left, right, invariants):
        axes = sorted(zip(signs, left, right))
        monomial = tuple(k for _, k, _ in axes)+tuple(l for _, _, l in axes)+invariants
        return ind, monomial, tuple(sign for sign, _, _ in axes)

    return min(sort_axes(indices, k, l, (k2, l2, dot)),
               sort_axes((b, a, c), l, k, (l2, k2, dot)))


@lru_cache(maxsize=None)
def _moment_jet(indices, powers, signs, order):
    q, scale, terms = _scalar_terms(indices, powers, signs)
    result = defaultdict(Fraction)
    for (a, b, c), weight in terms:
        for power, coefficient in _ratio_jet(a, b, c, q, order):
            result[power] += weight*coefficient/scale
    return tuple(sorted((power, coefficient) for power, coefficient in result.items() if coefficient))


def moment_jet(indices, powers, order=2, *, axis_signs=None):
    """Tuples (epsilon power, Fraction) of the normalized integral."""
    return _moment_jet(*_canonical(indices, powers, axis_signs), order)


def moment_at_epsilon(indices, powers, epsilon, *, axis_signs=None):
    """The same normalized integral as an exact rational at a regular epsilon."""
    q, scale, terms = _scalar_terms(*_canonical(indices, powers, axis_signs))
    epsilon = Fraction(epsilon)
    value = Fraction(0)
    for (a, b, c), weight in terms:
        common, factors = _ratio_factors(a, b, c, q)
        for intercept, slope, exponent in factors:
            common *= (intercept+slope*epsilon)**exponent
        value += common*weight/scale
    return value


@lru_cache(maxsize=None)
def _tadpole_jet(index, pairs, order):
    factors = Counter()
    _add_rising_factors(factors, -1, 1, index-1-pairs, 1)
    return _expand_jet(Fraction(1, factorial(index-1)),
                       ((k, l, exponent) for (k, l), exponent in factors.items()), order)


@lru_cache(maxsize=None)
def _one_loop_moment_jet(index, pairs, scalar_power, order):
    rank_pairs = sum(pairs)
    common = Fraction(prod(_pairings(p) for p in pairs), 2**rank_pairs)
    result = defaultdict(Fraction)
    for lowering in range(min(index-1, scalar_power)+1):
        weight = (-1)**(scalar_power-lowering)*comb(scalar_power, lowering)
        for power, coefficient in _tadpole_jet(index-lowering, rank_pairs, order):
            result[power] += common*weight*coefficient
    return tuple(sorted((power, coefficient) for power, coefficient in result.items() if coefficient))


def one_loop_moment_jet(index, powers, order=2, *, axis_signs=None):
    """One-loop tadpole divided by Gamma(epsilon−1), m=1.

    Numerator powers are the k-axis powers, followed by the power of k².
    """
    axes, scalar_power = tuple(powers[:-1]), powers[-1]
    signs = (1,)*len(axes) if axis_signs is None else tuple(axis_signs)
    if len(signs) != len(axes) or any(sign not in (1, -1) for sign in signs):
        raise ValueError("axis squared norms must be ±1")
    if any(p < 0 for p in powers):
        raise ValueError("numerator powers must be nonnegative")
    if index <= 0 or any(n % 2 for n in axes):
        return ()
    pairs = tuple(n//2 for n in axes)
    axis_scale = prod(s**p for s, p in zip(signs, pairs))
    return tuple((power, axis_scale*coef) for power, coef in
                 _one_loop_moment_jet(index, tuple(sorted(pairs)), scalar_power, order))


def main():
    """Compare with the independent symbolic Schwinger reduction."""
    import sympy as sp
    from audit_two_loop_vacuum_master import LOOP_SCALARS, shift_ratio, tensor_ratio

    basic = (0,)*7
    assert moment_jet((1, 1, 0), basic) == ((0, Fraction(1)),)
    assert moment_jet((1, 1, 1), basic) == tuple((i, Fraction(-2**max(0, i-1))) for i in range(3))
    assert moment_jet((2, 0, 1), (0, 1, 0, 1, 0, 0, 0)) == ()
    assert moment_jet((1, 1, 1), (1, 0, 0, 1, 0, 0, 0)) == ()

    base, at = (4, 5, 1), Fraction(1, 7)
    d = 4-2*sp.Rational(at)
    factor = shift_ratio((1, 1, 0), d, (base[0]-1, base[1]-1, base[2]))
    for powers in ((0,)*7, (1, 0, 1, 0, 0, 0, 0), (1, 2, 3, 2, 0, 0, 0),
                   (2, 0, 0, 2, 1, 2, 2), (1, 0, 1, 0, 0, 0, 2),
                   (2, 2, 4, 0, 3, 1, 1)):
        insertions = [(i//2, i%2) for i, n in enumerate(powers[:4]) for _ in range(n)]
        scalar = prod(symbol**n for symbol, n in zip(LOOP_SCALARS, powers[4:]))
        reference = tensor_ratio(base, d, insertions, lambda i, j: int(i==j),
                                 scalar_numerator=scalar)
        assert moment_at_epsilon(base, powers, at) == factor*reference, powers
        short_step = Fraction(1, 100000)
        truncated = sum(coef*short_step**i for i, coef in moment_jet(base, powers))
        assert abs(truncated-moment_at_epsilon(base, powers, short_step)) < short_step**3
    # Two p pairs, one e pair and one q pair with q² = -1.
    signed = (3, 0, 1, 1, 2, 1, 0, 0, 0)
    opts = dict(axis_signs=(1, 1, -1))
    signs = opts["axis_signs"]
    insertions = [(i//3, i%3) for i, n in enumerate(signed[:6]) for _ in range(n)]
    reference = tensor_ratio(base, d, insertions, lambda i, j: signs[i] if i == j else 0)
    assert moment_at_epsilon(base, signed, at, **opts) == factor*reference
    assert one_loop_moment_jet(1, (0, 0)) == ((0, Fraction(1)),)
    assert one_loop_moment_jet(2, (0, 0)) == ((0, Fraction(-1)), (1, Fraction(1)))
    assert one_loop_moment_jet(1, (0, 1)) == ((0, Fraction(-1)),)
    # For c=0 the two-loop weight is exactly the product of one-loop weights.
    axes = (2, 0, 4, 2, 2, 1, 0)
    left = one_loop_moment_jet(5, (2, 0, 2))
    right = one_loop_moment_jet(6, (4, 2, 1))
    combined = defaultdict(Fraction)
    for p, x in left:
        for q, y in right:
            if p+q <= 2:
                combined[p+q] += x*y
    assert moment_jet((5, 6, 0), axes) == tuple(sorted((p, x) for p, x in combined.items() if x))
    print("Vacuum weight checks passed (seven symbolic references, limiting cases and tadpole product).")


if __name__ == "__main__":
    main()
