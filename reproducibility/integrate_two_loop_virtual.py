"""Integrate fixed-kinematics two-loop Taylor coefficients by Clifford and vacuum reduction.

The amplitudes have tr(1)=4 and one factor exp(gamma_E*epsilon) per loop.
External directions are orthogonal, with -1 identifying a Wick-rotated axis.
The normalization is the stripped box J of the project's E4 computation.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
from math import factorial, prod
from numbers import Integral

import sympy as sp

from prepare_two_loop_virtual import routed_orders
from qed_vacuum_weight_cache import moment_jet

EPSILON = sp.Symbol("epsilon")
TILDE = -1  # (-i gamma(v))^2 = -v^2


def exact_series(expr, degree=2):
    value = sp.series(sp.cancel(expr), EPSILON, 0, degree+1).removeO().expand()
    return {j: Fraction(value.coeff(EPSILON, j)) for j in range(-3, degree+1)
            if value.coeff(EPSILON, j)}


@lru_cache(maxsize=None)
def tadpole_jet(index, axes, square, axis_signs):
    """One-loop integral over the common tadpole Gamma(epsilon-1)."""
    if any(k % 2 for k in axes):
        return {}
    pairs = sum(axes)//2
    wick = prod(Fraction(sign**(k//2)*factorial(k), 4**(k//2)*factorial(k//2))
                for sign, k in zip(axis_signs, axes))
    result = 0
    # (k^2)^square = (D_k-1)^square, then apply the Gaussian numerator.
    for lower in range(square+1):
        n = index-lower
        if n > 0:
            weight = (-1)**(square-lower)*sp.binomial(square, lower)
            result += weight*sp.rf(EPSILON-1, n-1-pairs)/factorial(n-1)
    return exact_series(wick*result)


def merge(left, right, degree):
    """Multiply the denominator series of two propagators on the same branch."""
    result = defaultdict(int)
    for (u, a, p), first in left.items():
        for (v, b, q), second in right.items():
            if u+v <= degree:
                result[(u+v, a+b, p+q)] += first*second
    return {k: v for k, v in result.items() if v}


def components(vector):
    return tuple((axis+2, int(component)) for axis, component in enumerate(vector) if component)


class Reduction:
    def __init__(self, axis_signs, degree):
        self.axis_signs = axis_signs
        self.degree = degree
        self.axes = len(axis_signs)
        self.bits = (degree + 8).bit_length()
        self.mask = (1 << self.bits)-1
        self.variables = 2*self.axes+3
        self.k_squared = 2*self.axes
        self.l_squared = 2*self.axes+1
        self.k_dot_l = 2*self.axes+2

    def symbol(self, index):
        return 1 << (self.bits*index)

    def powers(self, monomial):
        return tuple(monomial >> (self.bits*j) & self.mask for j in range(self.variables))

    def inner(self, a, b):
        """Euclidean bilinear form as (coefficient, encoded monomial)."""
        if a > b:
            a, b = b, a
        if a >= 2:
            return (self.axis_signs[a-2], 0) if a == b else (0, 0)
        if b >= 2:
            return 1, self.symbol(a*self.axes+b-2)
        pair = self.k_squared+a if a == b else self.k_dot_l
        return 1, self.symbol(pair)

    @lru_cache(maxsize=None)
    def slash_left(self, label, blade):
        """Multiply a tilde slash on the left of an antisymmetric blade."""
        before = (blade & ((1 << label)-1)).bit_count()
        if not (blade & (1 << label)):
            entries = [(blade | (1 << label), (-1)**before, 0)]
        else:
            entries = []
        ordered = [j for j in range(self.axes+2) if blade & (1 << j)]
        for index, j in enumerate(ordered):
            coefficient, monomial = self.inner(label, j)
            if coefficient:
                entries.append((blade ^ (1 << j), TILDE*(-1)**index*coefficient, monomial))
        return entries

    @lru_cache(maxsize=None)
    def blade_trace(self, alpha, beta):
        """Trace of two blades via the determinant of cross Gram entries."""
        grade = alpha.bit_count()
        if grade != beta.bit_count():
            return ()
        rows = [j for j in range(self.axes+2) if alpha & (1 << j)]
        columns = [j for j in range(self.axes+2) if beta & (1 << j)]
        coeffs = defaultdict(int)
        factor = 4*TILDE**grade*(-1)**(grade*(grade-1)//2)
        for perm in permutations(range(grade)):
            sign = (-1)**sum(perm[i] > perm[j] for i in range(grade) for j in range(i+1, grade))
            monomial, value = 0, factor*sign
            for i, j in enumerate(perm):
                item, powers = self.inner(rows[i], columns[j])
                monomial += powers
                value *= item
                if not value:
                    break
            if value:
                coeffs[monomial] += value
        return tuple((m, w) for m, w in coeffs.items() if w)

    @lru_cache(maxsize=None)
    def longitudinal_trace(self, alpha, beta):
        """Trace with gamma(k-l) at each endpoint of the exchanged line."""
        def reverse_sign(blade):
            n = blade.bit_count()
            return (-1)**(n*(n-1)//2)

        exchange = ((0, 1), (1, -1))
        coefficient = defaultdict(int)
        for first, first_sign in exchange:
            for middle, a, m in self.slash_left(first, alpha):
                for second, second_sign in exchange:
                    for final, b, n in self.slash_left(second, middle):
                        right_sign = reverse_sign(middle)*reverse_sign(final)
                        for insertion, trace in self.blade_trace(final, beta):
                            coefficient[m+n+insertion] -= first_sign*second_sign*a*b*right_sign*trace
        return tuple((monomial, value) for monomial, value in coefficient.items() if value)

    @lru_cache(maxsize=None)
    def denominator(self, label, shift):
        """Geometric expansion of D/(D+2 lambda P.r+lambda^2 r^2)."""
        quadratic = sum(self.axis_signs[j]*v*v for j, v in enumerate(shift))
        step = {(1, 1, self.symbol(label*self.axes+j)): -2*x
                for j, x in enumerate(shift) if x}
        if quadratic:
            step[(2, 1, 0)] = -quadratic
        identity = {(0, 0, 0): 1}
        total = Counter(identity)
        term = identity
        for _ in range(self.degree):
            term = merge(term, step, self.degree)
            total.update(term)
        return dict(total)

    def numerator(self, label, factors):
        """Multiply fermion numerators and external vertices as Clifford polynomials."""
        accumulated = {(0, 0, 0): 1}
        for kind, vector in reversed(factors):
            updated = defaultdict(int)
            is_propagator = kind == "p"
            if is_propagator:
                choices = ((0, label, 1), *((1, j, x) for j, x in components(vector)))
                updated.update(accumulated)  # the mass numerator, m=1
            else:
                choices = tuple((0, j, x) for j, x in components(vector))
            for (degree, blade, monomial), weight in accumulated.items():
                for extra, axis, multiplier in choices:
                    if degree+extra <= self.degree:
                        for target, coefficient, insertion in self.slash_left(axis, blade):
                            updated[(degree+extra, target, monomial+insertion)] += (
                                weight*multiplier*coefficient)
            accumulated = {k: v for k, v in updated.items() if v}
        return accumulated

    @lru_cache(maxsize=None)
    def branch(self, label, factors):
        denominators = {(0, 0, 0): 1}
        for kind, vector in factors:
            if kind == "p":
                denominators = merge(denominators, self.denominator(label, vector), self.degree)
        numerator = self.numerator(label, factors)
        coefficients = defaultdict(int)
        for (n, blade, powers), u in numerator.items():
            for (j, raised, insertion), w in denominators.items():
                if n+j <= self.degree:
                    coefficients[(n+j, blade, raised, powers+insertion)] += u*w
        result = [[] for _ in range(self.degree+1)]
        for (n, blade, raised, monomial), w in coefficients.items():
            if w:
                result[n].append((blade, raised, monomial, w))
        return result

    def integrate_one_loop(self, momenta, polarizations):
        result = defaultdict(Fraction)
        for tail in permutations(range(1, 4)):
            order = (0, *tail)
            offsets = route_offsets(order, momenta, self.axes)
            factors = tuple(item for i, leg in enumerate(order)
                            for item in (("e", polarizations[leg]), ("p", offsets[i])))
            for blade, extra, monomial, weight in self.branch(0, factors)[self.degree]:
                if blade:
                    continue
                powers = self.powers(monomial)
                jets = tadpole_jet(4+extra, powers[:self.axes], powers[self.k_squared], self.axis_signs)
                for eps, value in jets.items():
                    result[eps] += 4*weight*value
        return dict(result)

    def assemble_two_loop(self, momenta, polarizations, longitudinal=False):
        """Collect terms before the vacuum integrations, with d left symbolic."""
        patterns = Counter()
        for order in routed_orders():
            i, j = order.index("k_to_l"), order.index("l_to_k")
            offsets = route_offsets(order, momenta, self.axes)
            a = branch_factors(order, offsets, polarizations, i, j)
            b = branch_factors(order, offsets, polarizations, j, i+6)
            patterns[(a, b)] += 1
        constant, linear = defaultdict(int), defaultdict(int)
        trace = self.longitudinal_trace if longitudinal else self.blade_trace
        for (a, b), multiplicity in patterns.items():
            left, right = self.branch(1, a), self.branch(0, b)
            na = sum(kind == "p" for kind, _ in a)
            nb = 6-na
            for n in range(self.degree+1):
                for blades_a, lift_a, powers_a, u in left[n]:
                    grade = blades_a.bit_count()
                    for blades_b, lift_b, powers_b, w in right[self.degree-n]:
                        for addition, factor in trace(blades_a, blades_b):
                            key = (nb+lift_b, na+lift_a, powers_a+powers_b+addition)
                            if longitudinal:
                                constant[key] += multiplicity*u*w*factor
                                continue
                            term = multiplicity*(-1)**grade*u*w*factor
                            constant[key] += (4-2*grade)*term
                            linear[key] -= 2*term
        keys = set(constant) | set(linear)
        return {k: (constant[k], linear[k]) for k in keys if constant[k] or linear[k]}

    def integrate_two_loop(self, terms, photon_power=1):
        result = defaultdict(Fraction)
        for (a, b, monomial), (const, linear) in terms.items():
            powers = self.powers(monomial)
            for epsilon, weight in moment_jet((a, b, photon_power), powers, order=2,
                                              axis_signs=self.axis_signs):
                result[epsilon] += const*weight
                if epsilon < 2:
                    result[epsilon+1] += linear*weight
        return dict(result)


def route_offsets(order, momenta, axes):
    running = (0,)*axes
    offsets = []
    for leg in order:
        if isinstance(leg, int):
            running = tuple(x+y for x, y in zip(running, momenta[leg]))
        offsets.append(running)
    assert not any(running)
    return offsets


def branch_factors(order, offsets, polarizations, start, end):
    factors = [("p", offsets[start])]
    for index in range(start+1, end):
        leg = order[index % 6]
        factors.extend((("e", polarizations[leg]), ("p", offsets[index % 6])))
    return tuple(factors)


def mass_renormalized(one, two, degree):
    """Bare and counterterm in units of exp(2γϵ)*Gamma(ϵ-1)^2/4."""
    generator = (degree+2*EPSILON)*(EPSILON-1)*(3-2*EPSILON)/(1-2*EPSILON)
    counterterm = exact_series(generator*sum(v*EPSILON**n for n, v in one.items()))
    renormalized = {n: counterterm.get(n, 0)-two.get(n, 0) for n in range(-3, 3)}
    return counterterm, renormalized


def calculate(momenta, polarizations, signs, degree):
    if any(s not in (-1, 1) for s in signs):
        raise ValueError("external basis metric must be ±1")
    if any(len(v) != len(signs) or any(not isinstance(x, Integral) for x in v)
           for v in (*momenta, *polarizations)) or len(momenta) != len(polarizations) or len(momenta) != 4:
        raise ValueError("use four integer momenta and four integer polarizations in the specified basis")
    reduction = Reduction(signs, degree)
    one = reduction.integrate_one_loop(momenta, polarizations)
    print("one_loop_over_tadpole", one, flush=True)
    assembled = reduction.assemble_two_loop(momenta, polarizations)
    print("bare_monomials", len(assembled), flush=True)
    two = reduction.integrate_two_loop(assembled)
    print("two_loop_over_tadpole_squared", two, flush=True)
    ct, ren = mass_renormalized(one, two, degree)
    print("counterterm_over_tadpole_squared", ct, flush=True)
    print("bare_plus_counterterm_jet", ren, flush=True)
    return -one.get(1, 0), ren


def setup(kinematics):
    if kinematics == "collinear":
        p = ((1, 0), (1, 0), (-1, 0), (-1, 0))
        e = ((0, 1),)*4
        signs, scale = (1, 1), 1
    elif kinematics == "real-right-angle":
        p = ((1, 1, 0, 0), (1, -1, 0, 0), (-1, 0, -1, 0), (-1, 0, 1, 0))
        e = ((0, 0, 0, 1),)*4
        signs, scale = (-1, 1, 1, 1), 1
    elif kinematics == "virtual-interior":
        p = ((12, 0, 0, 0), (-3, -3, 0, 0), (-4, 0, -4, 0), (-5, 3, 4, 0))
        e = ((0, 0, 0, 1),)*4
        signs, scale = (-1, 1, 1, 1), 12
    else:
        p = ((4, 0, 0, 0), (-2, -2, 0, 0), (-1, 1, 0, 0), (-1, 1, 0, 0))
        x, y = (0, 0, 1, 0), (0, 0, 0, 1)
        if kinematics == "virtual-x":
            e = (x,)*4
        elif kinematics == "virtual-y":
            e = (x, x, y, y)
        else:
            e = (x, x, (0, 0, 1, 1), (0, 0, 3, 8))
        signs, scale = (-1, 1, 1, 1), 4
    return p, e, signs, scale


def finite_amplitudes(kinematics, degree, ward_leg=None):
    p, e, signs, scale = setup(kinematics)
    if ward_leg is not None:
        e = tuple(p[i] if i == ward_leg else v for i, v in enumerate(e))
    one, renormalized = calculate(p, e, signs, degree)
    assert all(v == 0 for k, v in renormalized.items() if k < 2), renormalized
    final = Fraction(renormalized[2], 4*scale**degree)
    one = Fraction(one, scale**degree)
    print("one_loop_finite", one, "two_loop_finite", final, float(final))
    if ward_leg is not None:
        assert one == final == 0
    return one, final


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, choices=(4, 6, 8), default=4)
    parser.add_argument("--kinematics", choices=("collinear", "real-right-angle", "virtual-x",
                                                 "virtual-y", "virtual-projector", "virtual-interior"),
                        default="collinear")
    parser.add_argument("--ward-leg", type=int, choices=range(4))
    parser.add_argument("--internal-longitudinal", action="store_true")
    options = parser.parse_args()
    if options.internal_longitudinal:
        if options.ward_leg is not None:
            parser.error("use one Ward check per invocation")
        p, e, signs, _ = setup(options.kinematics)
        reducer = Reduction(signs, options.degree)
        terms = reducer.assemble_two_loop(p, e, longitudinal=True)
        jet = reducer.integrate_two_loop(terms, photon_power=2)
        assert not any(jet.values()), jet
        print("internal_longitudinal_monomials", len(terms), "zero_Laurent_coefficients_through_finite_part")
        return
    one, final = finite_amplitudes(options.kinematics, options.degree, options.ward_leg)
    if options.ward_leg is not None:
        return
    if options.degree == 4 and options.kinematics == "collinear":
        assert one == -Fraction(16, 15)
        assert final == one*Fraction(40, 9)
    if options.kinematics == "real-right-angle":
        expected = {4: (Fraction(-32, 15), Fraction(-256, 27)),
                    6: (Fraction(16, 315), Fraction(1, 15)),
                    8: (Fraction(-68, 175), Fraction(-478201, 183750))}
        assert (one, final) == expected[options.degree]


if __name__ == "__main__":
    main()
