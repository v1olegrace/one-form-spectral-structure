"""Exact rational one-loop normalization for the virtual p^6 projection."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import factorial, gcd, lcm, prod

import numpy as np
import sympy as sp

from three_photon_amplitude import ETA, G
from three_photon_window import CONFIGS, TWO_LOOP_EH, _three_body, invariant_products

PAIRS = ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2))
METRIC = tuple(map(int, ETA))


def compositions(n, size):
    """Ordered nonnegative integer tuples summing to n."""
    if size == 1:
        yield (n,)
    else:
        for head in range(n + 1):
            for tail in compositions(n-head, size-1):
                yield (head, *tail)


def exact_simplex_nodes(degree=6):
    """Rational cubature checked against all barycentric monomials of the requested degree."""
    nodes = []
    level = degree//2
    offset = 4+2*level
    for i in range(level+1):
        denominator = offset-2*i
        weight = Q((-1)**i * denominator**(2*level+1),
                   2**(2*level)*factorial(i)*factorial(offset-i))
        for beta in compositions(level-i, 4):
            nodes.append((tuple(2*j+1 for j in beta), denominator, weight))
    for n in range(degree+1):
        for powers in compositions(n, 4):
            measured = sum(weight * prod(Q(x, denominator)**j for x, j in zip(xs, powers))
                           for xs, denominator, weight in nodes)
            exact = Q(prod(factorial(j) for j in powers), factorial(n+3))
            assert measured == exact
    return nodes


def real_form(matrix):
    """Real integer block representation of a Gaussian-integer matrix."""
    real, imag = matrix.real.astype(np.int64), matrix.imag.astype(np.int64)
    return np.block([[real, -imag], [imag, real]])


GAMMA = np.array([real_form(matrix) for matrix in G])
UNIT = np.eye(8, dtype=np.int64)


def slash(vector):
    return np.einsum("...a,aij->...ij", np.asarray(vector)*np.asarray(METRIC), GAMMA)


def polarization_batch(momenta):
    """Spatial transverse bases with exact norms for the three massless legs."""
    axes = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
    bases = [(axes, (1, 1, 1))]
    for p in momenta[1:]:
        factor = gcd(int(p[1]), int(p[2]))
        plane, normal = (0, -p[2]//factor, p[1]//factor, 0), (0, 0, 0, 1)
        assert p[3] == 0 and p[1]**2+p[2]**2 == p[0]**2 > 0
        bases.append(((plane, normal), (int(p[0]//factor)**2, 1)))
    pols, norms = [], []
    for row in product(*(range(len(eps)) for eps, _ in bases)):
        pols.append([bases[i][0][j] for i, j in enumerate(row)])
        norms.append(prod(bases[i][1][j] for i, j in enumerate(row)))
    return np.asarray(pols, dtype=np.int64), norms


def chain_trace(vertices, slots):
    """Convert the realified trace back to the spinor trace."""
    matrix = vertices[0] @ slots[0]
    for vertex, slot in zip(vertices[1:], slots[1:]):
        matrix = (matrix @ vertex) @ slot
    trace = np.trace(matrix, axis1=-2, axis2=-1)
    assert np.all(trace % 2 == 0)
    return trace // 2


def node_polynomials(vertices, shifted, pol_count):
    """Numerators at all simplex nodes, with the powers of the node denominator removed."""
    n0 = np.zeros((5, len(shifted[0]), pol_count), dtype=np.int64)
    n2 = np.zeros((3, len(shifted[0]), pol_count), dtype=np.int64)
    for degree in range(5):
        for subset in combinations(range(4), degree):
            n0[degree] += chain_trace(vertices, [shifted[i] if i in subset else UNIT
                                                for i in range(4)])
    for i, j in combinations(range(4), 2):
        remaining = [k for k in range(4) if k not in (i, j)]
        for degree in range(3):
            for subset in combinations(remaining, degree):
                slots = [shifted[k] if k in subset else UNIT for k in range(4)]
                for g, sign in zip(GAMMA, METRIC):
                    slots[i], slots[j] = g, g
                    n2[degree] += sign * chain_trace(vertices, slots)
    t4 = np.zeros(pol_count, dtype=np.int64)
    for a, b, c, d in PAIRS:
        for (g, sign_g), (h, sign_h) in product(zip(GAMMA, METRIC), repeat=2):
            slots = [None]*4
            slots[a] = slots[b] = g
            slots[c] = slots[d] = h
            t4 += sign_g*sign_h*chain_trace(vertices, slots)
    return n0, n2, t4


def exact_box(momenta, eps, nodes, degrees=(4, 6)):
    """Integrate the selected even degree coefficients with exact rational weights."""
    if np.abs(momenta).max() > 100 or np.abs(eps).max() > 100:
        raise ValueError("integer trace bound needs components no larger than 100")
    coefficients = [[Q(0) for _ in eps] for _ in degrees]
    xs = np.array([n[0] for n in nodes])
    denominator = np.array([n[1] for n in nodes])
    for perm in permutations(range(1, 4)):
        order = (0, *perm)
        ordered = momenta[list(order)]
        vertices = slash(eps[:, list(order)].transpose(1, 0, 2))
        k = np.array([-ordered[0], ordered[2]+ordered[3], ordered[3], np.zeros(4, dtype=int)])
        mean = xs @ k
        shifted = np.array([slash(denominator[:, None]*v-mean)[:, None, :, :] for v in k])
        vertex_norms = np.abs(vertices).sum(axis=-1).max(axis=-1)
        shift_norms = np.abs(shifted).sum(axis=-1).max(axis=(-1, -2))
        v_bound = max(prod(max(1, int(z)) for z in row) for row in vertex_norms.T)
        w_bound = max(prod(max(1, int(z)) for z in row) for row in shift_norms.T)
        worst_trace = 8 * v_bound * w_bound
        if 96*worst_trace >= 2**63:
            raise OverflowError("integer trace bound exceeds int64")
        n0, n2, t4 = node_polynomials(vertices, shifted, len(eps))
        square = lambda x: (x*x*np.asarray(METRIC)).sum(axis=-1)
        r = denominator * (xs @ square(k)) - square(mean)
        for index, degree in enumerate(degrees):
            for j, (_, denom, weight) in enumerate(nodes):
                power = int(r[j])
                for h in range(len(eps)):
                    accum = sum(int(n0[d, j, h])*(1+(degree-d)//2)*power**((degree-d)//2)
                                for d in (0, 2, 4))
                    accum -= sum(Q(int(n2[d, j, h])*power**((degree-d)//2), 2)
                                 for d in (0, 2))
                    accum += Q(int(t4[h])*power**(degree//2), 2*degree)
                    coefficients[index][h] += weight*accum/denom**degree
    return coefficients


def invariant_parts(p, e):
    """Components of J4 in the Euler-Heisenberg X**2 and Y**2 channels."""
    electric = p[:, :1]*e[:, 1:] - e[:, :1]*p[:, 1:]
    magnetic = np.cross(p[:, 1:], e[:, 1:])
    x = electric @ electric.T - magnetic @ magnetic.T
    y2 = electric @ magnetic.T + magnetic @ electric.T
    xx = sum(int(x[a, b])*int(x[c, d]) for a, b, c, d in PAIRS)
    yy = sum(int(y2[a, b])*int(y2[c, d]) for a, b, c, d in PAIRS)
    return -Q(16, 45)*xx, -Q(28, 45)*yy


def dkr_degree_six(momenta, polarizations):
    """Literal covariant continuation of Dicus–Kao–Repko's real-photon representative."""
    metric = np.asarray(METRIC)
    eta = np.diag(metric)
    fields = [np.outer(p, e)-np.outer(e, p) for p, e in zip(momenta, polarizations)]
    lowered = [eta @ f @ eta for f in fields]
    numerator = 0
    for a, b, c, d in permutations(range(4)):
        pa, pb, pc = momenta[a], momenta[b], momenta[c]
        pa_lower = pa*metric
        ff = int((lowered[a]*fields[b]).sum())
        t1 = ff * int(pa_lower @ fields[c] @ eta @ fields[d] @ pa_lower)
        t2 = 3*int(pa_lower @ pb)*ff*int((lowered[c]*fields[d]).sum())
        t3 = 11*int(pa_lower @ pc)*int(np.trace(lowered[a] @ fields[b] @ lowered[c] @ fields[d]))
        numerator += t1+t2+t3
    return -Q(numerator, 945)


def symmetric_basis(y):
    a, b, c = y
    e2, e3 = a*b+b*c+c*a, a*b*c
    return (1, e2, e3, e2**2, e2*e3)


def evaluate_configuration(config, nodes, check_ward=False):
    q, photons, dalitz = _three_body(*config)
    raw = [q, *[[-c for c in p] for p in photons]]
    factor = lcm(*(Q(c).denominator for p in raw for c in p))
    p = np.array([[int(c*factor) for c in k] for k in raw])
    eps, norms = polarization_batch(p)
    j4, j6 = exact_box(p, eps, nodes)
    forms = [invariant_parts(p, e) for e in eps]
    assert j4 == [a+b for a, b in forms]
    mass = int(p[0, 0])
    for coefficient, e, (jx, jy) in zip(j6, eps, forms):
        residual = coefficient - dkr_degree_six(p, e)
        assert residual == mass**2*(jx/3+Q(5, 21)*jy)
    if check_ward:
        for leg in range(4):
            ward = eps.copy()
            ward[:, leg] = p[leg]
            assert all(value == 0 for row in exact_box(p, ward, nodes) for value in row)
    interference = [sum(2*a*pair[i]/norm for a, pair, norm in zip(j6, forms, norms))
                    / (4608*mass**10) for i in range(2)]
    return symmetric_basis(dalitz), interference


def exact_angular_response():
    """Check the two virtual directions with integrated and Dalitz-weighted rates."""
    a, b = sp.symbols("a b")
    c = 1-a-b
    e2, e3 = a*b+b*c+c*a, a*b*c
    lx = (40*e2**2-16*e3)/9
    ly = (238*e2**2-280*e3)/9
    for config in CONFIGS:
        q, photons, (u, v, _) = _three_body(*config)
        forms = invariant_products([q, *photons])
        weights = (8, 56)
        exact = tuple(2*weights[i]*sum(forms[i][j]*weights[j] for j in range(2))/q[0]**8
                      for i in range(2))
        assert exact == (lx.subs({a: u, b: v}), ly.subs({a: u, b: v}))

    def da(f):
        polynomial = sp.Poly(f, a, b)
        return sum(w*Q(factorial(r)*factorial(t), factorial(r+t+2))
                   for (r, t), w in polynomial.terms())

    base = (lx+ly)/2
    average = da(e2*base)/da(base)
    assert average == sp.Rational(3125, 11424)
    normalized_rates = tuple(-da(v)/(4*da(base)) for v in (lx, ly))
    normalized_shapes = tuple(-da((e2-average)*v)/(4*da(base)) for v in (lx, ly))
    assert normalized_rates == (-sp.Rational(3, 34), -sp.Rational(14, 34))
    assert normalized_shapes == (-sp.Rational(11, 55488), sp.Rational(11, 55488))
    print("relative_rate_response", *normalized_rates, "angular_response", *normalized_shapes)


def main():
    nodes = exact_simplex_nodes()
    # All six interior configurations are rational; five fix the polynomial
    # and the remaining one is an exact prediction.
    samples = [evaluate_configuration(config, nodes, check_ward=index==0)
               for index, config in enumerate(CONFIGS[:-1])]
    basis = sp.Matrix([row for row, _ in samples[:5]])
    phase_space = sp.Matrix([Q(1, v) for v in (2, 8, 120, 30, 420)])
    integrated = []
    for sector in range(2):
        weights = basis.inv()*sp.Matrix([v[sector] for _, v in samples[:5]])
        assert (sp.Matrix([samples[5][0]])*weights)[0] == samples[5][1][sector]
        print("sector", sector, "polynomial", list(weights))
        integrated.append(weights.dot(phase_space))
    c0 = sp.Rational(17, 11664000)
    c1 = sum(integrated)
    k_eh = sum(a*b for a, b in zip(integrated, TWO_LOOP_EH))/c1
    print("interferences_X_Y", *integrated)
    print("c1", c1, "c1/c0", c1/c0, "k_eh", k_eh, "k_dyson", -2*c0/(15*c1))
    print("dkr_virtual_difference_delta_c1_over_c0", sp.Rational(26, 51),
          "dkr_literal_c1_over_c0", c1/c0-sp.Rational(26, 51))
    assert c1/c0 == sp.Rational(335, 714)
    assert k_eh == sp.Rational(85453, 16884)
    exact_angular_response()


if __name__ == "__main__":
    main()
