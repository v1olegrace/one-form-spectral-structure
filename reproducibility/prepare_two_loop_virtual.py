"""Generate the sewn QED four-photon integrand and check its hard Taylor expansion."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations

import numpy as np

from three_photon_amplitude import G

EUCLIDEAN_GAMMA = np.array([G[0], *(1j*G[i] for i in range(1, 4))])
IDENTITY = np.eye(4, dtype=complex)


def routed_orders():
    """Fix external leg 0 and identify the exchanged internal endpoints."""
    for perm in permutations((1, 2, 3)):
        for first, second in combinations(range(1, 6), 2):
            external = iter(perm)
            yield (0, *("k_to_l" if j == first else "l_to_k" if j == second
                        else next(external) for j in range(1, 6)))


def route(order, momenta, k, ell):
    """Return hard base and soft shift after each vertex for incoming momenta."""
    shift = np.zeros(4, dtype=momenta.dtype)
    base, routing = k, []
    for vertex in order:
        if vertex == "k_to_l":
            base = ell
        elif vertex == "l_to_k":
            base = k
        else:
            shift = shift + momenta[vertex]
        routing.append((base, shift))
    assert np.allclose(shift, 0, atol=1e-14) and base is k
    return routing


def slash(momentum):
    return np.einsum("a,aij->ij", momentum, EUCLIDEAN_GAMMA)


def propagator(p, mass=1):
    """Euclidean propagator. np.dot supplies the analytic bilinear form."""
    return (mass*IDENTITY - 1j*slash(p))/(mass**2 + np.dot(p, p))


def propagator_coefficients(base, shift, order, mass):
    """Inverse scalar quadratic by recurrence, times the linear spin numerator."""
    constant = mass**2 + np.dot(base, base)
    linear, quadratic = 2*np.dot(base, shift), np.dot(shift, shift)
    scalar = [1/constant, -linear/constant**2]
    for _ in range(2, order + 1):
        scalar.append(-(linear*scalar[-1]+quadratic*scalar[-2])/constant)
    n0, n1 = mass*IDENTITY - 1j*slash(base), -1j*slash(shift)
    return [n0*scalar[0], *(n0*scalar[j]+n1*scalar[j-1] for j in range(1, order+1))]


def vertex_matrices(order, eps, gamma):
    return [gamma if isinstance(leg, str) else eps[leg] for leg in order]


def product_series(left, right, order):
    return [sum(left[j] @ right[n-j] for j in range(n+1)) for n in range(order+1)]


def diagram_coefficients(order, routing, eps, terms, mass):
    def contract(gamma):
        vertices = vertex_matrices(order, eps, gamma)
        factors = [[vertex @ coefficient for coefficient in series]
                   for vertex, series in zip(vertices, props)]
        result = factors[0]
        for factor in factors[1:]:
            result = product_series(result, factor, terms)
        return np.trace(np.asarray(result), axis1=-1, axis2=-2)

    props = [propagator_coefficients(base, shift, terms, mass) for base, shift in routing]
    return sum(contract(gamma) for gamma in EUCLIDEAN_GAMMA)


def direct_diagram(angle_lambda, order, routing, eps, mass):
    """Evaluate the six unexpanded propagators on a complex Taylor contour."""
    propagators = [propagator(base+angle_lambda*shift, mass) for base, shift in routing]
    total = 0j
    for gamma in EUCLIDEAN_GAMMA:
        vertices = vertex_matrices(order, eps, gamma)
        matrix = IDENTITY
        for vertex, prop in zip(vertices, propagators):
            matrix = (matrix @ vertex) @ prop
        total += np.trace(matrix)
    return total


def check_local_ward(k, p):
    before, after = propagator(k), propagator(k+p)
    return float(np.max(np.abs(before @ (1j*slash(p)) @ after - before + after)))


def contracted_dirac_trace(between, outside, gram):
    """Return (constant, linear in d) of tr(gamma_mu A gamma_mu B), tr(1)=4.

    A and B are words of slashed vectors. gram[i][j] may be an exact symbol
    for any hard or external scalar product.
    """
    @lru_cache(maxsize=None)
    def trace(word):
        if not word:
            return 4
        if len(word) % 2:
            return 0
        return sum((-1)**(j-1)*gram[word[0]][word[j]]*trace(word[1:j]+word[j+1:])
                   for j in range(1, len(word)))

    parity = (-1)**len(between)
    constant = 2*sum(
        (-1)**i*trace(between[:i]+between[i+1:]+(label,)+outside)
        for i, label in enumerate(between)
    )
    return constant, parity*trace(between+outside)


def check_contracted_trace():
    """Independent explicit Euclidean Clifford representations at d=4 and d=6."""
    pauli_x = np.array([[0, 1], [1, 0]])
    pauli_y = np.array([[0, -1j], [1j, 0]])
    pauli_z = np.diag([1, -1])
    gamma6 = np.array([*(np.kron(g, pauli_z) for g in EUCLIDEAN_GAMMA),
                       np.kron(IDENTITY, pauli_x), np.kron(IDENTITY, pauli_y)])
    vectors = np.array([[1, 2, 0, -1, 0, 1], [1, 0, -2, 1, 2, 0],
                        [0, -1, 1, 1, 2, -1], [2, 1, 0, 2, -1, 0]])
    for gamma in (EUCLIDEAN_GAMMA, gamma6):
        dimension = len(gamma)
        selected = vectors[:, :dimension]
        gram = selected @ selected.T
        slashes = np.einsum("va,aij->vij", selected, gamma)
        for a, b in (((), ()), ((0,), (1,)), ((0, 1), (2, 3)),
                     ((0, 2, 0), (1, 3, 2)), ((0, 1, 2, 3), (2, 0))):
            matrices = [np.eye(gamma.shape[-1], dtype=complex) for _ in range(2)]
            for word, matrix in zip((a, b), matrices):
                for label in word:
                    matrix[:] = matrix @ slashes[label]
            direct = 4/gamma.shape[-1] * sum(
                np.trace(g @ matrices[0] @ g @ matrices[1]) for g in gamma
            )
            constant, coefficient = contracted_dirac_trace(a, b, gram)
            assert direct == constant + dimension*coefficient
    print("dimension_generic_dirac_trace_checks", 10)


def check_at_point(momenta, polarizations, k, ell):
    """Compare all Taylor coefficients through λ⁶ with direct contour extraction."""
    inputs = np.array(momenta, dtype=float)
    eps = list(map(slash, polarizations))
    orders = list(routed_orders())
    routes = [route(order, inputs, k, ell) for order in orders]
    chord_sq = np.dot(k-ell, k-ell)
    degree = 6
    coefficients = sum(diagram_coefficients(order, routing, eps, degree, 1)
                       for order, routing in zip(orders, routes)) / chord_sq
    samples = 96
    radius = 0.45
    # For the two tested fixtures, every shifted propagator is analytic on
    # and inside this contour by a strict triangle inequality.
    for routing in routes:
        for base, shift in routing:
            assert 2*radius*abs(np.dot(base, shift))+radius**2*np.dot(shift, shift) < 1+np.dot(base, base)
    circle = radius*np.exp(2j*np.pi*np.arange(samples)/samples)
    direct = [sum(direct_diagram(z, order, routing, eps, 1)
                  for order, routing in zip(orders, routes)) / chord_sq for z in circle]
    contour_coefficients = np.fft.fft(direct)[:degree+1]/samples/radius**np.arange(degree+1)
    error = np.max(np.abs(coefficients-contour_coefficients))
    assert error < 2e-11
    local_ward = max(check_local_ward(k, p) for p in inputs)
    assert local_ward < 1e-13
    return coefficients, error, local_ward


def main():
    counts = Counter(order.index("l_to_k")-order.index("k_to_l") for order in routed_orders())
    chord_distance = Counter()
    for distance, count in counts.items():
        chord_distance[min(distance, 6-distance)] += count
    assert dict(chord_distance) == {1: 24, 2: 24, 3: 12}
    print("total", sum(chord_distance.values()), "chord_classes", sorted(chord_distance.items()))
    check_contracted_trace()
    p = np.array([[.3, .2, -.1, .4], [-.2, .05, .12, -.2],
                  [.1, -.18, .21, -.09], [-.2, -.07, -.23, -.11]])
    k = np.array([.4, -.25, .55, .2])
    ell = np.array([-.35, .5, -.2, .15])
    for label, external in (("fixture_A", p), ("fixture_B", np.roll(p, 1, axis=1)*.85)):
        coefficients, error, ward = check_at_point(external, IDENTITY.real, k, ell)
        print(label, "integrand_p4", coefficients[4], "integrand_p6", coefficients[6],
              "max_contour_disagreement", error, "local_ward_disagreement", ward)


if __name__ == "__main__":
    main()
