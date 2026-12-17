"""Exact projector for the local parity-even four-photon coefficient of degree six.

For an Abelian gauge-invariant local vertex much below massive thresholds, the
quartic term of this degree consists of four F tensors and two derivatives,
modulo integration by parts. We only need its interference with the leading
Euler-Heisenberg vertex, rather than its full off-shell tensor.

Conventions: g=(+---), all momenta incoming, A=-iM with the coupling factors
removed, and the project convention J=-A. For the real-photon controls,
Ajjath--Chaubey--Shao (arXiv:2604.00099v2) Eq. (22) prints A directly, whereas
Eq. (23) prints iM and must be negated when used as A.
"""

from fractions import Fraction
from itertools import permutations, product
from math import lcm

import numpy as np
import sympy as sp

from audit_exact_virtual_projection import exact_box, exact_simplex_nodes, invariant_parts
from audit_on_shell_two_loop_matching import C1_EXACT, HELICITIES
from three_photon_amplitude import scattering_kinematics
from three_photon_window import BASIS, CONFIGS, TWO_LOOP_EH, _three_body

METRIC = np.array([1, -1, -1, -1])
ASSIGNMENTS = tuple(permutations(range(4)))

# Rational momenta with virtual invariant one, after division by four.
BOUNDARY_MOMENTA_NUMERATOR = np.array([
    [4, 0, 0, 0], [-2, 0, 0, -2], [-1, 0, 0, 1], [-1, 0, 0, 1],
])
BOUNDARY_POLARIZATIONS = np.array([
    [0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 1, 0], [0, 3, 8, 0],
])
MOMENTS = sp.Matrix([[sp.Rational(1, d) for d in (2, 8, 120, 30, 420)]])


def graph_values(p, polarizations):
    """Return the 80 Bose-symmetrized graphs and 180 times the EH amplitude.

    A parity-even metric contraction of four F tensors (degree two) and two
    momenta (degree one) decomposes into a path between the momenta and cycles
    of F tensors. The path can contain zero, one, two or four F tensors.
    With zero F, the cycles can be two of length two or one of length four.
    With three F on the path, the remaining self-trace vanishes. A pair of
    Levi-Civita tensors reduces to metric contractions. Each path graph has
    sixteen ways to choose the legs on which the two derivatives act.
    """
    strengths = (
        p[:, None, :, None]*polarizations[:, :, None, :]
        - polarizations[:, :, :, None]*p[:, None, None, :]
    )*METRIC
    n = polarizations.shape[1]
    totals = np.zeros((n, 5, 4, 4), dtype=strengths.dtype)
    eh = np.zeros(n, dtype=strengths.dtype)

    def trace(matrix):
        return np.trace(matrix, axis1=-2, axis2=-1)

    for order in ASSIGNMENTS:
        legs = list(order)
        momenta = p[legs]
        lowered = momenta*METRIC
        gram = lowered @ momenta.T
        a, b, c, d = strengths[legs]
        ab, cd = a @ b, c @ d
        four = ab @ cd

        def path(matrix):
            return lowered[None, :, :] @ matrix @ momenta.T[None, :, :]

        two_cycles = trace(ab)*trace(cd)
        four_cycle = trace(four)
        totals[:, 0] += four_cycle[:, None, None]*gram
        totals[:, 1] += two_cycles[:, None, None]*gram
        totals[:, 2] += path(a)*trace(b @ cd)[:, None, None]
        totals[:, 3] += path(ab)*trace(cd)[:, None, None]
        totals[:, 4] += path(four)
        eh += 14*four_cycle-5*two_cycles

    return totals.reshape(n, 80), eh


def check_integer_products(p, polarizations):
    """Bound every integer multiplication and reduction by an int64-safe norm."""
    scale = int(np.abs(p).max())
    pol = int(np.abs(polarizations).max())
    field_norm = 8*scale*pol
    # Row norm of F <= 8*scale*pol. The two traces of length 2 can
    # contribute up to sixteen such diagonal products to each graph term.
    bound = len(ASSIGNMENTS)*max(64*scale**2, 136)*field_norm**4
    if bound >= 2**63:
        raise OverflowError("the contraction fixture exceeds the checked int64 range")


def boundary_row():
    """One virtual leg, B=3 A_xxxx + 8 A_xxyy."""
    eps = BOUNDARY_POLARIZATIONS[:, None, :]
    p = BOUNDARY_MOMENTA_NUMERATOR
    check_integer_products(p, eps)
    graph, _ = graph_values(p, eps)
    return [Fraction(int(x), 4**6) for x in graph[0]]


def on_shell_rows():
    """The same helicity phase convention as audit_on_shell_two_loop_matching."""
    p, pols = scattering_kinematics(0, omega=0.5)
    p = 2*np.asarray(p)
    assert np.array_equal(p, np.rint(p))
    p = p.astype(np.int64)
    e = []
    for helicity in HELICITIES[:3]:
        row = []
        for (a, b), h in zip(pols, helicity):
            assert np.array_equal(a, np.rint(a)) and np.array_equal(b, np.rint(b))
            sign = 1 if h == "+" else -1
            row.append([int(x)+sign*sp.I*int(y) for x, y in zip(a, b)])
        e.append(row)
    eps = np.asarray(e, dtype=object).transpose(1, 0, 2)
    cols, _ = graph_values(p, eps)
    # Six powers of p/2 and 1/sqrt(2) on each of the four polarizations.
    return [[sp.simplify(v)/(4*2**6) for v in line] for line in cols]


def dalitz_interferences():
    """Evaluate all polynomials of degree at most five and integrate exactly."""
    basis, values = [], []
    configurations = list(product(range(4), repeat=4))
    polarizations = np.array([[BASIS[i] for i in ids]
                              for ids in configurations]).transpose(1, 0, 2)
    weights = [int(np.prod(METRIC[list(ids)])) for ids in configurations]

    for fixture in CONFIGS:
        q, photons, (a, b, c) = _three_body(*fixture)
        e2, e3 = a*b+b*c+c*a, a*b*c
        basis.append([1, e2, e3, e2**2, e2*e3])
        momenta = [q, *[[-value for value in k] for k in photons]]
        scale = lcm(*(Fraction(x).denominator for p in momenta for x in p))
        p = np.array([[int(scale*x) for x in k] for k in momenta])
        check_integer_products(p, polarizations)
        cols, eh = graph_values(p, polarizations)
        numerator_weights = [int(h)*w for h, w in zip(eh, weights)]
        # Convert products to Python integers before summing. Coupling factors
        # removed: 2/4608 from the interference and 1/180 from A_EH.
        norm = 2304*180*int(p[0, 0])**10
        values.append([
            Fraction(sum(int(c)*weight for c, weight in zip(op, numerator_weights)), norm)
            for op in cols.T
        ])

    x = sp.Matrix(basis)
    y = sp.Matrix(values)
    interpolants = x[:5, :].inv()*y[:5, :]
    assert x*interpolants == y
    return MOMENTS*interpolants


def verify_master_projector():
    """Check the exact row identity without presuming a five-tensor basis."""
    # With four Ward-invariant F tensors the covariant polarization sum
    # suffices, including for the virtual leg. The interferences are Lorentz
    # polynomials of degree ten, hence degree five in the Dalitz invariants
    # after normalizing by (p0^2)^5. Complete Bose symmetrization implies that
    # only the elementary symmetric generators e2,e3 remain at fixed e1=1.
    targets = dalitz_interferences()
    responses = sp.Matrix([*on_shell_rows(), boundary_row()])
    result = responses.T.gauss_jordan_solve(targets.T)[0].T
    assert responses.rank() == 4
    assert result*responses == targets
    assert tuple(result) == tuple(sp.Rational(q) for q in (
        "1/2177280", "-1/155520", "-11/14515200", "-1/259200",
    ))
    return result


def benchmark_amplitudes(projector):
    p = BOUNDARY_MOMENTA_NUMERATOR
    e = BOUNDARY_POLARIZATIONS
    j4, j6 = exact_box(p, e[None, :, :], exact_simplex_nodes())
    a4, a6 = -j4[0]/4**4, -j6[0]/4**6
    a4_nlo = -sum(a*k for a, k in zip(invariant_parts(p, e), TWO_LOOP_EH))/4**4
    assert (a4, a6, a4_nlo) == (
        Fraction(-34, 45), Fraction(-113, 630), Fraction(-311, 81),
    )
    lo = sp.Matrix([sp.Rational(q) for q in ("-1/126", "-1/1260", "4/315", a6)])
    assert (projector*lo)[0] == C1_EXACT
    # Eq. (23) in arXiv:2604.00099v2 is iM rather than A=-iM.
    boundary_unknown = sp.symbols("B")
    nlo = sp.Matrix([sp.Rational(-49, 720), sp.Rational(-53, 10800),
                     sp.Rational(1849, 16200), boundary_unknown])
    k6 = sp.expand((projector*nlo)[0]/C1_EXACT)
    assert k6 == -sp.Rational(20269, 160800)-sp.Rational(378, 67)*boundary_unknown
    return a4, a6, a4_nlo, k6


def main():
    projector = verify_master_projector()
    print("exact_graph_checks", 80, "projector_rank", 4, "weights", list(projector))
    a4, a6, a4_nlo, k6 = benchmark_amplitudes(projector)
    print("boundary_A4_1L", a4, "boundary_A6_1L", a6, "boundary_A4_2L", a4_nlo)
    print("reconstructed_c1", C1_EXACT, "two_loop_k6", k6)


if __name__ == "__main__":
    main()
