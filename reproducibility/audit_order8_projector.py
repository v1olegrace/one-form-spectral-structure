"""Exact projection of the local parity-even QED grade-eight four-photon vertex.

Scope: one virtual and three real photons. Couplings are stripped and A=-J.
The 2048 graph columns span the gauge-invariant local 4F+4-derivative vertex.
At grade eight, two paths connect the four derivatives, with disjoint cycles
of fields. The possible path lengths and cycles are
(0,0);[4], (0,0);[2,2], (0,1);[3], (0,2);[2], (1,1);[2],
(0,4);[], (1,3);[], (2,2);[]. Cycles of length one vanish identically.
Each derivative can act on any of four fields. A pair of epsilon tensors
reduces to metric contractions, while a single epsilon is parity odd.

The on-shell controls are equations (22)-(23) of arXiv:2604.00099v2.
Equation (23) is in the iM convention, which is the project's J sign.
"""

import argparse
from fractions import Fraction
from itertools import product
from math import factorial, prod

import numpy as np
import sympy as sp

from audit_complete_virtual_projector import (
    ASSIGNMENTS, BOUNDARY_MOMENTA_NUMERATOR, METRIC,
    graph_values as grade6_graph_values, on_shell_rows as grade6_onshell_rows,
)
from audit_exact_virtual_projection import exact_box, exact_simplex_nodes, polarization_batch
from audit_on_shell_two_loop_matching import HELICITIES
from integrate_two_loop_virtual import Reduction, calculate, finite_amplitudes
from three_photon_amplitude import scattering_kinematics
from three_photon_window import BASIS, CONFIGS, _three_body


EXTRA_CONFIGS = tuple(
    (a, (1, 0, 0), b, (0, 1, 0), c, (Fraction(-a, c), Fraction(-b, c), 0))
    for a, b, c in ((9, 40, 41), (20, 21, 29))
)
ON_WEIGHTS = tuple(map(Fraction, ("-277/125971200", "617/587865600", "-29/146966400")))
VIRTUAL_WEIGHTS = tuple(map(Fraction, ("1/5443200", "1/3024000", "1/4838400")))
BOUNDARY = ((4, 0, 0, 0), (-1, -1, 0, 0), (-1, -1, 0, 0), (-2, 2, 0, 0))
INTERIOR = ((12, 0, 0, 0), (-3, -3, 0, 0), (-4, 0, -4, 0), (-5, 3, 4, 0))
VIRTUAL_FIXTURES = (
    (BOUNDARY, ((0, 0, 1, 0), (0, 0, 0, 1), (0, 0, -743, 1), (0, 0, 162, 1))),
    (INTERIOR, ((0, 326, 219, 30), (0, 0, 0, 1), (0, 0, 0, 1), (0, -4, 3, 1))),
    (INTERIOR, ((0, 283, -444, 0), (0, 0, 0, 1), (0, 4, 0, 0), (0, 0, 0, 1))),
)
Y_PROJECTOR = tuple(map(Fraction, (
    "-361/125971200", "281/251942400", "19/62985600", "1/777600", "1/432000", "1/691200",
)))
Y_VIRTUAL_FIXTURES = (
    (BOUNDARY, ((0, 0, 1, 0), (0, 0, 0, 1), (0, 0, -121, 1), (0, 0, 38, 1))),
    (INTERIOR, ((0, 58, 37, 10), (0, 0, 0, 1), (0, 0, 0, 1), (0, -4, 3, 1))),
    (INTERIOR, ((0, 53, -76, 0), (0, 0, 0, 1), (0, 4, 0, 0), (0, 0, 0, 1))),
)


def graph_values(p, e, y_part=False):
    """Return degree-eight graphs and 180 times the EH amplitude or its Y component."""
    f = (p[:, None, :, None]*e[:, :, None, :]
         - e[:, :, :, None]*p[:, None, None, :])*METRIC
    if f.dtype != object:
        # Row norms bound every matrix product, trace, and open path.
        f_max = [int(np.abs(v).sum(axis=-1).max()) for v in f]
        gram_bound = int(np.abs(p).sum(axis=-1).max())*int(np.abs(p).max())
        bound = 24*max(16*gram_bound**2, 136)*prod(f_max)
        if bound >= 2**63:
            raise OverflowError("integer graph evaluation exceeds its checked capacity")
    n = e.shape[1]
    totals = np.zeros((n, 8, 4, 4, 4, 4), dtype=f.dtype)
    eh = np.zeros(n, dtype=f.dtype)

    def trace(tensor):
        return np.trace(tensor, axis1=-2, axis2=-1)

    for permutation in ASSIGNMENTS:
        legs = list(permutation)
        momenta = p[legs]
        lowered = momenta*METRIC
        gram = np.broadcast_to(lowered @ momenta.T, (n, 4, 4))
        a, b, c, d = f[legs]
        ab, cd = a @ b, c @ d
        abcd = ab @ cd

        def path(tensor):
            return lowered[None, :, :] @ tensor @ momenta.T[None, :, :]

        trace_abcd = trace(abcd)
        trace_ab_cd = trace(ab)*trace(cd)
        paths_and_cycles = (
            (gram, gram, trace_abcd), (gram, gram, trace_ab_cd),
            (gram, path(a), trace(b @ cd)), (gram, path(ab), trace(cd)),
            (path(a), path(b), trace(cd)), (gram, path(abcd), None),
            (path(a), path(b @ cd), None), (path(ab), path(cd), None),
        )
        for i, (first, second, cycles) in enumerate(paths_and_cycles):
            value = first[..., None, None]*second[:, None, None, :, :]
            totals[:, i] += value if cycles is None else value*cycles[:, None, None, None, None]
        eh += 14*trace_abcd-(7 if y_part else 5)*trace_ab_cd
    return totals.reshape(n, 2048), eh


def symmetric_basis(a, b, c):
    e2, e3 = a*b+b*c+c*a, a*b*c
    return [1, e2, e3, e2**2, e2*e3, e2**3, e3**2]


def integrate_polynomials(basis, values):
    """Exact degree-six interpolation at seven nodes and two hold-outs."""
    x, y = sp.Matrix(basis), sp.Matrix(values)
    coeffs = x[:7, :].inv()*y[:7, :]
    assert x*coeffs == y

    a, b = sp.symbols("a b")
    moments = []
    for term in symmetric_basis(a, b, 1-a-b):
        moments.append(sum(
            w*sp.Rational(factorial(i)*factorial(j), factorial(i+j+2))
            for (i, j), w in sp.Poly(term, a, b).terms()
        ))
    assert moments == list(map(sp.Rational, (
        "1/2", "1/8", "1/120", "1/30", "1/420", "31/3360", "1/5040",
    )))
    return sp.Matrix([moments])*coeffs


def integrals_over_dalitz(y_part=False):
    """Project grade-eight graphs against the leading one-loop amplitude."""
    ids = list(product(range(4), repeat=4))
    polarizations = np.array([[BASIS[i] for i in row] for row in ids]).transpose(1, 0, 2)
    signs = [int(np.prod(METRIC[list(row)])) for row in ids]
    basis, values = [], []
    for fixture in (*CONFIGS, *EXTRA_CONFIGS):
        q, photons, dalitz = _three_body(*fixture)
        p = np.array([q, *[[-v for v in k] for k in photons]])
        assert all(Fraction(v).denominator == 1 for row in p for v in row)
        graph, eh = graph_values(p.astype(np.int64), polarizations, y_part)
        weights = np.array([int(v)*w for v, w in zip(eh, signs)], dtype=object)
        denominator = 2304*180*int(p[0, 0])**12
        values.append([Fraction(int(z), denominator) for z in graph.astype(object).T@weights])
        basis.append(symmetric_basis(*dalitz))
    return integrate_polynomials(basis, values)


def onshell_rows():
    """Three existing helicities at s=1, t=u=−1/2."""
    p, polarizations = scattering_kinematics(0, omega=0.5)
    p = 2*np.asarray(p)
    assert np.array_equal(p, np.rint(p))
    e = []
    for helicity in (HELICITIES[0], HELICITIES[2], HELICITIES[3]):
        e.append([[
            int(x)+(1 if h == "+" else -1)*sp.I*int(y)
            for x, y in zip(a, b)
        ] for (a, b), h in zip(polarizations, helicity)])
    graph, _ = graph_values(p.astype(np.int64), np.array(e, dtype=object).transpose(1, 0, 2))
    return [[sp.simplify(v)/(4*2**8) for v in row] for row in graph]


def virtual_rows(fixtures=VIRTUAL_FIXTURES):
    """Three fixture rows obtained by multilinearity and planar reflection."""
    rows = []
    for momenta, polarizations in fixtures:
        graph, _ = graph_values(np.array(momenta, dtype=object),
                                np.array(polarizations, dtype=object)[:, None, :])
        rows.append([Fraction(v, momenta[0][0]**8) for v in graph[0]])
    return rows


def verify_projector():
    targets = integrals_over_dalitz()
    responses = sp.Matrix([*onshell_rows(), *virtual_rows()])
    weights = sp.Matrix([ON_WEIGHTS + VIRTUAL_WEIGHTS])
    assert responses.rank() == 6
    assert weights*responses == targets
    print("grade8_graph_checks", 2048, "rank", 6, "weights", list(weights), flush=True)
    return weights


def grade8_onshell(order):
    """Return the three A (=−iM stripped) controls at s=1, t=u=−1/2."""
    h = Fraction(1, 2)
    s, t, u = 1, -h, -h
    q = s*s+t*t+u*u
    if order == 1:
        mixed = lambda x, y, z: x*x*(91*x*x-50*y*z)/18900
        return (-q*q/945, mixed(s, t, u), mixed(u, t, s))
    a, b = Fraction(178007, 5670000), Fraction(118901, 15876000)
    mixed = lambda x, y, z: x*x*(a*x*x+b*(y*y+z*z))
    return (-Fraction(59, 5670)*q*q, mixed(s, t, u), mixed(u, t, s))


def check_real_angle():
    """Published helicity combination for four equal normal polarizations."""
    expected = []
    for order in (1, 2):
        all_plus, direct, crossed = grade8_onshell(order)
        expected.append(-4**4*(all_plus+direct+2*crossed)/2)
    assert tuple(expected) == (Fraction(-68, 175), Fraction(-478201, 183750))
    assert finite_amplitudes("real-right-angle", 8) == tuple(expected)


def integrate_virtual():
    """Optional direct exact integration of the three p8 fixture amplitudes."""
    for i, (momenta, polarizations) in enumerate(VIRTUAL_FIXTURES):
        one, jet = calculate(momenta, polarizations, (-1, 1, 1, 1), 8)
        assert not any(v for k, v in jet.items() if k < 2), jet
        scale = momenta[0][0]**8
        result = (Fraction(one, scale), Fraction(jet[2], 4*scale))
        print("virtual_fixture", i+1, "J8_1L", result[0], "J8_2L", result[1], flush=True)
        yield result


def grade6_self_interference():
    """Compute 2<J6^(1),J6^(2)> with an independent exact graph projector."""
    nodes = exact_simplex_nodes()
    basis, values = [], []
    for fixture in (*CONFIGS, *EXTRA_CONFIGS):
        q, photons, dalitz = _three_body(*fixture)
        p = np.array([q, *[[-v for v in k] for k in photons]])
        assert all(Fraction(v).denominator == 1 for row in p for v in row)
        p = p.astype(np.int64)
        pols, norms = polarization_batch(p)
        _, j6 = exact_box(p, pols, nodes)
        scale = 2304*int(q[0])**12
        weights = np.array([-j/Fraction(scale*n) for j, n in zip(j6, norms)], dtype=object)
        graph, _ = grade6_graph_values(p, pols.transpose(1, 0, 2))
        values.append(list(graph.astype(object).T@weights))
        basis.append(symmetric_basis(*dalitz))
    row = integrate_polynomials(basis, values)

    x, y = (0, 1, 0, 0), (0, 0, 1, 0)
    eps = np.array(((x,)*4, (x, x, y, y))).transpose(1, 0, 2)
    virtual, _ = grade6_graph_values(BOUNDARY_MOMENTA_NUMERATOR, eps)
    responses = sp.Matrix([
        *grade6_onshell_rows(), *[[Fraction(int(v), 4**6) for v in line] for line in virtual],
    ])
    weights = responses.T.gauss_jordan_solve(row.T)[0].T
    assert weights*responses == row
    assert list(weights) == list(map(sp.Rational, (
        "19/228614400", "-359/228614400", "-1/6096384", "-17/5443200", "-89/12700800",
    )))
    # Ajjath et al. Eq. (23) and the integrated virtual-x/y controls.
    renormalized = sp.Matrix(list(map(sp.Rational, (
        "-49/720", "-53/10800", "1849/16200", "-1699/25920", "-647/5184",
    ))))
    result = (weights*renormalized)[0]
    assert result == sp.Rational(655913, 617258880000)
    print("degree6_interference_with_J6_1L", result, flush=True)
    return result


def eh_interference():
    """Compute 2<J8^(1),J4^(2)> by independently projecting the EH Y component."""
    target = integrals_over_dalitz(y_part=True)
    responses = sp.Matrix([*onshell_rows(), *virtual_rows(Y_VIRTUAL_FIXTURES)])
    assert responses.rank() == 6
    assert sp.Matrix([Y_PROJECTOR])*responses == target

    amplitudes = list(grade8_onshell(1))
    reduction = Reduction((-1, 1, 1, 1), 8)
    for p, e in Y_VIRTUAL_FIXTURES:
        one = reduction.integrate_one_loop(p, e)
        # J=-one[1] because the factored Gamma(epsilon−1) starts at −1/epsilon.
        # The graph projector uses A=-J.
        amplitudes.append(Fraction(one[1], p[0][0]**8))
    exact_y = sum(w*a for w, a in zip(Y_PROJECTOR, amplitudes))
    exact_x = Fraction(131, 914457600)-exact_y
    assert (exact_x, exact_y) == (Fraction(331, 10287648000), Fraction(653, 5878656000))
    result = Fraction(40, 9)*exact_x+Fraction(1315, 252)*exact_y
    assert result == Fraction(71369, 98761420800)
    print("degree8_interference_J4_X,Y,2L", exact_x, exact_y, result, flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--real-control", action="store_true")
    parser.add_argument("--compute-virtual", action="store_true")
    parser.add_argument("--self-interference", action="store_true")
    parser.add_argument("--eh-interference", action="store_true")
    options = parser.parse_args()
    verify_projector()
    if options.real_control:
        check_real_angle()
    if options.compute_virtual:
        fixtures = tuple(integrate_virtual())
        expected = (Fraction(131, 914457600), Fraction(1867001, 1646023680000))
        for order in (1, 2):
            coefficients = (*grade8_onshell(order), *[-row[order-1] for row in fixtures])
            projected = sum(w*z for w, z in zip(ON_WEIGHTS + VIRTUAL_WEIGHTS, coefficients))
            assert projected == expected[order-1]
            print("degree8_interference_with_J4_1L", order, projected, flush=True)
    if options.self_interference:
        grade6_self_interference()
    if options.eh_interference:
        eh_interference()


if __name__ == "__main__":
    main()
