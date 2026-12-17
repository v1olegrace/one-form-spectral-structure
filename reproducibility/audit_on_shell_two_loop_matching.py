"""Match the real-photon p^6 controls and project this part into the 3-photon cut.

Conventions: all momenta incoming, g=(+---), amplitudes stripped as -iM.
The project box J has the opposite sign to this stripped physical amplitude.
The O3, O4, O6, O7 contractions are from Pascalutsa, Pauk and Vanderhaeghen,
arXiv:1204.0740, Eq. (24). Their two real-photon structures alone do not
span the general non-forward amplitude. The third structure OD is from
Dicus, Kao and Repko, arXiv:hep-ph/9709415, Eq. (14). Controls for one and
two loops are Ajjath, Chaubey and Shao, arXiv:2604.00099v2, Eqs. (22)-(23).
"""

from fractions import Fraction
from itertools import permutations, product

import numpy as np
import sympy as sp

from audit_three_photon_s5 import eh_invariant_parts
from three_photon_amplitude import (
    box, decay_kinematics, lagrangian_amplitudes, scattering_kinematics, simplex_rule,
)
from three_photon_window import BASIS, CONFIGS, _three_body

METRIC = np.array([1, -1, -1, -1])
PERMUTATIONS = tuple(permutations(range(4)))
HELICITIES = ("++++", "-+++", "--++", "+-+-", "+--+")
MOMENTS = sp.Matrix([sp.Rational(1, d) for d in (2, 8, 120, 30, 420)])
C1_EXACT = sp.Rational(67, 97977600)  # audit_exact_virtual_projection.py


def amplitudes(p, e):
    """Return O3, O4, OD, O6, O7 and the leading EH amplitude."""
    p, e = np.asarray(p), np.asarray(e)
    lower_p = p*METRIC
    gram = lower_p @ p.T
    strength = (p[:, :, None]*e[:, None, :] - e[:, :, None]*p[:, None, :])*METRIC
    pairs = {(i, j): strength[i] @ strength[j] for i, j in product(range(4), repeat=2)}
    traces = {ij: np.trace(pair) for ij, pair in pairs.items()}
    result = [0]*6
    for i, j, k, l in PERMUTATIONS:
        products = traces[i, j]*traces[k, l]
        chain = np.trace(pairs[i, j] @ pairs[k, l])
        contracted = lower_p[i] @ pairs[k, l] @ p[i]
        result[0] -= gram[i, j]*chain
        result[1] -= gram[i, j]*products
        result[2] += traces[i, j]*contracted
        result[3] -= gram[i, i]*chain
        result[4] -= gram[i, i]*products
        result[5] += 14*chain - 5*products
    return (*result[:5], result[5]/Fraction(180))


def on_shell_reference(s, t, u):
    """Return LO p^4, LO p^6, NLO p^4, NLO p^6 for the five helicities."""
    q = s*s+t*t+u*u
    p = s*t*u
    crossed = (s, u, t)
    return np.asarray([
        (-q/15, -2*p/63, -5*q/12, -49*p/180),
        (0, -p/315, 0, -53*p/2700),
        *((11*x*x/45, 4*x**3/315, 391*x*x/324, 1849*x**3/16200)
          for x in crossed),
    ])


def check_matching():
    """Solve exactly at 90 degrees, independently check at two more angles."""
    expected_matrix = sp.Matrix([
        [sp.Rational(-3, 4), -3, 0],
        [0, 0, sp.Rational(3, 4)],
        [0, -4, 0],
    ])
    p, pols = scattering_kinematics(0, omega=0.5)
    rational_p = [[sp.Rational(float(v)) for v in k] for k in p]
    exact_rows = []
    for helicity in HELICITIES[:3]:
        # Leave out 1/sqrt(2) on each of the four legs, then divide by four.
        polarizations = [[int(x)+(1 if h=='+' else -1)*sp.I*int(y)
                          for x, y in zip(*axes)] for axes, h in zip(pols, helicity)]
        exact_rows.append([sp.simplify(v/4) for v in amplitudes(rational_p, polarizations)[:3]])
    at_right_angle = sp.Matrix(exact_rows)
    assert expected_matrix == at_right_angle
    lo = at_right_angle.inv()*sp.Matrix([sp.Rational(-2, 252), sp.Rational(-1, 1260), sp.Rational(4, 315)])
    nlo = at_right_angle.inv()*sp.Matrix([sp.Rational(-49, 720), sp.Rational(-53, 10800), sp.Rational(1849, 16200)])
    worst = 0.0
    for angle in (0.0, 0.31, 0.8):
        p, pols = scattering_kinematics(angle, omega=0.5)
        s, t, u = ((p[i]+p[j]) @ ((p[i]+p[j])*METRIC) for i, j in ((0, 1), (1, 2), (0, 2)))
        for row, (helicity, ref) in enumerate(zip(HELICITIES, on_shell_reference(s, t, u))):
            pol = [(axes[0]+(1 if h == '+' else -1)*1j*axes[1])/np.sqrt(2)
                   for axes, h in zip(pols, helicity)]
            values = np.asarray(amplitudes(p, pol), dtype=complex)
            parts = -eh_invariant_parts(p, pol)
            if angle == 0 and row < 3:
                assert np.max(abs(values[:3]-np.asarray(at_right_angle.row(row), dtype=float))) < 1e-13
            model = np.array([
                values[5], values[:3] @ np.asarray(lo, dtype=float).ravel(),
                parts @ np.array([40/9, 1315/252]), values[:3] @ np.asarray(nlo, dtype=float).ravel(),
            ])
            worst = max(worst, np.max(abs(model-ref)), np.max(abs(values[3:5])))
    assert worst < 2e-13
    print("exact_matched_coefficients_1L_2L", list(lo), list(nlo))
    print("max_matching_error", f"{worst:.4g}")
    return nlo


def exact_projection():
    """Integrate the polynomial interferent using seven rational Dalitz points."""
    evaluation_rows = []
    values = []
    for config in CONFIGS:
        q, final, (a, b, c) = _three_body(*config)
        e2, e3 = a*b+b*c+c*a, a*b*c
        evaluation_rows.append([1, e2, e3, e2**2, e2*e3])
        p = np.array([q] + [[-x for x in k] for k in final], dtype=object)
        summed = [Fraction(0)]*5
        for labels in product(range(4), repeat=4):
            signs = int(np.prod(METRIC[list(labels)]))
            *ops, eh = amplitudes(p, [BASIS[i] for i in labels])
            for i, op in enumerate(ops):
                summed[i] += 2*signs*eh*op
        values.append([v/(4608*q[0]**10) for v in summed])
    fit = sp.Matrix(evaluation_rows)
    targets = sp.Matrix(values)
    coefficients = fit[:5, :].inv()*targets[:5, :]
    assert fit*coefficients == targets
    return (MOMENTS.T*coefficients).T


def check_virtual_one_loop():
    """Compare the independent one-loop box to DKR plus the virtual terms."""
    worst = 0.0
    worst_basis = 0.0
    basis_coeffs = np.array([22/945, -1/315, -1/945, -59/945, 1/45])
    for point in ((1/3, 1/3, 1/3), (0.15, 0.35, 0.5), (0.07, 0.21, 0.72)):
        p, pols = decay_kinematics(1.0, point)
        coeffs = box(p, pols, simplex_rule(5), kmax=6)
        for labels in product(*(range(len(axes)) for axes in pols)):
            pol = [axes[idx] for axes, idx in zip(pols, labels)]
            parts = eh_invariant_parts(p, pol)
            j6_dkr = lagrangian_amplitudes(p, pol)[1]
            predicted = j6_dkr+parts @ np.array([1/3, 5/21])
            worst = max(worst, abs(coeffs[labels][6]-predicted))
            basis_prediction = -np.asarray(amplitudes(p, pol)[:5]) @ basis_coeffs
            worst_basis = max(worst_basis, abs(coeffs[labels][6]-basis_prediction))
    assert max(worst, worst_basis) < 5e-14
    print("max_virtual_1L_residual", f"{worst:.4g}")
    print("max_virtual_1L_basis_residual", f"{worst_basis:.4g}")


def main():
    nlo = check_matching()
    weights = exact_projection()
    absolute = (weights[:3, :].T*nlo)[0]
    relative = absolute/C1_EXACT
    print("exact_projection_weights", list(weights))
    print("exact_projected_absolute_coefficient", absolute)
    print("partial_k6_using_exact_c1", relative, float(relative))
    print("weights_unfixed_c6_c7_using_exact_c1",
          *[w/C1_EXACT for w in weights[3:, :]])
    check_virtual_one_loop()


if __name__ == "__main__":
    main()
