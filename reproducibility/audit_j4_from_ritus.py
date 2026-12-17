"""J4 at the virtual boundary point from the weak-field Euler-Heisenberg Lagrangian.

An independent route to the degree-four boundary amplitudes that the two-loop
integrator returns (audit_completed_s5.py: |J4^(1)| = 34/45, |J4^(2)| = 311/81).
It imports no repository function. Inputs:

* the boundary point: incoming momenta (4,0,0,0), (-2,0,0,-2), (-1,0,0,1), (-1,0,0,1)
  divided by four (first leg virtual, q^2 = m^2 = 1) and polarizations x, x, x+y, 3x+8y;
* L = (2 alpha^2/45 m^4) [(1 + (40/9) a) X^2 + 7 (1 + (1315/252) a) Y^2], X = E^2 - B^2,
  Y = E.B, a = alpha/pi (Ritus 1975 for the two-loop factors);
* the loop measure of the project, d^4k/pi^2 instead of d^4k/(2 pi)^4, a factor 16 pi^2,
  with the couplings e^4 and the factor a of the two-loop term removed.

At degree four a virtual leg enters only through its field strength, so the local
quartic form applies to it unchanged. Run: python audit_j4_from_ritus.py
"""
from itertools import permutations

import sympy as sp

ETA = sp.diag(1, -1, -1, -1)
MOMENTA = tuple(sp.Matrix(v)/4 for v in ([4, 0, 0, 0], [-2, 0, 0, -2], [-1, 0, 0, 1], [-1, 0, 0, 1]))
POLARIZATIONS = tuple(sp.Matrix(v) for v in ([0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 1, 0], [0, 3, 8, 0]))
RITUS = (sp.Rational(40, 9), sp.Rational(1315, 252))


def _dual_up(f_dn):
    """F~^{mu nu} = (1/2) eps^{mu nu rho sigma} F_{rho sigma}; the sign of eps cancels in Y^2."""
    out = sp.zeros(4, 4)
    for mu, nu, rho, sg in permutations(range(4)):
        out[mu, nu] += sp.Rational(1, 2)*sp.LeviCivita(mu, nu, rho, sg)*f_dn[rho, sg]
    return out


def quartic_parts(momenta=MOMENTA, polarizations=POLARIZATIONS):
    """(A_X, A_Y): the parts of X^2 and Y^2 linear in each of the four field strengths."""
    assert sum(momenta, sp.zeros(4, 1)) == sp.zeros(4, 1)
    assert all((p.T*ETA*e)[0] == 0 for p, e in zip(momenta, polarizations))
    up = [p*e.T - e*p.T for p, e in zip(momenta, polarizations)]
    dn = [ETA*f*ETA for f in up]
    dual = [_dual_up(f) for f in dn]
    dot = lambda a, b: sum(a[i, j]*b[i, j] for i in range(4) for j in range(4))
    pairings = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
    # X = -(1/2) F.F and Y = -(1/4) F.F~; (sum_i F_i)^4 holds each pairing 8 times.
    ax = sp.Rational(8, 4)*sum(dot(dn[i], up[j])*dot(dn[k], up[l]) for (i, j), (k, l) in pairings)
    ay = sp.Rational(8, 16)*sum(dot(dn[i], dual[j])*dot(dn[k], dual[l]) for (i, j), (k, l) in pairings)
    return ax, ay


def boundary_j4():
    """(|J4^(1)|, |J4^(2)|) in the project normalization."""
    ax, ay = quartic_parts()
    # 2 alpha^2/45 = e^4/(360 pi^2); times 16 pi^2 for the measure: 2/45.
    norm = sp.Rational(2, 45)
    one = norm*(ax + 7*ay)
    two = norm*(RITUS[0]*ax + 7*RITUS[1]*ay)
    return abs(one), abs(two)


def main():
    ax, ay = quartic_parts()
    one, two = boundary_j4()
    print("A_X", ax, "A_Y", ay)
    print("J4_one_loop", one, "J4_two_loop", two, "ratio", two/one)
    assert (one, two) == (sp.Rational(34, 45), sp.Rational(311, 81))


if __name__ == "__main__":
    main()
