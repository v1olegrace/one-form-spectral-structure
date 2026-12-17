"""Known O(alpha**5 s**5) terms of the three-photon cut in static QED."""

from fractions import Fraction
from itertools import product

import mpmath as mp
import numpy as np

from audit_dalitz_and_charge import (
    ALPHA_DENOMINATOR, ROOT, photon_s5_radiative_sensitivity,
)
from audit_reducible_pair_order3 import moments as reducible_pair_order3
from three_photon_amplitude import (
    SERIES, box, decay_kinematics, simplex_rule, triangle_rule,
)
from three_photon_window import TWO_LOOP_EH

C0 = Fraction(17, 11664000)
C1_CHECK = C0 * Fraction(335, 714)  # E4's numerical reconstruction
K0 = Fraction(1555, 153)
DYSON_S5 = -2 * C0 / 15
PAIRINGS = ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2))


def eh_invariant_parts(momenta, polarizations):
    """Contributions to the leading box J4 from X**2 and Y**2."""
    k = np.asarray(momenta)
    e = np.asarray(polarizations)
    electric = k[:, :1]*e[:, 1:] - e[:, :1]*k[:, 1:]
    magnetic = np.cross(k[:, 1:], e[:, 1:])
    x = electric @ electric.T - magnetic @ magnetic.T
    y = (electric @ magnetic.T + magnetic @ electric.T) / 2
    return np.array([
        -16/45 * sum(x[a, b]*x[c, d] for a, b, c, d in PAIRINGS),
        -112/45 * sum(y[a, b]*y[c, d] for a, b, c, d in PAIRINGS),
    ])


def symmetric_dalitz_rule():
    """Three orbit representatives of a degree-five exact symmetric cubature."""
    import sympy as sp

    root = sp.sqrt(15)
    points = [(sp.Rational(1, 3),) * 3]
    weights = [sp.Rational(9, 80)]
    for sign in (-1, 1):
        a = (9 + sign*2*root) / 21
        points.append((a, (1-a)/2, (1-a)/2))
        weights.append((155 - sign*root) / 800)
    basis = [(1, a*b+b*c+c*a, a*b*c, (a*b+b*c+c*a)**2, (a*b+b*c+c*a)*a*b*c)
             for a, b, c in points]
    exact = [sp.Rational(1, d) for d in (2, 8, 120, 30, 420)]
    assert [sp.simplify(sum(w*v for w, v in zip(weights, entries)))
            for entries in zip(*basis)] == exact
    return [((float(a), float(b)), float(w)) for (a, b, _), w in zip(points, weights)]


def known_interference(feynman_order, dalitz_rule):
    """Return (leading, slope, EH two-loop leading, known EH/slope cross terms)."""
    rule = simplex_rule(feynman_order)
    sums = np.zeros(6)
    max_mismatch = 0.0
    for (a, b), weight in dalitz_rule:
        p, pols = decay_kinematics(1.0, (a, b, 1-a-b))
        coeffs = box(p, pols, rule, kmax=6)
        for indices in product(*(range(len(pol)) for pol in pols)):
            eh = eh_invariant_parts(p, [pol[i] for pol, i in zip(pols, indices)])
            j4, j6 = coeffs[indices][[4, 6]].real
            max_mismatch = max(max_mismatch, abs(j4 - eh.sum()))
            two_loop_j4 = np.dot(eh, np.array(TWO_LOOP_EH, dtype=float))
            sums[:4] += weight * 2*np.array([j4*j4/2, j4*j6, j4*two_loop_j4, j6*two_loop_j4])
            sums[4:] += weight * 2*j6*eh
    sums /= 4608
    assert max_mismatch < 2e-12
    assert np.isclose(sums[0], float(C0), rtol=1e-10, atol=0)
    assert np.isclose(sums[1], float(C1_CHECK), rtol=1e-10, atol=0)
    assert np.isclose(sums[2], float(C0*K0), rtol=1e-10, atol=0)
    assert np.isclose(sums[3], np.dot(sums[4:], np.array(TWO_LOOP_EH, dtype=float)),
                      rtol=1e-10, atol=0)
    return sums, max_mismatch


def polarization_1_subthreshold(s, alpha):
    """Positive timelike, on-shell-subtracted one-loop polarization, s <= 4."""
    return -2*alpha/mp.pi * mp.quad(
        lambda t: t*(1-t)*mp.log1p(-s*t*(1-t)), [0, mp.mpf(".5"), 1],
    )


def dress_spectral_polynomial(u, alpha):
    """O(alpha**5) external propagator factor applied to the six-term model."""
    # Positive Taylor coefficients: (2/n) B(n+2,n+2) for Pi1/(alpha/pi).
    # At x=2 the series is continuous. Use the closed one-loop expression there.
    def pi1(x):
        if x < mp.mpf(".01"):
            s = x*x
            return alpha/mp.pi * s/15 * mp.hyper([1, 1, 3], [2, mp.mpf("3.5")], s/4)
        v = mp.sqrt(4/x**2 - 1)
        if not v:
            return 8*alpha/(9*mp.pi)
        return alpha/(3*mp.pi)*(mp.mpf(5)/3+4/x**2-2*(1+2/x**2)*v*mp.atan(1/v))

    def integrand(x, power):
        rho = (alpha/mp.pi)**4*x**8*mp.polyval(list(reversed(SERIES)), x*x)
        return -4*x*mp.exp(-u*x)*rho*pi1(x)*(x-2)**power

    for x in map(mp.mpf, (".008", ".2", ".9", "1.9")):
        expected = polarization_1_subthreshold(x*x, alpha)
        assert abs(pi1(x)/expected - 1) < mp.mpf("1e-23")
    cuts = [0, mp.mpf(".01"), mp.mpf(".25"), mp.mpf(".5"), 1, mp.mpf("1.5"), 2]
    return [mp.quad(lambda x: integrand(x, k), cuts) for k in (0, 1)]


def main():
    regular = ((f"Gauss {nf} {nd}", nf, list(zip(*triangle_rule(nd))))
               for nf, nd in ((5, 4), (6, 5)))
    grids = [*regular, ("Dalitz grau 5, 3 orbitas", 5, symmetric_dalitz_rule())]
    for label, nf, grid in grids:
        values, mismatch = known_interference(nf, grid)
        c0, c1, mixed0, mixed1, mix_x, mix_y = values
        k_dyson = float(DYSON_S5) / c1
        print(f"{label}, max_leading_tensor_mismatch {mismatch:.8e}", flush=True)
        print("c0 c1 k0 k_eh k_dyson share_X share_Y",
              *(f"{v:.12g}" for v in (c0, c1, mixed0/c0, mixed1/c1, k_dyson, mix_x/c1, mix_y/c1)),
              flush=True)
    with mp.workdps(32):
        alpha = 1/mp.mpf(ALPHA_DENOMINATOR)
        radius = mp.mpf(ROOT)
        unit = photon_s5_radiative_sensitivity(radius, alpha)
        for label, coeff in (("known_1PI_interference", mp.mpf(mixed1/c1)),
                             ("reducible_s5", mp.mpf(k_dyson)),
                             ("known_s5_subtotal", mp.mpf(mixed1/c1+k_dyson))):
            print(label, *(mp.nstr(v*coeff, 12) for v in unit), flush=True)
        print("model_dressing_up_to_x2",
              *(mp.nstr(v, 12) for v in dress_spectral_polynomial(radius, alpha)), flush=True)
        # Enclosures from the preceding audit with the subthreshold box,
        # reducible pair at alpha**2, and irreducible pair at alpha**3 to x=3.9.
        previous = (("-.01", ("5.0108295743e-26", "5.1895209776e-26")),
                    (".01", ("-7.5095814631e-26", "-7.3370110935e-26")))
        for offset, bracket in previous:
            u = radius + mp.mpf(offset)
            mixed_eh = (mixed1/c1)*photon_s5_radiative_sensitivity(u, alpha)[1]
            dressing = dress_spectral_polynomial(u, alpha)[1]
            pair = reducible_pair_order3(u, 12, alpha/mp.pi)[1]
            print("updated_bracket", mp.nstr(u, 12),
                  *(mp.nstr(mp.mpf(d) + mixed_eh + dressing + pair, 12) for d in bracket),
                  flush=True)


if __name__ == "__main__":
    main()
