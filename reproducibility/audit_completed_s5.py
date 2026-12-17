"""Reproduce the integrated O((alpha/pi)**5 s**5) three-photon coefficients."""

from fractions import Fraction as Q

import mpmath as mp
import numpy as np

from audit_complete_virtual_projector import benchmark_amplitudes, verify_master_projector
from audit_dalitz_and_charge import ALPHA_DENOMINATOR, ROOT, photon_s5_radiative_sensitivity
from audit_on_shell_two_loop_matching import C1_EXACT, amplitudes, check_matching, exact_projection
from integrate_two_loop_virtual import finite_amplitudes, setup


def report_profiles(increment, dressed):
    """Update the tested radii from the edition 02 enclosures."""
    previous = (
        ("-.01", "4.430513028532755e-26", "4.609204431832755e-26"),
        (".01", "-8.08197056950506e-26", "-7.909400199905061e-26"),
    )
    with mp.workdps(35):
        alpha = 1/mp.mpf(ALPHA_DENOMINATOR)
        u0 = mp.mpf(ROOT)
        incremental = mp.mpf(increment.numerator)/increment.denominator
        total = mp.mpf(dressed.numerator)/dressed.denominator
        phi_unit, slope_unit = photon_s5_radiative_sensitivity(u0, alpha)
        print("u0_s5_dressed_phi_d", mp.nstr(total*phi_unit, 14), mp.nstr(total*slope_unit, 14))
        print("u0_increment_since_edition02_phi_d",
              mp.nstr(incremental*phi_unit, 14), mp.nstr(incremental*slope_unit, 14))
        for delta, lower, upper in previous:
            u = u0+mp.mpf(delta)
            _, weight = photon_s5_radiative_sensitivity(u, alpha)
            shift = incremental*weight
            print("u_updated_lower_upper", mp.nstr(u, 13),
                  mp.nstr(mp.mpf(lower)+shift, 14), mp.nstr(mp.mpf(upper)+shift, 14))


def main():
    projector = verify_master_projector()
    a4, a6, a4_nlo, formula = benchmark_amplitudes(projector)
    assert finite_amplitudes("virtual-projector", 4) == (-a4, -a4_nlo)
    leading, boundary_j = finite_amplitudes("virtual-projector", 6)
    assert leading == -a6 and boundary_j == Q(30977, 25920)
    # The published projector variables are A = -J.
    k6 = Q(formula.subs("B", -boundary_j))
    assert k6 == Q(177321, 26800)

    b3, b4, b_d = map(Q, check_matching())
    _, j_x = finite_amplitudes("virtual-x", 6)
    _, j_y = finite_amplitudes("virtual-y", 6)
    assert boundary_j == 3*j_x+8*j_y
    b6 = 4*(-j_y+b3/8+b_d/4)
    b7 = -j_x+b3/8+3*b_d/4-b6/2
    coefficients = (b3, b4, b_d, b6, b7)
    assert (b6, b7) == (Q(-121, 300), Q(5081, 32400))
    weights = list(map(Q, exact_projection()))
    absolute = sum(w*b for w, b in zip(weights, coefficients))
    c1 = Q(C1_EXACT)
    assert absolute/c1 == k6
    previous_representative = sum(w*b for w, b in zip(weights[:3], coefficients[:3]))/c1
    p, e, _, scale = setup("virtual-interior")
    p = np.array([[Q(component, scale) for component in row] for row in p], dtype=object)
    prediction = -sum(w*b for w, b in zip(amplitudes(p, e)[:5], coefficients))
    assert finite_amplitudes("virtual-interior", 6) == (Q(31, 2268), prediction)
    assert prediction == Q(4679, 58320)

    k_eh, k_prop = Q(85453, 16884), Q(-476, 1675)
    irreducible, dressed = k_eh+k6, k_eh+k6+k_prop
    print("b6_b7", b6, b7)
    print("k6_k1PI_kDressed", k6, irreducible, dressed)
    print("absolute_1PI_and_dressed", irreducible*c1, dressed*c1)
    report_profiles(k6-previous_representative, dressed)


if __name__ == "__main__":
    main()
