"""Audit the real-photon normal-polarization projection of arXiv:2604.00099v2."""

from fractions import Fraction as Q

from integrate_two_loop_virtual import calculate, finite_amplitudes


def projected(s, t, u, all_plus, one_minus, two_minus):
    return -(all_plus+4*one_minus+two_minus(s, t, u)
             +two_minus(t, s, u)+two_minus(u, t, s))/2


def published_one_loop(s, t, u):
    # Eq. 22, in A=-iM with the coupling removed.
    mixed = s*t*u*(s*s+t*t+u*u)

    def two_minus(x, y, z):
        return x**3*(48*x*x+49*y*z)/Q(103950)

    return projected(s, t, u, -mixed/Q(990), -mixed/Q(41580), two_minus)


def published_two_loop(s, t, u):
    # Eq. 23 uses iM and so its helicity coefficients change sign in A.
    mixed = s*t*u*(s*s+t*t+u*u)

    def two_minus(x, y, z):
        return (Q(123234401, 17288964000)*x**5
                -Q(3568207, 1920996000)*x**3*(y*y+z*z)
                -Q(27757, 411642000)*x*x*(y**3+z**3)
                +Q(1090403, 2881494000)*x*(y**4+z**4)
                +Q(475021, 960498000)*(y**5+z**5)
                +Q(475021, 2881494000)*(y**6+z**6)/x)

    return projected(s, t, u, -Q(1949, 170100)*mixed,
                     -Q(18971, 95256000)*mixed, two_minus)


def main():
    point = (Q(4), Q(-2), Q(-2))
    one_loop, two_loop = finite_amplitudes("real-right-angle", 10)
    assert one_loop == published_one_loop(*point) == -Q(192, 1925)
    from_paper = published_two_loop(*point)
    assert two_loop == -Q(1275742, 1488375)
    assert from_paper == -Q(150667717, 180093375)
    print("one_loop_control", one_loop)
    print("two_loop_local", two_loop, "two_loop_eq23", from_paper,
          "difference_local_minus_eq23", two_loop-from_paper)
    momenta = ((5, 5, 0, 0), (5, -5, 0, 0), (-5, -3, -4, 0), (-5, 3, 4, 0))
    normal = ((0, 0, 0, 1),)*4
    one_oblique, jet = calculate(momenta, normal, (-1, 1, 1, 1), 10)
    assert all(value == 0 for order, value in jet.items() if order < 2)
    two_oblique = jet[2]/4
    # Four identical normal polarizations give a symmetric homogeneous
    # polynomial of degree five in s,t,u, proportional to stu*(s²+t²+u²).
    s, t, u = 100, -20, -80
    scale = Q(s*t*u*(s*s+t*t+u*u), 384)
    assert one_oblique == scale*one_loop
    assert two_oblique == scale*two_loop
    print("oblique_one_loop", one_oblique, "oblique_two_loop", two_oblique)


if __name__ == "__main__":
    main()
