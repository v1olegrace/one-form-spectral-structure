"""Locality audit of the published two-loop four-photon expansion at O(m^-10).

Compares the normal-polarization projection of arXiv:2604.00099v2, Eq. (23),
with the local two-loop reduction of integrate_two_loop_virtual.py, order by
order, in exact rational arithmetic. The local values come from the recorded
runs (the December research record); audit_on_shell_degree10.py recomputes the degree-10
value in about 90 s.

Facts checked here:

1. Degrees 6 and 8 agree exactly with Eq. (23) in the same projection.
2. At degree 10, the projection of Eq. (23) is exactly
   C*s2*s3 + D*s2**4/s3, with s2 = st+tu+us and s3 = stu, and D equal to the
   coefficient of the (x_t^6+x_u^6)/x_s term. s2**4/s3 is not a polynomial, so
   C, the non-pole part of this projection, is unambiguous within it. It is
   not a Wilson coefficient: see audit_degree10_helicity.py for the
   helicity-by-helicity comparison.
3. The local reduction gives a polynomial: its value at two kinematic points
   scales as stu(s^2+t^2+u^2) (asserted in audit_on_shell_degree10.py), and
   all four Ward replacements vanish at degree 10.
4. The local coefficient differs from C by about 18 per cent.

Exact rationals only; no floating point enters a comparison.
"""

from fractions import Fraction as Q

from audit_on_shell_degree10 import projected, published_two_loop

POINT = (Q(4), Q(-2), Q(-2))
# Recorded local two-loop finite parts at POINT, real-right-angle kinematics.
LOCAL = {6: Q(1, 15), 8: Q(-478201, 183750), 10: Q(-1275742, 1488375)}
POLE = Q(475021, 2881494000)
CONTROL_POINTS = ((Q(100), Q(-20), Q(-80)), (Q(3), Q(-1), Q(-2)),
                  (Q(5), Q(-4), Q(-1)), (Q(7), Q(-3), Q(-4)))


def symmetric(s, t, u):
    return s*t + t*u + u*s, s*t*u


def eq23_lower(degree, s, t, u):
    """Eq. (23) at momentum degree 6 or 8, in A = -(iM)."""
    p2, s3 = s*s + t*t + u*u, s*t*u
    if degree == 6:
        def two_minus(x, y, z):
            return Q(1849, 16200)*x**3
        return projected(s, t, u, -Q(49, 180)*s3, -Q(53, 2700)*s3, two_minus)
    if degree == 8:
        def two_minus(x, y, z):
            return x*x*(Q(178007, 5670000)*x*x + Q(118901, 15876000)*(y*y + z*z))
        return projected(s, t, u, -Q(59, 5670)*p2**2, 0, two_minus)
    raise ValueError("degree 6 or 8")


def decompose_degree10():
    """Return (C, D) with Eq. (23) = C*s2*s3 + D*s2**4/s3, checked off the fit."""
    rows = []
    for point in (POINT, *CONTROL_POINTS):
        s2, s3 = symmetric(*point)
        rows.append((s2*s3, s2**4/s3, published_two_loop(*point)))
    (a1, b1, y1), (a2, b2, y2) = rows[0], rows[1]
    det = a1*b2 - a2*b1
    c, d = (y1*b2 - y2*b1)/det, (a1*y2 - a2*y1)/det
    assert all(a*c + b*d == y for a, b, y in rows[2:]), "Eq. (23) is not C*s2*s3 + D*s2^4/s3"
    return c, d


def main():
    for degree in (6, 8):
        paper = eq23_lower(degree, *POINT)
        assert paper == LOCAL[degree], (degree, paper, LOCAL[degree])
        print("degree", degree, "Eq23", paper, "local", LOCAL[degree], "equal True")
    c, d = decompose_degree10()
    assert d == POLE
    s2, s3 = symmetric(*POINT)
    local = LOCAL[10]/(s2*s3)
    print("degree 10 Eq23 non-pole part C", c, float(c), "pole coefficient D", d)
    print("degree 10 local reduction", local, float(local))
    print("relative difference (local - C)/C", float((local - c)/c))
    assert local != c


if __name__ == "__main__":
    main()
