"""Absolute coefficient bounds for the subtracted Euclidean vertex.

All amplitudes here are per polarization, uniform in the Dalitz triangle.
The bounds include the internal massless propagator, all Euclidean momenta,
the zero-momentum forests, and the on-shell mass shift. See the thesis, Part II.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb

from flint import arb, ctx

from real_axis_budget import ALPHA, ROOT, ball, gamma_weight, p7


def radial(q, log=0):
    """Integral of h^(-q) (1+log*log(h)), h=sqrt(1+r^2), measure 2r^3 dr."""
    return Q(4, (q-2)*(q-4)) * (1 + log*(Q(1, q-2)+Q(1, q-4)))


def one(d):
    """Upper bound on 2^d times the degree-d one-loop amplitude."""
    return 24*comb(d+3, 3)*radial(d+4)


def short(n, k, d):
    """Integrated short factor, with the long radial decay included."""
    m = 3-n
    if k < m:
        return 4*comb(2, m)*comb(m, k)*(m-k)*radial(d+4, 1)
    if k == m:
        return 4*comb(2, m)*radial(d+4)
    if k == m+1:
        return comb(3, k)*radial(d+4, 2)
    return comb(n+k-1, k)*Q(2, n+k-4)*radial(8-n+d-k)


@lru_cache(None)
def two(d):
    """Upper bound on 2^d times the degree-d two-loop OS amplitude."""
    result = Q(5*d, 8)*one(d)
    for n, count in ((1, 24), (2, 24), (3, 12)):
        long = 6-n
        result += 4*count*sum(comb(d-k+long-1, long-1)*short(n, k, d)
                              for k in range(d+1))
    return result


def coefficient(p):
    return sum(one(j)*two(2*p-j) for j in range(4, 2*p-3, 2))/(192*4**p)


def series_tail(t, start, degree):
    """Sum of binom(k+degree,degree) t^k, k>=start, bounded geometrically."""
    ratio = t*Q(start+degree+1, start+1)
    assert 0 < ratio < 1
    return comb(start+degree, degree)*t**start/(1-ratio)


def circle_cap(radius, last=640):
    t = radius/2
    series1 = sum(one(d)*t**d for d in range(4, last+1, 2))
    series2 = sum(two(d)*t**d for d in range(4, last+1, 2))
    # 4 and 760 majorize the two series after the binomial factors.
    bound1 = series1 + 4*series_tail(t, last+1, 3)
    bound2 = series2 + 760*series_tail(t, last+1, 5)
    return bound1*bound2/192


def point_cap(x, stop=32):
    """Upper bound on |F5(x^2)-P7(x^2)| including the Taylor tail."""
    s = x*x
    finite = sum(coefficient(p)*s**p for p in range(8, stop))
    return finite + Q(4*760, 192)*series_tail(x/2, 2*stop, 9)


def low_cap(x, u, stop=32):
    def weight(p):
        return 4*gamma_weight(2*p+2, u, ball(x))-2*gamma_weight(2*p+3, u, ball(x))
    finite = sum(ball(coefficient(p))*weight(p) for p in range(8, stop))
    # For t<=x, (t/x)^(2p) <= (t/x)^(2*stop) throughout the omitted tail.
    tail = Q(4*760, 192)*series_tail(x/2, 2*stop, 9)/x**(2*stop)
    return (ball(ALPHA)/arb.pi())**5*(finite+ball(tail)*weight(stop))


def main():
    import json
    ctx.prec = 768
    ends = json.loads((ROOT/"output/data/e4_budget_window.json").read_bytes())["thesis"]
    u0 = arb(ends["u_minus"])
    print("absolute C8 cap", ball(coefficient(8)).str(12))
    print("circle |s|=3.6 (using |xi|<=1.898)", ball(circle_cap(Q(949, 500))).str(12))
    print("ellipse disk |xi|<=1.91", ball(circle_cap(Q(191, 100))).str(12))
    for x in (Q(3, 100), Q(1, 5), Q(1, 4), Q(27, 100)):
        print("low region", x, "both ends", low_cap(x, u0).str(12))
    x = (1+arb.legendre_p_root(100, 70))*7/8
    assert x < arb("0.351884")
    residual = ball(point_cap(Q(351884, 10**6)))
    tolerance = arb("1e-11") + arb("2e-4")*x**16
    print("pilot x", x.str(14), "P7", p7(x*x).str(14), "residual cap", residual.str(14))
    print("pilot target", tolerance.str(12), "width factor", (residual/tolerance).str(12))
    for j in range(4, 13, 2):
        print("C8 majorant, one-loop degree", j, ball(one(j)*two(16-j)/(192*4**8)).str(10))


if __name__ == "__main__":
    main()
