"""Validated Gaussian rule for the signed low-energy remainder (10 physical inputs).

The validation of the quadrature assumes the forest representation and its
explicit analytic majorant in the thesis, Part II. The physical density intervals
are additional inputs. No two-loop float values are treated as intervals.
"""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb, arb_mat, arb_poly, ctx
from scipy.linalg import eigvalsh_tridiagonal

from real_axis_budget import ROOT, ball, ALPHA, gamma_weight, p7, poly_cap
from forest_coefficients import circle_cap

N = 10
A, C, D, RHO = Q(5, 4), Q(3, 7), Q(191, 100), Q(8, 3)


def map_x(t):
    return ball(A)*(1+t)/(1+ball(C)*t)


def dx_dt(t):
    return ball(A*(1-C))/(1+ball(C)*t)**2


def ellipse_inside_disk():
    # |1+ct|²D² - A²|1+t|² is quadratic in v=cos(theta).
    a, b = (RHO+1/RHO)/2, (RHO-1/RHO)/2
    q2 = D**2*C**2-A**2
    q1 = 2*a*(D**2*C-A**2)
    q0 = D**2*(1+C**2*b*b)-A**2*(1+b*b)
    assert C*a < 1 and q2 < 0 and q0+q2-abs(q1) > 0
    assert A*(1-1) == 0 and 2*A/(1+C) == Q(7, 4)


def total_mass(u):
    return 4*gamma_weight(18, u, ball(Q(7, 4))) - 2*gamma_weight(19, u, ball(Q(7, 4)))


def moments(u):
    # Enclose all normalized moments, integrating a known analytic weight.
    # The ellipse of parameter 2 lies inside that of parameter 8/3.
    order = 256
    axis = Q(5, 4)
    bound = ball(2*D**17*(2+D)*A*(1-C)/(1-C*axis)**2 * axis**(2*N-1))
    bound *= (u*ball(D)).exp()
    err = 16*bound/2**(2*order)
    sums = [arb(0) for _ in range(2*N)]
    for i in range(order):
        t, w = arb.legendre_p_root(order, i, weight=True)
        x = map_x(t)
        term = w*2*x**17*(2-x)*(-u*x).exp()*dx_dt(t)
        for j in range(2*N):
            sums[j] += term
            term *= t
    mass = total_mass(u)
    enclosed = [(s+arb(0, err.abs_upper()))/mass for s in sums]
    assert enclosed[0].contains(1)
    enclosed[0] = arb(1)
    return enclosed


def gaussian_rule(m):
    def inner(p):
        return sum(c*m[i] for i, c in enumerate(p.coeffs()))
    t = arb_poly([0, 1])
    ps, h = [arb_poly([1])], [arb(1)]
    # Enclose each monic polynomial separately. Iterating a ball-valued
    # three-term recurrence loses precision through interval dependency.
    for degree in range(1, N+1):
        gram = arb_mat([[m[i+j] for j in range(degree)] for i in range(degree)])
        rhs = arb_mat([[-m[i+degree]] for i in range(degree)])
        solution = gram.solve(rhs)
        orth = arb_poly([solution[i, 0] for i in range(degree)]+[1])
        ps.append(orth)
        if degree < N:
            h.append(inner(orth*orth))
            assert h[-1] > 0
    diag, beta = [], []
    for j in range(N):
        square = ps[j]*ps[j]
        diag.append(inner(t*square)/h[j])
        if j:
            beta.append(h[j]/h[j-1])
    starts = eigvalsh_tridiagonal([float(a.mid()) for a in diag],
                                  [float(b.sqrt().mid()) for b in beta])
    poly = ps[-1]
    derivative = poly.derivative()
    roots, weights = [], []
    for start in starts:
        z = arb(float(start))
        for _ in range(5):
            z = (z - poly(z)/derivative(z)).mid()
        eps = arb("1e-60")
        lo, hi = z-eps, z+eps
        assert poly(lo)*poly(hi) < 0
        root = lo.union(hi)
        assert -1 < root < 1 and (not roots or roots[-1] < root)
        roots.append(root)
        w = 1/sum(p(root)**2/v for p, v in zip(ps[:-1], h))
        assert w > 0
        weights.append(w)
    # Opposite signs in N disjoint intervals exhaust the N simple roots.
    # The Christoffel weights belong to the exact measure specified above.
    for j in range(2*N):
        assert sum(w*r**j for r, w in zip(roots, weights)).overlaps(m[j])
    return roots, weights


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--nodes", action="store_true")
    ap.add_argument("--enclosures", type=Path,
                    help="10 interval pairs of decimal strings keyed by indices 0..9 for this rule")
    args = ap.parse_args()
    ctx.prec = 768
    ellipse_inside_disk()
    thesis = json.loads((ROOT/"output/data/e4_budget_window.json").read_bytes())["thesis"]
    u0, u1 = [arb(thesis[k]) for k in ("u_minus", "u_plus")]
    mass = total_mass(u0)
    pref = (ball(ALPHA)/arb.pi())**5
    budget = arb(thesis["margin"])/2
    tol = arb("0.00014")
    cap = ball((circle_cap(D)+poly_cap(D))/D**16)
    err = 4*pref*mass*cap*((u1-u0)*ball(D)).exp()/ball(RHO)**(2*N)/(1-1/ball(RHO))
    roots, weights = gaussian_rule(moments(u0))
    supplied = json.loads(args.enclosures.read_bytes()) if args.enclosures else None
    if args.enclosures and (not isinstance(supplied, dict) or set(supplied) != {str(i) for i in range(N)}):
        raise ValueError("Expected this rule's 10 ordered decimal-string pairs, indexed 0 to 9")
    sums, control = [arb(0), arb(0)], [arb(0), arb(0)]
    for i, (t, w) in enumerate(zip(roots, weights)):
        x = map_x(t)
        if args.nodes:
            print(i, x.str(25), (x*x).str(25), w.str(25), (tol*x**16).str(12), sep=" | ")
        if supplied is not None:
            lo, hi = supplied[str(i)]
            if not isinstance(lo, str) or not isinstance(hi, str) or Q(lo) > Q(hi):
                raise ValueError(f"invalid interval at node {i}")
            residual = ball(Q(lo)).union(ball(Q(hi))) - p7(x*x)
        for k, u in enumerate((u0, u1)):
            gain = pref*mass*w*(-(u-u0)*x).exp()
            control[k] += gain*tol
            if supplied is not None:
                sums[k] -= gain*residual/x**16
    model_G = tol*((u1-u0)*ball(D)).exp()
    model_err = 4*pref*mass*model_G/ball(RHO)**(2*N)/(1-1/ball(RHO))
    for val, u in zip(control, (u0, u1)):
        assert (val+arb(0, model_err.abs_upper())).overlaps(pref*tol*total_mass(u))
    print("Gauss nodes", N, "moments verified", 2*N, "range in x", map_x(roots[0]).str(12), map_x(roots[-1]).str(12))
    print("weighted mass including a^5", (mass*pref).str(15), "physical Gauss error <=", err.str(15))
    for k in range(2):
        assert control[k]+err < budget
        print("endpoint", k, "sufficient budget", (control[k]+err).str(14), "allocation", budget.str(5))
    if supplied is not None:
        intervals = [v+arb(0, err.abs_upper()) for v in sums]
        print("signed integral enclosures", [v.str(16) for v in intervals])
        if not all(v.abs_upper() < budget for v in intervals):
            raise SystemExit("Inputs do not enclose the low remainder within both allocations.")
    else:
        print("Physical values at the 10 nodes are required for a physical certificate.")


if __name__ == "__main__":
    main()
