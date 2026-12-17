"""Helicity-by-helicity comparison with arXiv:2604.00099v2 at momentum degree 10.

Input: exact local amplitudes for linear polarizations (run_linear_polarizations.py).
Each leg is N (normal to the scattering plane) or P (in the plane).

Method, free of any assumed phase convention:

1. At a fixed kinematic point, the eight parity-even linear amplitudes are a
   fixed linear map T of the five helicity functions
       H = (M++++, M-+++, M--++, M+-+-, M+--+),
   with M+-+- = M--++ at s<->u and M+--+ = M--++ at s<->t (paper, below Eq. 22).
   T depends on the polarization conventions only, not on the loop order or
   the degree.
2. T is determined row by row, in exact rationals, from the orders at which
   the local reduction and the paper are expected to agree:
       one loop, Eq. (22), degrees 4, 6, 8, 10;
       two loops, Eq. (23), degrees 4, 6, 8.
   Seven equations for five unknowns per row: the fit must be exactly
   consistent, or the script stops.
3. With T fixed, the two-loop degree-10 local amplitudes are inverted for H.
   The result is compared with Eq. (23) helicity by helicity. The local M--++
   is tested against the local form x^2 (a x^3 + b x p), p = yz.

All amplitudes are in A = -iM: Eq. (22) as printed, Eq. (23) with its sign
flipped. The coupling factors are removed, as in audit_on_shell_degree10.py.
"""

import argparse
import json
import sys
import sympy as sp

R = sp.Rational
CALIBRATION = [("one_loop", 4), ("one_loop", 6), ("one_loop", 8), ("one_loop", 10),
               ("two_loop", 4), ("two_loop", 6), ("two_loop", 8)]
EVEN = ["NNNN", "NNPP", "NPNP", "NPPN", "PNNP", "PNPN", "PPNN", "PPPP"]
# Local two-loop M--++ at degree 10 in A = -iM: x^2 (A10 x^3 + B10 x yz), y + z = -x.
# Fitted independently at the oblique and Pythagorean points, with identical results.
A10 = R(389503, 71442000)
B10 = R(8173, 2646000)


def eq22(k, s, t, u):
    """One loop, momentum degree 2k: (M++++, M-+++, f) with f(x, y, z) for M--++."""
    p2, s3 = s*s + t*t + u*u, s*t*u
    allp = {2: -R(1, 15)*p2, 3: -R(2, 63)*s3, 4: -R(1, 945)*p2**2, 5: -R(1, 990)*s3*p2}[k]
    onem = {2: 0, 3: -R(1, 315)*s3, 4: 0, 5: -R(1, 41580)*s3*p2}[k]

    def f(x, y, z):
        return {2: R(11, 45)*x**2, 3: R(4, 315)*x**3,
                4: x**2*(91*x**2 - 50*y*z)/18900,
                5: x**3*(48*x**2 + 49*y*z)/103950}[k]
    return allp, onem, f


def eq23(k, s, t, u):
    """Two loops in A = -(iM), momentum degree 2k."""
    p2, s3 = s*s + t*t + u*u, s*t*u
    allp = {2: R(5, 12)*p2, 3: R(49, 180)*s3, 4: R(59, 5670)*p2**2, 5: R(1949, 170100)*s3*p2}[k]
    onem = {2: 0, 3: R(53, 2700)*s3, 4: 0, 5: R(18971, 95256000)*s3*p2}[k]

    def f(x, y, z):
        if k == 2:
            return -R(391, 324)*x**2
        if k == 3:
            return -R(1849, 16200)*x**3
        if k == 4:
            return -x**2*(R(178007, 5670000)*x**2 + R(118901, 15876000)*(y*y + z*z))
        return -(R(123234401, 17288964000)*x**5 - R(3568207, 1920996000)*x**3*(y*y + z*z)
                 - R(27757, 411642000)*x**2*(y**3 + z**3) + R(1090403, 2881494000)*x*(y**4 + z**4)
                 + R(475021, 960498000)*(y**5 + z**5) + R(475021, 2881494000)*(y**6 + z**6)/x)
    allp, onem = -allp, -onem
    return allp, onem, (lambda x, y, z: -f(x, y, z))


def helicity_vector(model, k, s, t, u):
    allp, onem, f = model(k, s, t, u)
    return [allp, onem, f(s, t, u), f(u, t, s), f(t, s, u)]


def load(path, point):
    """Exact amplitudes of one point, keyed by (configuration, loop, degree)."""
    data, inv = {}, None
    for line in open(path, encoding="utf-8"):
        row = json.loads(line)
        if row["point"] != point:
            continue
        inv = tuple(R(v) for v in row["invariants"])
        for loop in ("one_loop", "two_loop"):
            data[(row["config"], loop, row["degree"])] = R(row[loop])
    return inv, data


def fit_map(inv, data):
    s, t, u = inv
    rows = {}
    for config in EVEN:
        eqs, rhs = [], []
        for loop, degree in CALIBRATION:
            key = (config, loop, degree)
            if key not in data:
                continue
            model = eq22 if loop == "one_loop" else eq23
            eqs.append(helicity_vector(model, degree//2, s, t, u))
            rhs.append(data[key])
        A, b = sp.Matrix(eqs), sp.Matrix(rhs)
        if A.rank() < 5:
            raise SystemExit(f"{config}: calibration rank {A.rank()} < 5; add data")
        solution, params = A.gauss_jordan_solve(b)
        if params.shape[0]:
            raise SystemExit(f"{config}: map not unique")
        assert A*solution == b, f"{config}: calibration inconsistent"
        rows[config] = list(solution)
    return rows


def local_degree10(a, b, s, t, u):
    """Helicity vector of the local model: Eq. (23) for ++++ and -+++, x^2 (a x^3 + b x yz) for --++."""
    allp, onem, _ = eq23(5, s, t, u)
    a, b = sp.sympify(a), sp.sympify(b)

    def f(x, y, z):
        return a*x**5 + b*x**3*y*z
    return [allp, onem, f(s, t, u), f(u, t, s), f(t, s, u)]


def analyse(inv, data):
    """Fit the map, invert degree 10 at two loops and fit the local form of M--++."""
    s, t, u = inv
    odd = [k for k, v in data.items() if k[0].count("N") % 2 and v != 0]
    assert not odd, f"parity-odd amplitudes must vanish: {odd}"
    T = fit_map(inv, data)
    M = sp.Matrix([T[c] for c in EVEN])
    rhs = sp.Matrix([data[(c, "two_loop", 10)] for c in EVEN])
    H, params = M.gauss_jordan_solve(rhs)
    assert not params.shape[0] and M*H == rhs, "degree-10 two-loop system inconsistent"
    a, b = sp.symbols("a b")
    model = local_degree10(a, b, s, t, u)
    sol = sp.solve([model[2] - H[2], model[3] - H[3]], [a, b], dict=True)[0]
    third = sp.simplify(model[4].subs(sol) - H[4]) == 0
    return T, list(H), sol[a], sol[b], third


def predict(T, a, b, inv):
    s, t, u = inv
    one = helicity_vector(eq22, 5, s, t, u)
    two = local_degree10(a, b, s, t, u)
    return {c: (sum(x*y for x, y in zip(T[c], one)), sum(x*y for x, y in zip(T[c], two))) for c in EVEN}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("results")
    parser.add_argument("--point", default="oblique", help="point at which the map is fitted")
    parser.add_argument("--check", nargs="*", default=["right-angle", "pythagorean"],
                        help="points predicted with the fitted map and local model")
    options = parser.parse_args()
    inv, data = load(options.results, options.point)
    s, t, u = inv
    T, H, a, b, third = analyse(inv, data)
    print("map T (rows: linear configuration; columns: M++++, M-+++, M--++, M+-+-, M+--+)")
    for config, row in T.items():
        print(f"  {config}: {[str(v) for v in row]}")
    paper = helicity_vector(eq23, 5, s, t, u)
    names = ["M++++", "M-+++", "M--++(s,t,u)", "M+-+-", "M+--+"]
    print(f"\ntwo loops, degree 10, at (s,t,u) = ({s},{t},{u}); A = -iM")
    for name, local, pub in zip(names, H, paper):
        rel = float((local - pub)/pub) if pub else float("nan")
        print(f"  {name:13s} local {str(local):>28s}  Eq.23 {str(pub):>28s}  rel.diff {rel:+.4e}")
    print(f"\nlocal M--++ = x^2 (a x^3 + b x p): a = {a}, b = {b}; third crossing consistent: {third}")
    s3p2 = s*t*u*(s*s + t*t + u*u)
    print(f"local M++++ / (stu Sum x^2) = {H[0]/s3p2}   (Eq.23 in A: {-R(1949, 170100)})")
    print(f"local M-+++ / (stu Sum x^2) = {H[1]/s3p2}   (Eq.23 in A: {-R(18971, 95256000)})")
    status = 0 if third and H[0] == paper[0] and H[1] == paper[1] else 1
    for point in options.check:
        other, other_data = load(options.results, point)
        if not other_data:
            print(f"\n{point}: no data")
            continue
        predicted = predict(T, a, b, other)
        exact = all(other_data.get((c, loop, 10)) == value
                    for c, pair in predicted.items()
                    for loop, value in zip(("one_loop", "two_loop"), pair))
        distinct = len({pair[1] for pair in predicted.values()})
        print(f"\n{point} {other}: map from {options.point}, Eq.22 and the local model reproduce the "
              f"degree-10 amplitudes exactly ({distinct} distinct two-loop values): {exact}")
        status |= 0 if exact else 1
    return status


if __name__ == "__main__":
    sys.exit(main())
