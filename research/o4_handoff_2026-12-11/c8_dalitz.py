"""Positive rational cubature for the Bose-summed degree-eight Dalitz polynomial.

Run with --one-loop for the physical one-loop control. No two-loop jobs or
shared result files are touched. rational_rule() returns (y, area_weight).
"""

import argparse
from fractions import Fraction as Q
from itertools import permutations
from math import factorial
from pathlib import Path
import sys

import sympy as sp


# Interior triples selected on the denominator-30 lattice. The selection only
# proposes nodes. Solving the moment equations and checking them proves the rule.
TRIPLES = ((10, 10, 10), (15, 10, 5), (15, 14, 1), (17, 7, 6), (17, 11, 2),
           (20, 9, 1), (21, 5, 4), (23, 6, 1), (27, 2, 1), (28, 1, 1))


def simplex_moment(powers):
    a, b, c = powers
    return Q(factorial(a) * factorial(b) * factorial(c), factorial(2 + a + b + c))


def rational_rule():
    y = [tuple(Q(k, 30) for k in triple) for triple in TRIPLES]
    a, b, c = sp.symbols("a b c")
    e2, e3 = a*b + b*c + c*a, a*b*c
    rows, moments = [], []
    for j in range(8 // 3 + 1):
        for i in range((8 - 3*j) // 2 + 1):
            polynomial = sp.Poly(e2**i * e3**j, a, b, c)
            rows.append([polynomial(*node) for node in y])
            moments.append(sum(coef * simplex_moment(powers) for powers, coef in polynomial.terms()))
    weights = [Q(w) for w in sp.Matrix(rows).inv() * sp.Matrix(moments)]
    assert len(weights) == 10 and min(weights) > 0 and sum(weights) == Q(1, 2)
    return list(zip(y, weights))


def verify(rule):
    # Independent check: expand each orbit and integrate every barycentric
    # monomial of total degree <= 8, without using the symmetric moment matrix.
    orbits = [(set(permutations(node)), weight) for node, weight in rule]
    count = 0
    for a in range(9):
        for b in range(9 - a):
            for c in range(9 - a - b):
                value = sum(w * sum(i**a * j**b * k**c for i, j, k in pts) / len(pts)
                            for pts, w in orbits)
                assert value == simplex_moment((a, b, c)), (a, b, c, value)
                count += 1
    return count


def one_loop_control(rule):
    import numpy as np

    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "reproducibility"))
    import three_photon_amplitude as tpa

    # At s^8 the highest amplitude degree is 12. The chosen Feynman
    # simplex rule integrates this expansion (2*8-3 >= 12).
    feynman = tpa.simplex_rule(8)
    coeffs = np.zeros(5)
    for node, weight in rule:
        momenta, pols = tpa.decay_kinematics(1.0, tuple(map(float, node)))
        tensor = tpa.box(momenta, pols, feynman, kmax=12)
        for p in range(4, 9):
            coeffs[p-4] += float(weight) * sum(
                np.vdot(tensor[..., k], tensor[..., 2*p-k]).real
                for k in range(4, 2*p-3, 2)
            ) / 4608
    reference = np.array(tpa.SERIES[:5])
    print("one-loop c4..c8:", coeffs.tolist())
    print("max relative difference from stored series:", np.max(np.abs(coeffs / reference - 1)))
    assert np.max(np.abs(coeffs / reference - 1)) < 2e-12


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--one-loop", action="store_true")
    args = parser.parse_args()
    rule = rational_rule()
    print("exact barycentric moments:", verify(rule), "positive orbit weights:", len(rule))
    for node, weight in rule:
        print(tuple(map(str, node)), str(weight))
    if args.one_loop:
        one_loop_control(rule)
