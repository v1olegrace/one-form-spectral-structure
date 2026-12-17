"""Bose-symmetrized parity-even F^4 d^(n-4) graph columns at degrees 6, 8, 10.

A metric contraction of four field strengths F (two indices each) and k
momenta (one index each), k = n-4, decomposes into k/2 open paths between
momenta and closed cycles of F. Cycles of length one vanish. The derivative
endpoints are assigned to legs in 4^k ways; the sum over the 24 orderings of
the legs symmetrizes. Degrees 6 and 8 reproduce the column order of
audit_complete_virtual_projector.graph_values and
audit_order8_projector.graph_values. Arithmetic is exact (Python integers).
"""
from itertools import permutations

import numpy as np

METRIC = np.array([1, -1, -1, -1], dtype=object)
ASSIGNMENTS = tuple(permutations(range(4)))

# (path words, cycle) ; "" is a bare p.p path ; cycle "ab|cd" = tr(ab) tr(cd)
TYPES = {
    6: (((""), "abcd"), ((""), "ab|cd"), (("a"), "bcd"), (("ab"), "cd"), (("abcd"), None)),
    8: ((("", ""), "abcd"), (("", ""), "ab|cd"), (("", "a"), "bcd"), (("", "ab"), "cd"),
        (("a", "b"), "cd"), (("", "abcd"), None), (("a", "bcd"), None), (("ab", "cd"), None)),
    10: ((("", "", ""), "abcd"), (("", "", ""), "ab|cd"), (("", "", "a"), "bcd"),
         (("", "", "ab"), "cd"), (("", "a", "b"), "cd"), (("", "", "abcd"), None),
         (("", "a", "bcd"), None), (("", "ab", "cd"), None), (("a", "b", "cd"), None)),
}


def ncols(degree):
    return len(TYPES[degree])*16**((degree-4)//2)


def _paths(word):
    return (word,) if isinstance(word, str) else tuple(word)


def weighted_columns(p, pols, weights, degree):
    """sum_h weights[h] * G_col(p, pols[h]) for every column, as Python ints.

    p: 4x4 integer momenta (energy first, mostly-minus METRIC);
    pols: (n, 4, 4) integer polarizations (h, leg, component);
    weights: n integers.
    """
    p = np.array([[int(x) for x in row] for row in p], dtype=object)
    e = np.array([[[int(x) for x in v] for v in row] for row in pols], dtype=object).transpose(1, 0, 2)
    w = np.array([int(x) for x in weights], dtype=object)
    n = e.shape[1]
    f = (p[:, None, :, None]*e[:, :, None, :] - e[:, :, :, None]*p[:, None, None, :])*METRIC
    k = (degree-4)//2
    out = [np.zeros(16**k, dtype=object) for _ in TYPES[degree]]

    def trace(m):
        return np.trace(m, axis1=-2, axis2=-1)

    for legs in ASSIGNMENTS:
        legs = list(legs)
        mom = p[legs]
        lowered = mom*METRIC
        gram = lowered @ mom.T
        named = dict(zip("abcd", f[legs]))

        def product(word):
            m = named[word[0]]
            for ch in word[1:]:
                m = m @ named[ch]
            return m

        def path(word):
            if word == "":
                return np.broadcast_to(gram, (n, 4, 4))
            return lowered[None, :, :] @ product(word) @ mom.T[None, :, :]

        for t, (words, cycle) in enumerate(TYPES[degree]):
            if cycle is None:
                c = w
            elif "|" in cycle:
                left, right = cycle.split("|")
                c = w*trace(product(left))*trace(product(right))
            else:
                c = w*trace(product(cycle))
            factors = [path(word).reshape(n, 16) for word in _paths(words)]
            acc = c[:, None]*factors[0]
            for extra in factors[1:-1]:
                acc = (acc[:, :, None]*extra[:, None, :]).reshape(n, -1)
            if len(factors) == 1:
                out[t] += acc.sum(axis=0)
            else:
                # (prev, n) @ (n, 16): row-major order (i1, j1, ..., ik, jk)
                out[t] += (acc.T @ factors[-1]).reshape(-1)
    return np.concatenate(out)
