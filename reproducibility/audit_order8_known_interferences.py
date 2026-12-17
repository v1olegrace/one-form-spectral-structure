"""Exact lower-degree interferences that contribute to the three-photon s**6 term."""

import argparse
from fractions import Fraction as Q
from math import lcm

import numpy as np
import sympy as sp

from audit_complete_virtual_projector import (
    BOUNDARY_MOMENTA_NUMERATOR, check_integer_products, graph_values, on_shell_rows,
)
from audit_exact_virtual_projection import (
    exact_box, exact_simplex_nodes, invariant_parts, polarization_batch, symmetric_basis,
)
from three_photon_window import CONFIGS, TWO_LOOP_EH, _three_body

FIXTURES = (*CONFIGS,
            (9, (1, 0, 0), 40, (0, 1, 0), 41, (Q(-9, 41), Q(-40, 41), 0)),
            (20, (1, 0, 0), 21, (0, 1, 0), 29, (Q(-20, 29), Q(-21, 29), 0)))
MOMENTS = sp.Matrix([[sp.Rational(1, d) for d in (2, 8, 120, 30, 420)]
                     + [sp.Rational(31, 3360), sp.Rational(1, 5040)]])


def degree_six_basis(point):
    basic = symmetric_basis(point)
    return (*basic, basic[1]**3, basic[2]**2)


def obtain_rows(nodes):
    rows, values, graphs = [], [], []
    for fixture in FIXTURES:
        q, photons, abc = _three_body(*fixture)
        momenta = [q, *[[-value for value in v] for v in photons]]
        denominator = lcm(*(value.denominator for row in momenta for value in row))
        p = np.array([[int(denominator*v) for v in row] for row in momenta])
        eps, norms = polarization_batch(p)
        j6, j8 = exact_box(p, eps, nodes, degrees=(6, 8))
        forms = [invariant_parts(p, pol) for pol in eps]
        denominator = 4608*int(p[0, 0])**12
        values.append([*(2*sum(a*form[i]/norm for a, form, norm in zip(j8, forms, norms))/denominator
                         for i in range(2)), sum(a*a/n for a, n in zip(j6, norms))/denominator])
        pols = eps.transpose(1, 0, 2)
        try:
            check_integer_products(p, pols)
        except OverflowError:
            columns, _ = graph_values(p.astype(object), pols.astype(object))
        else:
            columns, _ = graph_values(p, pols)
        # The vertices of graph_values refer to A, while the one-loop box is J=-A.
        graphs.append([-2*sum(j*int(a)/norm for j, a, norm in zip(j6, column, norms))/denominator
                       for column in columns.T])
        rows.append(degree_six_basis(abc))
    return sp.Matrix(rows), sp.Matrix(values), sp.Matrix(graphs)


def integrate(rows, values):
    fit = rows[:7, :].inv()*values[:7, :]
    assert rows*fit == values
    return MOMENTS*fit


def pure_virtual_row(polarizations):
    e = np.asarray(polarizations)[:, None, :]
    p = BOUNDARY_MOMENTA_NUMERATOR
    check_integer_products(p, e)
    columns, _ = graph_values(p, e)
    return [Q(int(x), 4**6) for x in columns[0]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also integrate the three virtual degree-eight controls")
    options = parser.parse_args()
    rows, l8e4, six_six = obtain_rows(exact_simplex_nodes(8))
    x8, y8, six_squared = integrate(rows, l8e4)
    assert x8+y8 == sp.Rational(131, 914457600)
    eight = sum(w*d for w, d in zip((x8, y8), TWO_LOOP_EH))
    x, y = (0, 1, 0, 0), (0, 0, 1, 0)
    controls = sp.Matrix([*on_shell_rows(), pure_virtual_row((x,)*4),
                          pure_virtual_row((x, x, y, y))])
    target = integrate(rows, six_six)
    projector = controls.T.gauss_jordan_solve(target.T)[0].T
    assert projector*controls == target
    measurements = sp.Matrix([sp.Rational(x) for x in
                              ("-49/720", "-53/10800", "1849/16200",
                               "-1699/25920", "-647/5184")])
    six = (projector*measurements)[0]
    print("2J8_1L_J4_2L", eight)
    print("2J6_1L_J6_2L", six)
    print("c2_1L", x8+y8+six_squared)
    print("rank", controls.rank(), "exact_Gamma_six_projector_weights", list(projector))
    print("sum_lower_degree_interferences", eight+six)
    if options.full:
        from audit_order8_projector import grade8_onshell, integrate_virtual, verify_projector

        p8 = verify_projector()
        samples = list(integrate_virtual())
        lo = sp.Matrix([*grade8_onshell(1), *[-v[0] for v in samples]])
        assert (p8*lo)[0] == x8+y8
        nlo = sp.Matrix([*grade8_onshell(2), *[-v[1] for v in samples]])
        high = (p8*nlo)[0]
        assert high == sp.Rational(1867001, 1646023680000)
        irreducible = eight + six + high
        dyson = -2*(sp.Rational(67, 97977600)/15+sp.Rational(17, 11664000)/140)
        dressed = irreducible + dyson
        assert irreducible == sp.Rational(14416757, 4938071040000)
        assert dressed == sp.Rational(13863701, 4938071040000)
        print("C6_1PI_Dyson_dressed", irreducible, dyson, dressed)


if __name__ == "__main__":
    main()
