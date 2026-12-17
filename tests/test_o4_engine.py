"""Tests of the independent numerical two-loop engine (O4/O5, December 2026).

`reproducibility/o4_two_loop_numeric.py` evaluates the renormalized two-loop
gamma* -> 3 gamma amplitude at complex s without the exact engine. Its runs take
minutes to hours, so the tests below read the stored record
`output/data/o4_two_loop_numeric.json` and pin the numbers that the December research record
and Part II quote; two fast tests exercise the inner functions directly. The
engine results are floating-point evidence. The separate rational projections
and conditional interval bounds below use fractions and Arb respectively.
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "reproducibility"))
import o4_two_loop_numeric as engine  # noqa: E402
from audit_s7_coefficient import C0, C1, C6_1PI, C7_1PI  # noqa: E402

RECORD = REPO / "output" / "data" / "o4_two_loop_numeric.json"
THESIS = REPO / "viole_laplace_thesis" / "part2_static_qed.tex"
BCONFIG = "bconfig_nr32_na14_s1.0_nu16_ntri10_R0.8_nx32"
COEFFICIENTS = "coefficients_nr24_na10_dal4_R0.8"
CIRCLE = "circle_rs3.6_base_dal3_nu16_ntri10_A"
CIRCLE_DAL4 = "circle_rs3.6_base_dal4_nu16_ntri10_A4"
REFINE = "refine_rs3.6_y0.5,0.3,0.2_v1"
BOUND = 5.64          # the Cauchy condition of Part II at R = 3.6, x_c = 1.75


@pytest.fixture(scope="module")
def record():
    return json.loads(RECORD.read_text(encoding="utf-8"))


def test_engine_imports_nothing_from_the_exact_two_loop_engine():
    source = (REPO / "reproducibility" / "o4_two_loop_numeric.py").read_text(encoding="utf-8")
    imports = [line for line in source.splitlines() if line.startswith(("import ", "from "))]
    assert imports == ["from __future__ import annotations", "import itertools", "import math",
                       "import numpy as np"]


def test_inner_functions_obey_the_ward_identities():
    """Lambda_R(p1,p2; p1-p2) = Sigma_R(p2) - Sigma_R(p1), G(.; p1-p2, eb) = Lambda_R(p2,p3) - Lambda_R(p1,p3)."""
    rng = np.random.default_rng(7)
    p = [rng.normal(size=4) * 0.3 + 1j * rng.normal(size=4) * 0.1 for _ in range(3)]
    lam = engine.vertex_R(p[0][None], p[1][None], (p[0] - p[1])[None])[0, 0]
    assert np.abs(lam - (engine.sigma_R(p[1]) - engine.sigma_R(p[0]))).max() < 1e-12
    eb = rng.normal(size=4)
    g = engine.g_function(p[0][None], p[1][None], p[2][None],
                          engine.slash(p[0] - p[1])[None], engine.slash(eb)[None])[0, 0, 0]
    rhs = (engine.vertex_R(p[1][None], p[2][None], eb[None])[0, 0]
           - engine.vertex_R(p[0][None], p[2][None], eb[None])[0, 0])
    assert np.abs(g - rhs).max() < 1e-11


@pytest.mark.parametrize("key, exact, tol", [("J4_1", Q(34, 45), 1e-12), ("J6_1", Q(113, 630), 1e-12),
                                             ("J4_2", Q(311, 81), 1e-9), ("J6_2", Q(30977, 25920), 5e-9)])
def test_b_configuration_reproduces_the_exact_engine(record, key, exact, tol):
    """O5: J6^(2) = -B = 30977/25920 by an independent route."""
    entry = record[BCONFIG][key]
    assert Q(entry["exact"]) == exact
    re, im = entry["value"]
    assert abs(re - float(exact)) / float(exact) < tol and abs(im) < 1e-11


def test_dalitz_integrated_coefficients_reproduce_c5_c6_c7(record):
    k6 = Q(-20269, 160800) - Q(378, 67) * Q(-30977, 25920)
    exact = {"s4": C0 * Q(1555, 153), "s5": C1 * (Q(85453, 16884) + k6), "s6": C6_1PI, "s7": C7_1PI}
    block = record[COEFFICIENTS]
    for name, value in exact.items():
        assert Q(block[name]["exact"]) == value
        assert block[name]["rel_err_rule"] < 1e-6


def test_norm_on_the_circle_is_far_below_the_cauchy_condition(record):
    circle = record[CIRCLE]
    absf = circle["absF5"]
    assert circle["thetas_deg"][0] == 0.0 and circle["nodes_done"] == circle["nodes_total"]
    assert absf[0] == max(absf)
    assert 0.10 < absf[0] < 0.11 < BOUND / 50
    assert all(abs(z[1]) < 1e-12 for z in (circle["F5"][0], circle["F5"][-1]))   # real at s = +R and -R
    dal4 = record[CIRCLE_DAL4]["absF5"][0]
    assert abs(dal4 - absf[0]) / absf[0] < 1e-3
    base = record[REFINE]["settings"]["base:16:10"]["rel_diff_to_ref"]["0.0"]["integrand"]
    assert base < 5e-3


def test_thesis_quotes_the_stored_norm(record):
    text = THESIS.read_text(encoding="utf-8")
    assert f"{record[CIRCLE]['absF5'][0]:.3f}" in text
    assert "M_R\\approx0.104" in text


HANDOFF = REPO / "research" / "o4_handoff_2026-12-11"
sys.path.insert(0, str(HANDOFF))


def test_degree_eight_rule_and_missing_basis_term():
    from c8_dalitz import rational_rule, verify
    from o4_gates import sym_basis

    rule = rational_rule()
    points = np.array([y for y, _ in rule], dtype=float)
    design, indices = sym_basis(points, 8)
    assert (4, 0) in indices
    assert len(indices) == np.linalg.matrix_rank(design) == 10
    assert verify(rule) == 165


def test_recovered_circle_and_direct_endpoint(record):
    mixed = record["circle_rs3.6_mixed_dal3_nu16_ntri10_M3"]
    assert mixed["nodes_done"] == mixed["nodes_total"] == len(mixed["per_node"]) == 9
    total = sum(row["w"]*complex(*row["integrand"][0]) for row in mixed["per_node"])
    assert abs(total-complex(*mixed["F5"][0])) < 1.e-14
    partial = record["circle_rs3.6_mixed_dal4_nu16_ntri10_M4a"]
    direct = json.loads((RECORD.parent/"o4_endpoint_mixed_dal4.json").read_bytes())
    assert len(direct["rows"]) == 16
    assert abs(direct["rows"][0]["integrand"]-partial["per_node"][0]["integrand"][0][0]) < 2.e-11
    value = sum(row["w"]*row["integrand"] for row in direct["rows"])
    assert abs(value-direct["F5"]) < 1.e-14
    assert abs(value/record["summary_O4_MR"]["M_R"]-1) < 1.4e-6
    assert f"{value:.8f}" in THESIS.read_text(encoding="utf-8")


def test_c8_convolution_and_alias_control(record):
    from c8_dalitz import rational_rule
    from o4_gates import EXACT_F5

    result = json.loads((RECORD.parent/"o4_c8_18_8_12_8_fft32_r0.8.json").read_bytes())
    w = np.array([float(v) for _, v in rational_rule()])
    coeffs = w @ np.array([r["values"] for r in result["rows"]])
    decimated = w @ np.array([r["half_order"] for r in result["rows"]])
    np.testing.assert_allclose(coeffs, result["C4_to_C8"], rtol=1.e-14)
    np.testing.assert_allclose(coeffs[:4], [float(v) for v in EXACT_F5.values()], rtol=5.e-7)
    assert abs(coeffs[4]/float(C7_1PI) - result["C8_over_exact_C7"]) < 1.e-14
    assert 0.28667 < result["C8_over_exact_C7"] < 0.28670
    assert np.all((2.1e-7 < decimated[:4]/coeffs[:4]-1) & (decimated[:4]/coeffs[:4]-1 < 2.4e-7))
    control = json.loads((RECORD.parent/"o4_alias_node2.json").read_bytes())
    old = np.array(record[COEFFICIENTS]["fN"][2])/4608
    np.testing.assert_allclose(old, control["half_order"][:4], rtol=1.4e-9)
    permuted = json.loads((RECORD.parent/"o4_c8_24_10_16_10_fft48_r0.7_control.json").read_bytes())
    assert sorted(permuted["rows"][0]["y"]) == sorted(result["rows"][1]["y"])
    assert abs(permuted["rows"][0]["values"][4]/result["rows"][1]["values"][4]-1) < 1.43e-5


def test_forest_bounds_and_weighted_defects():
    from flint import arb, ctx
    from five_points import WEIGHTS, X, STOP, error_bound, moment
    from forest_coefficients import ALPHA, ball, coefficient, low_cap

    old_prec = ctx.prec
    try:
        ctx.prec = 1024
        u = arb("20.62251671")
        assert 5 < coefficient(8) < 6
        assert low_cap(Q(1, 5), u) < arb("4.16e-28")
        coeffs = [coefficient(p) for p in range(8, STOP)]
        nodes = [ball(Q(x)) for x in X]
        pref = (ball(ALPHA)/arb.pi())**5
        for end, ws in zip([u, arb("20.64251671")], WEIGHTS):
            weights = [ball(Q(v)) for v in ws]
            err, tail = error_bound(end, moment(u, 0), nodes, weights, coeffs)
            assert 0 < pref*tail < arb("1.06e-31")
            assert arb("4.46e-27") < pref*err < arb("4.524e-27")
            assert pref*(err + moment(u, 0)*sum(weights)*arb("2e-4")) < arb("3.05e-26")
    finally:
        ctx.prec = old_prec


def test_exact_c8_projections_and_numerical_cross_check():
    from exact_c8_parts import degree8_maps, s7
    from budget_c8 import dressing

    data = RECORD.parent
    exact = json.loads((data/"o4_c8_exact.json").read_bytes())
    c8 = Q(2680015970336681, 10276515941852160000000)
    assert Q(exact["C8"]) == sum(map(Q, exact["parts"].values())) == c8
    assert Q(exact["C8_over_C7"]) == c8/C7_1PI
    assert c8+dressing(8) == Q(2539729441382681, 10276515941852160000000)
    rows = json.loads(s7.ONE_LOOP_FILE.read_bytes())
    d12 = json.loads((data/"o4_one_loop_degree12.json").read_bytes())
    weights, holds = degree8_maps(rows)
    assert len(weights) == 10 and len(holds) == 2
    for d, expected in [(8, s7.REGRESSION_4_8), (10, Q(3360527221, 12443939020800000)),
                        (12, Q(exact["parts"]["4,12"]))]:
        record = json.loads((data/f"o4_contract_J4_J{d}.json").read_bytes())
        assert len(record) == len(rows) == 12
        two = []
        for row in rows:
            idx = str(row["index"])
            v = record[idx]
            assert not v["poles"] and v["degree"] == d and str(v["index"]) == idx
            right = d12[idx] if d == 12 else row["J"][str(d)]
            direct = sum(Q(a)*Q(b)/n for a, b, n in zip(row["J"]["4"], right, row["norms"]))
            assert Q(v["one"]) == direct/2304
            two.append(Q(v["two"]))
        for i, h in enumerate(holds):
            assert sum(w*v for w, v in zip(h, two)) == two[10+i]
        assert sum(w*v for w, v in zip(weights, two)) == expected
    for tag, tol in [("18_8_12_8_fft32_r0.8", 2e-5), ("22_10_16_10_fft32_r0.75", 1e-8)]:
        r = json.loads((data/f"o4_c8_{tag}.json").read_bytes())
        assert len(r["rows"]) == 10
        assert abs(sum(v["area_weight"]*v["values"][4] for v in r["rows"])/float(c8)-1) < tol
    thesis = THESIS.read_text(encoding="utf-8")
    assert str(c8.numerator) in thesis and str(c8.denominator) in thesis


def test_degree_twelve_ward_legs():
    ref, *ward = json.loads((RECORD.parent/"o4_ward_degree12.json").read_bytes())
    assert ref["leg"] is None and Q(ref["one"]) and Q(ref["two"]) and not ref["poles"]
    assert [v["leg"] for v in ward] == list(range(4))
    for row in ward:
        assert row["terms"] > 0 and not row["poles"]
        assert Q(row["one"]) == Q(row["two"]) == 0


def test_constant_term_reduction_and_cauchy_limit():
    from flint import arb, ctx
    from budget_c8 import calculate
    from four_points import X, validate
    from forest_coefficients import ball, p7

    old_prec = ctx.prec
    try:
        ctx.prec = 1024
        assert calculate() == json.loads((RECORD.parent/"o4_budget_c8.json").read_bytes())
        for err, tail, correction, total in validate():
            assert 0 < tail < arb("1.05e-31")
            assert 0 < correction < arb("6.12e-31")
            assert arb("2.035e-26") < err < arb("2.095e-26")
            assert total < arb("2.912e-26")
        # Synthetic controls exercise the interface, never physical intervals.
        model = {}
        for key in X:
            f = p7(ball(Q(key))**2)
            model[key] = [str(float(f)-1e-15), str(float(f)+1e-15)]
        validate(model)
        with pytest.raises(SystemExit):
            validate({key: ["0", "1"] for key in X})
    finally:
        ctx.prec = old_prec


def test_coupling_sweep_and_four_node_screens():
    from four_points import X
    sweep = json.loads((RECORD.parent/"o4_coupling_sweep_exact_c8.json").read_bytes())
    assert [r["divisor"] for r in sweep["rows"]] == [4**j for j in range(7)]
    assert sweep["max_change"] < 5e-9
    assert abs(sweep["rows"][0]["shift_C8"]+4.87748e-6) < 1e-11
    for grid in ("coarse", "medium"):
        screen = json.loads((RECORD.parent/f"o4_four_{grid}.json").read_bytes())
        assert screen["status"] == "NUMERICAL EVIDENCE"
        for key in X:
            row = screen["nodes"][key]
            assert len(row["rows"]) == 9
            assert 0 < (row["F5"]-row["P7"])/float(key)**16 < 1e-6
