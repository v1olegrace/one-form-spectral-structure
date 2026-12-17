"""Fast regression tests for the E4 audit scripts of December 2026.

Each test pins a number that the December research record reports, so a change in the
scripts or in the pinned environment that moves it fails here first. The
rational tests need only the core requirements (their import chain reaches
sympy and numpy); the interval tests need python-flint and skip without it.
"""

from __future__ import annotations

import sys
from fractions import Fraction as Q
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reproducibility"))
from audit_degree10_locality import (  # noqa: E402
    CONTROL_POINTS,
    LOCAL,
    POINT,
    POLE,
    decompose_degree10,
    eq23_lower,
    symmetric,
)
from audit_on_shell_degree10 import published_one_loop  # noqa: E402

ALL_POINTS = (POINT, *CONTROL_POINTS)


# --------------------------------------------------------------------------
# arXiv:2604.00099v2, Eqs. (22)-(23), against the local two-loop reduction
# --------------------------------------------------------------------------

@pytest.mark.parametrize("degree", [6, 8])
def test_eq23_agrees_exactly_with_the_local_reduction_below_degree_10(degree):
    assert eq23_lower(degree, *POINT) == LOCAL[degree]


def test_eq22_one_loop_projection_is_a_symmetric_polynomial_at_degree_10():
    """Four identical normal polarizations: a multiple of stu(s^2+t^2+u^2)."""
    ratios = {published_one_loop(*p) / (p[0]*p[1]*p[2]*(p[0]**2 + p[1]**2 + p[2]**2))
              for p in ALL_POINTS}
    assert ratios == {Q(-1, 3850)}


def test_eq23_degree_10_is_one_local_and_one_nonlocal_structure():
    """C*s2*s3 + D*s2^4/s3 exactly, D the (x_t^6+x_u^6)/x_s coefficient."""
    c, d = decompose_degree10()
    assert d == POLE
    assert c == Q(94572209, 17288964000)


def test_local_reduction_differs_from_the_nonpole_part_of_eq23_at_degree_10():
    """C is the non-pole part of one projection, not a Wilson coefficient.

    The discrepancy is resolved by the helicity tests below: it sits in the
    printed M--++ of Eq. (23), which is not local at degree 10.
    """
    c, _ = decompose_degree10()
    s2, s3 = symmetric(*POINT)
    local = LOCAL[10] / (s2*s3)
    assert local == Q(637871, 142884000)
    assert -0.19 < float((local - c) / c) < -0.18


# --------------------------------------------------------------------------
# Helicity by helicity at degree 10, from stored exact linear-polarization data
# --------------------------------------------------------------------------

LINEAR_DATA = Path(__file__).resolve().parents[1] / "output" / "data" / "e4_linear_polarizations.jsonl"


@pytest.fixture(scope="module")
def helicity():
    import audit_degree10_helicity as hel

    inv, data = hel.load(LINEAR_DATA, "oblique")
    return hel, inv, data, hel.analyse(inv, data)


def test_linear_polarization_map_is_exact_and_point_independent(helicity):
    """Seven calibration orders fix five columns per row; the map is simple and the same at a second point."""
    hel, _, _, (T, *_rest) = helicity
    assert {Q(str(v)) for row in T.values() for v in row} <= {Q(0), Q(1, 2), -Q(1, 2), Q(2), -Q(2)}
    inv, data = hel.load(LINEAR_DATA, "pythagorean")
    assert hel.fit_map(inv, data) == T


def test_degree10_allplus_and_oneminus_agree_exactly_with_eq23(helicity):
    hel, (s, t, u), _, (_, H, *_rest) = helicity
    paper = hel.helicity_vector(hel.eq23, 5, s, t, u)
    assert H[:2] == paper[:2]


def test_degree10_local_mmpp_has_the_local_form(helicity):
    """x^2 (a x^3 + b x yz), consistent in all three crossings, the same at two generic points."""
    hel, _, _, (_, _, a, b, third) = helicity
    assert (a, b) == (hel.A10, hel.B10) == (Q(389503, 71442000), Q(8173, 2646000))
    assert third
    inv, data = hel.load(LINEAR_DATA, "pythagorean")
    assert hel.analyse(inv, data)[2:] == (a, b, True)


@pytest.mark.parametrize("point", ["right-angle", "pythagorean"])
def test_local_model_predicts_points_outside_the_fit(helicity, point):
    hel, _, _, (T, *_rest) = helicity
    inv, data = hel.load(LINEAR_DATA, point)
    for config, (one, two) in hel.predict(T, hel.A10, hel.B10, inv).items():
        assert data[(config, "one_loop", 10)] == one
        assert data[(config, "two_loop", 10)] == two


def test_stored_linear_data_reproduce_from_the_reduction():
    """Provenance: two cheap rows recomputed from integrate_two_loop_virtual."""
    import json

    from run_linear_polarizations import compute

    stored = {(r["point"], r["config"], r["degree"]): r for r in map(json.loads, open(LINEAR_DATA, encoding="utf-8"))}
    for key in (("oblique", "NNPP", 4), ("pythagorean", "NPPN", 4)):
        row = compute(*key)
        assert (row["one_loop"], row["two_loop"]) == (stored[key]["one_loop"], stored[key]["two_loop"])


# --------------------------------------------------------------------------
# Interval audits (python-flint)
# --------------------------------------------------------------------------

@pytest.fixture
def flint_context():
    flint = pytest.importorskip("flint")
    saved = flint.ctx.prec, flint.ctx.cap
    yield flint
    flint.ctx.prec, flint.ctx.cap = saved


def test_threshold_remainder_controls(flint_context):
    arb = flint_context.arb
    flint_context.ctx.prec = 1536
    import audit_threshold_remainder as thr

    alpha = thr.ball(thr.ALPHA)
    for radius in (thr.LOWER_RADIUS, thr.UPPER_RADIUS):
        continuum, poles = thr.coulomb_upper(arb(radius), alpha)
        assert continuum + poles < arb("9.1e-31")
    multiplier = thr.low_energy_multiplier(arb(thr.LOWER_RADIUS), alpha, arb("3.6"), arb("1.75"))
    sufficient = arb("1.9e-26") / multiplier
    assert sufficient > arb("0.61") and sufficient < arb("0.611")
    assert thr.check_finite_matching() == -Q(5, 8)


def test_euclidean_input_tolerance_at_the_lower_radius(flint_context):
    arb = flint_context.arb
    import audit_euclidean_conditioning as euc

    flint_context.ctx.prec = 640
    flint_context.ctx.cap = euc.TAYLOR
    (m0,) = euc.fixture_moments(1)
    (g0, f0), _ = euc.absolute_gains([Q(1)], 18)
    radius = euc.RADII[0]
    coefficients = euc.candidate(radius, 67)
    error = euc.rigorous_error(radius, coefficients)
    (g, f), _ = euc.absolute_gains(coefficients, 18)
    remaining = arb("3.8e-26") - error * m0
    eta_f = remaining / (f + error * f0)
    eta_g = remaining / (g + error * g0)
    assert eta_f > arb("4.8e-27") and eta_f < arb("4.9e-27")
    assert eta_g > arb("1.36e-26") and eta_g < arb("1.38e-26")


# --------------------------------------------------------------------------
# The a^5 s^7 coefficient (audit_s7_coefficient.py, 8 December 2026)
# --------------------------------------------------------------------------

@pytest.fixture(scope="module")
def s7():
    pytest.importorskip("flint")
    import contextlib
    import io
    import json

    import audit_s7_coefficient as module

    data = json.load(open(module.ONE_LOOP_FILE, encoding="utf-8"))
    with contextlib.redirect_stdout(io.StringIO()):
        one_loop = module.one_loop_stage(data)
    selection = json.load(open(module.SELECTION_FILE, encoding="utf-8"))
    fixtures = [json.loads(line) for line in open(module.FIXTURE_FILE, encoding="utf-8")]
    return module, data, one_loop, selection, fixtures


@pytest.mark.parametrize("degree", [6, 8])
def test_graph_columns_reproduce_the_earlier_evaluators(degree):
    import numpy as np

    from qed_graph_columns import weighted_columns

    if degree == 6:
        from audit_complete_virtual_projector import graph_values
    else:
        from audit_order8_projector import graph_values
    p = np.array(((12, 0, 0, 0), (-3, -3, 0, 0), (-4, 0, -4, 0), (-5, 3, 4, 0)), dtype=object)
    pols = np.array((((0, 1, 2, 0), (0, 1, -1, 3), (1, 0, 1, 2), (0, 2, 0, -1)),
                     ((1, 0, 0, 1), (2, 0, 1, 1), (0, 1, 0, 0), (1, 1, 1, 0))), dtype=object)
    weights = (3, -2)
    old, _ = graph_values(p, pols.transpose(1, 0, 2))
    expected = [sum(w*int(old[h, j]) for h, w in enumerate(weights)) for j in range(old.shape[1])]
    assert list(map(int, weighted_columns(p.tolist(), pols.tolist(), list(weights), degree))) == expected


def test_s7_one_loop_functionals_and_reducible_part(s7):
    module, _, one_loop, _, _ = s7
    assert one_loop["c2"] == Q(128941, 576108288000)
    assert one_loop["c3"] == Q(14929, 234710784000)
    assert one_loop["2<J10,J4^(2)>"] == Q(2927447, 19554761318400)
    # Pi_1 = 2a sum_n s^n B(n+2,n+2)/n gives 1/15, 1/140, 1/945.
    from math import factorial

    beta = [2*Q(factorial(n+1)**2, factorial(2*n+3))/n for n in (1, 2, 3)]
    assert beta == [Q(1, 15), Q(1, 140), Q(1, 945)]
    assert one_loop["reducible"] == -2*(one_loop["c2"]*beta[0] + module.C1*beta[1] + module.C0*beta[2])
    assert one_loop["reducible"] == Q(-61493, 1440270720000)


@pytest.mark.parametrize("pair", ["8,6", "6,8", "4,10"])
def test_s7_stored_weights_reproduce_the_projector_exactly(s7, pair):
    module, data, _, selection, _ = s7
    a, b = map(int, pair.split(","))
    target = module.target_row(data, a, b)
    rows = {c["label"]: c["row"] for c in module.onshell_candidates(b) + module.virtual_candidates(b)}
    combined = [Q(0)]*len(target)
    for fixture in selection[pair]:
        weight = Q(fixture["weight"])
        combined = [x + weight*y for x, y in zip(combined, rows[fixture["label"]])]
    assert combined == target


def test_s7_assembly_from_stored_integrations(s7):
    import contextlib
    import io

    module, _, one_loop, selection, fixtures = s7
    with contextlib.redirect_stdout(io.StringIO()):
        c7, dressed, parts = module.assemble(selection, fixtures, one_loop)
    assert (c7, dressed) == (module.C7_1PI, module.C7_DRESSED)
    assert c7 == Q(871632407627, 958183304601600000)
    assert parts["4,10"] == Q(3360527221, 12443939020800000)
    assert 0.311 < c7/module.C6_1PI < 0.312


def test_s7_stored_degree6_integration_reproduces(s7):
    module, _, _, selection, fixtures = s7
    stored = {(r["label"], r["degree"]): r for r in fixtures if r["ward_leg"] is None}
    fixture = next(f for f in selection["8,6"] if f["kind"] == "virtual")
    row = module.fixture_job(fixture["label"], 6, fixture["p"], fixture["e"])
    reference = stored[(fixture["label"], 6)]
    assert (row["one"], row["two"], row["poles"]) == (reference["one"], reference["two"], reference["poles"])


def test_s7_budget_shift_and_cauchy_condition(s7, flint_context):
    import contextlib
    import io

    module = s7[0]
    with contextlib.redirect_stdout(io.StringIO()):
        module.budget_stage(module.C7_1PI)
    arb = flint_context.arb
    flint_context.ctx.prec = 1536
    import audit_threshold_remainder as thr

    multiplier = thr.low_energy_multiplier(arb(thr.LOWER_RADIUS), thr.ball(thr.ALPHA),
                                           arb("3.6"), arb("1.75"), order=8)
    sufficient = arb("1.9e-26") / multiplier
    assert sufficient > arb("3.529") and sufficient < arb("3.531")


# --------------------------------------------------------------------------
# The recentred window of 9 December 2026 (e4_budget_window.py, edition 0.8)
# --------------------------------------------------------------------------

REPO = Path(__file__).resolve().parents[1]
BUDGET_JSON = REPO / "output" / "data" / "e4_budget_window.json"
THESIS_SOURCES = ("main.tex", "part2_static_qed.tex")


@pytest.fixture(scope="module")
def budget():
    import json

    return json.load(open(BUDGET_JSON, encoding="utf-8"))


def to_tex(value):
    """The form in which the thesis prints a display string of the JSON."""
    if isinstance(value, list):
        low, high = value
        return f"[\\,{low},\\ {high}\\,]"
    mantissa, _, exponent = value.partition("e")
    return f"{mantissa}\\times10^{{{int(exponent)}}}" if exponent else mantissa


# Values of edition 0.7 that depended on its window or on the dressed norm.
STALE = ("M_R\\le3.53", "M_R\\le0.6105", "9.02\\times10^{-31}", "4.851\\times10^{-27}",
         "1.369\\times10^{-26}", "1.18\\times10^{-26}", "1.62\\times10^{-4}", "5.87\\times10^{-5}",
         "u_0=20.63638512")


def test_thesis_prints_the_budget_window_strings(budget):
    text = " ".join(" ".join((REPO / "viole_laplace_thesis" / name).read_text(encoding="utf-8").split())
                    for name in THESIS_SOURCES)
    missing = {key: to_tex(value) for key, value in budget["thesis"].items() if to_tex(value) not in text}
    assert not missing
    assert not [value for value in STALE if value in text]


def test_cauchy_bound_uses_the_irreducible_taylor_coefficients():
    """E1: the remainder omitted by the budget is that of F5^1PI, dressed minus reducible."""
    import audit_threshold_remainder as thr
    from audit_s7_coefficient import C6_1PI, C7_1PI, C7_DRESSED
    from audit_spectral_sign_witness import C0, C1, DRESSED_S5, DRESSED_S6

    c4, c5, c6, c7 = thr.TAYLOR_1PI
    assert c4 == C0 * Q(1555, 153)
    assert c5 == DRESSED_S5 + 2 * C0 / 15
    assert c6 == DRESSED_S6 + 2 * (C1 / 15 + C0 / 140)
    assert (c6, c7) == (C6_1PI, C7_1PI)
    assert C7_DRESSED - C7_1PI == Q(-61493, 1440270720000)


def test_window_controls_reproduce_the_json(budget, flint_context):
    """The cheap controls at the recentred ends; no external data needed."""
    import math

    import audit_threshold_remainder as thr
    import e4_budget_window as window

    arb = flint_context.arb
    flint_context.ctx.prec = 1536
    shown = budget["thesis"]
    alpha, margin, lower = thr.ball(thr.ALPHA), arb(shown["margin"]), arb(shown["u_minus"])
    for side in ("u_minus", "u_plus"):
        continuum, poles = thr.coulomb_upper(arb(shown[side]), alpha)
        assert window.two_digits_down((continuum + poles).upper(), 4, up=True) == shown[f"coulomb_{side}"]
    multiplier = thr.low_energy_multiplier(lower, alpha, arb("3.6"), arb("1.75"), order=8)
    assert f"{float(multiplier.mid()):.4g}" == shown["cauchy_multiplier_from_s8"]
    sufficient = margin / 2 / multiplier
    assert f"{math.floor(float(sufficient.lower()) * 100) / 100:.2f}" == shown["sufficient_M_R_1pi"]
    k = 8 * alpha**3 / (45 * arb.pi())
    charge = (margin / (k * (2 / lower**6 - 6 / lower**7))).sqrt()
    assert window.two_digits_down(charge.lower()) == shown["wichmann_kroll_charge_limit"]


def test_budget_window_reproduces_from_the_supplement(budget):
    """Regression of every edition at the old ends, then the new ends, centre and margin."""
    pytest.importorskip("flint")
    import contextlib
    import io

    import mpmath as mp

    import e4_budget_window as window

    if not window.SUPPLEMENT.exists():
        pytest.skip(f"Onishchenko's supplement is not in data/external/ (see {window.SUPPLEMENT_URL})")
    pair3 = window.load_pair3(window.SUPPLEMENT)
    with contextlib.redirect_stdout(io.StringIO()):
        window.regress(pair3)
    shown = budget["thesis"]
    with mp.workdps(35):
        ends = {}
        for side in ("u_minus", "u_plus"):
            ends[side] = window.stages(window.components(shown[side], pair3))["edition07"]
            assert list(window.outward(*ends[side])) == shown[f"interval_{side}"]
        centre, step = mp.mpf(shown["u_c"]), mp.mpf("1e-8")
        assert window.midpoint(centre - step, pair3) > 0 > window.midpoint(centre + step, pair3)
        assert window.two_digits_down(min(ends["u_minus"][0], -ends["u_plus"][1])) == shown["margin"]


# --------------------------------------------------------------------------
# External controls of 9 December 2026: the one-loop series against Table I of
# McDermott, Patel and Ramani (arXiv:1705.00619), and J4 from Ritus's Lagrangian
# --------------------------------------------------------------------------

# c_k of their Eq. (9), Gamma/Gamma_EH = 1 + sum_k c_k (m'^2/m_e^2)^k, k = 1 ... 5.
# Their c_6 = 867635449/1614300688000 is not pinned: our s^10 ratio is 37% larger,
# and both their own exact width (arXiv ancillary file) and our unexpanded one-loop
# density side with ours (audit_mpr_table.py).
MPR_TABLE_I = (Q(335, 714), Q(128941, 839664), Q(44787, 1026256),
               Q(1249649333, 108064756800), Q(36494147, 12382420050))


def test_one_loop_series_agrees_with_mcdermott_patel_ramani(s7):
    import three_photon_amplitude as tpa

    matrix, order = tpa.products_matrix()
    series = {}
    for a in range(4, order + 1, 2):
        for b in range(4, order + 1, 2):
            series[(a + b)//2] = series.get((a + b)//2, 0.0) + matrix[a, b]
    assert series[4] == pytest.approx(float(Q(17, 11664000)), rel=1e-14)
    for k, ratio in enumerate(MPR_TABLE_I, start=1):
        assert series[4 + k]/series[4] == pytest.approx(float(ratio), rel=1e-13)
    # exact for k <= 3: c_1 from audit_exact_virtual_projection.py, c_2 and c_3 from the
    # one-loop functionals that audit_s7_coefficient.py derives
    module, _, one_loop, _, _ = s7
    exact = (module.C1, one_loop["c2"], one_loop["c3"])
    assert tuple(c/module.C0 for c in exact) == MPR_TABLE_I[:3]


def test_boundary_j4_follows_from_the_euler_heisenberg_lagrangian():
    import audit_j4_from_ritus as ritus

    assert ritus.quartic_parts() == (-3, -2)
    assert ritus.boundary_j4() == (Q(34, 45), Q(311, 81))


def test_unexpanded_density_decides_c6_against_table_i():
    """The criterion of audit_mpr_table.py on the stored densities (no recomputation)."""
    import audit_mpr_table as mpr

    c = mpr.series()
    _, result = mpr.gaps(c)
    for s, g in result.items():
        assert abs(g["rule_change"]) < 2e-4
        assert g["gap_ours"] < g["line"] < g["gap_theirs"]
        assert abs(g["gap_ours"] - g["predicted_tail"]) < 1e-4
    shift, margin = mpr.budget_shift(c)
    assert all(abs(v) < 1e-3*margin for v in shift.values())


def test_their_exact_width_sides_with_our_series():
    """Their ancillary file (Package-X), after the one constant by which it misses 1 at s -> 0."""
    import audit_mpr_table as mpr

    if not mpr.MPR_FILE.exists():
        pytest.skip(f"the ancillary file is not in data/external/mpr_2017/ (see {mpr.MPR_URL})")
    f = mpr.file_comparison(mpr.series())
    assert 0.9940 < f["norm"] < 0.9943 and f["norm_spread"] < 1e-4
    assert f["drift_ours"] < 2e-4 < 1e-3 < f["drift_theirs"]
    assert all(abs(dev) < 1e-3 for s, dev in f["density"].items() if s <= 3.3)
