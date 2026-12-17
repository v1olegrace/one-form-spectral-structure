"""Focused checks for the 14 December research update."""
from fractions import Fraction as Q
import json
from math import comb, factorial
import sys
from pathlib import Path
import numpy as np
import pytest
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import outer_bounds as outer
import inner_bounds as inner
import budget_checks as budget
import one_loop_pilot as pilot
import ordering_probe as ordering
import helicity_check
from forest_coefficients import radial, one, two

ctx.prec = 192


def read(name):
    return json.loads((HERE/(name+".json")).read_bytes())


def test_sphere_and_angular_measure():
    directions, weights = pilot.engine.sphere3_rule(6,6,12)
    assert np.max(abs(np.linalg.norm(directions,axis=1)-1))<1e-14
    assert np.max(abs(weights@directions))<1e-14
    assert np.max(abs(weights@directions**2-1/4))<1e-14
    assert radial(6,1)==Q(7,8)


def test_series_switch_and_geometric_envelopes():
    assert pilot.engine._NSER==13 and pilot.engine._ZSMALL==0.05
    t = Q(1,20)
    exact = inner.scalar_tails(t,13)
    for k in range(4):
        for tail, cap in zip((
            sum(t**n/(n+1+k) for n in range(13,50)),
            sum((n+1)*t**n/(n+1+k) for n in range(13,50)),
            sum(t**n/(n*(n+2)) for n in range(14,50)),
            sum(t**n/(n*(n+1)) for n in range(14,50))),exact):
            assert 0<tail<=cap


def test_out_of_domain_rejected():
    for x,angle,strip in [(2,0,0),(1,2,0),("1.9",0,"0.1")]:
        with pytest.raises(ValueError):
            outer.constants(x,angle,strip)
    with pytest.raises(ValueError):
        inner.tensors(arb(10),arb(".9"),arb(".2"))


def test_multiplicities_and_tail_constants():
    for n in (1,2,3):
        m = 3-n
        for k in range(m):
            assert comb(2,m)*comb(m,k)*(m-k)==2
        for d in (2,4,6,8,10,12,30):
            assert sum(comb(n+k-1,k)*comb(5-n+d-k,d-k) for k in range(d+1))==comb(d+5,5)
            if d>=4:
                assert one(d)<=4*comb(d+3,3)
                assert two(d)<=760*comb(d+5,5)


def test_mixed_term_and_centers():
    assert Q(2,4608)*12/2==Q(1,384)>Q("0.0026")
    assert all(arb(row["fraction"])<arb("0.98") for row in outer.tolerances())


def test_scalar_trace_against_dirac_matrices():
    cfg=pilot.config()
    directions,_=pilot.engine.sphere3_rule(3,3,8)
    for r in (0.01,1,9):
        points=r*directions
        for x in (0,float(outer.X[0])):
            matrix=pilot.engine._chunk_values(cfg,pilot.engine.wick(points),x,1,1,False,loops=1)[0]
            direct=pilot.scalar_trace(points,x*cfg.K)
            np.testing.assert_allclose(matrix.ravel(),direct,rtol=1e-12,atol=1e-12)


def test_centering_at_real_dalitz_nodes():
    points,weights=pilot.gates.fund_rule(6)
    assert abs(weights.sum()-0.5)<1e-14
    for y in points:
        cfg=pilot.engine.Config(*pilot.gates.dalitz_config(y))
        assert np.max(np.abs(cfg.K[:,0])+np.linalg.norm(cfg.K[:,1:],axis=1))<=0.5+1e-13
    for k in range(1,11):
        assert abs(weights@(points**k).sum(axis=1)-3*factorial(k)/factorial(k+2))<1e-14


def test_isolation_and_reversal():
    cfg=pilot.config()
    p=pilot.engine.wick(np.array([[.5,.2,.12,.45],[-.5,-.2,-.12,-.45]]))
    before=(pilot.engine.ORIENTATIONS,pilot.engine._diagram_set)
    a,b=[ordering.sample(cfg,p,x,8,5) for x in (0.7,-0.7)]
    for key in a:
        np.testing.assert_allclose(a[key],b[key][::-1],rtol=1e-10,atol=1e-12)
    assert before==(pilot.engine.ORIENTATIONS,pilot.engine._diagram_set)


def test_cutoff_and_convergence():
    data=read("one_loop_pilot")
    rows=data["outer_runs"]
    assert 1e-9 < abs(rows[1]["difference"]) < 1.52e-6
    assert abs(rows[1]["real"]-rows[2]["real"])<1e-12
    assert rows[3]["difference"]*rows[4]["difference"]<0
    assert abs(rows[-1]["difference"])<1e-10
    a,b=[r["rows"][-1]["values"]["on_shell"] for r in read("ordering_probe")]
    assert a["paired_exponent"]-a["raw_exponent"]>0.9
    assert abs(a["paired_exponent"]-b["paired_exponent"])<2e-7


@pytest.mark.parametrize("index",range(4))
def test_design_budget(index):
    layer=read("inner_bounds")["layers"][index]
    saved=read("outer_bounds")["designs"][index]
    x=outer.X[index]
    targets=outer.TARGETS[index]
    design=outer.design(x,targets)
    assert design["product_nodes"]==saved["product_nodes"]
    assert layer["outer_times_dalitz"]==design["product_nodes"]*layer["dalitz_order"]**2
    assert 2*arb(design["outer_total"][1])<arb(targets[1])
    assert arb(layer["dalitz_error"])<arb(layer["dalitz_target"])
    assert arb(layer["denominator_floor"])>0
    assert arb(layer["propagated_series"])<arb(targets[1])/8


def test_both_endpoints_and_tail():
    a,b=read("budget_checks")["widths"]
    assert all(arb(l)<arb(r) for l,r in zip(a["relative_limits"],b["relative_limits"]))
    assert 0<arb(b["joint_fraction"])<arb(a["joint_fraction"])<1
    for row in budget.tail_rows():
        assert 0<arb(row["negative_moment_limit"])<arb(row["positive_moment_limit"])
        assert 0<arb(row["slope_through_three"])<arb("0.000157")


def test_exact_master_series_from_arcsine():
    import sympy as sp
    t = sp.Symbol("t")
    expanded = sp.series(4*sp.asin(t/2)**4,t,0,16).removeO()
    for n in range(2,8):
        assert expanded.coeff(t,2*n)==helicity_check.coefficient(n)


def test_excluded_truncations():
    observed = helicity_check.evaluate()
    assert observed["word_products"]==80
    assert observed==read("helicity_check")
    for row in observed["trials"]:
        a,b=map(Q,row["missing"])
        c,d=map(Q,observed["printed_defect"])
        assert a*b<0<c*d
        assert c*b-d*a==Q(row["determinant"])!=0
