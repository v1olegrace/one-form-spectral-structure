"""Acceptance tests for the proof inputs, finite grids and isolated terms."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import sys
import numpy as np
from flint import arb,acb,ctx
import pytest

BASE=Path(__file__).resolve().parent
sys.path[:0]=[str(BASE/d) for d in ("P0b","P1d","P1inner")]
import paired
import grid
import panels
import rounding
import ball_probe
import cancellation


def read(name):
    return json.loads((BASE/name).read_bytes())


def test_frozen_conclusion_and_source():
    paired.verify_inputs()
    expected=read("R_d/result.json")["conclusion_sha256"]
    assert expected=="943509f88c3637ac092ea092a980abbc0128a423a13dd930d7ae7e5e4c7dc760"
    assert sha256((BASE/"R_d/derivation.md").read_bytes()).hexdigest()==expected


def test_ordered_difference_identity():
    rng=np.random.default_rng(15)
    def matrix():
        return rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    a,b,c,d,e,f,u,v=[matrix() for _ in range(8)]
    def T(x,y,z):
        return x@u@y@v@z
    np.testing.assert_allclose(T(a,b,c)-T(d,e,f),T(a-d,b,c)+T(d,b-e,c)+T(d,e,c-f),atol=1e-11)


def test_clifford_map_and_insertion_counts():
    engine=paired.engine
    assert np.isclose(np.linalg.norm(engine.KMAP,2),4)
    np.testing.assert_allclose(engine.kmap(engine.ONE),4*engine.ONE)
    assert [comb(2,m)*comb(m,k)*(m-k) for m in (1,2) for k in range(m)]==[2,2,2]
    assert Q(5,8)*6*4*4/2==30


def test_vertex_regrouping():
    rng=np.random.default_rng(42)
    engine=paired.engine
    p,q=rng.normal(size=(2,4))+1j*rng.normal(size=(2,4))
    P,Qm=engine.slash(p),engine.slash(q)
    e=engine.G[2]
    for u in (0,.1,.7,1):
        v=1-u
        for t in (0,.3,1):
            H=u*P+v*Qm
            target=(1-t+t*t*u*v)*(Qm@e@P)+(-t*u+t*t*u*u)*(P@e@P)
            target+=(-t*v+t*t*v*v)*(Qm@e@Qm)+t*t*u*v*(P@e@Qm)
            np.testing.assert_allclose((Qm-t*H)@e@(P-t*H),target,atol=1e-13)


@pytest.mark.parametrize("i",range(4))
def test_replay_and_independent_cells(i):
    ctx.prec=192
    row=grid.ROUTES[i]
    assert row["node_delta"]==0 and row["old_hi"]==row["log_limits"][1]
    assert row["product_nodes"]==row["panels"]*row["radial_order"]*row["polar_order"]**2*row["periodic_count"]
    assert arb(row["constants"][1]).overlaps(paired.corrected(row["x"])[1])
    bounds=read("P0b/outer_charges.json")[i]
    assert all(2*arb(b)<arb(e) for b,e in zip(bounds["total"],row["epsilon"]))
    assert all(arb(v)>0 for v in bounds["domains"])


def test_search_and_repeat():
    search=read("P0b/search.json")
    assert search["evaluations"]==259584
    assert max(r["ratio"] for r in search["rows"])<.002
    peak=read("P0b/peak.json")
    assert peak["numpy"]==search["maximizer"]
    assert all(arb(v["ratio"])<arb(".0002") for v in peak["balls"])


def test_delta_scan():
    ctx.prec=224
    assert grid.audit()==read("P1d/review.json")


@pytest.mark.parametrize("index",[0,1])
def test_layers(index):
    ctx.prec=224
    layer=read("P1inner/layers.json")[index]
    assert layer==panels.node(index)
    assert len(layer["per_panel"])==14
    assert all(b["lower"]==a["upper"] for a,b in zip(layer["per_panel"],layer["per_panel"][1:]))
    assert all(arb(t)<arb(e) for t,e in zip(layer["amplitude_totals"],layer["absolute_amplitude_targets"]))
    assert layer["panel_cost_keys"]["selected"]<layer["panel_cost_keys"]["legacy_"]
    assert arb(layer["proxy_fraction_only"])<arb(".21")


def test_integer_gate():
    ctx.prec=144
    assert rounding.quantize(arb(3)/2)==3*(1<<51)
    assert rounding.complex_term(acb(-2,0))==(-2*rounding.UNIT,0)
    with pytest.raises(ArithmeticError):
        rounding.quantize(arb(0,1))
    with pytest.raises(ArithmeticError):
        rounding.quantize(arb("nan"))
    assert sum([rounding.UNIT]*10000)==10000*(1<<52)


def test_moment_basis():
    ctx.prec=192
    a,d=acb(500,4),acb(1)
    H,J=cancellation.shifted_moments(np.array([500+4j]),np.array([1+0j]))
    i,j,_,_=ball_probe.moments(a,a-d)
    for order in range(4):
        for values,expected in ((i,H),(j,J)):
            transformed=sum((-1)**k*comb(order,k)*values[k] for k in range(order+1))
            assert abs(complex(transformed)-expected[order][0])<1e-16


def test_balls_and_cancellation():
    runs=read("P1inner/probe.json")
    assert len(runs)==12
    assert all(a["integers"]==b["integers"] for a,b in zip(runs[::2],runs[1::2]))
    assert max(max(r["radii"]) for r in runs)<1e-24
    for r in read("P1inner/cancellation.json"):
        assert r["before_error"]>1e-11
        assert r["after_error"]<2e-18
        assert r["improvement"]>1e7
