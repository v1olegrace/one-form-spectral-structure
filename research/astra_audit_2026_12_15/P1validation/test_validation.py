"""Regression, precision, symmetry and negative tests for the validation supplement."""
import json
import sys
from itertools import product
from pathlib import Path
import mpmath as mp
import numpy as np
import pytest
from flint import arb,acb,ctx

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import stable_engine as stable
import ball_engine as balls
import finite_rule as finite
import reflection
import self_energy
import budget


@pytest.fixture(autouse=True)
def precision():
    before=ctx.prec
    ctx.prec=192
    yield
    ctx.prec=before


def read(name):
    return json.loads((HERE/(name+".json")).read_bytes())


@pytest.mark.parametrize("z",[0,1e-12,.04999999,.05000001,.14999999,.15000001,
                               .21+.9j,-4j,.999999,-1.0])
def test_moments_against_direct_integration(z):
    a=1.5+.1j
    d=a*(1-z)
    h,j,log=stable.endpoint_moments(a,d)
    with mp.workdps(48):
        A,D=mp.mpc(a),mp.mpc(d)
        def denominator(t):
            return D+(A-D)*t
        for degree,seq in enumerate((h,j),1):
            for k,value in enumerate(seq):
                target=mp.quad(lambda t: t**k/denominator(t)**degree,[0,1])
                assert abs(complex(value)-complex(target))<4e-12*max(1,float(abs(target)))
        target=mp.quad(lambda t: (1-t)*mp.log(denominator(t)),[0,1])
        assert abs(complex(log)-complex(target))<2e-12


def test_analytic_ball_at_zero_and_switch():
    first,second,l0,l1=finite.analytic(1,0)
    assert l0.contains(0) and l1.contains(0)
    for k in range(4):
        assert ((k+1)*first[k]).contains(1) and ((k+1)*second[k]).contains(1)
    for z in [arb(1)/10,arb(1)/8,acb(0,arb(1)/6)]:
        v,w=finite.analytic(1,z),balls.moments(1,z)
        for a,b in zip(v[0]+v[1]+list(v[2:]),w[0]+w[1]+list(w[2:])):
            assert a.overlaps(b)
    with pytest.raises(ArithmeticError):
        finite.analytic(1,1)
    with pytest.raises(ArithmeticError):
        stable.endpoint_moments(1,1j)


def test_ordered_triangle_coefficients():
    rng=np.random.default_rng(224)
    for _ in range(4):
        u=rng.dirichlet([1,1,1])
        t=rng.random()
        mon=np.array([(t*u[0])**i*(t*u[1])**j*(1-t)**k for i,j,k in stable.raw._MONO])
        table=(stable.TABLE@mon).reshape(4,4,4)
        rows=np.array([[1,int(i==0)-t*u[0],int(i==1)-t*u[1],1-t] for i in range(3)])
        np.testing.assert_allclose(table,np.einsum("i,j,k->ijk",*rows),atol=3e-15)


def test_engine_isolation_and_complex_tensor():
    old,new=stable.raw,stable.engine
    assert old.vertex_R is not new.vertex_R and old.g_function is not new.g_function
    rng=np.random.default_rng(2081)
    p,q,r=.17*(rng.normal(size=(3,4,4))+1j*rng.normal(size=(3,4,4)))
    e=rng.normal(size=(3,4))+1j*rng.normal(size=(3,4))
    a,b=old.slash(e[:2]),old.slash(e[1:])
    np.testing.assert_allclose(new.vertex_R(p,q,e,nu=8),old.vertex_R(p,q,e,nu=8),atol=5e-12,rtol=1e-11)
    np.testing.assert_allclose(new.g_function(p,q,r,a,b,7),old.g_function(p,q,r,a,b,7),atol=5e-12,rtol=1e-11)


def test_ward_key_and_charge_coverage():
    keys=[k for i in range(4) for k in balls.ward_keys(i)]
    assert len(set(keys))==44 and set(keys).isdisjoint(balls.PHYSICAL)
    assert len(balls.EVEN)==12 and len(balls.PHYSICAL)==24
    data=read("terms")
    assert [(r["node"],r["panel"]) for r in data]==list(product((1,2),(-4,0,9)))
    for row in data:
        assert len(row["entries"])==68
        assert {tuple(z["polarization"]) for z in row["entries"]}==set(keys+balls.PHYSICAL)
        assert [r["bits"] for r in row["precision"]]==[144,224]
        assert all(r["accepted"]==136 for r in row["precision"])
        assert all(z["stable_gate"]==["below","below"] for z in row["entries"])
        if row["panel"]==9:
            assert all(z["original_coordinate_excess"][1] for z in row["entries"] if z["physical"])


def test_live_ball_regression_and_bad_kinematics():
    args=balls.geometry(0,0)
    values=balls.weighted(*args[:-1],include_ward=True)
    encoded=balls.discretize(values)
    for entry in read("terms")[0]["entries"]:
        assert [list(t) for t in encoded[tuple(entry["polarization"])]]==entry["integers"]
    K=[k.copy() for k in args[1]]
    K[1][0]+=1
    with pytest.raises(ArithmeticError):
        balls.polarizations(K)


def test_coverage_checks_are_atomic():
    a=finite.Accumulator(1,1)
    term={k:(acb(0),acb(0)) for k in balls.PHYSICAL}
    good=(0,0,0,0)
    with pytest.raises(ValueError):
        a.add(good,{})
    bad={**term,balls.NORMAL:(acb(0),acb(arb(0,1)))}
    with pytest.raises(ArithmeticError):
        a.add(good,bad)
    assert len(a.expected)==2
    a.add(good,term)
    with pytest.raises(ValueError):
        a.add(good,term)
    with pytest.raises(ValueError):
        a.close(arb(1)/2)
    a.add((0,0,0,1),term)
    assert a.close(arb(1)/2)[0]==0
    with pytest.raises(ValueError):
        finite.join([])


def test_exact_hermitian_product():
    u=balls.UNIT
    full={k:((3*u,2*u),(-5*u,7*u)) for k in balls.EVEN}
    # Re(conj(3+2i)*(-5+7i))=-1, repeated twelve times.
    c=balls.density(full,arb(1)/2)
    assert abs(arb(c)/u+arb(1)/384)<=arb(12)/u
    for bad in [(),((1,),(2,3)),((True,1),(2,3)),((1,1),(1.,2))]:
        with pytest.raises(ValueError):
            balls.density({**full,balls.NORMAL:bad},arb(1))
    with pytest.raises(ValueError):
        balls.density(full,arb(-1))
    del full[balls.NORMAL]
    with pytest.raises(ValueError):
        balls.density(full,arb(1))


def test_mass_difference_and_guard():
    p=np.array([[12500j,520.,30.,0.]])
    shift=np.array([-.4,.31,-.1,0.])
    target=self_energy.reference(p[0],shift)
    diff=self_energy.difference(p,p+shift,shift)[0]
    assert max(abs(target[i,j]-complex(diff[i,j])).upper() for i,j in product(range(4),repeat=2))<1e-13
    with pytest.raises(ArithmeticError):
        self_energy.difference(p*0,p*0+shift,shift)
    row=read("self_energy")[-1]
    assert row["ordinary_error"]>1e-11 and row["ward_residual"]<2e-14
    row=read("inner_ward")[-1]
    assert max(row["stable"][1:])<5e-14 and min(row["original"][1:])>1e-11


def test_angular_normalization_and_reflection():
    for n in (1,2,3,16,21):
        m=[reflection.multiplicity(i,j,n) for i,j in product(range(n),repeat=2)]
        assert sum(m)==n*n and sum(v>0 for v in m)==((n+1)//2)**2
    for n in (2,3):
        w=sum(w for _,_,w in finite.grid(1,n))
        assert w.contains(8)
    assert sum(finite.dalitz(i,j)[2] for i,j in product(range(2),repeat=2)).contains(arb(1)/2)


def test_integrated_convergence_and_projection():
    a,b,c,d=read("integrated_ward")
    assert a["odd_max"]<1e-12 and a["imaginary_max"]<1e-12
    for k in ("one","two"):
        np.testing.assert_allclose(a["physical_"+k],b["physical_"+k],atol=1e-12,rtol=0)
        np.testing.assert_allclose([w[k] for w in a["ward"]],[w[k] for w in b["ward"]],atol=1e-12,rtol=0)
        for leg in range(4):
            assert d["ward"][leg][k]<c["ward"][leg][k]<b["ward"][leg][k]
    assert [w["components"] for w in d["ward"]]==[8,12,12,12]
    assert d["box_discrepancy"]<8e-9 and max(w["two"] for w in d["ward"])<5e-7
    box=read("box_check")
    assert box["successive_maxima"][-1]<5e-13
    assert abs(box["outer_differences"][-1]-d["box_discrepancy"])<1e-14


def test_complete_rules_and_reduced_rule():
    records=read("finite_rule")
    folded=read("reflection")
    assert len(records)==len(folded["grids"])==2
    for record,f in zip(records,folded["grids"]):
        a,b=record["results"]
        assert a["integer"]==b["integer"]
        assert record["orders"]==f["orders"]
        assert all(s["amplitudes"]==t["amplitudes"] for s,t in zip(a["points"],b["points"],strict=True))
        assert arb(a["reference"]).overlaps(arb(f["reference"]))
        assert arb(f["charge"])<arb(b["charge"])
        for item in (a,b,f):
            assert arb(item["integer_error"])<arb(item["charge"])<arb("1.08e-14")
        assert abs(float(arb(a["reference"]))-a["floating"])<1e-15
        with pytest.raises(ValueError):
            finite.join(a["points"][:-1]+[a["points"][0]])
    assert abs(arb(records[0]["results"][0]["reference"])-arb(records[1]["results"][0]["reference"]))>arb("5e-4")
    assert [r["orbits"] for r in folded["design_counts_only"]]==[295680,745360]


def test_analytic_replacement_of_the_short_series():
    checks=read("series_check")
    assert len(checks)==6 and sum(r["terms"] for r in checks)==816
    assert all(r["precision"]==192 and r["changed_complex_integers"]==0 for r in checks)
    assert max(max(r["largest_errors"]) for r in checks)<1/balls.UNIT


def test_tail_maximum_and_independent_finite_integrals():
    a,b=read("search"),read("tail_check")
    assert a["evaluations"]==259584 and len(a["rows"])==832
    assert b["revised"]==max(a["rows"],key=lambda row:row["ratio"])
    assert b["revised"]["component"]==15 and b["revised"]["y"]==[.979,.02,.001]
    assert abs(b["revised"]["ratio"]-float(arb(b["enclosed"][0]["selected"])))<1e-13
    assert arb(b["original_enclosed"][-1]["selected"])<arb(b["original"]["ratio"])/10
    for kind in ("enclosed","original_enclosed"):
        data=b[kind]
        assert len(data)==3
        assert all(len(r["all_components"])==24 and all(arb(t)<1 for t in r["all_components"]) for r in data)
        assert abs(arb(data[1]["selected"])-arb(data[2]["selected"]))<arb("1e-19")


def test_log_panel_stabilizers():
    rows=read("panel_orbits")
    assert [r["members"] for r in rows]==[4]*6+[2,2,1]
    assert all(len(r["folded_integers"])==24 for r in rows)
    assert all(len(r["cpu_seconds"])==r["members"] for r in rows)
    assert all(arb(r["radius"])>arb(r["panel"]).exp() and
               arb(r["radius"])<arb(r["panel"]+1).exp() for r in rows)


def test_budget_variable_region_and_no_proxy_acceptance():
    data=read("budget")
    assert len(data)==2
    for row in data:
        assert row["measured_A1"] is None and row["measured_A2"] is None
        e1,e2=arb(row["e1"]),arb(row["e2"])
        x,y=arb(row["A1_axis_intercept"]),arb(row["A2_axis_intercept"])
        goal=arb(row["design_target"])
        def error(a,b):
            return budget.density_error(a,b,e1,e2,arb(row["dalitz"]),arb(row["final_gate"]))
        assert error(x,arb(0)).overlaps(goal) and error(arb(0),y).overlaps(goal)
        assert error(x/3,y/3)<goal and error(x,y)>goal
        with pytest.raises(ValueError):
            error(-x,y)
