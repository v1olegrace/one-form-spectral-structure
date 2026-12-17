"""Independent controls for the exact coefficients, conditional endpoints and pilot."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
from math import factorial as fac,comb
import sys,json
from flint import arb,ctx
import pytest

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import null_frame as nf
import majorants as m
import certificate as c
import simplex
import one_loop as box
import crosschecks
import information
import five_points
from three_photon_amplitude import box as reference, simplex_rule,decay_kinematics


def read(name):
    return json.loads((HERE/(name+".json")).read_bytes())


@pytest.fixture(autouse=True)
def set_precision():
    old=ctx.prec
    ctx.prec=256
    yield
    ctx.prec=old


def test_products_and_rational_controls():
    previous=read("crosschecks")
    check=crosschecks.compare()
    assert check["legacy_pairs"]==55
    assert {str(k):v for k,v in check["coefficients"].items()}==previous["coefficients"]
    assert check["largest_relative_discrepancy"]<1e-13
    assert [r["nonzero"] for r in previous["photon_ward"]]==[0]*3


@pytest.mark.parametrize("j",[1,2,4,8,13])
def test_ward_and_normalization(j):
    t,d=nf.tensor(j)
    assert nf.virtual_ward(t)
    for leg in (1,2,3):
        u,_=nf.tensor(j,leg)
        assert not any(u.values())
    if j==1:
        assert not any(t.values())
        return
    gram=nf.gram(t,t,j,j)
    old=read("diagonals")["diagonals"][j-2]
    assert nf.integrate(gram,4608*d*d)==Q(old["M"])
    assert nf.bernstein_upper(gram,d*d)==Q(old["bernstein"])
    first=t[next(k for k,row in t.items() if k[0]==0 and row)]
    first[0,0]=first.get((0,0),0)+1
    assert not nf.virtual_ward(t)


def test_factorial_box_against_full_dirichlet_expansion():
    # Expand (u0*u3*y_a + u1*u3*y_a + u0*u3*y_b + u0*u3*y_c + u0*u2*y_c)^n.
    for j in range(2,9):
        for r in range(3):
            n=j-r
            powers=[v for k in range(2*r+1) for v in nf.indices(k)]
            labels,t=nf.moment_rows(j,n,powers)
            for l,(h,b,f) in enumerate(powers):
                for col,(i,v,k) in enumerate(labels):
                    direct=0
                    for a in range(i+1):
                        for z in range(k+1):
                            alpha=(n-a+h,a+b,z+f,n-z)
                            val=fac(n)//(fac(i)*fac(v)*fac(k))*comb(i,a)*comb(k,z)
                            for q in alpha:
                                val*=fac(q)
                            direct+=val*fac(2*j+3)//fac(sum(alpha)+3)
                    assert t[l,col]==direct


def test_scalar_envelopes():
    rows=m.read()
    assert len(rows)==220
    for row in rows:
        assert row["integrated"]>0 and row["uniform"]<row["legacy"]
        assert row["uniform"].upper()>=row["integrated"].lower()
    assert rows[5]["legacy"]/rows[5]["integrated"]>851
    assert rows[16]["legacy"]/rows[16]["integrated"]>1692
    assert all(Q(t["M"])>0 for t in read("diagonals")["diagonals"])


def test_positive_moments_against_incomplete_gamma():
    ctx.prec=1792
    for u in map(arb,m.ENDS):
        for j in [0,1,2,11,44,126,215,216]:
            a=m.mu(u,j)
            b=five_points.moment(u,j)
            assert a>0 and a.overlaps(b)


def test_conditional_not_vacuous():
    rows=m.read()[5:]
    for e in m.ENDS:
        ms=c.moments(arb(e))
        assert c.value_case(rows,ms,"1",["-0.00015","0.00020"])["sufficient_for_this_input"]
        assert not c.value_case(rows,ms,"1",["-0.00016","0.00022"])["sufficient_for_this_input"]
        for k,limits in [("1",["1","0"]),("2",["0","1"]),("0",["0","0"]),("1",[0,1])]:
            with pytest.raises(ValueError):
                c.value_case(rows,ms,k,limits)
        with pytest.raises(ValueError):
            c.defect(rows[:-1],ms,[],[],"integrated")
        result=c.two_values(rows,ms)
        assert result["legacy_witness_fraction"]>50
        assert result["improved_fraction"]<arb("0.30")


def test_recorded_information_witness():
    ctx.prec=768
    rows=m.read()[5:]
    for e,r in read("information").items():
        z=[Q(v) for v in r["annihilating_coefficients"]]
        assert sum(z)==0 and all(m.ball(abs(w))<row["integrated"] for w,row in zip(z,rows,strict=True))
        value=m.prefactor()*sum(m.ball(w)*m.mu(arb(e),i) for i,w in enumerate(z,1))
        assert value.overlaps(arb(r["one_node_radius_lower"]))
        assert arb(r["gap"])<arb("2e-37")
        assert arb(r["zero_node_fraction"])>6
        assert arb(r["allocation_fraction"])<arb("0.49")


def test_symmetric_rule_exact_residual():
    rule,full=simplex.rational_rule()
    assert len(rule)==10 and len(full)==42
    assert sum(w for _,w in full)==Q(1,2)
    residual=simplex.residual(full)
    assert residual==Q(read("simplex")["Lagrange_defect"])<Q(1,10**61)
    for h,j,k in [(2,3,4),(14,0,0),(7,2,5),(1,0,0)]:
        assert abs(sum(w*a**h*b**j*c**k for (a,b,c),w in full)-simplex.triangle(h,j,k))<=residual


def test_physical_box_at_one_scale():
    y=[arb(s) for s in [".21",".33",".46"]]
    values=box.evaluate(y,arb(1))
    p,pols=decay_kinematics(1.0,tuple(map(float,y)))
    output=reference(p,pols,simplex_rule(6),full=True)
    assert max(abs(output[k]-float(v)) for k,v in values.items())<7e-7
    with pytest.raises(ValueError):
        box.frame([arb(0),arb(0),arb(1)])
    with pytest.raises(ValueError):
        box.amplitude_tails("2")


def test_orbit_plan_and_actual_gate_sizes():
    schedule=read("schedule")[0]
    panels=schedule["panels"]
    assert [p["lower"] for p in panels]==list(range(-3,8))
    assert all(p["p"]%2==p["m"]%2==0 for p in panels)
    full=sum(p["nr"]*p["m"]*p["p"]**2 for p in panels)
    assert full*10//4==schedule["total_orbits"]==1411720
    e=sum(arb(p["error"]) for p in panels)+sum(arb(schedule[k]) for k in ("low","high","rounding"))
    assert e.overlaps(arb(schedule["e2"]))
    assert arb(schedule["density_error"])<arb("0.00006638")
    data=read("timing")
    samples=data["records"]
    assert len(samples)==132
    base={(s["panel"],s["index"]):s["integers"] for s in samples[:110]}
    assert len(base)==110
    assert all(s["integers"]==base[s["panel"],s["index"]] for s in samples[110:])
    assert all(len(s["integers"])==12 and s["max_radius"]<2**-52 for s in samples)


def test_no_promoted_pilot():
    assert "No verified center" in read("pilot")["status"]
    assert read("certificate")["status"]=="CONDITIONAL"
    assert all(arb(d["no_node_triangle_bound"])>m.budget() for d in read("certificate")["ends"])
