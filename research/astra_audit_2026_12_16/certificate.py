"""Reproducible single-real-value reduction of the P7-subtracted low spectral integral."""
from fractions import Fraction as Q
import argparse
import json
from flint import arb,ctx
from majorants import HERE, X, WEIGHTS, TOL, STOP, CUT, ENDS, C8, prefactor, budget
from majorants import read, ball, dump, p7, mu, coeff_tail

BOXES={"1":("-0.00015","0.00020"),X[1]:("-0.00013","0.00021"),
       "0.96":("-0.000075","0.00011"),"0.95":("-0.00006","0.00009")}


def moments(u):
    return [mu(u,j) for j in range(STOP-8)]


def defect(rows,m,xs,ws,kind):
    if not (len(xs)==len(ws) and all(0<x<=ball(CUT) for x in xs)):
        raise ValueError("Invalid node or weight count")
    if len(rows)!=STOP-9 or len(m)!=STOP-8 or any(row["p"]!=9+i for i,row in enumerate(rows)):
        raise ValueError("Coefficient coverage error")
    finite=sum(row[kind]*abs(m[j]-sum(w*x**(2*j) for x,w in zip(xs,ws)))
               for j,row in enumerate(rows,1))
    # Bound both masses separately. Every x is at most the fixed right endpoint.
    tail=(m[0]+sum(abs(w) for w in ws))*coeff_tail()/ball(CUT)**16
    return prefactor()*finite,prefactor()*tail


def value_case(rows,m,xkey,box):
    if not isinstance(xkey,str) or len(box)!=2 or not all(isinstance(v,str) for v in box):
        raise ValueError("Exact decimal or rational strings required")
    x=ball(Q(xkey))
    lo,hi=map(Q,box)
    if not 0<x<=ball(CUT) or lo>hi:
        raise ValueError("Invalid input interval")
    b=ball(C8)
    w=m[1]/x**2
    finite,tail=defect(rows,m,[x],[w],"integrated")
    center=p7(x**2)-x**16*b*(m[0]/w-1)
    slope=prefactor()*w/x**16
    half=(budget()-finite-tail)/slope
    box_error=slope*max(abs(ball(lo)-center),abs(ball(hi)-center))
    bound=box_error+finite+tail
    # Positive and negative endpoints are formed separately to avoid radius inflation.
    lower=-slope*(ball(hi)-center)-finite-tail
    upper=-slope*(ball(lo)-center)+finite+tail
    return dict(x=xkey,hypothetical_F_interval=box,integrated_weight=w,coefficient_error=finite,
                infinite_tail=tail,F_center=center,F_radius=half,
                F_allowed_lower=center-half,F_allowed_upper=center+half,
                conditional_low_lower=lower,conditional_low_upper=upper,
                absolute_bound=bound,allocation=budget(),fraction=bound/budget(),
                sufficient_for_this_input=bool(half>0 and bound<budget()))


def two_values(rows,m):
    x,y=[ball(Q(t)) for t in X[:2]]
    a,b=x*x,y*y
    w=(m[1]*b-m[2])/(a*(b-a))
    v=(m[2]-m[1]*a)/(b*(b-a))
    if not (w>0 and v>0):
        raise ArithmeticError("Negative weight")
    old=sum(defect(rows,m,[x,y],[w,v],"legacy"))
    new=sum(defect(rows,m,[x,y],[w,v],"integrated"))
    # A normalized pair of polynomial perturbations leaving G(0), G(x), G(y) fixed.
    # The old and new coefficient boxes are distinct information classes.
    amplitude=arb(1)/4
    perturbation=amplitude*abs(m[3]-(a+b)*m[2]+a*b*m[1])*prefactor()
    if not all(abs(c)<row["legacy"] for c,row in zip([amplitude*a*b,-amplitude*(a+b),amplitude],rows)):
        raise ArithmeticError("Witness outside legacy box")
    gtol=ball(Q(7,100000))
    bound=new+prefactor()*(abs(ball(C8)*(m[0]-w-v))+(w+v)*gtol)
    return dict(nodes=X[:2],weights=[w,v],original_error=old,improved_error=new,
                improved_fraction=new/budget(),legacy_witness_radius=perturbation,
                legacy_witness_fraction=perturbation/budget(),
                conditional_abs_G_cap=gtol,conditional_total=bound)


def run():
    rows=read()[5:]
    sides=[]
    reference=mu(arb(ENDS[0]),0)
    for side,e in enumerate(ENDS):
        m=moments(arb(e))
        w=[ball(Q(t))*reference for t in WEIGHTS[side]]
        nodes=[ball(Q(t)) for t in X]
        baseline=sum(defect(rows,m,nodes,w,"legacy"))
        full=baseline+prefactor()*(abs(ball(C8)*(m[0]-sum(w)))+sum(w)*ball(TOL))
        none=sum(defect(rows,m,[],[],"integrated"))+prefactor()*m[0]*ball(C8)
        two=two_values(rows,m)
        cases=[value_case(rows,m,k,v) for k,v in BOXES.items()]
        if not all(t["sufficient_for_this_input"] for t in cases):
            raise ArithmeticError("Candidate interval rejected")
        if not (full<budget() and two["conditional_total"]<budget() and two["legacy_witness_fraction"]>1):
            raise ArithmeticError("Baseline, alternative or witness failed")
        sides.append(dict(u=e,old_four_error=baseline,old_four_conditional_total=full,
                          no_node_triangle_bound=none,one_value=cases,two_values=two))
    return dict(status="CONDITIONAL",scope="Low-energy correction to P7 only. No physical density interval supplied.",
                precision_bits=ctx.prec,stop_exclusive=STOP,ends=sides)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--test",nargs=3,metavar=("X","LOW","HIGH"))
    args=parser.parse_args()
    ctx.prec=256
    if args.test:
        rows=read()[5:]
        tests=[value_case(rows,moments(arb(e)),args.test[0],args.test[1:]) for e in ENDS]
        print(json.dumps(dict(status="Conditional interval test only",tests=tests),default=dump,indent=1))
        if not all(t["sufficient_for_this_input"] for t in tests):
            raise SystemExit(1)
    else:
        result=run()
        for row in result["ends"]:
            print(row["u"],"original",row["old_four_error"].str(10),
                  "two",row["two_values"]["improved_error"].str(10))
            for c in row["one_value"]:
                print(c["x"],*(c[k].str(8) for k in ("F_allowed_lower","F_allowed_upper","absolute_bound")))
        (HERE/"certificate.json").write_text(json.dumps(result,default=dump,indent=2))
