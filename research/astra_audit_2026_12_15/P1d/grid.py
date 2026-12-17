"""Independent finite-grid order search with exact feasibility and Arb order comparisons."""
from fractions import Fraction as Q
from pathlib import Path
import json
from flint import arb,ctx

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
ROOT=HERE.parents[2]
DELTA=ROOT/"output/astra_work/P1d-OPUS-20261215T0420-d365"
ROUTES=json.loads((BASE/"P0b/route.json").read_bytes())


def real(value):
    return arb(value.numerator)/value.denominator


def margins(lam,step):
    delta=Q(step,500)
    return min(1-lam-2*lam*(1+lam)*delta,1-lam**2*(1+2*delta)**2)


def order(factor,rho,allowance):
    def cost(n):
        return 4*factor*rho**(-2*n)/(1-1/rho)
    lo,hi=0,1
    while cost(hi)>=allowance:
        lo,hi=hi,hi*2
        if hi>65536:
            raise ValueError("Order too large")
    while hi-lo>1:
        mid=(hi+lo)//2
        if cost(mid)<allowance:
            hi=mid
        else:
            lo=mid
    assert cost(hi)<allowance and cost(hi-1)>=allowance
    return hi,cost(hi)


def factors(x,r,step,length,method):
    lam=Q(x)/2
    assert margins(lam,step)>0
    c=real(margins(lam,step))
    d=arb(step)/500
    z=1+2*d
    rho=2*d+(1+4*d*d).sqrt()
    a=real(lam)
    bare=1/(1-a)
    h2=1+r*r
    logcap=((1+z*(1+z)*(r+a)**2)/c).log()+arb.pi()/2
    if method=="legacy":
        p=1+a
        v=(2*(1+z+z*z)*p*p+8*(1+z)*p+2)*(1+h2.log())/c+2+logcap
        f=1+(1+z)*p
        g=4*(1+d)*h2*(f**3/c**2+4*f/c)
        damping=arb(1)
    elif method=="centered":
        b=a*(1+z)
        w=(1+b*b).sqrt()
        f=(1+(1+b)**2).sqrt()
        v=(2*w**2+8*w+2)/c+2+logcap
        g=8*(1+d)*(f**3/c**2+4*f/c)
        damping=(r*r/h2)**2
    else:
        raise ValueError("Unknown method")
    # 2 radial, 2 shifted and zero, 24 vertices or twice 12 triangles.
    common=96*length*damping
    return rho, common*bare**4*v, common*bare**3*g


def trial(row,step,upper,length,method):
    rho,vertex,triangle=factors(row["x"],arb(upper).exp(),step,length,method)
    allocation=arb(row["epsilon"][1])/8
    nv,ev=order(vertex,rho,allocation)
    nt,et=order(triangle,rho,allocation)
    return dict(cost=nv+nt*nt,vertex=nv,triangle=nt,step=step,
                vertex_error=ev.upper().str(14),triangle_error=et.upper().str(14))


def choices(row,upper,length,method):
    table=[]
    step=1
    while margins(Q(row["x"])/2,step)>0:
        table.append(trial(row,step,upper,length,method))
        step+=1
    return table


def best(table):
    return min(table,key=lambda r:(r["cost"],r["step"]))


def audit():
    reference=json.loads((DELTA/"delta_scan.json").read_bytes())["layers"]
    previous=json.loads((ROOT/"research/astra_audit_2026_12_14/outer_bounds.json").read_bytes())["designs"]
    result=[]
    for ref,row,old in zip(reference,ROUTES,previous,strict=True):
        assert old["x"]==row["x"]==ref["x"]
        lo,hi=old["log_limits"]
        assert ref["log_limits"]==[lo,hi]
        table=choices(row,hi,hi-lo,"legacy")
        selected=best(table)
        assert len(table)+1==ref["margin_lost_at_step"]
        assert selected["step"]==500*Q(ref["best_delta"])
        assert (selected["vertex"],selected["triangle"])==(ref["vertex_order"],ref["triangle_order"])
        assert selected["cost"]==ref["cost_key"]
        assert best(table[:99])["cost"]==ref["astra_range_best"]["cost_key"]
        result.append(dict(x=row["x"],best=selected,first_invalid=len(table)+1,
                      minimizing_steps=[r["step"] for r in table if r["cost"]==selected["cost"]]))
    return result


if __name__=="__main__":
    ctx.prec=224
    results=audit()
    for row in results:
        print(row["x"],row["best"]["step"],row["minimizing_steps"],row["first_invalid"])
    (HERE/"review.json").write_text(json.dumps(results,indent=2))
