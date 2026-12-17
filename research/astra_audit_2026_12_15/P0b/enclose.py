"""Revalidate a fixed design with Arb cells, independent of float index selection."""
import json
from flint import arb,ctx
from paired import HERE,corrected,verify_inputs,design
from rot_lemma import Region,bound_f1,bound_f2


def point(region,radius):
    return [bound_f1(region,radius),bound_f2(region,radius,90)]


def mass(region,left,panels,padding):
    # All selected log panels have width one. Use exact integer indices.
    totals=[arb(0),arb(0)]
    for i in range(left,left+panels):
        peaks=[arb(0),arb(0)]
        for j in range(16):
            width=(1+2*padding)/16
            a=arb(i)-padding+j*width
            b=arb(i)-padding+(j+1)*width
            radius=a.exp().union(b.exp())
            assert radius.contains(a.exp()) and radius.contains(b.exp())
            values=point(region,radius)
            for k,val in enumerate(values):
                top=(2*(4*b).exp()*val).upper()
                assert top.is_finite() and top>0
                if top>peaks[k]:
                    peaks[k]=top
        totals=[s+v for s,v in zip(totals,peaks)]
    return totals


def enclose(row):
    x=row["x"]
    lo,hi=row["log_limits"]
    panels=row["panels"]
    assert panels==hi-lo
    alpha=arb(row["radial_angle"])
    beta=arb(row["angular_strip_hundredths"])/100
    n,p,m=row["radial_order"],row["polar_order"],row["periodic_count"]
    sector,strip=Region(x,"rot",alpha),Region(x,"strip",beta)
    r=arb(lo).exp()
    low=[v*r**4/2 for v in point(Region(x,"rot",0),arb(0).union(r))]
    high=[c*(hi+arb(3)/2)*arb(-2*hi).exp() for c in corrected(x)]
    major=(1+4*alpha**2).sqrt()
    rho=major+2*alpha
    radial=[4*v*rho**(-2*n)/(1-1/rho) for v in mass(sector,lo,panels,(major-1)/2)]
    peak=mass(strip,lo,panels,arb(0))
    polar=[4*v*(-2*p*beta).exp()/(1-(-beta).exp()) for v in peak]
    periodic=[2*v/((m*beta).exp()-1) for v in peak]
    summed=[sum(t) for t in zip(low,high,radial,polar,polar,periodic)]
    for i,eps in enumerate(row["epsilon"]):
        assert 2*summed[i]<arb(eps)
    parts=dict(low=low,high=high,radial=radial,each_polar=polar,periodic=periodic,total=summed)
    return dict(x=x,domains=[sector.F.str(14),strip.F.str(14)],
                **{key:[v.upper().str(16) for v in vals] for key,vals in parts.items()})


if __name__=="__main__":
    ctx.prec=192
    verify_inputs()
    result=[]
    for row in json.loads((HERE/"route.json").read_bytes()):
        result.append(enclose(row))
        print(row["x"],result[-1]["total"],flush=True)
    (HERE/"outer_charges.json").write_text(json.dumps(result,indent=2))
