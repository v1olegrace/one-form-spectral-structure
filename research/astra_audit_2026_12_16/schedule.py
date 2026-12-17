"""Outward panel design for a single real scale. This script does no density integration."""
import json,sys
from fractions import Fraction as Q
from flint import arb,ctx
from majorants import HERE,ROOT,ball,dump
PREV=ROOT/"research/astra_audit_2026_12_15"
sys.path[:0]=[str(PREV/"P0b"),str(PREV/"P1d")]
from enclose import Region,mass,point,corrected
from grid import factors,order,margins

LO,HI=-3,8
UNIT=2**52


def choose_angular(x,l,eps):
    best=None
    for step in [44,50,56,60,63,65,67,69]:
        beta=arb(step)/100
        if ball(Q(x))*beta.exp()/2>=1:
            continue
        reg=Region(x,"strip",beta)
        upper=mass(reg,l,1,arb(0))[1]
        p,ep=order(upper,beta.exp(),eps)
        p+=p%2
        ep=4*upper*(-2*p*beta).exp()/(1-(-beta).exp())
        m=next(k for k in range(2,200,2) if 2*upper/((k*beta).exp()-1)<eps)
        em=2*upper/((m*beta).exp()-1)
        cost=(p*p*m,float(2*ep+em))
        if best is None or cost<best[0]:
            best=(cost,dict(p=p,m=m,beta_hundredths=step,angular_sup=upper,
                            each_polar=ep,periodic=em))
    return best[1]


def choose_radial(x,l,eps):
    best=None
    for step in [46,54,60,64,66,68,70]:
        alpha=arb(step)/100
        if 1-ball(Q(x))**2*alpha.cos()**2/(4*(2*alpha).cos())<=0:
            continue
        reg=Region(x,"rot",alpha)
        b=(1+4*alpha*alpha).sqrt()
        upper=mass(reg,l,1,(b-1)/2)[1]
        n,error=order(upper,b+2*alpha,eps)
        cost=(n,float(error))
        if best is None or cost<best[0]:
            best=(cost,dict(nr=n,alpha_hundredths=step,radial_sup=upper,radial=error))
    return best[1]


def choose_inner(x,l,eps):
    best=None
    for step in range(1,501):
        if margins(Q(x)/2,step)<=0:
            break
        rho,v,g=factors(x,arb(l+1).exp(),step,1,"centered")
        nv,ev=order(v,rho,eps)
        nt,et=order(g,rho,eps)
        cost=(nv+nt*nt,float(ev+et))
        if best is None or cost<best[0]:
            best=(cost,dict(step_over_500=step,vertex=ev,triangle=et,nv=nv,nt=nt))
    return best[1]


def design(row):
    x=row["x"]
    limit=arb({"1":"1.20","0.96":"0.72","0.95":"0.58"}[x])
    small=arb(LO).exp()
    low=point(Region(x,"rot",0),arb(0).union(small))[1]*small**4/2
    high=corrected(x)[1]*(arb(HI)+arb(3)/2)*arb(-2*HI).exp()
    panels=[]
    # Six terms per panel. This is a sizing target. The final sum is checked directly.
    eps=(limit-low-high)/(6*(HI-LO))
    for l in range(LO,HI):
        q=dict(lower=l,**choose_radial(x,l,eps),**choose_angular(x,l,eps),
               **choose_inner(x,l,eps))
        err=q["radial"]+2*q["each_polar"]+q["periodic"]+q["vertex"]+q["triangle"]
        count=q["nr"]*q["m"]*(q["p"]//2)**2
        q.update(error=err,orbits=count)
        panels.append(q)
    n=sum(p["orbits"] for p in panels)
    charge=arb(n)/UNIT
    e2=low+high+sum(q["error"] for q in panels)+charge
    if not e2<limit:
        raise ArithmeticError("Schedule misses its target")
    # Computed J1 polynomial and quadrature J2. Use balls for the final 120 real products.
    density=(arb(row["A1"])*e2+arb(row["box_error"])+arb(row["degree14_rounding"])
             +arb(row["high_degree"])+arb(120)/UNIT)
    gates={"1":("-0.00015","0.00020"),"0.96":("-0.000075","0.00011"),"0.95":("-0.00006","0.00009")}
    lo,hi=map(arb,gates[x])
    if not lo+density<hi-density:
        raise ArithmeticError("No acceptable center")
    return dict(x=x,low=low,high=high,panels=panels,total_orbits=10*n,rounding=charge,
                e2=e2,density_error=density,acceptable_center_lo=lo+density,
                acceptable_center_hi=hi-density,
                cpu_seconds_per_orbit_for_48h_ten_workers=10*48*3600/(10*n))


if __name__=="__main__":
    ctx.prec=192
    records=[]
    for row in json.loads((HERE/"simplex.json").read_bytes())["studies"]:
        out=design(row)
        records.append(out)
        print(row["x"],out["total_orbits"],out["e2"].str(9),out["density_error"].str(9),
              out["acceptable_center_lo"].str(9),out["acceptable_center_hi"].str(9),flush=True)
    (HERE/"schedule.json").write_text(json.dumps(records,default=dump,indent=1))
