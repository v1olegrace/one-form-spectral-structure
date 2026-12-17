"""Nine isolated log-panel orbits. No full node, timing projection or density."""
import json
from time import process_time
from flint import arb,acb,ctx
from ball_engine import HERE,PHYSICAL,EVEN,geometry,weighted,quantize,UNIT
from finite_rule import analytic
from reflection import multiplicity


def angular_sample(n,period,r,radial,i,j):
    psi=arb.pi()*(i+1)/(n+1)
    phi=arb.pi()*5/period
    c,w=arb.legendre_p_root(n,j,weight=True)
    s=(1-c*c).sqrt()
    P=[acb(0,r*psi.cos()),r*psi.sin()*s*phi.cos(),r*psi.sin()*s*phi.sin(),r*psi.sin()*c]
    weight=2*r**4*radial*psi.sin()**2*w/((n+1)*period)
    return P,weight


def check(index,panel,i,j):
    route=json.loads((HERE.parent/"P0b/route.json").read_bytes())[index]
    nr,n,period=(route[k] for k in ("radial_order","polar_order","periodic_count"))
    p0,K,w0,x,nv,nt,_=geometry(index,panel)
    z,radial=arb.legendre_p_root(nr,0,weight=True)
    r=(panel+route["log_limits"][0]+(1+z)/2).exp()
    orbit=sorted({(a,b) for a in (i,n-1-i) for b in (j,n-1-j)})
    if len(orbit)!=multiplicity(i,j,n):
        raise ArithmeticError("Invalid orbit")
    total={k:[acb(0),acb(0)] for k in PHYSICAL}
    times=[]
    for a,b in orbit:
        P,w=angular_sample(n,period,r,radial/2,a,b)
        if (a,b)==(2,4):
            if not (w.overlaps(w0) and all(v.overlaps(t) for v,t in zip(P,p0))):
                raise ArithmeticError("Sample does not reproduce the previous log rule")
        start=process_time()
        values=weighted(P,K,w,x,nv,nt,moment_rule=analytic)
        times.append(process_time()-start)
        if (a,b)==(i,j):
            base=values
        for key in PHYSICAL:
            for loop in (0,1):
                target=base[key][loop]
                if a!=i:
                    target=target.conjugate()
                if b!=j and key not in EVEN:
                    target=-target
                if not values[key][loop].overlaps(target):
                    raise ArithmeticError("Member fails reflection")
                total[key][loop]+=values[key][loop]
    folded=[]
    for key in PHYSICAL:
        for loop in (0,1):
            value=total[key][loop]
            predicted=len(orbit)*base[key][loop].real if key in EVEN else arb(0)
            if not value.overlaps(acb(predicted)):
                raise ArithmeticError("Orbit sum mismatch")
            if key in EVEN:
                integer=quantize(predicted)
                if not abs(value-arb(integer)/UNIT)<arb(1)/UNIT:
                    raise ArithmeticError("Orbit charge exceeded")
                folded.append(integer)
    return dict(node=index+1,panel=panel-4,indices=[i,j],radius=r.str(16),members=len(orbit),
                orders=[nv,nt],folded_integers=folded,cpu_seconds=times)


if __name__=="__main__":
    ctx.prec=192
    jobs=[(node,panel,2,4) for node in range(2) for panel in (0,4,13)]
    jobs+=[(1,13,i,j) for i,j in ((10,4),(2,10),(10,10))]
    records=[]
    for job in jobs:
        row=check(*job)
        print(*job,row["members"],row["cpu_seconds"],flush=True)
        records.append(row)
    (HERE/"panel_orbits.json").write_text(json.dumps(records,indent=1))
