"""Bounded timing sample only. One angular/radial representative per panel and Dalitz orbit."""
import sys,json,time
from multiprocessing import get_context
from pathlib import Path
from fractions import Fraction as Q
from flint import arb,acb,ctx
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"astra_audit_2026_12_15/P1validation"))
from finite_rule import analytic
from ball_engine import weighted,EVEN,quantize


def rational(s):
    v=Q(s)
    return arb(v.numerator)/v.denominator


def sample(args):
    panel,pt,i,bits=args
    ctx.prec=bits
    start=time.perf_counter()
    cpu=time.process_time()
    y=list(map(rational,pt["y"]))
    e,f=(1-y[0])/2,(1-y[1])/2
    c=1-y[2]/(2*e*f)
    k=[[e,e,arb(0),arb(0)],[f,f*c,f*(1-c**2).sqrt(),arb(0)]]
    k.append([int(j==0)-k[0][j]-k[1][j] for j in range(4)])
    K=[[arb(int(j==0))/2-sum(v[j] for h,v in enumerate(k) if mask&(1<<h))
        for j in range(4)] for mask in range(8)]
    lo,n,p,m=[panel[k] for k in ("lower","nr","p","m")]
    if not (p%2==0 and m%2==0):
        raise ValueError("This sample requires an even angular rule")
    ip=(i-1+lo)%(p//2)
    it=(i*3+lo)%(p//2)
    ia=(7*i+lo)%m
    ir=i%n
    u,wu=arb.legendre_p_root(n,ir,weight=True)
    r=(lo+(1+u)/2).exp()
    psi=arb.pi()*(ip+1)/(p+1)
    phi=arb.pi()*(2*ia+1)/m
    ct,wt=arb.legendre_p_root(p,it,weight=True)
    st=(1-ct*ct).sqrt()
    P=[acb(0,r*psi.cos()),r*psi.sin()*st*phi.cos(),r*psi.sin()*st*phi.sin(),r*psi.sin()*ct]
    w=r**4*wu*psi.sin()**2*wt/((p+1)*m)
    values=weighted(P,K,w,arb(1),panel["nv"],panel["nt"],moment_rule=analytic)
    result=[quantize(4*values[key][1].real) for key in EVEN]
    return dict(panel=lo,index=i,bits=bits,sample=[ir,ip,it,ia],integers=result,
                max_radius=max(float((4*values[key][1].real).rad()) for key in EVEN),
                cpu=time.process_time()-cpu,elapsed=time.perf_counter()-start)


def run():
    schedule=json.loads((HERE/"schedule.json").read_bytes())[0]
    simplex=json.loads((HERE/"simplex.json").read_bytes())["studies"][0]
    if not (schedule["x"]==simplex["x"]=="1" and len(simplex["points"])==10 and len(schedule["panels"])==11):
        raise ValueError("Unexpected design")
    planned=[(p,pt,i,144) for p in schedule["panels"] for i,pt in enumerate(simplex["points"])]
    if len(planned)!=110:
        raise ValueError("Sample size guard")
    higher=[(p,pt,i,224) for p,pt,i,_ in planned if i in (0,9)]
    start=time.perf_counter()
    with get_context("spawn").Pool(10) as pool:
        first=pool.map(sample,planned,chunksize=1)
        elapsed=time.perf_counter()-start
        subset=pool.map(sample,higher,chunksize=1)
    reduced=[r for r in first if r["index"] in (0,9)]
    if not all(a["integers"]==b["integers"] for a,b in zip(reduced,subset,strict=True)):
        raise ArithmeticError("Precision mismatch")
    means=[sum(z["elapsed"] for z in first if z["panel"]==p["lower"])/10 for p in schedule["panels"]]
    weighted_hours=sum(p["orbits"]*t for p,t in zip(schedule["panels"],means))/3600
    naive_hours=elapsed/110*schedule["total_orbits"]/3600
    return dict(status="Short sample only. Neither a full integration nor a runtime guarantee.",
                workers=10,first_wall_seconds_including_startup=elapsed,mean_worker_seconds=means,
                stratified_hours_at_full_utilization=weighted_hours,
                uniform_sample_extrapolation_hours=naive_hours,
                high_precision_matches=len(subset),records=first+subset)


if __name__=="__main__":
    result=run()
    print({k:v for k,v in result.items() if k!="records"})
    (HERE/"timing.json").write_text(json.dumps(result,indent=1))
