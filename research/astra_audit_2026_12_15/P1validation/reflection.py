"""Exact symmetry reduction for two finite test grids. Route counts are arithmetic only."""
from itertools import product
import json
import multiprocessing
from flint import acb, arb, ctx
from ball_engine import HERE, weighted, EVEN, quantize, density, UNIT
from finite_rule import analytic, grid, dalitz, DALITZ


def multiplicity(i,j,n):
    if not (0<=i<n and 0<=j<n):
        raise ValueError("Invalid polar index")
    if 2*i>=n or 2*j>=n:
        return 0
    return (2-int(2*i==n-1))*(2-int(2*j==n-1))


def counts(panels,nr,n,period):
    if any(type(t) is not int or t<=0 for t in (panels,nr,n,period)):
        raise ValueError("Positive integer orders required")
    original=panels*nr*n*n*period
    reduced=panels*nr*((n+1)//2)**2*period
    return dict(full=original,orbits=reduced,original_charge=2*original/UNIT,
                orbit_charge=reduced/UNIT)


def point(job):
    desc,pair=job
    ctx.prec=176
    nr,na,inner=desc
    _,K,wy=dalitz(*pair)
    sums={k:[[0,0],[0,0]] for k in EVEN}
    direct={k:[arb(0),arb(0)] for k in EVEN}
    seen=set()
    n=0
    for (ir,i,j,ip),p,w in grid(nr,na):
        m=multiplicity(i,j,na)
        if m==0:
            continue
        orbit={(ir,a,b,ip) for a in (i,na-1-i) for b in (j,na-1-j)}
        if len(orbit)!=m or not seen.isdisjoint(orbit):
            raise ArithmeticError("Overlapping or incorrect orbit")
        seen.update(orbit)
        n+=1
        values=weighted(p,K,w,arb(4)/5,inner,inner,moment_rule=analytic)
        for k in EVEN:
            for loop in range(2):
                folded=m*values[k][loop].real
                direct[k][loop]+=folded
                sums[k][loop][0]+=quantize(folded)
    info=counts(1,nr,na,2*na)
    if len(seen)!=info["full"] or n!=info["orbits"]:
        raise ArithmeticError("Incomplete orbit coverage")
    q=density(sums,wy)
    e=arb(n)/UNIT
    direct_total=arb(0)
    cap=arb(len(EVEN))/UNIT
    for k,(a,b) in direct.items():
        c,d=[arb(z[0])/UNIT for z in sums[k]]
        if not (abs(c-a)<=e and abs(d-b)<=e):
            raise ArithmeticError("Amplitude charge failed")
        direct_total+=wy*a*b/2304
        cap+=wy*((abs(c)+abs(d))*e+e**2)/2304
    if not abs(direct_total-arb(q)/UNIT)<cap:
        raise ArithmeticError("Density charge failed")
    return dict(indices=pair,integer=q,reference=direct_total.str(36),charge=cap.str(28),**info)


def calculate(pool):
    ctx.prec=224
    grids=json.loads((HERE/"finite_rule.json").read_bytes())
    trials=[]
    for test in grids:
        jobs=[(test["orders"],p) for p in product(range(DALITZ),repeat=2)]
        rows=pool.map(point,jobs)
        for a,b in zip(rows,test["results"][-1]["points"],strict=True):
            if tuple(b["indices"])!=a["indices"] or not arb(a["reference"]).overlaps(arb(b["reference"])):
                raise ArithmeticError("Reflected and unreduced densities disagree")
        total=sum(a["integer"] for a in rows)
        cost=sum(arb(a["charge"]) for a in rows)
        ref=sum(arb(a["reference"]) for a in rows)
        err=abs(ref-arb(total)/UNIT)
        if not (err<cost and ref.overlaps(arb(test["results"][-1]["reference"]))):
            raise ArithmeticError("Grid sum mismatch")
        trials.append(dict(orders=test["orders"],points=rows,reference=ref.str(33),integer=total,
                           integer_error=err.str(24),charge=cost.str(24)))
        print(test["orders"],total,ref.str(16),err.str(8))
    route=json.loads((HERE.parent/"P0b/route.json").read_bytes())
    layers=json.loads((HERE.parent/"P1inner/layers.json").read_bytes())
    summary=[]
    for row,layer in zip(route[:2],layers,strict=True):
        info=counts(row["panels"],row["radial_order"],row["polar_order"],row["periodic_count"])
        if info["full"]!=row["product_nodes"] or layer["x"]!=row["x"]:
            raise ArithmeticError("Inconsistent route")
        summary.append(dict(x=row["x"],all_dalitz=info["orbits"]*layer["dalitz_order"]**2,**info))
    return dict(bits=176,grids=trials,design_counts_only=summary)


if __name__=="__main__":
    with multiprocessing.get_context("spawn").Pool(4) as pool:
        result=calculate(pool)
    (HERE/"reflection.json").write_text(json.dumps(result,indent=1))
