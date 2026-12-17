"""Recheck the largest NumPy ratio at elevated precision before interpreting it."""
from pathlib import Path
import json
import sys
from flint import arb,acb,ctx
from paired import corrected,HERE,design
sys.path.insert(0,str(HERE.parent/"P1inner"))
from ball_probe import evaluate


def check(radius,x,nu,nt):
    k=[[arb(1)/3,arb(1)/3,arb(0),arb(0)],
       [arb(1)/3,-arb(1)/6,arb(3).sqrt()/6,arb(0)],
       [arb(1)/3,-arb(1)/6,-arb(3).sqrt()/6,arb(0)]]
    K=[[arb(int(i==0))/2-sum(q[i] for j,q in enumerate(k) if m&(1<<j)) for i in range(4)] for m in range(8)]
    f=[evaluate([acb(0,sign*radius),arb(0),arb(0),arb(0)],K,arb(x),nu,nt)[1] for sign in (1,-1)]
    h=(1+arb(radius)**2).sqrt()
    value=sum(f)/2
    ratio=abs(value)/(corrected(x)[1]*(1+h.log())/h**6)
    assert ratio<1
    return dict(orders=[nu,nt],value=value.str(16),ratio=ratio.str(16))


if __name__=="__main__":
    ctx.prec=192
    peak=json.loads((HERE/"search.json").read_bytes())["maximizer"]
    assert peak["y"]==[1/3]*3 and peak["direction"]==[0,0,0,1]
    assert peak["component"]==16 and peak["x"]==design.X[0]
    rows=[check(int(peak["radius"]),peak["x"],nv,nt) for nv,nt in ((16,10),(24,16),(32,22))]
    print(rows)
    (HERE/"peak.json").write_text(json.dumps(dict(numpy=peak,balls=rows),indent=2))
