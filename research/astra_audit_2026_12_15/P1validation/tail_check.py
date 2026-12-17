"""Repeat the prescribed real-axis stress test with the isolated endpoint engine."""
import json
import sys
from types import FunctionType
from flint import acb,arb,ctx
from stable_engine import HERE, engine
from ball_engine import weighted, PHYSICAL
from finite_rule import analytic

sys.path.insert(0,str(HERE.parent/"P0b"))
import paired


def check_peak(row):
    ctx.prec=192
    x=arb(row["x"])
    y=[arb(1)/3]*3 if row["y"]==[1/3]*3 else [arb(str(t)) for t in row["y"]]
    if row["y"]==[.5,1/3,1/6]:
        y=[arb(1)/2,arb(1)/3,arb(1)/6]
    if not (sum(y)-1).contains(0):
        raise ArithmeticError("Unknown configuration")
    e,f=(1-y[0])/2,(1-y[1])/2
    c=1-y[2]/(2*e*f)
    k=[[e,e,arb(0),arb(0)],[f,f*c,f*(1-c*c).sqrt(),arb(0)]]
    k.append([int(i==0)-k[0][i]-k[1][i] for i in range(4)])
    K=[[arb(int(i==0))/2-sum(q[i] for j,q in enumerate(k) if m&(1<<j)) for i in range(4)] for m in range(8)]
    unit=[arb(t) for t in row["direction"]]
    norm=sum(v**2 for v in unit).sqrt()
    r=arb(row["radius"])
    h=(1+r*r).sqrt()
    P=[acb(0,r*unit[3]/norm)]+[r*v/norm for v in unit[:3]]
    data=[]
    for nv,nt in ((16,10),(24,16),(32,22)):
        tensors=[weighted([sign*t for t in P],K,arb(1),x,nv,nt,moment_rule=analytic)
                 for sign in (-1,1)]
        ratios=[abs(sum(t[key][1] for t in tensors)/2)*h**6/
                (paired.corrected(row["x"])[1]*(1+h.log())) for key in PHYSICAL]
        data.append(dict(orders=[nv,nt],selected=ratios[row["component"]].str(22),
                         all_components=[v.str(22) for v in ratios]))
        if not all(v<1 for v in ratios):
            (HERE/"peak_failure.json").write_text(json.dumps(data,indent=1))
            raise ArithmeticError("Peak failed the paired bound")
    return data


if __name__=="__main__":
    # Separate globals confine the output path and floating engine to this copy.
    run=FunctionType(paired.search.__code__,dict(vars(paired),engine=engine,HERE=HERE))
    run()
    revised=json.loads((HERE/"search.json").read_bytes())
    prior=json.loads((HERE.parent/"P0b/search.json").read_bytes())
    initial=prior["maximizer"]
    compare=[r for r in revised["rows"] if all(r[k]==initial[k] for k in ("radius","x","orders","y"))]
    result=dict(original=initial,rerun_group=compare,revised=revised["maximizer"],
                enclosed=check_peak(revised["maximizer"]))
    if any(initial[k]!=revised["maximizer"][k] for k in ("radius","x","y","direction","component")):
        result["original_enclosed"]=check_peak(initial)
    print([r["selected"] for r in result["enclosed"]])
    (HERE/"tail_check.json").write_text(json.dumps(result,indent=1))
