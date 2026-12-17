"""Binary64 fixed-size comparison on a mapped radial grid unrelated to the production panels."""
from fractions import Fraction as Q
from multiprocessing import get_context
from pathlib import Path
import json,sys
import numpy as np
from flint import arb,ctx

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"astra_audit_2026_12_15/P1validation"))
from stable_engine import engine, gates
from ball_engine import EVEN


def evaluate(job):
    ctx.prec=144
    (nr,n,inner),row=job
    y=[float(Q(x)) for x in row["y"]]
    p,pol=gates.dalitz_config(y)
    config=engine.Config(p,pol)
    points,weights=engine.outer_grid(nr,n,n,2*n)
    select=(points[:,2]>0)&(points[:,3]>0)
    result=engine.integrate(config,[1.],points[select],4*weights[select],nu=inner,ntri=inner,chunk=128)
    t=sum(z[0] for z in result["classes"].values())+5*result["xi_d_one"][0]/8
    a=np.array([float(arb(v)) for v in row["one_loop"]])
    b=np.array([t[key].real for key in EVEN])
    c=np.array([result["one"][0][key].real for key in EVEN])
    w=float(arb(row["weight"]))/2304
    return dict(count=int(select.sum()),A2=float(w*sum(abs(b))),
                mixed=float(w*(a@b)),same_grid=float(w*(c@b)),box_error=float(max(abs(c-a))))


def calculate():
    data=json.loads((HERE/"simplex.json").read_bytes())
    if [tuple(k) for k in data["labels"]]!=EVEN or data["studies"][0]["x"]!="1":
        raise ValueError("Wrong basis or scale")
    outputs=[]
    with get_context("spawn").Pool(4) as pool:
        for shape in [(8,4,8),(12,4,8),(12,6,8),(12,6,10)]:
            batch=pool.map(evaluate,[(shape,row) for row in data["studies"][0]["points"]],chunksize=1)
            item={k:sum(r[k] for r in batch) for k in ("count","A2","mixed","same_grid")}
            item.update(orders=shape,box_max=max(r["box_error"] for r in batch))
            outputs.append(item)
            print(item,flush=True)
    return dict(status="Floating evidence at x=1 only. No verified center.",results=outputs)


if __name__=="__main__":
    (HERE/"pilot.json").write_text(json.dumps(calculate(),indent=1))
