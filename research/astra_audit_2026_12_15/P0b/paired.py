"""Real paired tails, mechanical replay and a falsification search. No production."""
import hashlib
import json
from pathlib import Path
import re
import sys
from flint import arb, ctx
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OPUS = ROOT/"research/o4_handoff_2026-12-11/opus"
FROZEN = HERE/"inputs.md"
sys.path[:0] = [str(OPUS),str(ROOT/"reproducibility")]
import rot_design as design
import o4_two_loop_numeric as engine
import o4_gates as gates


def verify_inputs():
    data=FROZEN.read_bytes()
    assert hashlib.sha256(data).hexdigest()=="201bd95b0aafa3c461b0ebc47bd8d08077fb17b87236e302d0b6b67c5d23ad23"
    pairs=re.findall(r"\| (\S+) \| ([a-f0-9]{64}) \|",data.decode())
    assert len(pairs)==4
    for name,value in pairs:
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==value,name


def corrected(x,angle=0,strip=0):
    angle,strip=arb(angle),arb(strip)
    if not (0<=angle<arb.pi()/2 and strip>=0):
        raise ValueError("Invalid sector")
    d=(1-angle.sin())**(-arb(1)/2)
    q=d*arb(x)*strip.exp()/2
    if not (0<q<1):
        raise ValueError("Series outside its disk")
    def even(n):
        return ((1+q)**n+(1-q)**n)/(2*(1-q*q)**n)-1
    mass=15*d**4*2*q*((1-q)**-5-(1+q)**-5)
    exceptional=3*2+2*2
    diagrams=6*(4+4+2)
    factor=diagrams*4*max(8,exceptional)
    return [(4*strip).exp()*value for value in
            (24*d**4*even(4),factor*d**8*even(6)+mass)]


def replay():
    verify_inputs()
    ctx.prec=192
    prior={r["x"]:r for r in json.loads((OPUS/"rot_design.json").read_bytes()) if r["tail"]=="paired_h6"}
    saved=design.constants
    rows=[]
    try:
        design.constants=corrected
        for i,x in enumerate(design.X):
            constants=corrected(x)
            assert all(u.overlaps(v) for u,v in zip(constants,saved(x)))
            row=design.design(i,"paired_h6")
            old=prior[x]
            row.update(constants=[c.str(19) for c in constants],old_hi=old["log_limits"][1],
                       old_nodes=old["product_nodes"],node_delta=row["product_nodes"]-old["product_nodes"])
            print(x,row["constants"],row["log_limits"],row["product_nodes"],row["node_delta"],flush=True)
            rows.append(row)
    finally:
        design.constants=saved
    (HERE/"route.json").write_text(json.dumps(rows,indent=2))


def search():
    verify_inputs()
    ctx.prec=192
    directions=np.random.default_rng(15122026).normal(size=(9,4))
    directions/=np.linalg.norm(directions,axis=1)[:,None]
    directions=np.vstack([np.eye(4),directions])
    both=np.vstack([directions,-directions])
    radii=np.logspace(-1,4,26)
    points=np.concatenate([r*both for r in radii])
    momenta=engine.wick(points)
    configs=[[1/3]*3,[.5,1/3,1/6],[.73,.25,.02],[.979,.02,.001]]
    rows=[]
    for y in configs:
        cfg=engine.Config(*gates.dalitz_config(y))
        for nu,nt in [(16,10),(24,16)]:
            _,base,_=engine._chunk_values(cfg,momenta,0,nu,nt,True)
            for x in design.X:
                _,actual,margin=engine._chunk_values(cfg,momenta,float(x),nu,nt,False)
                delta=sum(actual[key]-base[key] for key in engine.CLASSES)/4
                value=(delta+5*actual["xi_d_one"]/8).reshape(len(radii),2,len(directions),-1)
                paired=np.abs(value.mean(axis=1))
                h=np.hypot(1,radii)
                ratio=paired/(float(corrected(x)[1])*(1+np.log(h))/h**6)[:,None,None]
                assert margin>0 and np.all(np.isfinite(ratio))
                for r,ratios in zip(radii,ratio):
                    direction,pol=np.unravel_index(ratios.argmax(),ratios.shape)
                    rows.append(dict(x=x,y=y,orders=[nu,nt],radius=float(r),
                        ratio=float(ratios.max()),direction=directions[direction].tolist(),component=int(pol)))
                    if ratios.max()>1:
                        (HERE/"counterexample.json").write_text(json.dumps(rows[-1],indent=1))
                        raise SystemExit("Ratio above one. Candidate frozen for independent evaluation.")
    best=max(rows,key=lambda v:v["ratio"])
    output=dict(status="Float64 search only",maximizer=best,directions=directions.tolist(),
                evaluations=len(rows)*len(directions)*24,rows=rows)
    print(best,output["evaluations"])
    (HERE/"search.json").write_text(json.dumps(output,indent=1))


if __name__=="__main__":
    {"search":search,"replay":replay}[sys.argv[1]]()
