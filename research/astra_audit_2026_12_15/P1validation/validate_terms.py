"""Compare all physical polarizations and each single Ward replacement at six points."""
from ball_engine import (HERE, ctx, PHYSICAL, NORMAL, weighted, discretize, geometry, arb,
                         polarizations, np, raw, engine, UNIT, json)
from itertools import product


def floating(module,args):
    P,K,w,x,nv,nt,_=args
    p,bases=polarizations(K)
    arrays=[np.array([[float(a) for a in q] for q in basis+[momentum]])
            for momentum,basis in zip(p,bases)]
    cfg=module.Config(np.array([[float(a) for a in q] for q in p]),arrays)
    cfg.K=np.array([[float(a) for a in q] for q in K])
    pt=np.array([[complex(v) for v in P]])
    base,zero,_=module._chunk_values(cfg,pt,0.,nv,nt,True)
    one,two,_=module._chunk_values(cfg,pt,float(x),nv,nt,False)
    full=sum(two[k]-zero[k] for k in module.CLASSES)/4+5*two["xi_d_one"]/8
    return ((one-base)[0]*float(w),full[0]*float(w))


def run(i,panel,previous):
    records=[]
    values=[]
    for bits in (144,224):
        ctx.prec=bits
        args=geometry(i,panel)
        current=weighted(*args[:-1],include_ward=True)
        encoded=discretize(current)
        assert len(current)==68
        maxrad=max(float(v.rad()) for seq in current.values() for v in seq)
        records.append(dict(bits=bits,max_radius=maxrad,accepted=len(encoded)*2))
        if values:
            assert all(v.overlaps(w) for key in current for v,w in zip(values[0][key],current[key]))
            assert values[1]==encoded
        values=[current,encoded]
    assert [list(z) for z in encoded[NORMAL]]==previous["integers"]
    floats={"original":floating(raw,args),"stable":floating(engine,args)}
    families={"physical":PHYSICAL,"ward":[k for k in current if k not in PHYSICAL]}
    detail=[]
    for key,seq in current.items():
        row=dict(polarization=key,physical=key in PHYSICAL,
                 intervals=[v.str(22) for v in seq],integers=encoded[key])
        for label,terms in floats.items():
            # The comparison subtracts each dyadic result from a reference ball.
            distances=[abs(ref-complex(t[key])) for ref,t in zip(seq,terms)]
            row[label]=[float(d.upper()) for d in distances]
            row[label+"_gate"]=["below" if d<arb(1)/UNIT else
                                "above" if d>arb(1)/UNIT else "unresolved" for d in distances]
            row[label+"_coordinate_excess"]=[max(abs((ref-complex(t[key])).real).lower(),
                                                   abs((ref-complex(t[key])).imag).lower())>arb(1)/UNIT
                                              for ref,t in zip(seq,terms)]
        detail.append(row)
    metrics={}
    for family in families:
        selection=[r for r in detail if r["physical"]==(family=="physical")]
        metrics[family]={}
        for label in floats:
            worst=max(selection,key=lambda r:r[label][1])
            metrics[family][label]=dict(max_one=max(r[label][0] for r in selection),
                max_two=worst[label][1],worst_two=worst["polarization"],
                exceeds_quantum=sum(r[label+"_gate"][1]=="above" for r in selection),
                exceeds_coordinate=sum(r[label+"_coordinate_excess"][1] for r in selection))
    return dict(node=i+1,panel=panel-4,orders=args[4:6],precision=records,metrics=metrics,entries=detail)


if __name__=="__main__":
    previous=json.loads((HERE.parent/"P1inner/probe.json").read_bytes())
    records=[]
    for i,panel in product(range(2),[0,4,13]):
        record=run(i,panel,previous[2*len(records)])
        records.append(record)
        print(i+1,panel-4,record["metrics"]["physical"],flush=True)
    (HERE/"terms.json").write_text(json.dumps(records,indent=1))
