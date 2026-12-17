"""Finite validation only. No production abscissa or production grid is integrated."""
import json
import itertools
import time
import multiprocessing
from stable_engine import HERE,engine,raw,gates,np


def ward_inner():
    points,_=gates.fund_rule(4)
    directions,_=raw.sphere3_rule(4,4,10)
    rows=[]
    for scale in (.8,1.043799543948948):
        p,pols=gates.dalitz_config(points[5])
        cfg=raw.Config(p,pols)
        radii=np.array([.03,.3,1.,4.,50.,1000.,10000.,22026.])
        # Align common momentum and use exact external differences in the contractions.
        common=raw.wick((radii[:,None,None]*directions[None,::20]).reshape(-1,4))
        for n in [10,16,24]:
            maxima={label:np.zeros((len(radii),3)) for label in ("original","stable")}
            for a,b,c in [(7,6,4),(6,2,0),(2,0,7),(0,7,6)]:
                p1,p2,p3=[common+scale*cfg.K[k] for k in (a,b,c)]
                d1,d2=scale*(cfg.K[a]-cfg.K[b]),scale*(cfg.K[b]-cfg.K[c])
                eps=np.eye(4)[1:]
                for label,module in [("original",raw),("stable",engine)]:
                    first=module.vertex_R(p1,p2,d1[None],nu=n)[:,0]
                    target=module.sigma_R(p2)-module.sigma_R(p1)
                    second=module.g_function(p1,p2,p3,module.slash(d1[None]),module.slash(eps),n)[:,0]
                    rhs2=module.vertex_R(p2,p3,eps,nu=n)-module.vertex_R(p1,p3,eps,nu=n)
                    third=module.g_function(p1,p2,p3,module.slash(eps),module.slash(d2[None]),n)[:,:,0]
                    rhs3=module.vertex_R(p1,p3,eps,nu=n)-module.vertex_R(p1,p2,eps,nu=n)
                    for j,res in enumerate((first-target,second-rhs2,third-rhs3)):
                        errs=np.abs(res.reshape(len(radii),-1)).max(axis=1)
                        maxima[label][:,j]=np.maximum(maxima[label][:,j],errs)
            for k,r in enumerate(radii):
                rows.append(dict(scale=scale,radius=r,order=n,**{key:v[k].tolist() for key,v in maxima.items()}))
    return rows


def piece(task):
    config,scale,nodes,weights,ninner=task
    result=engine.integrate(config,[scale],nodes,weights,nu=ninner,ntri=ninner,chunk=112)
    return [result["one"][0],result["xi_d_one"][0]]+[result["classes"][k][0] for k in engine.CLASSES]


def integrated(nr,na,ninner,pool=None,reduce=False):
    scale=.8
    # Physical entries plus one momentum replacement per leg.
    p,pols=gates.dalitz_config([.21,.33,.46])
    physical=tuple(len(a) for a in pols)
    config=raw.Config(p,[np.vstack((a,p[i])) for i,a in enumerate(pols)])
    nodes,weights=engine.outer_grid(nr,na,na,2*na)
    full_count=len(nodes)
    if reduce:
        # At real x, time reflection conjugates the trace. Reflection in z
        # multiplies it by (-1)^number_of_normal_polarizations.
        idx=np.indices((nr,na,na,2*na)).reshape(4,-1)
        keep=(2*idx[1]<na)&(2*idx[2]<na)
        nodes=nodes[keep].copy()
        weights=weights[keep].copy()
        for axis,column in [(1,3),(2,2)]:
            paired=2*idx[axis,keep]!=na-1
            weights[paired]*=2
            nodes[~paired,column]=0
    tasks=[(config,scale,nodes[i:i+112],weights[i:i+112],ninner) for i in range(0,len(nodes),112)]
    outputs=list(map(piece,tasks)) if pool is None else pool.map(piece,tasks,chunksize=1)
    values=[sum(parts) for parts in zip(*outputs)]
    if reduce:
        indices=np.indices(values[0].shape)
        z_count=sum((indices[i]==choice).astype(int) for i,choice in enumerate([2,0,0,0]))
        values=[np.where(z_count%2==0,a.real,0.) for a in values]
    one,der=values[:2]
    two=sum(values[2:])+5*der/8
    select=tuple(slice(0,j) for j in physical)
    normal=[2,0,0,0]
    odd=[k for k in itertools.product(*[range(n) for n in physical])
         if sum(k[i]==normal[i] for i in range(4))%2]
    ward=[]
    for i,n in enumerate(physical):
        s=list(select)
        s[i]=n
        s=tuple(s)
        ward.append(dict(leg=i,components=one[s].size,one=float(np.max(abs(one[s]))),
                         two=float(np.max(abs(two[s]))),
                         scale=max(float(np.max(abs(a[s]))) for a in values[2:])))
    box=gates.box_tensor(p,pols,scale,16)
    return dict(nr=nr,na=na,inner=ninner,nodes=full_count,evaluated=len(nodes),projected=reduce,ward=ward,
                one_max=float(np.max(abs(one[select]))),two_max=float(np.max(abs(two[select]))),
                box_discrepancy=float(np.max(abs(one[select]-box))),
                odd_max=float(max(abs(t[k]) for t in (one,two) for k in odd)),
                imaginary_max=float(max(np.max(abs(t[select].imag)) for t in (one,two))),
                physical_one=one[select].real.ravel().tolist(),physical_two=two[select].real.ravel().tolist())


if __name__=="__main__":
    start=time.perf_counter()
    data=ward_inner()
    (HERE/"inner_ward.json").write_text(json.dumps(data,indent=1))
    print("Inner",data[-1],flush=True)
    summary=[]
    with multiprocessing.get_context("spawn").Pool(4) as pool:
        for orders in [(8,5,8,False),(8,5,8,True),(12,7,10,True),(16,9,12,True)]:
            result=integrated(*orders[:3],pool=pool,reduce=orders[-1])
            summary.append(result)
            (HERE/"integrated_ward.json").write_text(json.dumps(summary,indent=1))
            print(orders,result["nodes"],result["box_discrepancy"],max(w["two"] for w in result["ward"]),
                  time.perf_counter()-start,flush=True)
