"""Isolate lost digits on the last panel. Two algebraic bases, one quadrature."""
import json
import numpy as np
from flint import arb,acb,ctx
import ball_probe as ref

E=ref.engine
HERE=ref.HERE


def shifted_moments(a,d):
    # D=d+(a-d)*tau. This diagnostic is restricted to large outer radii.
    delta=a-d
    assert np.min(np.abs(delta))>100
    h=[(np.log(a)-np.log(d))/delta]
    j=[1/(a*d)]
    for k in range(1,4):
        h.append((1/k-d*h[-1])/delta)
        j.append((h[-2]-d*j[-1])/delta)
    return h,j


def stable_triangle(indices,P,shifts,pol,n):
    U,w=E.triangle_rule(n)
    offsets=shifts[list(indices)]
    ps=P+offsets
    a=1-U@E.mdot(ps,ps)
    # Compute the variance with small offsets before adding P.
    d=np.ones_like(a)
    for i in range(3):
        for j in range(i):
            delta=offsets[i]-offsets[j]
            d-=U[:,i]*U[:,j]*E.mdot(delta,delta)
    bar=U@offsets
    H,J=shifted_moments(a,d)
    def mul(v,m):
        return v[:,None,None]*m
    a0,b0,c0=[E.ONE+E.slash(offset-bar) for offset in offsets]
    L=E.slash(P+bar)
    ab=a0@pol@b0
    mix=a0@pol@L+L@pol@b0
    ll=L@pol@L
    X=mul(J[0],ab@pol@c0)+mul(J[1],mix@pol@c0+ab@pol@L)
    X+=mul(J[2],ll@pol@c0+mix@pol@L)+mul(J[3],ll@pol@L)
    A,B,C=[mul(H[0]-H[1],v)+mul(H[1]-H[2],L) for v in (a0,b0,c0)]
    residue=pol@pol@C+A@pol@pol-E.kmap(pol@B@pol)/2
    return E.kmap(np.tensordot(w,X+residue,1))


def compare(route,layer):
    ctx.prec=224
    p,k,weight,_,panel=ref.geometry(route,layer,13)
    nv,nt=panel["vertex"],panel["triangle"]
    x=float(route["x"])
    P=np.array([complex(v) for v in p])
    K=np.array([[float(v) for v in s] for s in k])
    cfg=E.Config(np.zeros((4,4)),[np.array([[0.,0.,0.,1.]])]*4)
    cfg.K=K
    _,raw,_=E._chunk_values(cfg,P[None,:],x,nv,nt,False)
    _,zero,_=E._chunk_values(cfg,P[None,:],0,nv,nt,True)
    w=float(weight)
    original={key:(raw[key]-zero[key]).item()*w/4 for key in E.CLASSES}
    original["mass"]=raw["xi_d_one"].item()*5*w/8
    def evaluate(shifts):
        pol=cfg.E[0][0]
        S=E.propagator(P+shifts)
        total=0j
        for _,b,c in ref.permutations((1,2,4)):
            masks=[7,b|c,c,0]
            for i in range(2):
                a,b1,c1,d=masks[i:]+masks[:i]
                g=stable_triangle((a,b1,c1),P,shifts,pol,nt)
                total+=np.trace(pol@S[a]@g@S[c1]@pol@S[d])
        return total
    triangle=w*(evaluate(x*K)-evaluate(0*K))/4
    # Re-evaluate the exact same geometry as binary64 dyadics inside the ball engine.
    p64=[acb(v.real,v.imag) for v in P]
    k64=[[arb(v) for v in a] for a in K]
    exact=ref.evaluate(p64,k64,arb(x),nv,nt)[1]*arb(w)
    before=sum(original.values())
    after=sum(v for key,v in original.items() if key!="g")+triangle
    change=abs(before-complex(exact))
    residual=abs(after-complex(exact))
    assert residual<change/100
    return dict(x=route["x"],panel=9,dyadic_reference=exact.str(16),
                original_classes={key:[v.real,v.imag] for key,v in original.items()},
                original=[before.real,before.imag],triangle_replaced=[after.real,after.imag],
                before_error=change,after_error=residual,improvement=change/residual)


if __name__=="__main__":
    layers=json.loads((HERE/"layers.json").read_bytes())
    routes=json.loads((HERE.parent/"P0b/route.json").read_bytes())
    result=[compare(route,layer) for route,layer in zip(routes,layers)]
    print(json.dumps(result,indent=1))
    (HERE/"cancellation.json").write_text(json.dumps(result,indent=2))
