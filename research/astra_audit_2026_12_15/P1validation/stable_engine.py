"""Numerical cross-check of the finite O4 rule. The shared engine stays untouched."""
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
import importlib.util
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path.insert(0,str(ROOT/"reproducibility"))
import o4_two_loop_numeric as raw
import o4_gates as gates

# A private module has independent function globals, keeping the reference live.
spec=importlib.util.spec_from_file_location("finite_rule_copy",raw.__file__)
engine=importlib.util.module_from_spec(spec)
spec.loader.exec_module(engine)


def endpoint_moments(a,d,triangle=True):
    """H and J use tau = 1-t. Accept complex A,d in the right half-plane."""
    a,d=np.broadcast_arrays(np.asarray(a,complex),np.asarray(d,complex))
    if not (np.all(a.real>0) and np.all(d.real>0)):
        raise ArithmeticError("A denominator left the right half-plane")
    delta=a-d
    z=delta/a
    small=np.abs(z)<.15
    h=[np.empty_like(a) for _ in range(3)]
    j=[np.empty_like(a) for _ in range(4)] if triangle else []
    log_moment=np.empty_like(a)
    if small.any():
        # On the original 13-term branch reproduce its truncated polynomials.
        # Otherwise use 24 terms at |z|<0.15 to avoid unstable recursion.
        for mask,count in ((small & (np.abs(z)<.05),13),(small & (np.abs(z)>=.05),24)):
            if not mask.any():
                continue
            t=z[mask]
            ns=range(count)
            for k in range(3):
                h[k][mask]=raw._horner(t,[1/((n+k+1)*comb(n+k,k)) for n in ns])/a[mask]
            for k in range(len(j)):
                j[k][mask]=raw._horner(t,[(n+1)/((n+k+1)*comb(n+k,k)) for n in ns])/a[mask]**2
            log_moment[mask]=np.log(a[mask])/2-t*raw._horner(t,[1/((n+1)*(n+3)) for n in ns])
    large=~small
    if large.any():
        A,D,B=a[large],d[large],delta[large]
        log_a,log_d=np.log(A),np.log(D)
        h[0][large]=(log_a-log_d)/B
        for k in (1,2):
            h[k][large]=(1/k-D*h[k-1][large])/B
        if triangle:
            j[0][large]=1/(A*D)
            for k in (1,2,3):
                j[k][large]=(h[k-1][large]-D*j[k-1][large])/B
        # Equivalent to integration by parts; avoid cancellation at large B.
        log_moment[large]=(log_d+B*(h[0][large]-2*h[1][large]+h[2][large]))/2
    return h,j,log_moment


def endpoints(ps,u):
    """Form the small endpoint directly from momentum differences."""
    a=1-np.stack([raw.mdot(p,p) for p in ps],axis=-1)@u.T
    d=np.ones_like(a)
    for i,p in enumerate(ps):
        for k in range(i):
            diff=p-ps[k]
            d-=raw.mdot(diff,diff)[:,None]*(u[:,i]*u[:,k])
    return a,d


@lru_cache(None)
def vertex_rule(n):
    u,w=raw.gauss01(n)
    return np.column_stack((u,1-u)),w


def stable_vertex(p1,p2,eps,E=None,nu=16):
    u,w=vertex_rule(nu)
    h,_,log=endpoint_moments(*endpoints((p1,p2),u),triangle=False)
    s=u[:,0]
    v0=h[0]@w
    v1=h[1]@w
    v2=h[2]@w
    b1=-(h[0]-h[1])@(w*s)
    b2=(h[0]-2*h[1]+h[2])@(w*s*s)
    mixed=-(h[1]-h[2])@(w*s)
    if E is None:
        E=raw.slash(eps)
    base=raw.slash(p2)[:,None]
    diff=raw.slash(p1-p2)[:,None]
    e=E[None]
    def scale(c):
        return c[:,None,None,None]
    X=scale(v2)*(base@e@base)+scale(mixed)*(diff@e@base+base@e@diff)
    X+=scale(b2+b1)*(diff@e@diff)+scale(v1)*(base@e@diff)
    y=2*v1[:,None]*raw.mdot(p2[:,None],eps[None])
    y+=(2*b1+v0)[:,None]*raw.mdot((p1-p2)[:,None],eps[None])
    return 2*X-4*y[...,None,None]*raw.ONE+2*scale(v0-1-log@w)*e


def coefficients():
    # In basis (I, slash(p1-p3), slash(p2-p3), slash(p3)), the last
    # slot always carries tau. The third factor has no Kronecker offset.
    table=np.zeros((4,4,4,len(raw._MONO)),dtype=int)
    for indices in product(range(4),repeat=3):
        terms={(0,0,0):1}
        for slot,k in enumerate(indices):
            if k==0:
                continue
            power=tuple(int(i==k) for i in (1,2,3))
            factors={power:1 if k==3 else -1}
            if k<3 and slot==k-1:
                factors[(0,0,0)]=1
            terms=raw._poly_mul(terms,factors)
        for power,coef in terms.items():
            table[indices+(raw._MONO_INDEX[power],)]=coef
    return table.reshape(64,-1)


TABLE=coefficients()


@lru_cache(None)
def triangle_rule(n):
    u,w=raw.triangle_rule(n)
    groups={}
    for index,(i,j,k) in enumerate(raw._MONO):
        groups.setdefault((k,i+j),[]).append((index,w*u[:,0]**i*u[:,1]**j))
    return u,w,[(k,b,[t[0] for t in rows],np.stack([t[1] for t in rows],axis=1))
                for (k,b),rows in groups.items()]


def triangle_scalars(p1,p2,p3,ntri):
    u,w,groups=triangle_rule(ntri)
    a,d=endpoints((p1,p2,p3),u)
    h,j,_=endpoint_moments(a,d)
    values=np.empty((len(p1),len(raw._MONO)),complex)
    for k,b,idx,weights in groups:
        moments=sum((-1)**i*comb(b,i)*j[k+i] for i in range(b+1))
        values[:,idx]=moments@weights
    # The single-line terms contain one extra t factor.
    extra=h[0]-2*h[1]+h[2]
    linear=np.stack([(h[0]-h[1])@w,-extra@(u[:,0]*w),-extra@(u[:,1]*w),(h[1]-h[2])@w],axis=1)
    return values,linear,np.minimum(a.real,d.real).min(axis=1)


def stable_triangle(p1,p2,p3,Ea,Eb,ntri=10,monitor=None):
    values,linear,margin=triangle_scalars(p1,p2,p3,ntri)
    if monitor is not None:
        monitor.append(float(margin.min()))
    n=len(p1)
    W=(values@TABLE.T).reshape(n,4,4,4)
    V=np.stack([np.broadcast_to(raw.ONE,(n,4,4)),raw.slash(p1-p3),raw.slash(p2-p3),raw.slash(p3)],axis=1)
    last=np.einsum("nabc,ncij->nabij",W,V)
    right=np.einsum("nbqij,nabjk->nqaik",V[:,:,None]@Eb[None,None],last)
    X=np.einsum("napij,nqajk->npqik",V[:,:,None]@Ea[None,None],right)
    base=np.einsum("na,naij->nij",linear,V)
    left=base+linear[:,0,None,None]*V[:,1]
    middle=base+linear[:,0,None,None]*V[:,2]
    both=Ea[:,None]@Eb[None]
    contractions=both[None]@base[:,None,None]+left[:,None,None]@both[None]
    contractions-=raw.kmap(Ea[None,:,None]@middle[:,None,None]@Eb[None,None])/2
    return raw.kmap(X+contractions)


engine.vertex_R=stable_vertex
engine.g_function=stable_triangle
