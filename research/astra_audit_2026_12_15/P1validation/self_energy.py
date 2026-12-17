"""Evaluate the Ward difference without subtracting two large self energies."""
import json
from flint import acb,arb,ctx
from stable_engine import raw as E, engine, gates, np, HERE


def difference(p1,p2,shift):
    """Sigma(p2)-Sigma(p1), given shift=p2-p1 independently of the large momenta."""
    s1=E.mdot(p1,p1)
    s2=E.mdot(p2,p2)
    ds=E.mdot(p1+p2,shift)
    change=-ds/(1-s1)
    if not (np.all(abs(s1)>2) and np.all(abs(s2)>2) and np.all(abs(change)<.5)):
        raise ArithmeticError("Use the ordinary or series branch at small momentum")
    # The logarithm identity holds here since both endpoints have positive
    # real part and the ratio lies inside a disk about one.
    if np.any((1-s1).real<=0) or np.any((1-s2).real<=0):
        raise ArithmeticError("Nonpositive endpoint")
    log1=np.log1p(-s1)
    # Form the real change via log1p on a real argument. Some complex
    # log1p libraries first add one to the real argument.
    logdiff=.5*np.log1p(2*change.real+abs(change)**2)+1j*np.arctan2(change.imag,1+change.real)
    u=ds/(s1*s2)
    d0=(1-1/s2)*logdiff+u*log1
    d1=((1-1/s2**2)*logdiff+u*(1/s1+1/s2)*log1+u)/2
    t2=(1-1/s2**2)*np.log1p(-s2)/2-1/(2*s2)-.25
    return (2*(E.slash(shift)*t2[...,None,None]+E.slash(p1)*d1[...,None,None])
            -4*d0[...,None,None]*E.ONE)


def reference(p,offset):
    import ball_engine as balls
    def sigma(v):
        _,_,l0,l1=balls.moments(1,balls.dot(v,v))
        return 2*balls.slash(v)*l1-4*balls.I*l0
    # Rebuild p2 from p1 and the independently specified dyadic shift.
    v=[acb(complex(z)) for z in p]
    b=[a+acb(complex(t)) for a,t in zip(v,offset)]
    return sigma(b)-sigma(v)


def check():
    ctx.prec=192
    points,_=gates.fund_rule(4)
    cfg=E.Config(*gates.dalitz_config(points[5]))
    directions,_=E.sphere3_rule(4,4,10)
    rows=[]
    for x in (.8,1.043799543948948):
        for radius in (50.,1000.,10000.,22026.):
            common=E.wick(radius*directions[::20])
            maxima=np.zeros(4)
            for i,j in ((7,6),(6,2),(2,0),(0,7)):
                p1,p2=[common+x*cfg.K[k] for k in (i,j)]
                shift=x*(cfg.K[j]-cfg.K[i])
                contracted=engine.vertex_R(p1,p2,-shift[None],nu=24)[:,0]
                plain=E.sigma_R(p2)-E.sigma_R(p1)
                stable=difference(p1,p2,shift)
                for k,p in enumerate(p1):
                    target=reference(p,shift)
                    for l,value in enumerate((plain[k],stable[k],contracted[k])):
                        err=max(float(abs(target[m,n]-complex(value[m,n])).upper()) for m in range(4) for n in range(4))
                        maxima[l]=max(maxima[l],err)
                maxima[3]=max(maxima[3],np.max(abs(stable-contracted)))
            rows.append(dict(scale=x,radius=radius,ordinary_error=maxima[0],difference_error=maxima[1],
                             vertex_error=maxima[2],ward_residual=maxima[3]))
    return rows


if __name__=="__main__":
    data=check()
    print(json.dumps(data[-1],indent=1))
    (HERE/"self_energy.json").write_text(json.dumps(data,indent=1))
