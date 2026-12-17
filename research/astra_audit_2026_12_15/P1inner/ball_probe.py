"""Isolated weighted quadrature terms for one normal polarization. No node production."""
from pathlib import Path
from itertools import permutations
from functools import lru_cache
import json
import sys
from flint import arb,acb,acb_mat,ctx

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/"reproducibility"))
import o4_two_loop_numeric as engine
from rounding import complex_term,quantize,UNIT
import numpy as np


def matrix(m):
    return acb_mat([[acb(int(z.real),int(z.imag)) for z in row] for row in m])


I=matrix(engine.ONE)
G=[matrix(m) for m in engine.G]
E=-G[3]
J=acb(0,1)


def dot(p,q):
    return p[0]*q[0]-sum(a*b for a,b in zip(p[1:],q[1:]))


def slash(p):
    return G[0]*p[0]-G[1]*p[1]-G[2]*p[2]-G[3]*p[3]


def kmap(m):
    return G[0]*m*G[0]-G[1]*m*G[1]-G[2]*m*G[2]-G[3]*m*G[3]


def gauss(n):
    return [((1+x)/2,w/2) for x,w in (arb.legendre_p_root(n,i,weight=True) for i in range(n))]


def moments(a,b):
    a,b=acb(a),acb(b)
    if not (a.real>0 and (a-b).real>0):
        raise ArithmeticError("Unresolved logarithm branch")
    z=b/a
    if abs(z)<arb(1)/20:
        powers=[z**n for n in range(14)]
        first=[sum(powers[n]/(n+k+1) for n in range(13)) for k in range(4)]
        second=[sum(powers[n]*(n+1)/(n+k+1) for n in range(13)) for k in range(4)]
        log0=-sum(powers[n]/(n*(n+1)) for n in range(1,14))
        log1=-sum(powers[n]/(n*(n+2)) for n in range(1,14))
    else:
        if not abs(z)>0:
            raise ArithmeticError("Unresolved moment at zero")
        log=(a-b).log()-a.log()
        first=[-log/z]
        second=[1/(1-z)]
        for k in range(1,4):
            second.append((second[-1]-first[-1])/z)
            first.append((first[-1]-acb(1)/k)/z)
        log0=-1-(1-z)*log/z
        log1=(z*z-1)*log/(2*z*z)-1/(2*z)-acb(1)/4
    return [v/a for v in first],[v/a**2 for v in second],log0,log1


def evaluate(P,K,x,nv,nt):
    vertex_rule,triangle_rule=gauss(nv),gauss(nt)
    # Only real unit z polarizations. The two tensor maps below use this E.
    def traces(scale):
        p=[[a+scale*b for a,b in zip(P,k)] for k in K]
        square=[dot(k,k) for k in p]
        sl=[slash(k) for k in p]
        S=[(g+I)/(d-1) for g,d in zip(sl,square)]
        derivative=[-(s*slash(k)*s)*scale for s,k in zip(S,K)]
        SE=[]
        for m in range(8):
            _,_,l0,l1=moments(1,square[m])
            SE.append(S[m]*(sl[m]*(2*l1)-I*(4*l0))*S[m])

        def parameters(indices,u):
            bar=[sum(w*p[m][i] for m,w in zip(indices,u)) for i in range(4)]
            a=1-sum(w*square[m] for m,w in zip(indices,u))
            v,j,_,l=moments(a,-dot(bar,bar))
            return bar,slash(bar),v,j,l+a.log()/2

        @lru_cache(None)
        def vertex(a,b):
            result=I*0
            for u,w in vertex_rule:
                bar,h,v,_,log=parameters((a,b),(u,1-u))
                X=(sl[b]*E*sl[a])*v[0]-(h*E*sl[a]+sl[b]*E*h)*v[1]+(h*E*h)*v[2]
                Y=-(p[a][3]+p[b][3])*v[0]+2*bar[3]*v[1]
                result+=((X*2-I*(4*Y))+E*(2*(v[0]-1-log)))*w
            return result

        @lru_cache(None)
        def triangle(a,b,c):
            result=I*0
            A,B,C=I+sl[a],I+sl[b],I+sl[c]
            for u,wu in triangle_rule:
                for v,wv in triangle_rule:
                    _,h,f,j,_=parameters((a,b,c),(u,(1-u)*v,(1-u)*(1-v)))
                    # Expand the three ordered factors without a monomial tensor.
                    ab=A*E*B
                    mixed=A*E*h+h*E*B
                    hh=h*E*h
                    X=(ab*E*C)*j[0]-(mixed*E*C+ab*E*h)*j[1]
                    X+=(hh*E*C+mixed*E*h)*j[2]-(hh*E*h)*j[3]
                    residual=-(A+C)*f[1]+h*(2*f[2])-kmap(E*(B*f[1]-h*f[2])*E)/2
                    result+=(X+residual)*(wu*wv*(1-u))
            return kmap(result)

        one=acb(0)
        der=acb(0)
        two=acb(0)
        for _,b,c in permutations((1,2,4)):
            masks=[7,b|c,c,0]
            one+=(E*S[7]*E*S[b|c]*E*S[c]*E*S[0]).trace()
            for i in range(4):
                a,b1,c1,d=masks[i:]+masks[:i]
                tail=E*S[b1]*E*S[c1]*E*S[d]
                der+=(E*derivative[a]*tail).trace()
                two+=(E*SE[a]*tail).trace()
                two+=(E*S[a]*vertex(a,b1)*S[b1]*E*S[c1]*E*S[d]).trace()
                if i<2:
                    two+=(E*S[a]*triangle(a,b1,c1)*S[c1]*E*S[d]).trace()
        return one,der,two
    one,der,two=traces(x)
    zero,_,base=traces(arb(0))
    return one-zero,(two-base)/4+der*5/8


def geometry(route,layer,index):
    # One interior Dalitz node, one outer Gauss node on the indicated panel.
    n=layer["dalitz_order"]
    (a,wa),(b,wb)=gauss(n)[1:3]
    u,v=a,(1-a)*b
    y=[1-u/2-2*v/3,u/2+v/3,v/3]
    e,f=(1-y[0])/2,(1-y[1])/2
    cosine=1-y[2]/(2*e*f)
    sine=(1-cosine**2).sqrt()
    k=[[e,e,arb(0),arb(0)],[f,f*cosine,f*sine,arb(0)]]
    k.append([int(i==0)-k[0][i]-k[1][i] for i in range(4)])
    K=[[arb(int(i==0))/2-sum(q[i] for j,q in enumerate(k) if m&(1<<j)) for i in range(4)] for m in range(8)]
    panel=layer["per_panel"][index]
    z,w=gauss(route["radial_order"])[0]
    r=(panel["lower"]+z).exp()
    na,period=route["polar_order"],route["periodic_count"]
    psi=arb.pi()*3/(na+1)
    phi=arb.pi()*5/period
    ct,wt=arb.legendre_p_root(na,4,weight=True)
    st=(1-ct*ct).sqrt()
    P=[J*r*psi.cos(),r*psi.sin()*st*phi.cos(),r*psi.sin()*st*phi.sin(),r*psi.sin()*ct]
    weight=2*r**4*w*psi.sin()**2*wt/((na+1)*period)
    return P,K,weight,wa*wb*(1-a),panel


def probe(route,layer,index,bits):
    ctx.prec=bits
    P,K,weight,wy,panel=geometry(route,layer,index)
    x=arb(route["x"])
    nv,nt=panel["vertex"],panel["triangle"]
    one,two=evaluate(P,K,x,nv,nt)
    terms=[one*weight,two*weight]
    integers=[list(complex_term(t)) for t in terms]
    # Also exercise the final density gate on this isolated pair only.
    finite=arb(sum(a*b for a,b in zip(*integers)))/(UNIT*UNIT)
    quantize(2*wy*finite/4608)
    # Double-precision check of the same rule and polarization.
    shape=np.array([[0.,0.,0.,1.]])
    cfg=engine.Config(np.zeros((4,4)),[shape]*4)
    cfg.K=np.array([[float(v) for v in k] for k in K])
    point=np.array([[complex(v) for v in P]])
    ref=engine.integrate(cfg,[float(x)],np.array([[point[0,1].real,point[0,2].real,
                          point[0,3].real,point[0,0].imag]]),np.array([float(weight)]),nu=nv,ntri=nt)
    other=[ref["one"].item(),(sum(ref["classes"].values())+0.625*ref["xi_d_one"]).item()]
    differences=[float(abs(complex(t)-d)) for t,d in zip(terms,other)]
    if max(differences)>=1e-12:
        print("Discrepancy for investigation",panel["lower"],bits,terms,other,differences,flush=True)
    return dict(x=route["x"],panel=panel["lower"],bits=bits,orders=[nv,nt],integers=integers,
        values=[t.str(18) for t in terms],radii=[float(t.rad()) for t in terms],
        numpy_absolute_differences=differences)


if __name__=="__main__":
    layers=json.loads((HERE/"layers.json").read_bytes())
    routes=json.loads((HERE.parent/"P0b/route.json").read_bytes())[:2]
    rows=[]
    for route,layer in zip(routes,layers):
        for index in [0,4,13]:
            a,b=[probe(route,layer,index,bits) for bits in (144,224)]
            assert a["integers"]==b["integers"]
            print(a["x"],a["panel"],max(a["radii"]),max(a["numpy_absolute_differences"]),flush=True)
            rows.extend([a,b])
    (HERE/"probe.json").write_text(json.dumps(rows,indent=2))
