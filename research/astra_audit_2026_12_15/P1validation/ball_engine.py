"""Scalar-moment Acb implementation of the complete physical polarization tensor.

Inputs are real kinematics in pole mass units, given as enclosures. Each polarization
component retains its complex enclosure until the final absolute integer gate.
"""
from itertools import permutations, product
from functools import lru_cache
import json
import sys
from flint import arb, acb, ctx
from stable_engine import HERE,raw,engine,np

sys.path.insert(0,str(HERE.parent/"P1inner"))
import ball_probe as reference
from ball_probe import I,slash,dot,moments,gauss,kmap
from rounding import complex_term,quantize,UNIT


def add(vectors):
    return [sum(c) for c in zip(*vectors)]


def sub(p,q):
    return [a-b for a,b in zip(p,q)]


def polarizations(K):
    momenta=[[arb(1),arb(0),arb(0),arb(0)]]+[sub(K[i],K[0]) for i in (1,2,4)]
    spatial=[[arb(int(i==j)) for j in range(4)] for i in (1,2,3)]
    bases=[spatial]
    for p in momenta[1:]:
        if not p[0]<0 or not dot(p,p).contains(0):
            raise ArithmeticError("Bad mass shell")
        bases.append([spatial[-1],[arb(0),-p[2]/p[0],p[1]/p[0],arb(0)]])
    if not all(v.contains(0) for v in add(momenta)):
        raise ArithmeticError("Inconsistent momentum conservation")
    for p,basis in zip(momenta,bases):
        for i,e in enumerate(basis):
            if not dot(p,e).contains(0):
                raise ArithmeticError("Non-transverse basis")
            if not all(dot(e,g).contains(-int(i==j)) for j,g in enumerate(basis)):
                raise ArithmeticError("Bad polarization metric")
    return momenta,bases


POWERS=tuple((a,b,d-a-b) for d in range(4) for a in range(d+1) for b in range(d-a+1))
SIZE=(3,2,2,2)
PHYSICAL=list(product(*(range(n) for n in SIZE)))
NORMAL=(2,0,0,0)
EVEN=[key for key in PHYSICAL if sum(a==b for a,b in zip(key,NORMAL))%2==0]


def ward_keys(leg):
    return list(product(*[(n,) if leg==i else range(n) for i,n in enumerate(SIZE)]))


def traces(P,K,x,pols,keys,nv,nt,moment_rule=moments):
    zero=x.is_zero()
    p=[[v+x*offset for v,offset in zip(P,k)] for k in K]
    square=[dot(v,v) for v in p]
    g=[slash(v) for v in p]
    E=[[slash(e) for e in choices] for choices in pols]
    S=[(v+I)/(d-1) for v,d in zip(g,square)]
    derivative=[-(s*slash(k)*s)*x for s,k in zip(S,K)]
    se=[]
    for i in range(8):
        _,_,l,t=moment_rule(1,square[i])
        se.append(S[i]*(g[i]*(2*t)-I*(4*l))*S[i])
    vrule=gauss(nv)
    trule=[((a,(1-a)*b,(1-a)*(1-b)),w*v*(1-a)) for a,w in gauss(nt) for b,v in gauss(nt)]

    def inner(indices,u):
        bar=[sum(w*p[i][j] for w,i in zip(u,indices)) for j in range(4)]
        a=1-sum(w*square[i] for w,i in zip(u,indices))
        h,j,_,t=moment_rule(a,-dot(bar,bar))
        return bar,h,j,t+a.log()/2

    @lru_cache(None)
    def vertex(i,j,leg,index):
        eps=pols[leg][index]
        e=E[leg][index]
        total=I*0
        for u,w in vrule:
            bar,h,_,log=inner((i,j),(u,1-u))
            b=slash(bar)
            X=(g[j]*e*g[i])*h[0]-(b*e*g[i]+g[j]*e*b)*h[1]+(b*e*b)*h[2]
            Y=(dot(p[i],eps)+dot(p[j],eps))*h[0]-2*dot(bar,eps)*h[1]
            total+=((X*2-I*(4*Y))+e*(2*(h[0]-1-log)))*w
        return total

    @lru_cache(None)
    def tensor(i,j,k):
        # In contrast to the floating engine, integrate in the original t basis.
        # Build coefficients by inclusion and exclusion in the three ordered slots.
        entries={power:acb(0) for power in POWERS}
        linear=[acb(0) for _ in range(4)]
        for u,w in trule:
            _,h,second,_=inner((i,j,k),u)
            powers=[[arb(1),v,v*v,v*v*v] for v in u]
            for a,b,c in POWERS:
                entries[a,b,c]+=second[a+b+c]*w*powers[0][a]*powers[1][b]*powers[2][c]
            linear[0]+=h[1]*w
            for slot in range(3):
                linear[slot+1]+=h[2]*w*u[slot]
        V=[I,g[i],g[j],g[k]]
        average=I*linear[0]-V[1]*linear[1]-V[2]*linear[2]-V[3]*linear[3]
        A=[average+V[slot]*linear[0] for slot in (1,2,3)]
        def coefficient(columns):
            terms=[((0,0,0),1)]
            for slot,column in enumerate(columns,1):
                if not column:
                    continue
                extra=[]
                for alpha,sign in terms:
                    raised=list(alpha)
                    raised[column-1]+=1
                    extra.append((tuple(raised),-sign))
                terms=(terms if column==slot else [])+extra
            return sum(sign*entries[alpha] for alpha,sign in terms)
        table=[[sum((V[c]*coefficient((a,b,c)) for c in range(4)),I*0)
                for b in range(4)] for a in range(4)]
        return V,A,table

    @lru_cache(None)
    def triangle(i,j,k,leg1,index1,leg2,index2):
        ea,eb=E[leg1][index1],E[leg2][index2]
        V,A,W=tensor(i,j,k)
        cubic=I*0
        for a in range(4):
            mid=sum((V[b]*eb*W[a][b] for b in range(4)),I*0)
            cubic+=V[a]*ea*mid
        return kmap(cubic+ea*eb*A[2]+A[0]*ea*eb-kmap(ea*A[1]*eb)/2)

    result={key:[acb(0) for _ in range(5)] for key in keys}
    for order in permutations((1,2,3)):
        legs=(0,)+order
        final=1<<(legs[3]-1)
        masks=[7,(1<<(legs[2]-1))|final,final,0]
        for key in keys:
            values=result[key]
            matrices=[E[l][key[l]] for l in legs]
            for offset in range(4):
                i,j,k,l=masks[offset:]+masks[:offset]
                ea,eb,ec,ed=matrices[offset:]+matrices[:offset]
                b,c=legs[(offset+1)%4],legs[(offset+2)%4]
                tail=eb*S[j]*ec*S[k]*ed*S[l]
                if offset==0:
                    values[0]+=(ea*S[i]*tail).trace()
                if not zero:
                    values[1]+=(ea*derivative[i]*tail).trace()
                values[2]+=(ea*se[i]*tail).trace()
                v=vertex(0 if zero else i,0 if zero else j,b,key[b])
                values[3]+=(ea*S[i]*v*S[j]*ec*S[k]*ed*S[l]).trace()
                if offset<2:
                    indices=(0,0,0) if zero else (i,j,k)
                    tri=triangle(*indices,b,key[b],c,key[c])
                    values[4]+=(ea*S[i]*tri*S[k]*ed*S[l]).trace()
    return result


def weighted(P,K,weight,scale,nv,nt,*,include_ward=False,moment_rule=moments):
    momenta,bases=polarizations(K)
    keys=PHYSICAL.copy()
    if include_ward:
        bases=[basis+[p] for p,basis in zip(momenta,bases)]
        for leg in range(4):
            keys.extend(ward_keys(leg))
    zero=traces(P,K,arb(0),bases,keys,nv,nt,moment_rule)
    active=traces(P,K,scale,bases,keys,nv,nt,moment_rule)
    output={}
    for key in keys:
        one,der,se,v,g=[(a-b)*weight for a,b in zip(active[key],zero[key])]
        output[key]=(one,(se+v+g)/4+der*5/8)
    return output


def discretize(values):
    return {key:[complex_term(v) for v in terms] for key,terms in values.items()}


def density(amplitudes,dalitz_weight):
    # Use only after summing all outer contributions for this Dalitz point.
    if any(k not in amplitudes for k in EVEN):
        raise ValueError("Missing even components")
    if not isinstance(dalitz_weight,arb) or not (dalitz_weight.is_finite() and dalitz_weight>0):
        raise ValueError("Expected a positive enclosed Dalitz weight")
    total=0
    for key in EVEN:
        if len(amplitudes[key])!=2 or any(len(row)!=2 or any(type(v) is not int for v in row)
                                          for row in amplitudes[key]):
            raise ValueError("Expected two pairs of exact integers")
        j1,j2=amplitudes[key]
        exact=sum(a*b for a,b in zip(j1,j2))
        total+=quantize(arb(exact)*dalitz_weight/(2304*UNIT*UNIT))
    return total


def geometry(index,panel):
    layers=json.loads((HERE.parent/"P1inner/layers.json").read_bytes())
    route=json.loads((HERE.parent/"P0b/route.json").read_bytes())[index]
    P,K,w,wy,row=reference.geometry(route,layers[index],panel)
    return P,K,w,arb(route["x"]),row["vertex"],row["triangle"],wy
