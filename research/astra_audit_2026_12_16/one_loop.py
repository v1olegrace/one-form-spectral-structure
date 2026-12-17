"""Evaluate the exact polynomial box in the physical polarization frame."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import json
from flint import arb,ctx,arb_mat
from majorants import HERE, X, ball, one, two, series_tail, read, coeff_tail, dump
from null_frame import tensor

LAST=25
EVEN=[k for k in product(range(3),range(2),range(2),range(2))
      if (int(k[0]==2)+sum(a==0 for a in k[1:]))%2==0]


def dot(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))


def frame(y):
    if len(y)!=3 or not all(v>0 for v in y) or not (sum(y)-1).contains(0):
        raise ValueError("Interior Dalitz geometry required")
    t=[(y[i-2]*y[i-1]/y[i]).sqrt() for i in range(3)]
    k=[(t[0]/2,0,0,t[0]/2),(t[1]/2,0,0,-t[1]/2),(t[2],t[2],0,0)]
    q=[sum(z) for z in zip(*k)]
    es=[dot(q,v) for v in k]
    x=[a/es[0]-b for a,b in zip(k[0],q)]
    c=-dot(x,k[1])/es[1]
    s=(1-c*c).sqrt()
    if not s>0:
        raise ArithmeticError("Unresolved Gram determinant")
    v=[(a/es[1]-b-c*f)/s for a,b,f in zip(k[1],q,x)]
    z=[arb(0),arb(0),arb(1),arb(0)]
    axes=[x,v,z]
    for i,a in enumerate([q]+axes):
        for j,b in enumerate([q]+axes):
            if not arb(dot(a,b)).contains((1 if i==0 else -1)*int(i==j)):
                raise ArithmeticError("Invalid rest tetrad")
    signs=[]
    for l,(momentum,component) in enumerate(zip(k,[1,1,3])):
        vx=-dot(momentum,x)/es[l]
        vy=-dot(momentum,v)/es[l]
        factor=-vy*x[component]+vx*v[component]
        if not (factor**2).contains(1):
            raise ArithmeticError("Gauge projection is not a unit component")
        signs.append(factor)
    return t,axes,signs


def gauss(n):
    for i in range(n):
        t,w=arb.legendre_p_root(n,i,weight=True)
        yield (1+t)/2,w/2


def points(n):
    for (a,wa),(b,wb) in product(gauss(n),repeat=2):
        v=(1-a)*b
        yield [1-a/2-2*v/3,a/2+v/3,v/3],wa*wb*(1-a)


@lru_cache(None)
def matrices(limit,precision):
    if precision!=ctx.prec:
        raise ValueError("Stale precision")
    out=[]
    for j in range(2,limit+1):
        t,d=tensor(j)
        keys=list(t)
        powers=sorted(set().union(*(r.keys() for r in t.values())))
        mat=arb_mat([[row.get(p,0) for p in powers] for row in t.values()])
        out.append((keys,d,[(a,b,2*j-a-b) for a,b in powers],mat))
    return out


def evaluate(y,scale,limit=LAST):
    t,axes,signs=frame(y)
    powers=[]
    for v in t:
        row=[arb(1)]
        for _ in range(2*limit):
            row.append(row[-1]*v*scale)
        powers.append(row)
    sums={}
    for keys,den,exponents,mat in matrices(limit,ctx.prec):
        monomials=arb_mat([[powers[0][a]*powers[1][b]*powers[2][c]] for a,b,c in exponents])
        col=mat*monomials
        for i,key in enumerate(keys):
            sums[key]=sums.get(key,arb(0))+col[i,0]/den
    values={}
    for key in EVEN:
        axis=axes[key[0]]
        factors=arb(1)
        for sign,pol in zip(signs,key[1:]):
            if pol==1:
                factors*=sign
        indices=tuple(1-pol for pol in key[1:])
        values[key]=factors*sum(axis[mu]*sums.get((mu,)+indices,0) for mu in range(4))
    return values


def amplitude_tails(x,limit=LAST):
    """J1 truncation after 2*limit and absolute J2 bound in each component."""
    t=Q(x)/2
    if not (0<t<1 and 2<=limit<60):
        raise ValueError("Outside the real series domain")
    first=sum(one(2*j)*t**(2*j) for j in range(limit+1,61))
    second=sum(two(2*j)*t**(2*j) for j in range(2,61))
    return ball(first+4*series_tail(t,122,3)),ball(second+760*series_tail(t,122,5))


def dalitz(x,n,rows):
    """Exact angular integral plus positive discrete rule on the first omitted degree."""
    r=ball(Q(x))
    if not (0<r<2 and 4<=n<=60):
        raise ValueError("Invalid scale or order")
    return (sum((v["integrated"]+v["uniform"])*r**(2*v["p"]) for v in rows if v["p"]>=2*n-1)
            +2*coeff_tail(Q(x)))


def compute(x,n,rows,limit=LAST):
    ar=ball(Q(x))
    e1,b2=amplitude_tails(x,limit)
    a=arb(0)
    weight_sum=arb(0)
    samples=[]
    for idx,(y,w) in enumerate(points(n)):
        values=evaluate(y,ar,limit)
        a+=sum(abs(v) for v in values.values())*w/2304
        if idx in (0,n*n//2,n*n-1):
            samples.append(dict(index=idx,y=y,values=list(values.values())))
        weight_sum+=w
    if not weight_sum.contains(arb(1)/2):
        raise ArithmeticError("Weight mismatch")
    return dict(x=x,dalitz_order=n,degree=2*limit,A1_polynomial=a,
                A1_true_discrete=a+arb(0,(e1/384).upper()),one_loop_remainder=e1,
                two_loop_absolute=b2,density_from_box_tail=e1*b2/384,
                density_from_dalitz=dalitz(x,n,rows),samples=samples)


if __name__=="__main__":
    ctx.prec=256
    rows=read()
    out=[]
    for x,n in [(X[0],10),(X[1],13),("1",8),("0.96",7),("0.95",7),("1",7)]:
        item=compute(x,n,rows)
        print(x,n,*(item[k].str(9) for k in ("A1_true_discrete","density_from_box_tail",
                                            "density_from_dalitz")),flush=True)
        out.append(item)
    (HERE/"one_loop.json").write_text(json.dumps(out,default=dump,indent=1))
