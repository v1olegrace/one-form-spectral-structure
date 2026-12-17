"""Two small complete quadratures at xi=4/5. No production input or production grid."""
from itertools import product
import json
import multiprocessing
from flint import arb, acb, ctx
from ball_engine import (HERE, gauss, moments, weighted, discretize, density, PHYSICAL, EVEN,
                         UNIT, dot, polarizations)
from stable_engine import engine, gates, np

RULES=((2,2,4),(3,3,6))
DALITZ=2


def analytic(a,b):
    """Enclose the analytic t moments even on the engine's small-argument branch."""
    a,b=acb(a),acb(b)
    if not (a.real>0 and (a-b).real>0):
        raise ArithmeticError("Unresolved moment denominator")
    z=b/a
    if not abs(z)<arb(1)/8:
        if not abs(z)>arb(1)/20:
            raise ArithmeticError("Unresolved series branch")
        return moments(a,b)
    count=(ctx.prec+17)//3+1
    powers=[acb(1)]
    for _ in range(count-1):
        powers.append(powers[-1]*z)
    # Bounding each Taylor coefficient in absolute value by one suffices.
    radius=arb(8)/(7*arb(8)**count)
    error=acb(arb(0,radius),arb(0,radius))
    h=[(sum(v/(i+k+1) for i,v in enumerate(powers))+error)/a for k in range(4)]
    j=[(sum((i+1)*v/(i+k+1) for i,v in enumerate(powers))+error)/a**2 for k in range(4)]
    logs=[-sum(powers[i]/(i*(i+k+1)) for i in range(1,count))+error for k in (0,1)]
    return h,j,*logs


def dalitz(i,j):
    (a,wa),(b,wb)=[gauss(DALITZ)[index] for index in (i,j)]
    v=(1-a)*b
    y=[1-a/2-2*v/3,a/2+v/3,v/3]
    e,f=(1-y[0])/2,(1-y[1])/2
    cosine=1-y[2]/(2*e*f)
    k=[[e,e,arb(0),arb(0)],[f,f*cosine,f*(1-cosine**2).sqrt(),arb(0)]]
    k.append([int(l==0)-k[0][l]-k[1][l] for l in range(4)])
    K=[[arb(int(l==0))/2-sum(q[l] for h,q in enumerate(k) if mask&(1<<h))
        for l in range(4)] for mask in range(8)]
    return y,K,wa*wb*(1-a)


def grid(nr,na):
    """Exact descriptors of a mapped radial Gauss rule times normalized S^3."""
    for ir,(u,wu) in enumerate(gauss(nr)):
        r=u/(1-u)
        for ip,it,ia in product(range(na),range(na),range(2*na)):
            psi=arb.pi()*(ip+1)/(na+1)
            phi=arb.pi()*(2*ia+1)/(2*na)
            ct,wt=arb.legendre_p_root(na,it,weight=True)
            st=(1-ct**2).sqrt()
            p=[acb(0,r*psi.cos()),r*psi.sin()*st*phi.cos(),r*psi.sin()*st*phi.sin(),r*psi.sin()*ct]
            if not (dot(p,p)+r**2).contains(0):
                raise ArithmeticError("Bad Wick rotation")
            w=2*r**3*wu/(1-u)**2*psi.sin()**2*wt/((na+1)*2*na)
            yield (ir,ip,it,ia),p,w


class Accumulator:
    """Check coverage and quantize before adding. Sum a direct Acb reference alongside."""
    def __init__(self,nr,na):
        self.expected=set(product(range(nr),range(na),range(na),range(2*na)))
        self.n=len(self.expected)
        self.values={k:[acb(0),acb(0)] for k in PHYSICAL}
        self.encoded={k:[[0,0],[0,0]] for k in PHYSICAL}

    def add(self,index,values):
        if index not in self.expected:
            raise ValueError("Duplicate or invalid sample")
        if set(values)!=set(PHYSICAL) or any(len(v)!=2 for v in values.values()):
            raise ValueError("Incomplete polarization or loop data")
        if any(not isinstance(z,acb) for v in values.values() for z in v):
            raise ValueError("Expected complex balls")
        numbers=discretize(values)
        self.expected.remove(index)
        for k in PHYSICAL:
            for loop in range(2):
                self.values[k][loop]+=values[k][loop]
                for axis in range(2):
                    self.encoded[k][loop][axis]+=numbers[k][loop][axis]

    def close(self,weight):
        if self.expected:
            raise ValueError("Missing samples")
        result=density(self.encoded,weight)
        direct=arb(0)
        e=arb(2*self.n)/UNIT
        charge=arb(len(EVEN))/UNIT
        for key,(a,b) in self.values.items():
            # Time reversal removes imaginary parts. Spatial reflection kills odd components.
            if not (a.imag.contains(0) and b.imag.contains(0)):
                raise ArithmeticError("Imaginary residual excludes zero")
            if key not in EVEN and not (a.real.contains(0) and b.real.contains(0)):
                raise ArithmeticError("Odd component excludes zero")
            direct+=(a.conjugate()*b).real*weight/2304
            c,d=[acb(*pair)/UNIT for pair in self.encoded[key]]
            if not (abs(c-a)<e and abs(d-b)<e):
                raise ArithmeticError("Unresolved amplitude charge")
            if key in EVEN:
                charge+=weight*((abs(c)+abs(d))*e+e**2)/2304
        if not abs(direct-arb(result)/UNIT)<charge:
            raise ArithmeticError("Unresolved density charge")
        return result,direct,charge


def evaluate(job):
    desc,indices,bits=job
    nr,na,inner=desc
    ctx.prec=bits
    y,K,weight=dalitz(*indices)
    x=arb(4)/5
    running=Accumulator(nr,na)
    for index,P,w in grid(nr,na):
        values=weighted(P,K,w,x,inner,inner,moment_rule=analytic)
        running.add(index,values)
    result,direct,charge=running.close(weight)
    # Use the independent vectorized tensor for a numerical comparison.
    coords=[float(t) for t in y]
    config=engine.Config(*gates.dalitz_config(coords))
    nodes,weights=engine.outer_grid(nr,na,na,2*na)
    data=engine.integrate(config,[.8],nodes,weights,nu=inner,ntri=inner,chunk=64)
    first=data["one"][0]
    second=sum(t[0] for t in data["classes"].values())+5*data["xi_d_one"][0]/8
    floating=float((first.conj()*second).real.sum()*float(weight)/2304)
    return dict(indices=indices,bits=bits,n=running.n,amplitudes=list(running.encoded.values()),
                integer=result,reference=direct.str(33),charge=charge.str(30),weight=weight.str(33),
                floating=floating,absolute_error=float(abs(direct-floating).upper()))


def join(rows):
    expected=set(product(range(DALITZ),repeat=2))
    if len(rows)!=len(expected) or {tuple(r["indices"]) for r in rows}!=expected:
        raise ValueError("Invalid Dalitz coverage")
    if len({(r["bits"],r["n"]) for r in rows})!=1:
        raise ValueError("Inconsistent quadrature")
    if not sum(arb(r["weight"]) for r in rows).contains(arb(1)/2):
        raise ArithmeticError("Inconsistent Dalitz normalization")
    center=sum(r["integer"] for r in rows)
    direct=sum(arb(r["reference"]) for r in rows)
    charge=sum(arb(r["charge"]) for r in rows)
    error=abs(arb(center)/UNIT-direct)
    if not error<charge:
        raise ArithmeticError("Unresolved total charge")
    return dict(points=rows,integer=center,reference=direct.str(31),
                charge=charge.str(26),integer_error=error.str(23),
                floating=sum(r["floating"] for r in rows))


def check(rule,pool):
    ctx.prec=224
    records=[]
    for bits in (144,224):
        jobs=[(rule,pair,bits) for pair in product(range(DALITZ),repeat=2)]
        record=join(pool.map(evaluate,jobs))
        if records:
            for a,b in zip(records[0]["points"],record["points"]):
                if (a["amplitudes"]!=b["amplitudes"] or a["integer"]!=b["integer"]
                    or not arb(a["reference"]).overlaps(arb(b["reference"]))):
                    raise ArithmeticError("Precision mismatch")
        records.append(record)
        print(rule,bits,record["reference"],record["charge"],flush=True)
    return dict(orders=rule,dalitz=DALITZ,scale="4/5",unit=UNIT,precisions=[144,224],results=records)


if __name__=="__main__":
    with multiprocessing.get_context("spawn").Pool(4) as pool:
        data=[check(desc,pool) for desc in RULES]
    (HERE/"finite_rule.json").write_text(json.dumps(data,indent=1))
