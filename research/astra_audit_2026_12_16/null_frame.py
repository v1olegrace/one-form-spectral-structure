"""Integer Dirac algebra for a homogeneous four-photon box in a fixed null frame."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, gcd
from fractions import Fraction as Q
from flint import fmpz_mat, fmpz_poly
import numpy as np

# The y matrix is i times the ordinary gamma^2. Contract it with the adjusted sign.
I=np.eye(4,dtype=np.int64)
G=[np.diag([1,1,-1,-1])]
for block in ([[0,1],[1,0]],[[0,1],[-1,0]],[[1,0],[0,-1]]):
    s=np.array(block,dtype=np.int64)
    G.append(np.block([[np.zeros_like(s),s],[-s,np.zeros_like(s)]]))
METRIC=(1,-1,1,-1)
# Slashes of 2 n_i with 2 n_i.n_j = 1 for i != j.
N=[G[0]-G[3],G[0]+G[3],2*(G[0]-G[1])]
POL=[[G[0],-G[1],-G[2],-G[3]],[-G[1],-G[2]],[-G[1],-G[2]],[-G[3],-G[2]]]
ORDERS=list(permutations(range(3)))


def keys(ward):
    sizes=[len(p) for p in POL]
    if ward is not None:
        sizes[ward]=1
    return [k for k in product(*(range(n) for n in sizes)) if normal_count(k,ward)%2==0]


def normal_count(k,ward):
    return int(k[0]==2)+sum(int(t==1) for i,t in enumerate(k[1:],1) if i!=ward)


def multiply_linear(poly,index,offset):
    """Multiply by the constant slot indicator minus the cumulative simplex weight."""
    out=defaultdict(int)
    for p,c in poly.items():
        out[p]+=offset*c
        for h in range(index):
            z=list(p)
            z[h]+=1
            out[tuple(z)]-=c
    return {p:c for p,c in out.items() if c}


def traces(e,columns):
    """Vector of integer traces, one entry per external polarization."""
    a=e[0]@columns[0]
    for h in range(1,4):
        a=(a@e[h])@columns[h]
    return np.trace(a,axis1=-2,axis2=-1)


@lru_cache(None)
def numerators(order,ward=None):
    """Return 16 times N0, N2 and N4, with each t exponent in external order."""
    labels=keys(ward)
    pol=POL.copy()
    if ward is not None:
        pol[ward]=[N[ward-1]]
    e=[np.stack([pol[h][k[h]] for k in labels]) for h in (0,)+tuple(v+1 for v in order)]
    phase=np.array([(-1)**(normal_count(k,ward)//2) for k in labels],dtype=np.int64)
    zero=(0,0,0)
    rows=defaultdict(lambda:np.zeros((3,len(labels)),dtype=np.int64))
    for options in product(range(4),repeat=4):
        deg=sum(bool(i) for i in options)
        if deg%2:
            continue
        v=[0,0,0]
        cols=[I]*4
        terms={zero:1}
        for h,option in enumerate(options):
            if option:
                leg=order[option-1]
                v[leg]+=1
                cols[h]=N[leg]
                terms=multiply_linear(terms,option,int(h<option))
        z=np.zeros((3,len(labels)),dtype=np.int64)
        z[0]=traces(e,cols)
        for a,b in combinations([i for i,t in enumerate(options) if t==0],2):
            for mu in range(4):
                tmp=cols.copy()
                tmp[a]=tmp[b]=G[mu]
                z[1]+=METRIC[mu]*traces(e,tmp)
        if deg==0:
            for a,b,c,d in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
                for mu,nu in product(range(4),repeat=2):
                    tmp=[None]*4
                    tmp[a]=tmp[b]=G[mu]
                    tmp[c]=tmp[d]=G[nu]
                    z[2]+=METRIC[mu]*METRIC[nu]*traces(e,tmp)
        for power,coef in terms.items():
            rows[(tuple(v),power)]+=z*phase*coef*2**(4-deg)
    return {k:v for k,v in rows.items() if v.any()}


def indices(n):
    return [(i,n-i-k,k) for i in range(n+1) for k in range(n-i+1)]


def moment_rows(j,n,powers):
    """Coefficients in y_a^i y_b^(n-i-k) y_c^k times (2j+3)! after integration."""
    fac=[factorial(i) for i in range(2*j+4)]
    abc=indices(n)
    multi=[fac[n]//(fac[i]*fac[b]*fac[k]) for i,b,k in abc]
    table=[]
    for h,l,m in powers:
        common=fac[2*j+3]//fac[2*n+3+h+l+m]
        # (n+1+h+l)! B(n-i+h+1,l+1), and the analogous second factor.
        left=[fac[n+1+h+l]//fac[n-i+h+l+1]*fac[n-i+h]*fac[l] for i in range(n+1)]
        right=[fac[n+1+m]//fac[n-k+m+1]*fac[n-k]*fac[m] for k in range(n+1)]
        table.append([common*mult*left[i]*right[k] for (i,_,k),mult in zip(abc,multi)])
    return abc,fmpz_mat(table)


def tensor(j,ward=None):
    """Homogeneous amplitude of degree 2j; ward=L replaces photon L by 2 n_L."""
    if j<1:
        raise ValueError("Use the subtracted amplitude")
    pols=keys(ward)
    size=len(pols)
    rows=[defaultdict(int) for _ in pols]
    for r in range(min(2,j)+1):
        n=j-r
        powers=indices(0) if not r else [z for m in range(2*r+1) for z in indices(m)]
        abc,table=moment_rows(j,n,powers)
        offsets=indices(2*r)
        for order in ORDERS:
            ns=numerators(order,ward)
            coef=np.zeros((len(offsets),size,len(powers)),dtype=np.int64)
            for k,v in enumerate(offsets):
                for b,power in enumerate(powers):
                    if (v,power) in ns:
                        z=ns[v,power]
                        coef[k,:,b]=4*j*(n+1)*z[0]-2*j*z[1]+z[2]
            # The j-dependent coefficients are small. All factorials use arbitrary integers.
            if j>128:
                raise ValueError("Outside checked integer kernel")
            active=np.flatnonzero(coef.reshape(-1,len(powers)).any(axis=1))
            if not len(active):
                continue
            cmat=fmpz_mat(coef.reshape(-1,len(powers))[active].tolist())
            vals=(cmat*table).tolist()
            inverse=[order.index(i) for i in range(3)]
            pairs=[(n-v[inverse[0]],n-v[inverse[1]]) for v in abc]
            for rowid,batch in zip(active,vals):
                idx,pol=divmod(int(rowid),size)
                a,b,_=offsets[idx]
                target=rows[pol]
                for (x,y),num in zip(pairs,batch):
                    if num:
                        target[x+a,y+b]+=int(num)
    den=64*j*factorial(2*j+3)
    div=den
    for row in rows:
        div=gcd(div,*row.values())
    return {k:{z:v//div for z,v in row.items() if v} for k,row in zip(pols,rows)},den//div


def virtual_ward(t):
    """Contract with 2 q, keeping t3 implicit by homogeneity."""
    grouped=defaultdict(lambda:defaultdict(int))
    for (leg,*pol),row in t.items():
        for i,p in enumerate(((1,0,0,1),(1,0,0,-1),(2,2,0,0))):
            for (a,b),value in row.items():
                grouped[tuple(pol)][a+(i==0),b+(i==1)]+=value*p[leg]
    return not any(any(d.values()) for d in grouped.values())


def gram(t,u,j,k):
    """Minkowski contraction on the virtual leg, then convert to invariant monomials."""
    m=j+k
    stride=2*m+1
    def pack(row):
        if not row:
            return fmpz_poly([])
        values=[0]*(max(a*stride+b for a,b in row)+1)
        for (a,b),value in row.items():
            values[a*stride+b]=value
        return fmpz_poly(values)
    total=fmpz_poly([])
    for key,row in t.items():
        f=pack(row)
        total+=(-1 if key[0]==0 else 1)*f*(f if t is u else pack(u[key]))
    coeff={}
    for idx,value in enumerate(total.coeffs()):
        if value:
            a,b=divmod(idx,stride)
            v=m-a,m-b,a+b-m
            if min(v)<0:
                raise ArithmeticError("Uncancelled non-invariant monomial")
            coeff[v]=int(value)
    if not all(coeff.get((k,i,jj))==coeff.get((i,k,jj))==v for (i,jj,k),v in coeff.items()):
        raise ArithmeticError("Bose symmetry failed")
    return coeff


def integrate(coeff,den):
    return sum((Q(v*factorial(i)*factorial(j)*factorial(k),den*factorial(i+j+k+2))
                for (i,j,k),v in coeff.items()),Q())


def bernstein_upper(coeff,den):
    return max((Q(v*factorial(i)*factorial(j)*factorial(k),den*factorial(i+j+k))
                for (i,j,k),v in coeff.items()),default=Q())


if __name__=="__main__":
    import time
    for j in (1,2,3,6,11,16,24):
        start=time.perf_counter()
        t,d=tensor(j)
        a=gram(t,t,j,j)
        m=integrate(a,4608*d*d)
        print(j,virtual_ward(t),len(a),float(m),float(bernstein_upper(a,d*d)),time.perf_counter()-start,flush=True)
