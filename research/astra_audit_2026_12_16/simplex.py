"""Polish a degree-14 symmetric triangle rule, then verify the rounded rule in Q."""
from fractions import Fraction as Q
from itertools import product,permutations
from math import factorial as fac
from functools import lru_cache
import json
import mpmath as mp
from flint import arb,ctx
from majorants import HERE,read,ball,dump
from one_loop import evaluate,amplitude_tails,dalitz,EVEN
from null_frame import indices

# Rounded starting guesses for Dunavant rule 14, taken from the numerical data
# at https://people.math.sc.edu/Burkardt/m_src/triangle_dunavant_rule/dunavant_subrule.m
# The six repeated coordinates precede four pairs. The third coordinate is implicit.
SEEDS=[
 ("0.48896391","0.02188358"),("0.41764472","0.03278835"),
 ("0.27347753","0.05177410"),("0.17720553","0.04216259"),
 ("0.06179988","0.01443370"),("0.01939096","0.00492340"),
 ("0.05712476","0.17226669","0.02466575"),("0.09291625","0.33686146","0.03857151"),
 ("0.01464695","0.29837288","0.01443631"),("0.00126833","0.11897450","0.00501023")]
DEGREE=14
SYMMETRIC=[(i,j) for i in range(8) for j in range(5) if 2*i+3*j<=DEGREE]


def triangle(a,b,c):
    return Q(fac(a)*fac(b)*fac(c),fac(a+b+c+2))


def symmetric(i,j):
    return sum(fac(i)//(fac(a)*fac(b)*fac(c))*triangle(i-a+j,i-b+j,i-c+j)
               for a,b,c in indices(i))


def decode(coords):
    vals=iter(coords)
    for row in SEEDS:
        a=next(vals)
        b=next(vals) if len(row)==3 else a
        yield (a,b,1-a-b),next(vals)


def polish():
    # Only propose rationals. All subsequent error tests are independent of the solver.
    with mp.workdps(105):
        x=mp.matrix([mp.mpf(t) for row in SEEDS for t in row])
        target=mp.matrix([mp.mpf(q.numerator)/q.denominator for q in
                          (symmetric(i,j) for i,j in SYMMETRIC)])
        def f(v):
            pts=[]
            for (a,b,c),weight in decode(v):
                pts.append((a*b+b*c+c*a,a*b*c,weight*(3 if a==b else 6)/2))
            # Keep permutation multiplicities fixed when differentiating.
            return mp.matrix([sum(e**i*h**j*w for e,h,w in pts) for i,j in SYMMETRIC])
        for _ in range(6):
            x-=mp.lu_solve(mp.jacobian(lambda *z:f(z),x),f(x)-target)
        scale=10**65
        return list(decode([Q(int(mp.nint(v*scale)),scale) for v in x]))


def rational_rule():
    points=polish()
    def orbit(y):
        return sorted(set(permutations(y)))
    total=sum(len(orbit(y))*w for y,w in points)
    rule=[(y,w/total/2) for y,w in points]
    if not all(min(y)>0 and sum(y)==1 and w>0 for y,w in rule):
        raise ArithmeticError("Non-interior rule")
    full=[(z,w) for y,w in rule for z in orbit(y)]
    if len(set(y for y,w in full))!=42 or sum(w for _,w in full)!=Q(1,2):
        raise ArithmeticError("Bad symmetric rule")
    return rule,full


@lru_cache(None)
def basis(k):
    # Coefficients of binom(DEGREE*y,k) in the ordinary power basis.
    poly=[Q(1)]
    for h in range(k):
        new=[Q(0)]*(len(poly)+1)
        for i,c in enumerate(poly):
            new[i]-=c*h/(h+1)
            new[i+1]+=c*DEGREE/(h+1)
        poly=new
    return poly


def lagrange_integral(alpha):
    return sum(u*v*w*triangle(a,b,c) for a,u in enumerate(basis(alpha[0]))
               for b,v in enumerate(basis(alpha[1])) for c,w in enumerate(basis(alpha[2])))


def residual(full):
    def choose(y):
        result=[Q(1)]
        for i in range(1,DEGREE+1):
            result.append(result[-1]*(DEGREE*y-i+1)/i)
        return result
    table=[(choose(a),choose(b),choose(c),w) for (a,b,c),w in full]
    errors=[]
    for alpha in indices(DEGREE):
        i,j,k=alpha
        errors.append(abs(lagrange_integral(alpha)-sum(w*a[i]*b[j]*c[k] for a,b,c,w in table)))
    return sum(errors)


def certify(x,rule,defect,rows):
    r=ball(Q(x))
    e1,b2=amplitude_tails(x)
    mass=arb(0)
    points=[]
    for y,w in rule:
        weight=ball(w*len(set(permutations(y))))
        y=tuple(sorted(y,reverse=True))
        values=evaluate(list(map(ball,y)),r)
        mass+=weight*sum(abs(z) for z in values.values())/2304
        points.append(dict(y=list(map(str,y)),weight=weight,one_loop=[values[k] for k in EVEN]))
    low=2*ball(defect)*sum(row["uniform"]*r**(2*row["p"]) for row in rows if row["p"]<=DEGREE)
    high=dalitz(x,8,rows)
    return dict(x=x,A1=mass,true_discrete_A1=mass+arb(0,(e1/384).upper()),
                degree14_rounding=low,high_degree=high,one_loop_tail=e1,
                absolute_two_loop=b2,box_error=e1*b2/384,points=points)


if __name__=="__main__":
    ctx.prec=256
    rule,full=rational_rule()
    err=residual(full)
    if err>=Q(1,10**50):
        raise ArithmeticError("Rational residual too large")
    rows=read()
    print("Lagrange defect",float(err),flush=True)
    studies=[certify(x,rule,err,rows) for x in ["1","0.96","0.95"]]
    data=dict(order=14,full_size=len(full),reduced_size=len(rule),labels=EVEN,
              rule=[dict(y=list(map(str,y)),weight_per_image=str(w)) for y,w in rule],
              Lagrange_defect=str(err),studies=studies)
    (HERE/"simplex.json").write_text(json.dumps(data,default=dump,indent=1))
    for row in studies:
        print(row["x"],row["A1"].str(10),row["high_degree"].str(10),row["degree14_rounding"].str(8))
