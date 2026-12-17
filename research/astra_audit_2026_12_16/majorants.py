"""Absolute interference bounds and independently positive Laplace moments."""
from pathlib import Path
from fractions import Fraction as Q
from math import comb
import json
import sys
from flint import arb,ctx

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
HANDOFF=ROOT/"research/o4_handoff_2026-12-11"
sys.path.insert(0,str(HANDOFF))
from four_points import ALPHA, X, WEIGHTS, TOL, p7, ball
from forest_coefficients import two,one,series_tail
from audit_threshold_remainder import TAYLOR_1PI
DATA=ROOT/"output/data"
WINDOW=json.loads((DATA/"e4_budget_window.json").read_bytes())["thesis"]
ENDS=[WINDOW[k] for k in ("u_minus","u_plus")]
C8=Q(json.loads((DATA/"o4_c8_exact.json").read_bytes())["C8"])
CUT=Q(7,4)
STOP=224


def prefactor():
    return (ball(ALPHA)/arb.pi())**5


def budget():
    return arb(WINDOW["margin"])/2


def mu(u,j,terms=156):
    """Positive expansion at the right endpoint, including a geometric remainder."""
    b=ball(CUT)
    z=u*b
    n=17+2*j
    w=arb(1)/(n+1)
    total=arb(0)
    for l in range(terms):
        total+=w*((2-b)+b*(l+1)/(n+l+2))
        w*=z/(n+l+2)
    q=z/(n+terms+2)
    if not (u>0 and q<1):
        raise ArithmeticError("Invalid moment parameters")
    return 2*(-z).exp()*b**(n+1)*(total+arb(0,(2*w/(1-q)).upper()))


def coeff_tail(cut=CUT):
    return ball(Q(3040,192)*series_tail(cut/2,2*STOP,9))


def coeffs():
    """Return H_p, the new integrated bound and the real pointwise version."""
    data=json.loads((HERE/"diagonals.json").read_bytes())
    A={j:ball(one(2*j)) for j in range(2,STOP)}
    B={j:ball(two(2*j)) for j in range(2,STOP)}
    rms={j:A[j]/arb(2).sqrt() for j in A}
    uniform=rms.copy()
    for row in data["diagonals"]:
        j=row["j"]
        rms[j]=4**j*(192*ball(Q(row["M"]))).sqrt()
        uniform[j]=4**j*(ball(Q(row["bernstein"]))/48).sqrt()
        if not (0 < rms[j] and rms[j] <= uniform[j] and uniform[j]<A[j]):
            raise ArithmeticError("Bad one-loop norm ordering")
    def convolve(p,seq):
        return sum(seq[j]*B[p-j] for j in range(2,p-1))/(192*4**p)
    return [dict(p=p,legacy=convolve(p,A),integrated=convolve(p,rms),
                 uniform=convolve(p,uniform)) for p in range(4,STOP)]


def dump(x):
    return x.str(34) if isinstance(x,arb) else x


def read():
    return [{k:(v if k=="p" else arb(v)) for k,v in row.items()}
            for row in json.loads((HERE/"bounds.json").read_bytes())]


if __name__=="__main__":
    ctx.prec=256
    data=coeffs()
    (HERE/"bounds.json").write_text(json.dumps(data,default=dump,indent=1))
    for entry in (data[5],data[8],data[16],data[36],data[56]):
        print(entry["p"],*(float(entry[k]) for k in ("legacy","integrated","uniform")),
              float(entry["legacy"]/entry["integrated"]))
