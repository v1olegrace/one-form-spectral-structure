"""Write exact diagonal norms, positivity bounds and independent low-order cross products."""
from pathlib import Path
from math import factorial
from fractions import Fraction as Q
from hashlib import sha256
import json
from time import perf_counter
from null_frame import tensor,virtual_ward,gram,integrate,bernstein_upper

HERE=Path(__file__).resolve().parent
MAX=60


def calculate(last=MAX):
    diagonals=[]
    pairs={}
    saved={}
    start=perf_counter()
    for j in range(1,last+1):
        t,d=tensor(j)
        if not virtual_ward(t) or (j==1 and any(t.values())):
            raise ArithmeticError("Ward identity or low-energy onset failed")
        g=gram(t,t,j,j)
        m=integrate(g,4608*d*d)
        b=bernstein_upper(g,d*d)
        if j>=2 and not 0<m<=b/9216:
            raise ArithmeticError("Bad norm or Bernstein bound")
        digest=sha256(json.dumps(sorted(g.items()),separators=(",",":")).encode()).hexdigest()
        if j>=2:
            diagonals.append(dict(j=j,M=str(m),bernstein=str(b),denominator=d,
                                  nonzero=len(g),gram_numerator_sha256=digest))
            if j<=11:
                saved[j]=(t,d)
            for k,(u,e) in saved.items():
                if j<=11 or j+k<=13:
                    pairs[f"{2*k},{2*j}"]=str(m if k==j else integrate(gram(t,u,j,k),4608*d*e))
        if j%10==0:
            print(j,round(perf_counter()-start,2),flush=True)
    return dict(last=last,diagonals=diagonals,products=pairs)


if __name__=="__main__":
    result=calculate()
    (HERE/"diagonals.json").write_text(json.dumps(result,indent=2))
