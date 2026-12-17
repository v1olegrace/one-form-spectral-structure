"""Projector diagnostics. Recompute Ward contractions as exact integer polynomials."""
import json
import sys
from fractions import Fraction as Q
from multiprocessing import get_context
from null_frame import tensor,virtual_ward,G,I,METRIC,N,np
from diagonals import HERE
sys.path.insert(0,str(HERE.parents[1]/"reproducibility"))
from three_photon_amplitude import PRODUCTS_K22


def check_leg(leg):
    for j in range(1,61):
        t,_=tensor(j,leg)
        if any(t.values()):
            raise ArithmeticError(f"Nonzero momentum replacement on leg {leg} at order {2*j}")
    return dict(leg=leg,orders=60,nonzero=0)


def compare():
    for i,g in enumerate(G):
        for j,h in enumerate(G):
            if not np.array_equal(g@h+h@g,2*int(i==j)*METRIC[i]*I):
                raise ArithmeticError("Clifford test failed")
    for i,g in enumerate(N):
        for j,h in enumerate(N):
            if not np.array_equal(g@h+h@g,4*int(i!=j)*I):
                raise ArithmeticError("Null frame failed")
    data=json.loads((HERE/"diagonals.json").read_bytes())
    table={tuple(map(int,k.split(","))):Q(v) for k,v in data["products"].items()}
    if set(table)!=set(PRODUCTS_K22):
        raise ValueError("Incomplete table")
    errors={str(k):abs(float(v)/PRODUCTS_K22[k]-1) for k,v in table.items()}
    coeff={}
    for p in range(4,14):
        coeff[p]=sum(table[min(i,2*p-i),max(i,2*p-i)] for i in range(4,2*p-3,2))
    if coeff[4]!=Q(17,11664000) or coeff[5]!=Q(67,97977600):
        raise ArithmeticError("Box normalization mismatch")
    if max(errors.values())>2e-12:
        raise ArithmeticError("Stored product discrepancy")
    return dict(legacy_pairs=len(table),largest_relative_discrepancy=max(errors.values()),
                coefficients={p:str(v) for p,v in coeff.items()})


if __name__=="__main__":
    out=compare()
    print(out,flush=True)
    with get_context("spawn").Pool(3) as pool:
        out["photon_ward"]=pool.map(check_leg,[1,2,3])
    (HERE/"crosschecks.json").write_text(json.dumps(out,indent=2))
