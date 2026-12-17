"""A rational witness nearly saturating the new single-value information bound."""
from fractions import Fraction as Q
from flint import arb,ctx
from majorants import (HERE,STOP,ENDS,CUT,ball,prefactor,mu,budget,coeff_tail,
                        read,dump,json)


def certified_floor(value):
    # Integer choice is advisory. Ball comparisons decide admission.
    scale=10**170
    candidate=Q(int((value.lower()*scale).lower().floor().unique_fmpz())-2,scale)
    if not (candidate>0 and ball(candidate)<value):
        raise ArithmeticError("Failed rational lower approximation")
    return candidate


def witness(rows,u):
    """Fix x=1. Match the first unknown moment and preserve the constant exactly."""
    m=[mu(u,j) for j in range(STOP-7)]
    weights=[]
    upper=arb(0)
    for j,row in enumerate(rows[1:],2):
        h=row["integrated"]
        d=m[j]-m[1]
        if not abs(d)>0:
            raise ArithmeticError("Unresolved defect sign")
        weights.append((1 if d>0 else -1)*certified_floor(h))
        upper+=h*abs(d)
    weights.insert(0,-sum(weights))
    if sum(weights)!=0 or not all(ball(abs(w))<row["integrated"] for w,row in zip(weights,rows,strict=True)):
        raise ArithmeticError("Infeasible annihilating polynomial")
    lower=sum(ball(w)*m[i] for i,w in enumerate(weights,1))*prefactor()
    # For p >= STOP factor x^(2*(STOP-8)) out of the tail, then use x <= CUT.
    # The discrete term at x=1 needs no factor beyond one.
    c=ball(CUT)
    tail=coeff_tail()*(m[-1]+m[1])/c**(2*STOP)
    total=prefactor()*(upper+tail)
    if not (0<lower and lower<total and total-lower<budget()*arb("1e-9")):
        raise ArithmeticError("Dual gap unresolved")
    zero=Q(24,10000)
    if not ball(zero)<rows[0]["integrated"]:
        raise ArithmeticError("Zero-sample perturbation invalid")
    return dict(zero_node_perturbation=str(zero),zero_node_fraction=ball(zero)*m[1]*prefactor()/budget(),
                one_node_radius_lower=lower,one_node_radius_upper=total,allocation_fraction=total/budget(),
                gap=total-lower,annihilating_coefficients=list(map(str,weights)))


if __name__=="__main__":
    ctx.prec=768
    rows=read()[5:]
    out={e:witness(rows,arb(e)) for e in ENDS}
    for e,d in out.items():
        print(e,*(d[k].str(12) for k in ("zero_node_fraction","one_node_radius_lower","one_node_radius_upper","gap")))
    (HERE/"information.json").write_text(json.dumps(out,indent=1,default=dump))
