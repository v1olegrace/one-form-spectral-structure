"""Conservative per-layer bounds. All external Dalitz points are real.

The inner Gauss bounds use the original real outer quadrature and an
analytic continuation in only one barycentric variable at a time.
"""
from fractions import Fraction as Q
import json
import sys
from flint import arb, ctx
from outer_bounds import X, TARGETS, ROOT, HERE, OLD

sys.path.insert(0,str(OLD))
from forest_coefficients import coefficient, series_tail, ball


def dalitz_tail(x, order, stop=230):
    """The omitted series is bounded uniformly before the Dalitz integration."""
    p = 2*order-1
    assert 4 <= p < stop
    return 2*(sum(coefficient(j)*x**(2*j) for j in range(p,stop))
              +Q(3040,192)*series_tail(x/2,2*stop,9))


def scalar_tails(t, count):
    """Absolute small-argument errors in I, J, T, L0 before A factors."""
    return (t**count/((count+1)*(1-t)), t**count/(1-t),
            t**(count+1)/((count+1)*(count+3)*(1-t)),
            t**(count+1)/((count+1)*(count+2)*(1-t)))


def tensors(r, lam, delta):
    # Bound a deformed affine parameter on a Bernstein ellipse of [0,1].
    a = 1-lam-(2*lam+2*lam**2)*delta
    b = 1-lam**2-4*lam**2*delta*(1+delta)
    if not (a > 0 and b > 0):
        raise ValueError("Denominator margin lost")
    c = a if a < b else b
    z = 1+2*delta
    p = r+lam
    dmax = 1+z*p**2+z**2*p**2
    logcap = dmax.log()-c.log()+arb.pi()/2
    # Integrate the denominator bound in t before taking the radial supremum.
    # Return bounds on ||vertex|| and ||triangle||/h respectively.
    unit = 1+lam
    log_weight = 1+(1+r*r).log()
    vertex = ((2*(1+z+z**2)*unit**2+4*(2+2*z)*unit+2)*log_weight/c
              + 2+logcap)
    f = 1+(1+z)*unit
    triangle = 4*(f**3/c**2+4*f/c)*(1+delta)
    return vertex,triangle,c


def series_charge(lam, length, count):
    # Real nodes. Bound errors of the three insertions divided by h, 1
    # and 1/h respectively, before multiplying the five, four, three long lines.
    ierror,jerror,terror,lerror = map(ball, scalar_tails(Q(1,20),count))
    bare = 1/(1-lam)
    p = 1+lam
    f = 1+2*p
    self_energy = 2*p*terror+4*lerror
    vertex = (6*p**2+16*p+2)*bare*ierror + 2*terror
    triangle = 4*(f**3*bare**2*jerror+4*f*bare*ierror)
    return 4*length*(24*bare**5*self_energy+24*bare**4*vertex+12*bare**3*triangle)


def plan_one(i,design):
    x = Q(X[i])
    data = json.loads((ROOT/"output/data/o4_four_medium.json").read_bytes(),parse_float=Q)
    target = data["nodes"][X[i]]["F5"]*[Q("0.2"),3,50,5000][i]
    # These are design targets in absolute units, independent of the actual F.
    n = next(n for n in range(5,116) if dalitz_tail(x,n) < target/50)
    lam = ball(x/2)
    lower,upper = design["log_limits"]
    r = arb(upper).exp()
    # Bound all discrete radial and angular weights by positivity.
    mass = 2*(upper-lower)
    bare = 1/(1-lam)
    eps2 = arb(TARGETS[i][1])
    charge = series_charge(lam,upper-lower,13)
    assert charge < eps2/8
    candidates = []
    for step in range(1,100):
        delta = arb(step)/500
        try:
            vertex,triangle,c = tensors(r,lam,delta)
        except ValueError:
            break
        rho = 2*delta+(1+4*delta**2).sqrt()
        # Include both the shifted and the zero-momentum traces.
        # One quarter cancels the trace dimension. Two triangle coordinates.
        factors = (2*24*mass*bare**4*vertex, 2*12*mass*bare**3*(1+r*r)*triangle*2)
        def required(factor):
            val = (32*factor/eps2/(1-1/rho)).log()/(2*rho.log())
            order = int(float(val))+1
            while not 4*factor*rho**(-2*order)/(1-1/rho) < eps2/8:
                order += 1
            return order
        nv,nt = map(required,factors)
        candidates.append((nv+nt**2,nv,nt,step,c))
    _,nv,nt,step,c = min(candidates,key=lambda v:v[0])
    return dict(x=X[i], dalitz_order=n, dalitz_count=n*n, degree=2*n-2,
                dalitz_error=ball(dalitz_tail(x,n)).str(10),
                dalitz_target=ball(target/50).str(10), delta=str(Q(step,500)),
                denominator_floor=c.str(10), vertex_order=nv, triangle_order=nt,
                propagated_series=charge.str(10),
                outer_times_dalitz=design["product_nodes"]*n*n)


def main():
    ctx.prec=192
    outer = json.loads((HERE/"outer_bounds.json").read_bytes())
    runs=[plan_one(i,d) for i,d in enumerate(outer["designs"])]
    result = dict(status="Conditional bounds in exact arithmetic. Floating-point errors excluded.",
                  series_switch="1/20", series_count=13,
                  scalar_tails=[str(s) for s in scalar_tails(Q(1,20),13)], layers=runs)
    print(json.dumps(result,indent=1))
    (HERE/"inner_bounds.json").write_text(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
