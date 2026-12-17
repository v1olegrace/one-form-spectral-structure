"""Conditional outer quadrature bounds for the antipodal Euclidean traces.

Use python-flint 0.9.0. No sampled amplitude is used as a rigorous input.
All angles are in radians. All momenta are in electron pole mass units.
"""
from pathlib import Path
import json
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OLD = ROOT/"research/o4_handoff_2026-12-11"
X = ("0.721008272056845", "1.043799543948948", "1.3793584135048667", "1.6643687522054904")
TARGETS = (("0.001", "0.0055"), ("0.11", "0.11"), ("3", "3"), ("100", "100"))


def constants(x, angle=0, strip=0):
    angle, strip = arb(angle), arb(strip)
    if not (0 <= angle < arb.pi()/2 and strip >= 0):
        raise ValueError("Invalid rotation or strip")
    scale = 1/(1-angle.sin()).sqrt()
    q = arb(x)*strip.exp()*scale/2
    if not (0 < q < 1):
        raise ValueError("The insertion series is not controlled")
    def even(n):
        return ((1-q)**(-n)+(1+q)**(-n))/2-1
    derivative = 2*q*((1-q)**(-5)-(1+q)**(-5))
    one = 24*scale**4*even(4)
    two = 2400*scale**8*even(6)+15*scale**4*derivative
    return [(4*strip).exp()*v for v in (one, two)]


def passes(bounds, targets, divisor):
    return all(b*divisor < t for b, t in zip(bounds, targets))


def first(values, evaluate, targets, divisor):
    for n in values:
        bounds = evaluate(n)
        if passes(bounds, targets, divisor):
            return n, bounds
    raise ArithmeticError("Search cap reached")


def design(x, targets):
    targets = list(map(arb, targets))
    real = constants(x)
    lo, low_error = first(range(1,50), lambda k: [c*arb(-4*k).exp()/2 for c in real], targets, 8)
    hi, high_error = first(range(1,60), lambda k: [c*(arb(3)/2+k)*arb(-2*k).exp() for c in real], targets, 8)
    # h=sqrt(1+R^2)>R. (3/2+log(h))/h^2 decreases for h>=1.
    candidates = []
    length = hi+lo
    for theta in ("0.1","0.2","0.25","0.32","0.4","0.5","0.6","0.7"):
        try:
            bound = constants(x, theta, 0)
        except ValueError:
            continue
        for panels in range(length, 4*length+1, max(1,length//4)):
            b = 2*arb(theta)*panels/length
            rho = b+(1+b*b).sqrt()
            def radial(n):
                return [4*length*2*c*rho**(-2*n)/(1-1/rho) for c in bound]
            n, radial_error = first(range(1,301), radial, targets, 8)
            candidates.append((panels*n, panels, n, theta, radial_error))
    radial_count, panels, nrad, theta, radial_error = min(candidates, key=lambda row:row[0])
    candidates = []
    for step in range(1,102):
        eta = arb(step)/100
        try:
            bound = [c*7/8 for c in constants(x,0,eta)]
        except ValueError:
            break
        rho = eta.exp()
        n, polar = first(range(1,1501), lambda k: [4*c*rho**(-2*k)/(1-1/rho) for c in bound], targets, 24)
        m, periodic = first(range(2,3002,2), lambda k: [2*c/(rho**k-1) for c in bound], targets, 24)
        candidates.append((n*n*m, n, m, step, polar, periodic))
    angular_count, n, m, step, polar, periodic = min(candidates,key=lambda row:row[0])
    total = [sum(v) for v in zip(low_error,high_error,radial_error,polar,polar,periodic)]
    if not passes(total,targets,2):
        raise ArithmeticError("Outer budget exceeded")
    def show(vals):
        return [a.str(12) for a in vals]
    return dict(x=x, epsilon=show(targets), real_constants=show(real), log_limits=[-lo,hi],
                upper_cutoff=arb(hi).exp().str(12), lower_tail=show(low_error), upper_tail=show(high_error),
                panels=panels, radial_order=nrad, radial_angle=theta, radial_bound=show(radial_error),
                angular_strip_hundredths=step, polar_order=n, periodic_count=m,
                each_polar_bound=show(polar), periodic_bound=show(periodic),
                outer_total=show(total), product_nodes=radial_count*angular_count)


def tolerances():
    amplitude = json.loads((OLD/"opus/amplitude_scale.json").read_bytes(),parse_float=arb)
    centers = json.loads((ROOT/"output/data/o4_four_medium.json").read_bytes(),parse_float=arb)["nodes"]
    rows = []
    for key, limits, relative in zip(X,TARGETS,("0.2","3","50","5000")):
        e1,e2 = map(arb,limits)
        v = amplitude[key]
        coefficient = arb(v["n_even"])/4608
        delta = v["A1"]*e2 + v["A2"]*e1 + coefficient*e1*e2
        target = arb(relative)*centers[key]["F5"]
        assert coefficient > arb("0.0026") and delta < target
        rows.append(dict(x=key, cross=coefficient.str(10), estimated_error=delta.str(10),
                         target=target.str(10), fraction=(delta/target).str(8)))
    return rows


def main():
    ctx.prec = 192
    runs = [design(x, targets) for x, targets in zip(X,TARGETS)]
    output = dict(status="Conditional on the rotated-forest bound and exact internal integration",
                  designs=runs, floating_scale_diagnostics=tolerances())
    (HERE/"outer_bounds.json").write_text(json.dumps(output,indent=2))
    for r,s in zip(runs,output["floating_scale_diagnostics"]):
        print(r["x"],r["real_constants"],r["log_limits"],r["upper_cutoff"],
              r["panels"],r["radial_order"],r["radial_angle"],
              r["angular_strip_hundredths"],r["polar_order"],r["periodic_count"],
              r["outer_total"],r["product_nodes"],s["fraction"])


if __name__ == "__main__":
    main()
