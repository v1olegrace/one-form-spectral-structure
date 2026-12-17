"""Independent two-endpoint stress test. No physical intervals are supplied."""
from fractions import Fraction as Q
import json
import sys
from flint import arb,ctx
from outer_bounds import X, ROOT, OLD, HERE

sys.path.insert(0,str(OLD))
import four_points as four
from five_points import ball, moment, p7, coefficient, error_bound, ALPHA, STOP


def width_rows():
    assert four.X == X
    data = ROOT/"output/data"
    centers = json.loads((data/"o4_four_medium.json").read_bytes(),parse_float=Q)["nodes"]
    window = json.loads((data/"e4_budget_window.json").read_bytes())["thesis"]
    ends = [arb(window[k]) for k in ("u_minus","u_plus")]
    budget = arb(window["margin"])/2
    nodes = [ball(Q(x)) for x in X]
    estimates = [ball(Q(centers[x]["F5"])) for x in X]
    coefficients = [Q(0)]+[coefficient(p) for p in range(9,STOP)]
    c8 = ball(Q(json.loads((data/"o4_c8_exact.json").read_bytes())["C8"]))
    pref = (ball(ALPHA)/arb.pi())**5
    ref = moment(ends[0],0)
    rows = []
    for u, weights in zip(ends,four.WEIGHTS):
        w = [ball(Q(t)) for t in weights]
        err, _ = error_bound(u,ref,nodes,w,coefficients)
        residuals = [(y-p7(x*x))/x**16 for x,y in zip(nodes,estimates)]
        central = -pref*(c8*(moment(u,0)-ref*sum(w))+ref*sum(a*b for a,b in zip(w,residuals)))
        spare = budget-pref*err-abs(central)
        assert spare > 0
        slopes = [pref*ref*a*abs(y)/x**16 for a,x,y in zip(w,nodes,estimates)]
        individual = [spare/c for c in slopes]
        ratios = [arb("0.2"),3,50,5000]
        used = sum(c*r for c,r in zip(slopes,ratios))/spare
        assert used < 1
        rows.append(dict(u=u.str(12),central=central.str(12),remaining=spare.str(12),
                         relative_limits=[a.str(12) for a in individual],joint_fraction=used.str(12)))
    return rows


def tail_rows():
    # Only a positive full measure with no extra contact term permits this test.
    data = json.loads((HERE.parent/"astra_audit_2026_12_12/spectral_stress.json").read_bytes(),
                      parse_float=Q)["runs"][-1]["ends"]
    cutoff = arb("2.65")
    pi = arb.pi()
    a = ball(ALPHA)/pi
    third = (-arb(325805)/93312+23*pi**2/90-4*pi**2*arb(2).log()/15+8135*arb(3).zeta()/2304)
    slope = a/15+41*a**2/162+a**3*third/4
    rows=[]
    for side,entry in data.items():
        u = ball(entry["u"])
        ref = ball(entry["pair_tail_2_65_to_12"])
        assert 1/(cutoff-2)+4/cutoff < u
        gain = (cutoff-2)*cutoff**4*(-u*cutoff).exp()
        target = arb("6.1e-26")/4
        rows.append(dict(side=side,gain=gain.str(12),slope_through_three=slope.str(12),
                         model_tail=ref.str(12),positive_moment_limit=((target+ref)/gain).str(12),
                         negative_moment_limit=((target-ref)/gain).str(12),
                         diagnostic_upper=(gain*slope-ref).str(12)))
    return rows


if __name__ == "__main__":
    ctx.prec=1024
    result = dict(status="Conditional. Centers and tail references are numerical proxies.",
                  widths=width_rows(),tail=tail_rows())
    print(json.dumps(result,indent=1))
    (HERE/"budget_checks.json").write_text(json.dumps(result,indent=2))
