"""One physical polarization at the first abscissa. Float64 convergence test."""
from pathlib import Path
import math
import sys
import json
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"reproducibility"))
import o4_gates as gates
import o4_two_loop_numeric as engine


def scalar_trace(points, shifts):
    # Slash e squares to -1. Conjugation of every other numerator changes
    # k into -k - 2(e.k)e. All external momenta have zero z component.
    assert not np.any(shifts[:,3])
    z2 = points[:,2]**2
    base = -(points*points).sum(1)
    squares = [base+2*(1j*points[:,3]*s[0]-points[:,0]*s[1]-points[:,1]*s[2])
               +engine.mdot(s,s) for s in shifts]
    total = np.zeros(len(points), dtype=complex)
    def dot(i,j):
        delta = shifts[i]-shifts[j]
        return (squares[i]+squares[j]-engine.mdot(delta,delta))/2
    for _, b, c in engine.ORIENTATIONS:
        i, j, k, l = 7, engine._bit(b)|engine._bit(c), engine._bit(c), 0
        ab, bc, cd, ad = [-dot(u,v)-2*z2 for u,v in ((i,j),(j,k),(k,l),(i,l))]
        ac, bd = dot(i,k), dot(j,l)
        num = 1+ab+bc+cd+ad+ac+bd+ab*cd-ac*bd+ad*bc
        total += 4*num/((1-squares[i])*(1-squares[j])*(1-squares[k])*(1-squares[l]))
    return total


def config():
    p, _ = gates.dalitz_config([7/12,1/3,1/12])
    transverse = [np.array([[0.,0.,0.,1.]]) for _ in range(4)]
    return engine.Config(p, transverse)


def evaluate(cfg, plan, extra):
    xi = float(plan["x"])
    n, m = plan["polar_order"]+extra, plan["periodic_count"]+2*extra
    sphere, weights = engine.sphere3_rule(n,n,m)
    rule, rw = engine.gauss01(plan["radial_order"]+extra)
    edges = np.linspace(*plan["log_limits"], plan["panels"]+1)
    terms = []
    for start, end in zip(edges,edges[1:]):
        for t,w in zip(rule,rw):
            r = np.exp(start+t*(end-start))
            points = r*sphere
            values = scalar_trace(points,xi*cfg.K)-scalar_trace(points,0*cfg.K)
            terms.append(2*r**4*w*(end-start)*(values@weights))
    return dict(nodes=len(terms)*len(weights), real=math.fsum(z.real for z in terms),
                imaginary=math.fsum(z.imag for z in terms))


def main():
    cfg = config()
    plan = json.loads((HERE/"outer_bounds.json").read_bytes())["designs"][0]
    xi = float(plan["x"])
    boxes = [complex(gates.box_tensor(cfg.p,cfg.pols,xi,n).item()) for n in (8,12,16)]
    assert max(abs(b.imag) for b in boxes)<1e-12
    runs = [evaluate(cfg,plan,extra) for extra in (-6,0,3)]
    # Keep the log-panel width fixed while changing only the cutoffs.
    for low, high in ((-8,10),(-5,13),(-8,13)):
        runs.append(evaluate(cfg,dict(plan,log_limits=[low,high],panels=high-low),0))
    for row, bounds in zip(runs,[[-5,10]]*3+[[-8,10],[-5,13],[-8,13]]):
        row["log_limits"] = bounds
    for row in runs:
        row["difference"] = row["real"]-boxes[-1].real
    assert abs(runs[1]["difference"])<1.52e-6 and abs(runs[2]["imaginary"])<1e-10
    assert abs(runs[-1]["difference"])<1e-10
    result = dict(status="Float64 comparison, one component only",xi=xi,orders=[8,12,16],
                  box_values=[b.real for b in boxes],outer_runs=runs)
    print(result)
    (HERE/"one_loop_pilot.json").write_text(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
