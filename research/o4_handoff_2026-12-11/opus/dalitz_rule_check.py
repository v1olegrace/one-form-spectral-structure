"""Float check of the Dalitz rule at node 1: fund_rule(n) for n = 3, 4, 5 on the coarse outer grid.
Writes only to the scratchpad. NUMERICAL EVIDENCE."""
import json, sys, time
sys.path.insert(0, "research/o4_handoff_2026-12-11")
from real_axis_checks import engine, gates, mp, np, physical_point

if __name__ == "__main__":
    out = sys.argv[1]
    x = float("0.721008272056845")
    nr, na = 14, 6
    nodes, weights = engine.outer_grid(nr, na, na, 2 * na)
    sel = (nodes[:, 2] > 0) & (nodes[:, 3] > 0)
    nodes, weights = nodes[sel], weights[sel] * 4
    rec = {}
    with mp.get_context("spawn").Pool(6) as pool:
        for n in (3, 4, 5):
            ys, wy = gates.fund_rule(n)
            t = time.time()
            vals = [physical_point(y, x, nodes, weights, pool, 6)[0] for y in ys]
            rec[n] = dict(F5=float(np.dot(wy, vals)), seconds=time.time() - t,
                          ys=ys.tolist(), w=wy.tolist(), vals=vals)
            print(n, rec[n]["F5"], "%.0fs" % rec[n]["seconds"], flush=True)
            json.dump(rec, open(out, "w"), indent=1)
