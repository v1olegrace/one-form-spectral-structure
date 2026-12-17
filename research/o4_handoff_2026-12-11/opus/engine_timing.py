"""Seconds per outer node (one process, xi and zero terms, 24 polarization components) at the
inner orders of astra_audit_2026_12_14/inner_bounds.json. NUMERICAL MEASUREMENT, machine-dependent.
Run from the repository root:  python research/o4_handoff_2026-12-11/opus/engine_timing.py out.json
"""
import json, sys, time
sys.path.insert(0, "reproducibility")
import o4_gates as g, o4_two_loop_numeric as E

ys, _ = g.fund_rule(3)
p, pols = g.dalitz_config(ys[4])
cfg = E.Config(p, pols)
nodes, _ = E.outer_grid(8, 4, 4, 8)
out = []
for xi, nu, nt, n in ((0.721008272056845, 16, 10, 512), (0.721008272056845, 35, 60, 512),
                      (1.043799543948948, 34, 60, 512), (1.3793584135048667, 54, 94, 512),
                      (1.6643687522054904, 131, 228, 64)):
    lM = E.wick(nodes[:n])
    t = time.time()
    E._chunk_values(cfg, lM, xi, nu, nt, False)
    E._chunk_values(cfg, lM, 0.0, nu, nt, True)
    out.append(dict(x=xi, nu=nu, ntri=nt, chunk=n, seconds_per_node=(time.time() - t) / n))
    print(out[-1], flush=True)
json.dump(out, open(sys.argv[1], "w"), indent=1)
