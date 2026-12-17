"""Seconds per outer node at the inner orders of 15 December (second round). NUMERICAL MEASUREMENT.

Same protocol as engine_timing.py (one process, xi and zero terms, 24 polarization components,
512 nodes, fund_rule(3) Dalitz point 4), with the reference orders of 14 December re-measured in
the same run so that the machine state cancels in the ratios:
  (35, 60), (34, 60)   inner_bounds.json of 14 December, nodes 1 and 2
  (14, 25), (26, 46)   delta scan of 15 December (P1d), nodes 1 and 2
  (12, 15), (22, 27)   per-panel maxima of astra_audit_2026_12_15/P1inner/orders.csv
Run from the repository root:  python research/o4_handoff_2026-12-11/opus/engine_timing_2.py out.json
"""
import json
import sys
import time

sys.path.insert(0, "reproducibility")
import o4_gates as g                                      # noqa: E402
import o4_two_loop_numeric as E                           # noqa: E402

ys, _ = g.fund_rule(3)
p, pols = g.dalitz_config(ys[4])
cfg = E.Config(p, pols)
nodes, _ = E.outer_grid(8, 4, 4, 8)
X1, X2 = 0.721008272056845, 1.043799543948948
runs = [(X1, 35, 60, "14 Dec"), (X1, 14, 25, "P1d"), (X1, 12, 15, "P1inner"),
        (X2, 34, 60, "14 Dec"), (X2, 26, 46, "P1d"), (X2, 22, 27, "P1inner")]
out = []
for rep in range(2):
    for xi, nu, nt, tag in runs:
        lM = E.wick(nodes[:512])
        t = time.perf_counter()
        E._chunk_values(cfg, lM, xi, nu, nt, False)
        E._chunk_values(cfg, lM, 0.0, nu, nt, True)
        out.append(dict(rep=rep, x=xi, nu=nu, ntri=nt, orders=tag,
                        seconds_per_node=(time.perf_counter() - t) / 512))
        print(out[-1], flush=True)
json.dump(out, open(sys.argv[1], "w"), indent=1)
