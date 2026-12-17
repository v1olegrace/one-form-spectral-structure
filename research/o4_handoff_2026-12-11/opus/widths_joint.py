import sys
sys.argv = [sys.argv[0], "x"]
exec(open("research/o4_handoff_2026-12-11/opus/widths_calibrate.py").read().split("t = time.time()")[0])
alone = [0.4711, 11.73, 795, 6.167e4]
for rel in ([0.25, 3, 80, 6000], [0.2, 4, 100, 1e4], [0.3, 4, 100, 1e4], [0.25, 2, 300, 3e4]):
    frac = sum(r / a for r, a in zip(rel, alone))
    print(rel, "sum of fractions %.3f" % frac, "ok" if ok(rel) else "FAIL")
