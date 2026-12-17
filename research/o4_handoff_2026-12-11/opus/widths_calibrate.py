"""Calibrate admissible enclosure half-widths for four_points.validate (synthetic inputs only)."""
import contextlib, io, json, sys, time
from fractions import Fraction as Q
sys.path.insert(0, "research/o4_handoff_2026-12-11")
from flint import arb, ctx
import four_points as fp
ctx.prec = 1024
med = json.load(open("output/data/o4_four_medium.json"))["nodes"]
F = {k: med[k]["F5"] for k in fp.X}

def ok(rel):
    inp = {}
    for k, r in zip(fp.X, rel):
        c, h = Q(F[k]), Q(F[k]) * Q(r)
        inp[k] = [str(float(c - h)), str(float(c + h))]
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            fp.validate(inp)
        return True
    except (SystemExit, AssertionError):
        return False

t = time.time(); print("zero width ok:", ok([0, 0, 0, 0]), "%.1fs" % (time.time() - t), flush=True)
res = {}
for i in range(4):
    lo, hi = 0.0, 1e6
    for _ in range(40):
        mid = (lo * hi) ** 0.5 if lo > 0 else hi / 1e6 if hi > 1 else hi / 2
        rel = [0.0] * 4; rel[i] = mid
        lo, hi = (mid, hi) if ok(rel) else (lo, mid)
        if lo > 0 and hi / lo < 1.01: break
    res[fp.X[i]] = lo
    print("node", i, fp.X[i], "max relative half-width alone: %.4g" % lo, flush=True)
json.dump(res, open(sys.argv[1], "w"), indent=1)
