"""Diagnosis of the failed one-loop cross-check (Opus, N14, 17 December 2026).

j1_check.json (medium rule, all rows) and j1_prod_check.json (production rule, rows 5 and 9) show no
sign flip, but differences from the stored one_loop.py values that do not shrink with the outer rule,
e.g. -3.93e-5 in tuple (2,0,0,0) on every row.  The outer rule covers 1/e^3 < r < e^8 only.  For the
two-loop amplitude the omitted ranges are charged in the budget as `low` and `high`; for the one-loop
amplitude the stored values are exact, so the omitted ranges belong in the comparison.

This script evaluates the one-loop part on unit panels below e^-3 (lower = -12 .. -4) and above e^8
(lower = 8, 9), with the driver's own term function, aligned fold, rows 0, 5 and 9, and compares
stored - (outer rule) with the tail, tuple by tuple.  Inner orders are 2 (the one-loop part does not
use them).

Run from the repository root (a few minutes on ten workers):
  python -B output/astra_work/N14-OPUS-20261217T0535-bfb1/j1_tail_check.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import x1_driver as X  # noqa: E402

LOWERS = tuple(range(-12, -3)) + (8, 9)
ROWS = (0, 5, 9)


def load_design(small, medium=False):
    sched, simplex, _ = X.__dict__["_orig_load"](False)
    return sched, simplex, [dict(lower=lo, nr=4, p=8, m=8, nv=2, nt=2) for lo in LOWERS]


X._orig_load = X.load_design
X.load_design = load_design
X.log_path = lambda fold, small, medium=False: HERE / "runs_j1tail" / f"chunks_{fold}.jsonl"


def per_tuple(path, rows, lowers=None):
    s = {o: {k: 0 for k in X.EVEN} for o in rows}
    for line in path.read_text().splitlines():
        r = json.loads(line)
        if r["row"] in rows and (lowers is None or r["lower"] in lowers):
            for k in X.EVEN:
                s[r["row"]][k] += r["sums1"][str(k)]
    return s


if __name__ == "__main__":
    from flint import arb, ctx
    X.run("aligned", 10, False, ROWS)
    X.totals("aligned", False, ROWS, one_loop=True)  # every chunk once, counts match
    ctx.prec = 200
    pts = json.loads((X.ASTRA16 / "simplex.json").read_bytes())["studies"][0]["points"]
    low = per_tuple(X.log_path("aligned", False), ROWS, set(range(-12, -3)))
    high = per_tuple(X.log_path("aligned", False), ROWS, {8, 9})
    rule = {o: v for o, v in per_tuple(HERE / "runs_j1/chunks_aligned.jsonl", (0,)).items()}
    rule.update(per_tuple(HERE / "runs_j1prod/chunks_aligned.jsonl", (5, 9)))
    out = dict(scope=__doc__.split("\n\n")[1].replace("\n", " "), lowers=list(LOWERS),
               outer_rule_source={"0": "medium rule (runs_j1)", "5": "production rule (runs_j1prod)",
                                  "9": "production rule (runs_j1prod)"}, rows={})
    for o in ROWS:
        stored = [arb(v) for v in pts[o]["one_loop"]]
        scale = max(float(abs(s).upper()) for s in stored)
        rows = []
        for s, k in zip(stored, X.EVEN):
            gap = float((s - arb(rule[o][k]) / X.UNIT).mid())
            tail_low = low[o][k] / X.UNIT
            tail_high = high[o][k] / X.UNIT
            rows.append(dict(tuple=list(k), stored_minus_rule=gap, low_tail=tail_low, high_tail=tail_high,
                             residual=gap - tail_low - tail_high))
        out["rows"][str(o)] = dict(scale=scale, tuples=rows,
                                   max_relative_before=max(abs(r["stored_minus_rule"]) for r in rows) / scale,
                                   max_relative_after=max(abs(r["residual"]) for r in rows) / scale)
    (HERE / "j1_tail_check.json").write_text(json.dumps(out, indent=1))
    for o in ROWS:
        r = out["rows"][str(o)]
        print(o, f"before {r['max_relative_before']:.3e}  after {r['max_relative_after']:.3e}")
        for t in r["tuples"]:
            print("  ", t["tuple"], f"gap {t['stored_minus_rule']:+.3e}  low {t['low_tail']:+.3e}  "
                                    f"high {t['high_tail']:+.3e}  residual {t['residual']:+.3e}")
