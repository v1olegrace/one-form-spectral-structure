"""Falsifier of the budget's low-radius charge for the two-loop amplitude (Opus, N14, 17 December 2026).

schedule.json charges the omitted range r < e^-3 with low = 0.0616 per even component of J2.  The
one-loop diagnosis (j1_tail_check.py) shows that this range carries a visible part of J1.  This script
evaluates the two-loop part on unit panels lower = -12 .. -4 with the inner orders of the schedule's
first panel (nv = 11, nt = 15), aligned fold, rows 0, 5 and 9, and compares each component of the tail
with the charge.  Floating summary of quantized terms; a falsifier, not a bound.

Run from the repository root (several minutes on ten workers):
  python -B output/astra_work/N14-OPUS-20261217T0535-bfb1/j2_tail_check.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import x1_driver as X  # noqa: E402

LOWERS = tuple(range(-12, -3))
ROWS = (0, 5, 9)
_original = X.load_design


def load_design(small, medium=False):
    sched, simplex, panels = _original(False)
    first = next(p for p in panels if p["lower"] == -3)
    return sched, simplex, [dict(lower=lo, nr=4, p=8, m=8, nv=first["nv"], nt=first["nt"]) for lo in LOWERS]


X.load_design = load_design
X.log_path = lambda fold, small, medium=False: HERE / "runs_j2tail" / f"chunks_{fold}.jsonl"

if __name__ == "__main__":
    from flint import arb
    X.run("aligned", 10, False, ROWS)
    sums, counts, bits = X.totals("aligned", False, ROWS)
    sched = json.loads((X.ASTRA16 / "schedule.json").read_bytes())[0]
    charge = float(arb(sched["low"]).mid())
    out = dict(scope=__doc__.split("\n\n")[1].replace("\n", " "), lowers=list(LOWERS), terms=counts, max_bits=bits,
               inner_orders=[load_design(False)[2][0]["nv"], load_design(False)[2][0]["nt"]],
               low_charge=charge, rows={})
    for o in ROWS:
        tail = {str(k): sums[o][k] / X.UNIT for k in X.EVEN}
        out["rows"][str(o)] = dict(tail=tail, largest=max(abs(v) for v in tail.values()))
    out["largest_over_charge"] = max(r["largest"] for r in out["rows"].values()) / charge
    out["below_charge"] = out["largest_over_charge"] < 1
    (HERE / "j2_tail_check.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
