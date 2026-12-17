"""One-loop cross-check on the production outer rule for the two worst rows of j1_check.json (5 and 9).

The medium rule of `x1_driver.py j1check` gave no sign flip anywhere but relative differences up to
9e-3, above the 1e-3 criterion fixed before that run.  If the differences are outer quadrature error,
they must shrink on the production rule.  Inner orders are set to 2, which the one-loop part does not
use; the two-loop sums of this run are meaningless and are not used.

Run from the repository root (about half an hour on ten workers):
  python -B output/astra_work/N14-OPUS-20261217T0535-bfb1/j1_prod_check.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import x1_driver as X  # noqa: E402

_original = X.load_design


def load_design(small, medium=False):
    sched, simplex, panels = _original(False)
    return sched, simplex, [dict(q, nv=2, nt=2) for q in panels]


X.load_design = load_design
X.log_path = lambda fold, small, medium=False: HERE / "runs_j1prod" / f"chunks_{fold}.jsonl"
ROWS = (5, 9)

if __name__ == "__main__":
    X.run("aligned", 10, False, ROWS)
    _, simplex, _ = X.load_design(False)
    sums1, counts, bits = X.totals("aligned", False, ROWS, one_loop=True)
    cmp = X.compare_one_loop(sums1, ROWS, simplex)
    medium = json.loads((HERE / "j1_check.json").read_text())["comparison"]
    out = dict(scope="Production outer rule, inner orders 2, aligned fold, rows 5 (aligned) and 9 (scalene): "
                     "outer-rule J1 against the stored one_loop.py values.",
               terms=counts, max_bits=bits, comparison=cmp,
               medium_rule={str(o): medium[str(o)] for o in ROWS},
               passes=all(r["sign_flips"] == 0 and r["max_relative_difference"] < 1e-3 for r in cmp.values()))
    (HERE / "j1_prod_check.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
