"""One-loop cross-check of row 0 on the production outer rule, with the radial tails (Opus, N14, 17 Dec 2026).

j1_prod_check.json records the failed 1e-3 check on rows 5 and 9; j1_tail_check.json explains it by the
ranges outside e^-3 < r < e^8.  assemble now requires |stored - (rule + tails)| < J1_TOLERANCE = 1e-5
(relative) on all ten rows, a tolerance set after that diagnosis.  Rows 5 (aligned isosceles) and 9
(scalene) meet it; this script tests row 0, the remaining orbit type (a, a, c), before any production run.
The production-rule log runs_j1prod/ is shared with j1_prod_check.py (rows 5 and 9 resume); tails come
from runs_j1tail/.

Run from the repository root (about twenty-five minutes on ten workers):
  python -B output/astra_work/N14-OPUS-20261217T0535-bfb1/j1_prod_row0.py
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


ROWS = (0, 5, 9)

if __name__ == "__main__":
    tails = X.tail_sums("aligned", 10, ROWS)  # resumes; rows 0, 5, 9 were computed by j1_tail_check.py
    X.load_design = load_design
    X.log_path = lambda fold, small, medium=False: HERE / "runs_j1prod" / f"chunks_{fold}.jsonl"
    X.run("aligned", 10, False, (0,))
    _, simplex, _ = X.load_design(False)
    sums1, counts, bits = X.totals("aligned", False, ROWS, one_loop=True)
    plain = X.compare_one_loop(sums1, ROWS, simplex)
    corrected = X.compare_one_loop(sums1, ROWS, simplex, tails)
    out = dict(scope="Production outer rule, inner orders 2, aligned fold, rows 0, 5, 9: stored one-loop values "
                     "against the rule alone and against rule + tails (TAIL_LOWERS of x1_driver.py).",
               tolerance=X.J1_TOLERANCE, tolerance_note="set after the tail diagnosis of j1_tail_check.py",
               terms=counts, max_bits=bits, rule_only=plain, rule_plus_tails=corrected,
               passes=all(r["sign_flips"] == 0 and r["max_relative_difference"] < X.J1_TOLERANCE
                          for r in corrected.values()))
    (HERE / "j1_prod_row0.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
