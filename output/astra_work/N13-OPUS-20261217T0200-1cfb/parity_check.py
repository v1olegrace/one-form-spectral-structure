"""Parity of the one-loop amplitude in planar decay kinematics (run N13).

Computational assistance: Claude Opus, 17 December 2026. Single model, unreviewed.
The decay plane is z = 0 in three_photon_amplitude.decay_kinematics. For each of
the 24 polarization index tuples (field direction x 3, two per photon) count the
polarization vectors with a z component (normal to the plane). Reflection
z -> -z maps the amplitude of a tuple with an odd count to minus itself, so it
must vanish. Checked: the box J1 at Dalitz points including near-edge points and
at several real xi, as |J1| on odd tuples relative to the largest component.
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "reproducibility"))
import three_photon_amplitude as tpa  # noqa: E402

POINTS = [(0.21, 0.33, 0.46), (0.1, 0.45, 0.45), (0.02, 0.49, 0.49), (0.05, 0.05, 0.90),
          (0.30, 0.30, 0.40), (0.001, 0.3, 0.699), (0.6, 0.2, 0.2), (0.15, 0.25, 0.60),
          (0.4, 0.45, 0.15), (0.33, 0.33, 0.34), (0.01, 0.01, 0.98)]
XIS = (0.5, 1.4)


def main():
    rule = tpa.simplex_rule(6)   # the zero pattern is structural; accuracy is irrelevant here
    out = {"points": [], "worst_odd_over_max": 0.0}
    for y in POINTS:
        p, pols = tpa.decay_kinematics(1.0, y)
        normal = [[abs(np.asarray(v)[3]) > 1e-12 for v in leg] for leg in pols]
        inplane_ok = all(abs(np.asarray(v)[3]) in (0.0, 1.0) or abs(np.asarray(v)[3]) < 1e-12
                         for leg in pols for v in leg)
        odd = [t for t in itertools.product(*(range(len(leg)) for leg in pols))
               if sum(normal[i][k] for i, k in enumerate(t)) % 2 == 1]
        row = {"y": y, "odd_tuples": len(odd), "pure_basis": bool(inplane_ok), "xi": {}}
        for xi in XIS:
            pc = [xi * np.asarray(v, complex) for v in p]
            b = np.asarray(tpa.box(pc, pols, rule, full=True))
            m = np.abs(b).max()
            worst = max(abs(b[t]) for t in odd) / m
            even_nonzero = sum(abs(b[t]) > 1e-12 * m for t in itertools.product(*(range(n) for n in b.shape))
                               if t not in odd)
            row["xi"][str(xi)] = {"odd_over_max": float(worst), "even_nonzero": int(even_nonzero)}
            out["worst_odd_over_max"] = max(out["worst_odd_over_max"], float(worst))
        out["points"].append(row)
        print(y, row["odd_tuples"], {k: (f"{v['odd_over_max']:.1e}", v["even_nonzero"]) for k, v in row["xi"].items()},
              flush=True)
    assert all(r["odd_tuples"] == 12 for r in out["points"])
    assert out["worst_odd_over_max"] < 1e-12
    (HERE / "parity_check.json").write_text(json.dumps(out, indent=1))
    print("worst odd/max", out["worst_odd_over_max"])


if __name__ == "__main__":
    main()
