"""Per-diagram test of Lemma R part (d): each engine trace against its own bound.

NUMERICAL EVIDENCE (float64 engine, high inner orders). Unlike rot_falsify.py this compares every
single diagram (one orientation, one class member, one polarization component) at xi = x and at
xi = 0 separately, so Ward cancellations between classes cannot hide a mis-scaled piece.
Run from the repository root:
    python research/o4_handoff_2026-12-11/opus/rot_pieces_check.py out.json
"""
import json
import sys
from pathlib import Path

import numpy as np
from flint import arb

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "reproducibility"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import o4_gates as gates                      # noqa: E402
import o4_two_loop_numeric as E               # noqa: E402
from rot_lemma import Region, bound_f2        # noqa: E402
from rot_falsify import DESIGN, omega         # noqa: E402


def traces(cfg, P, xi, zero, nu=40, ntri=24):
    """Per orientation: one-loop trace, its xi-derivative, and the 10 two-loop diagram traces."""
    rec = []
    original = E._diagram_set

    def capture(*args, **kw):
        one, two = original(*args, **kw)
        rec.append((one, two))
        return one, two
    E._diagram_set = capture
    try:
        E._chunk_values(cfg, E.wick(P), xi, nu, ntri, zero)
    finally:
        E._diagram_set = original
    out = []
    for one, two in rec:
        if isinstance(one, tuple):
            one, der = one
        else:
            der = None
        n = P.shape[0]
        flat = lambda a: np.abs(np.asarray(a)).reshape(n, -1).max(1)
        out.append(dict(one=flat(one), der=None if der is None else flat(der),
                        se=np.max([flat(t) for t in two[:4]], 0),
                        vertex=np.max([flat(t) for t in two[4:8]], 0),
                        g=np.max([flat(t) for t in two[8:]], 0)))
    return out


def ratios(cfg, P, x, reg, rho):
    _, parts = bound_f2(reg, arb(rho), ngrid=200, pieces=True)
    worst = {}
    for key, xi, zero in (("x", x, False), ("0", 0.0, True)):
        for o in traces(cfg, P, xi, zero):
            for name in ("one", "se", "vertex", "g"):
                b = float(parts[key][name])
                worst[name + "_" + key] = max(worst.get(name + "_" + key, 0.0), float(o[name].max()) / b)
            if key == "x":
                b = float(parts["x"]["d_one"])
                worst["d_one_x"] = max(worst.get("d_one_x", 0.0), float(o["der"].max()) / b)
    return worst


if __name__ == "__main__":
    rng = np.random.default_rng(15)
    ys, _ = gates.fund_rule(3)
    radii = [0.05, 0.3, 1.0, 1.6, 3.0, 10.0, 100.0, 1000.0, 10000.0]
    report = {}
    for x, (theta, eta) in DESIGN.items():
        xi = float(x)
        base = rng.uniform([0, 0, 0], [np.pi, np.pi, 2 * np.pi], size=(8, 3))
        worst = {}
        for y in (ys[0], ys[4], ys[8]):
            cfg = E.Config(*gates.dalitz_config(y))
            for r in radii:
                cases = [("rot", theta, (r * np.exp(1j * theta)) * omega(*base.T)),
                         ("rot", 0.0, r * omega(*base.T))]
                for which in range(3):
                    ang = base.astype(complex).copy()
                    ang[:, which] += 1j * eta
                    cases.append(("strip", eta, r * omega(*ang.T)))
                for mode, a, P in cases:
                    w = ratios(cfg, P, xi, Region(x, mode, a), r)
                    for k, v in w.items():
                        if v > worst.get(k, (0,))[0]:
                            worst[k] = (v, mode, a, r, list(map(float, y)))
        report[x] = {k: dict(max_ratio=v[0], mode=v[1], angle=v[2], r=v[3], y=v[4]) for k, v in worst.items()}
        print(x, {k: round(v[0], 6) for k, v in worst.items()}, flush=True)
    Path(sys.argv[1]).write_text(json.dumps(report, indent=1))
