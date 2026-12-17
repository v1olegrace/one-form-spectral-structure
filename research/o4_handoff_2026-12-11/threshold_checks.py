"""Exact box Landau determinants and finite-order diagnostics for E4."""
import json
import math
from pathlib import Path
import sys

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"reproducibility"))
from audit_threshold_remainder import TAYLOR_1PI


def check_landau():
    s, t, u, a, c = sp.symbols("s t u a c")
    y = sp.Matrix([[2, 2-s, 2-u, 2],
                   [2-s, 2, 2, 2-t],
                   [2-u, 2, 2, 2],
                   [2, 2-t, 2, 2]])
    det = sp.factor(y.det())
    assert sp.expand(det-t*u*(4*s+t*u-4*t-4*u)) == 0
    physical = sp.factor(det.subs({t: c*s, u: a*s}))
    assert sp.expand(physical-a*c*s**3*(a*c*s+4*(1-a-c))) == 0
    for drop, scale in enumerate((t, u, s-t, s-u)):
        indices = [i for i in range(4) if i != drop]
        assert sp.expand(y.extract(indices, indices).det()+2*scale**2) == 0
    # The negative determinant root cannot have a positive null vector.
    # Every entry of Y there is strictly positive for physical a,c.
    print("box determinant", physical, "triangle minors checked", 4)


def extrapolate():
    # Use only the previous four radiative coefficients and one-loop data.
    data = json.loads((ROOT/"output/data/t5_cauchy_scan.json").read_bytes())["one_loop"]
    c = {int(k): v for k, v in data["exact_coefficients"].items()}
    known = list(map(float, TAYLOR_1PI))
    ratios = np.array([v/c[p] for p, v in enumerate(known, 4)])
    slope, intercept = np.polyfit(np.sqrt(np.arange(4, 8)), ratios, 1)
    print("least-squares k(p)", slope, "* sqrt(p) +", intercept)
    print("model C8/C7", c[8]*(slope*math.sqrt(8)+intercept)/known[-1])
    for kappa in (data["tail_kappa"], 1., 1.5):
        series = list(known)
        for p in range(8, 256):
            one = c[p] if p <= 13 else c[13]*(13/p)**kappa*4.**(13-p)
            series.append(one*(slope*math.sqrt(p)+intercept))
        assert min(series) > 0
        print("heuristic kappa", kappa, "finite model at +3.6",
              math.fsum(v*3.6**p for p, v in enumerate(series, 4)))


if __name__ == "__main__":
    check_landau()
    extrapolate()
