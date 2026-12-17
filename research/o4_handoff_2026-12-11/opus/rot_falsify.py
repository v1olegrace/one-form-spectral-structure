"""Falsification test of the rotated-forest bound assumed in astra_audit_2026_12_14/outer_bounds.py.

NUMERICAL EVIDENCE only (float64 engine, inner Gauss rules). Run from the repository root:
    python research/o4_handoff_2026-12-11/opus/rot_falsify.py out.json

The assumed bound, read off outer_bounds.design():
  radial ellipse:  |r|^4 |f_k(r e^{i a} w)| <= c_k(x, |a|, 0)            (real directions w)
  angular strip:   |f_k(r w_c)| <= c_k(x, 0, b) h^-6 (1 + log h)         (one angle shifted by i b)
  real tails:      |f_k(r w)|  <= c_k(x, 0, 0) h^-6 (1 + log h),  h = sqrt(1 + r^2)
where f_1 = one(xi) - one(0), f_2 = (sum classes(xi) - sum classes(0))/4 + (5/8) xi d one/dxi,
per polarization component, paired over P and -P (the sphere rule is antipodally symmetric).
The script reports the largest ratio |f| / bound, and the smallest Re of every denominator
that the engine monitors (Re(1-k^2), Re A, Re(A-B) at the inner Gauss nodes).
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "reproducibility"))
sys.path.insert(0, str(ROOT / "research/astra_audit_2026_12_14"))
import o4_gates as gates                      # noqa: E402
import o4_two_loop_numeric as E               # noqa: E402
from outer_bounds import constants            # noqa: E402  (read only)

DESIGN = {  # x: (radial angle, angular strip) from outer_bounds.json
    "0.721008272056845": (0.7, 0.83),
    "1.043799543948948": (0.6, 0.49),
    "1.3793584135048667": (0.4, 0.30),
    "1.6643687522054904": (0.25, 0.15),
}


def omega(psi, theta, phi):
    """Sphere3 parametrization of sphere3_rule, (x, y, z, t), accepting complex angles."""
    s = np.sin(psi)
    return np.stack([s * np.sin(theta) * np.cos(phi), s * np.sin(theta) * np.sin(phi),
                     s * np.cos(theta), np.cos(psi)], -1)


def values(cfg, P, xi, nu, ntri):
    """Paired f1, f2 at Euclidean points P (N, 4), complex allowed. Returns (f1, f2, minre)."""
    both = np.concatenate([P, -P])
    lM = E.wick(both)
    o, bc, mr = E._chunk_values(cfg, lM, xi, nu, ntri, zero=False)
    o0, bc0, mr0 = E._chunk_values(cfg, lM, 0.0, nu, ntri, zero=True)
    f1 = o - o0
    f2 = 0.25 * sum(bc[c] - bc0[c] for c in E.CLASSES) + 0.625 * bc["xi_d_one"]
    n = P.shape[0]
    f1 = (f1[:n] + f1[n:]) / 2
    f2 = (f2[:n] + f2[n:]) / 2
    return f1.reshape(n, -1), f2.reshape(n, -1), min(mr, mr0)


def cvals(x, a, b):
    c = constants(x, a, b)
    return float(c[0].mid()), float(c[1].mid())


def scan(x, ys, radii, rng, nu, ntri, ndir=12):
    theta_d, eta_d = DESIGN[x]
    xi = float(x)
    rows = []
    base = rng.uniform([0, 0, 0], [np.pi, np.pi, 2 * np.pi], size=(ndir, 3))
    for y in ys:
        p, pols = gates.dalitz_config(y)
        cfg = E.Config(p, pols)
        # radial ellipse: real directions, rotated radius
        for a in (0.0, theta_d / 2, theta_d, -theta_d):
            w = omega(*base.T)
            for r in radii:
                P = (r * np.exp(1j * a)) * w
                f1, f2, mr = values(cfg, P, xi, nu, ntri)
                c1, c2 = cvals(x, abs(a), 0)
                h = np.sqrt(1 + r * r)
                prof = (1 + np.log(h)) / h ** 6
                rows.append(dict(kind="radial", y=list(y), a=a, b=0.0, r=r, minre=float(mr),
                                 rad1=float(r ** 4 * np.abs(f1).max() / c1),
                                 rad2=float(r ** 4 * np.abs(f2).max() / c2),
                                 prof1=float(np.abs(f1).max() / (c1 * prof)),
                                 prof2=float(np.abs(f2).max() / (c2 * prof)),
                                 abs1=float(np.abs(f1).max()), abs2=float(np.abs(f2).max())))
        # angular strip: one angle complexified at a time, real radius
        for which in range(3):
            for b in (eta_d / 2, eta_d, -eta_d):
                ang = base.astype(complex).copy()
                ang[:, which] += 1j * b
                w = omega(*ang.T)
                for r in radii:
                    P = r * w
                    f1, f2, mr = values(cfg, P, xi, nu, ntri)
                    c1, c2 = cvals(x, 0, abs(b))
                    h = np.sqrt(1 + r * r)
                    prof = (1 + np.log(h)) / h ** 6
                    rows.append(dict(kind="strip%d" % which, y=list(y), a=0.0, b=b, r=r,
                                     minre=float(mr),
                                     prof1=float(np.abs(f1).max() / (c1 * prof)),
                                     prof2=float(np.abs(f2).max() / (c2 * prof)),
                                     abs1=float(np.abs(f1).max()), abs2=float(np.abs(f2).max())))
    return rows


def summary(rows):
    out = {}
    for kind in sorted({r["kind"] for r in rows}):
        sel = [r for r in rows if r["kind"] == kind]
        d = dict(points=len(sel), min_minre=min(r["minre"] for r in sel))
        for key in ("rad1", "rad2", "prof1", "prof2"):
            if key in sel[0]:
                best = max(sel, key=lambda r: r[key])
                d[key] = dict(max=best[key], at=dict(r=best["r"], a=best["a"], b=best["b"], y=best["y"]))
        out[kind] = d
    return out


if __name__ == "__main__":
    rng = np.random.default_rng(20261215)
    ys_all, _ = gates.fund_rule(3)
    ys = [ys_all[i] for i in (0, 4, 8)]
    radii = [0.05, 0.3, 0.7, 1.0, 1.5, 2.2, 3.5, 6.0, 12.0, 40.0]
    only = sys.argv[2:] or list(DESIGN)
    report = {}
    for x in only:
        res = {}
        for nu, ntri in ((24, 16), (48, 28)):
            rows = scan(x, ys, radii, np.random.default_rng(20261215), nu, ntri)
            res["%d_%d" % (nu, ntri)] = dict(summary=summary(rows), rows=rows)
            print(x, nu, ntri, json.dumps(summary(rows))[:2000], flush=True)
        a, b = (res[k]["rows"] for k in res)
        res["inner_order_change"] = dict(
            f1=max(abs(u["abs1"] - v["abs1"]) / max(v["abs1"], 1e-300) for u, v in zip(a, b)),
            f2=max(abs(u["abs2"] - v["abs2"]) / max(v["abs2"], 1e-300) for u, v in zip(a, b)))
        print("order change", res["inner_order_change"], flush=True)
        report[x] = res
    Path(sys.argv[1]).write_text(json.dumps(report, indent=1))
