"""Lemma R: holomorphy floors and a crude two-loop majorant at complex outer momentum.

PROVED (derivation in the thesis, Part II), evaluated in Arb.
Run from the repository root:  python research/o4_handoff_2026-12-11/opus/rot_lemma.py out.json

Regions (Euclidean outer momentum P, x = xi = node abscissa, s = x^2):
  rot(a):   P = rho e^{i a'} w, w real unit, |a'| <= a < pi/4
  strip(b): P = rho w_c, w_c.w_c = 1, |Im w_c| <= sinh b, |Re w_c| <= cosh b
Every Feynman-parameter denominator of the engine is D = 1 + tau (P + x Kbar)^2 + x^2 V with
tau in [0,1], Kbar a convex combination of centred shifts (|K0| + |Kv| = 1/2 each) and
V = -sum u_i u_j m_ij^2 <= 0. Floors:  Re D >= 1 - s cos^2 a/(4 cos 2a)  (rot),
Re D >= 1 - s cosh(2b)/4 (strip).  Propagator norms: ||S(P)|| <= sc/h with sc = 1/sqrt(1-sin a)
(rot) or e^b (strip), h = sqrt(1 + rho^2).

The two-loop bound B2(rho) majorizes |f2| = |classes(x) - classes(0)|/4 + (5/8)|x d one/dx| per
polarization component, for every Dalitz point and every direction in the region. Inner
integrals are exact (the bound concerns the integrand, not the inner Gauss rules).
"""
import json
import sys
from pathlib import Path

from flint import arb, ctx

ctx.prec = 128
PI = arb.pi()


def floor_rot(x, a):
    x, a = arb(x), arb(a)
    return 1 - x * x * a.cos() ** 2 / (4 * (2 * a).cos())


def floor_strip(x, b):
    x, b = arb(x), arb(b)
    return 1 - x * x * (2 * b).cosh() / 4


class Region:
    def __init__(self, x, mode, angle):
        self.x = arb(x)
        self.mode = mode
        a = arb(angle)
        if mode == "rot":
            assert 0 <= angle < 0.78
            self.sc = 1 / (1 - a.sin()).sqrt()
            self.c = (2 * a).cos()
            self.m = arb(1)                       # cos a <= 1
            self.np = a.cos() + a.sin()           # N(P) = rho (cos a + sin a)
            self.F = floor_rot(x, angle)
        else:
            self.sc = a.exp()
            self.c = arb(1)
            self.m = a.cosh()
            self.np = a.exp()                      # |Re w| + |Im w| <= e^b
            self.F = floor_strip(x, angle)
        assert self.F > 0
        assert self.x * self.sc / 2 < 1          # Neumann ratio of the one-loop bound


def _lo(v):
    return arb(v.lower())


def _up(v):
    return arb(v.upper())


def _max(a, b):
    """Valid lower bound of max(a, b): the ball with the larger lower end."""
    return a if a.lower() >= b.lower() else b


def _maxup(a, b):
    """Valid upper bound of max(a, b): the ball with the larger upper end."""
    return a if a.upper() >= b.upper() else b


def bound_f2(reg, rho, ngrid=400, pieces=False):
    """Upper bound on |f2| for every |P| in the ball rho (arb; a wide ball covers an interval).

    Branches decided on an uncertain ball fall to the weaker valid alternative.
    """
    rho = arb(rho)
    h = (1 + rho * rho).sqrt()
    NP = reg.np * rho
    out = 0
    parts = {}
    for xi in (reg.x, arb(0)):
        F = reg.F if xi > 0 else arb(1)
        base = 1 - xi * xi / 4
        R = rho * rho * reg.c - rho * xi * reg.m - xi * xi / 4

        def g(tau):                     # lower bound of Re D, nondecreasing in tau
            if R >= 0:
                return _max(F, base + tau * R)
            return _max(F, base + R)

        def U(tau):                     # upper bound of |D|
            return 1 + tau * (NP + xi / 2) ** 2 + xi * xi / 4

        # propagator norm: Neumann bound and the direct bound, take the smaller
        q = reg.sc * xi / 2
        g1 = _max(F, 1 + R)
        direct = (1 + NP + xi / 2) / _lo(g1)
        sigma = direct
        if h > q:
            neu = reg.sc / (h - q)
            if neu.upper() < direct.upper():
                sigma = neu
        # tau grid: 0, geometric from tiny to 1
        t0 = arb((arb(10) ** -6 / (1 + _up(rho) ** 2)).mid())     # exact, independent of the ball
        nodes = [arb(0)] + [arb((t0 * (1 / t0) ** (arb(k) / ngrid)).mid()) for k in range(ngrid)] + [arb(1)]
        SE = V_X = V_Y = V_a0 = V_L = G_X = G_A = arb(0)
        Np = NP + xi / 2
        for a, b in zip(nodes, nodes[1:]):
            w = b - a
            ga, gb = g(a), g(b)
            ell = _maxup(U(b).log(), -(_lo(ga)).log()) + PI / 2
            Nb = b * NP + xi
            inv = 1 / _lo(ga)
            SE += w * (2 * b * Np + 4) * ell
            V_X += w * Nb * Nb * inv
            V_Y += w * 2 * Nb * inv
            V_a0 += w * inv
            V_L += w * (1 - a) * ell
            G_X += w * (1 + Nb) ** 3 * inv * inv / 2
            G_A += w * (1 - a) * (1 + Nb) * inv / 2
        Sig = SE
        Lam = 2 * V_X + 4 * V_Y + 2 * (V_a0 + 1 + V_L)
        Gb = 4 * (G_X + 4 * G_A)
        out += 6 * (4 * sigma ** 5 * Sig + 4 * sigma ** 4 * Lam + 2 * sigma ** 3 * Gb)
        if xi > 0:
            out += arb("0.625") * 48 * xi * sigma ** 5
        key = "x" if xi > 0 else "0"
        # single-diagram trace bounds (no 1/4, one orientation, one component)
        parts[key] = dict(se=_up(4 * sigma ** 5 * Sig), vertex=_up(4 * sigma ** 4 * Lam),
                          g=_up(4 * sigma ** 3 * Gb), one=_up(4 * sigma ** 4),
                          d_one=_up(16 * xi * sigma ** 5 / 2) if xi > 0 else None)
    if pieces:
        return _up(out), parts
    return _up(out)


def bound_f1(reg, rho):
    """Paired one-loop bound 24 sc^4 even4(q) h^-6 (Neumann series in x K)."""
    rho = arb(rho)
    h2 = 1 + rho * rho
    q = reg.x * reg.sc / 2
    assert q < 1
    even4 = ((1 - q) ** -4 + (1 + q) ** -4) / 2 - 1
    return _up(24 * reg.sc ** 4 * even4 / h2 ** 3)


def check_against_engine(path):
    """Every sampled engine value must lie below the bound (consistency, not proof)."""
    data = json.loads(Path(path).read_text())
    worst = {}
    for x, res in data.items():
        rows = res["48_28"]["rows"]
        w1 = w2 = 0.0
        for r in rows:
            if r["kind"] == "radial":
                reg = Region(x, "rot", abs(r["a"]))
            else:
                reg = Region(x, "strip", abs(r["b"]))
            b2 = float(bound_f2(reg, r["r"], ngrid=200).mid())
            b1 = float(bound_f1(reg, r["r"]).mid())
            w1, w2 = max(w1, r["abs1"] / b1), max(w2, r["abs2"] / b2)
        worst[x] = dict(max_ratio_f1=w1, max_ratio_f2=w2, points=len(rows))
    return worst


if __name__ == "__main__":
    out = {"floors": {}, "profile": {}}
    design = {"0.721008272056845": (0.7, 0.83), "1.043799543948948": (0.6, 0.49),
              "1.3793584135048667": (0.4, 0.30), "1.6643687522054904": (0.25, 0.15)}
    for x, (a, b) in design.items():
        out["floors"][x] = dict(rot=floor_rot(x, a).str(10), strip=floor_strip(x, b).str(10),
                                real=floor_rot(x, 0).str(10))
        prof = {}
        for mode, ang in (("rot", a), ("strip", b), ("rot", 0)):
            reg = Region(x, mode, ang)
            rows = []
            for rho in ("0.01", "0.3", "1", "3", "10", "100", "1000", "22026"):
                b2 = bound_f2(reg, arb(rho))
                h4 = (1 + arb(rho) ** 2) ** 2
                rows.append(dict(rho=rho, B2=b2.str(6), h4B2_over_1plog=(b2 * h4 / (1 + (h4.sqrt()).log())).str(6),
                                 B1=bound_f1(reg, arb(rho)).str(6)))
            prof["%s_%s" % (mode, ang)] = rows
        out["profile"][x] = prof
        print(x, json.dumps(out["floors"][x]), flush=True)
    src = Path(__file__).with_name("rot_falsify.json")
    if src.exists():
        out["engine_check"] = check_against_engine(src)
        print(json.dumps(out["engine_check"], indent=1))
    Path(sys.argv[1]).write_text(json.dumps(out, indent=1))
