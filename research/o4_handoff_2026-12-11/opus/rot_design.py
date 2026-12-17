"""Outer quadrature design of astra_audit_2026_12_14/outer_bounds.py, redone with the proved
majorants of rot_lemma.py in place of the assumed rotated-forest constants.

Run from the repository root:  python research/o4_handoff_2026-12-11/opus/rot_design.py out.json

Lower tail, radial ellipses and angular strips use the bounds of rot_lemma (parts a-c proved,
part d proved as a sketch). The upper tail beyond e^hi is charged two ways:
  paired_h6:  Astra's real constants, i.e. a pointwise paired h^-6 (1 + log h) two-loop bound on
              the real axis, which is NOT derived (the lemma set aside on 12 December);
  handoff_h5: the H^-5 majorant of HANDOFF section 2 (open problem C15: passed review as a
              sketch, two factors unchecked), which pushes hi to about 33-38.
Panel suprema are taken over arb balls covering each piece of the range (rigorous).
"""
import json
import sys
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "astra_audit_2026_12_14"))
from rot_lemma import Region, bound_f1, bound_f2          # noqa: E402
from outer_bounds import X, TARGETS, constants            # noqa: E402  (read only)

ctx.prec = 128


class Table:
    """Upper bounds of 2 e^{4t} B_k(e^t), k = 1, 2, on cells of width step covering [t1, t2]."""

    def __init__(self, reg, t1, t2, step=0.1, ngrid=60):
        self.t1, self.step = t1, step
        n = int((t2 - t1) / step) + 1
        self.cells = []
        for i in range(n):
            a, b = arb(t1 + i * step), arb(t1 + (i + 1) * step)
            rho = arb(((a.exp() + b.exp()) / 2).mid(), rad=float(((b.exp() - a.exp()) / 2).upper()) * 1.0001)
            w = 2 * (4 * b).exp()
            self.cells.append([arb((w * bound_f1(reg, rho)).upper()),
                               arb((w * bound_f2(reg, rho, ngrid)).upper())])

    def sup(self, T1, T2):
        i1 = max(0, int((float(T1) - self.t1) / self.step))
        i2 = min(len(self.cells) - 1, int((float(T2) - self.t1) / self.step) + 1)
        assert float(T1) >= self.t1 - 1e-12 and i2 >= i1
        out = [arb(0), arb(0)]
        for c in self.cells[i1:i2 + 1]:
            out = [v if v.upper() > o.upper() else o for v, o in zip(c, out)]
        return out


def first(values, ok):
    for n in values:
        if ok(n):
            return n
    raise ArithmeticError("Search cap reached")


def design(i, tail="handoff_h5"):
    x, (e1, e2) = X[i], TARGETS[i]
    eps = [arb(e1), arb(e2)]
    real = Region(x, "rot", 0)
    # lower tail: |f_k| <= sup over r <= e^-k of B_k (real directions), integral of 2 r^3 is r^4/2
    def low_ok(k):
        r = arb(0, rad=float(arb(-k).exp().upper()))
        b = [bound_f1(real, r), bound_f2(real, r, 120)]
        return all(v * arb(-4 * k).exp() / 2 * 8 < e for v, e in zip(b, eps))
    lo = first(range(1, 60), low_ok)
    rb = arb(-4 * lo).exp() / 2
    low = [bound_f1(real, arb(0, rad=float(arb(-lo).exp().upper()))) * rb,
           bound_f2(real, arb(0, rad=float(arb(-lo).exp().upper())), 120) * rb]
    if tail == "paired_h6":
        # upper tail: CONDITIONAL on a pointwise paired h^-6 (1 + log h) two-loop bound on the
        # real axis (Astra's real constants; the lemma set aside on 12 December)
        cr = constants(x)
        hi = first(range(1, 60), lambda k: all(c * (arb(3) / 2 + k) * arb(-2 * k).exp() * 8 < e
                                                for c, e in zip(cr, eps)))
        high = [c * (arb(3) / 2 + hi) * arb(-2 * hi).exp() for c in cr]
    else:
        # upper tail from the HANDOFF section 2 majorant (C15: passed review as a sketch, two
        # factors unchecked): |f2| <= [240*528 L^9 (1 + log H) + (5/8) 192 L^5] / H^5, H = 1 + r,
        # L = sqrt2 (1 + x/2)/(1 - x/2); and the proved paired one-loop bound 24 even4 h^-6.
        lam = arb(x) / 2
        L = arb(2).sqrt() * (1 + lam) / (1 - lam)
        q = arb(x) / 2
        c1 = 24 * (((1 - q) ** -4 + (1 + q) ** -4) / 2 - 1)
        def tails(k):
            R = arb(k).exp()
            return [c1 / R ** 2, 2 * 126720 * L ** 9 * (2 + (2 * R).log()) / R + 240 * L ** 5 / R]
        hi = first(range(1, 80), lambda k: all(t * 8 < e for t, e in zip(tails(k), eps)))
        high = tails(hi)
    length = hi + lo
    best = None
    for theta in ("0.1", "0.2", "0.25", "0.32", "0.4", "0.5", "0.6", "0.7"):
        try:
            reg = Region(x, "rot", float(theta))
        except AssertionError:
            continue
        table = Table(reg, -lo - 4.0, hi + 4.0)
        for panels in range(length, 4 * length + 1, max(1, length // 4)):
            w = arb(length) / panels
            b = 2 * arb(theta) * panels / length
            rhoE = b + (1 + b * b).sqrt()
            aE = w / 2 * (rhoE + 1 / rhoE) / 2
            Ms = [arb(0), arb(0)]
            for p in range(panels):
                c = -lo + w * p + w / 2
                m = table.sup(float((c - aE).lower()), float((c + aE).upper()))
                Ms = [S + (w / 2) * 8 * v for S, v in zip(Ms, m)]
            n = first(range(1, 400), lambda k: all(M * rhoE ** (-2 * k) / (1 - 1 / rhoE) * 8 < e
                                                   for M, e in zip(Ms, eps)))
            err = [M * rhoE ** (-2 * n) / (1 - 1 / rhoE) for M in Ms]
            if best is None or panels * n < best[0]:
                best = (panels * n, panels, n, theta, err)
    radial_count, panels, nrad, theta, radial_err = best
    best = None
    for step in range(2, 101, 2):
        eta = arb(step) / 100
        try:
            reg = Region(x, "strip", float(eta.mid()))
        except AssertionError:
            break
        # positive-weight radial sum of the majorant on the real panels [-lo, hi]
        table = Table(reg, -lo - 0.1, hi + 0.1)
        M = [arb(0), arb(0)]
        wpan = arb(length) / panels
        for p in range(panels):
            m = table.sup(float((-lo + wpan * p).lower()), float((-lo + wpan * (p + 1)).upper()))
            M = [S + wpan * v for S, v in zip(M, m)]
        rho = eta.exp()
        n = first(range(1, 3000), lambda k: all(4 * c * rho ** (-2 * k) / (1 - 1 / rho) * 24 < e
                                                for c, e in zip(M, eps)))
        m = first(range(2, 6002, 2), lambda k: all(2 * c / (rho ** k - 1) * 24 < e
                                                   for c, e in zip(M, eps)))
        polar = [4 * c * rho ** (-2 * n) / (1 - 1 / rho) for c in M]
        periodic = [2 * c / (rho ** m - 1) for c in M]
        if best is None or n * n * m < best[0]:
            best = (n * n * m, n, m, step, polar, periodic, M)
    angular_count, n, m, step, polar, periodic, M = best
    total = [sum(v) for v in zip(low, high, radial_err, polar, polar, periodic)]
    assert all(2 * t < e for t, e in zip(total, eps)), "outer budget exceeded"
    show = lambda vals: [v.str(6) for v in vals]
    return dict(x=x, tail=tail, epsilon=[e1, e2], log_limits=[-lo, hi], panels=panels, radial_order=nrad,
                radial_angle=theta, angular_strip_hundredths=step, polar_order=n, periodic_count=m,
                lower_tail=show(low), upper_tail=show(high), radial=show(radial_err),
                polar=show(polar), periodic=show(periodic), strip_mass=show(M),
                outer_total=show(total), product_nodes=radial_count * angular_count)


if __name__ == "__main__":
    only = [int(a) for a in sys.argv[2:]] or range(4)
    astra = json.loads((HERE.parents[1] / "astra_audit_2026_12_14/outer_bounds.json").read_text())["designs"]
    out = []
    for tail in ("paired_h6", "handoff_h5"):
        for i in only:
            d = design(i, tail)
            d["astra_product_nodes"] = astra[i]["product_nodes"]
            d["ratio_to_astra"] = d["product_nodes"] / astra[i]["product_nodes"]
            print(json.dumps(d), flush=True)
            out.append(d)
    Path(sys.argv[1]).write_text(json.dumps(out, indent=1))
