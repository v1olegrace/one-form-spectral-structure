"""Finite real-node test for the signed low-energy 1PI remainder. See research/REPRODUCING.md.

--nodes prints the exact-rule indices, enclosing decimal balls for x and s,
and the allowed absolute deviation from P7. --enclosures accepts a JSON
object mapping each required index to [lower, upper] for F5(s_i), as decimal
strings. Their physical validity is an input. This program checks the sum.
"""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

from flint import arb, ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reproducibility"))
from audit_threshold_remainder import ALPHA, TAYLOR_1PI, ball, gamma_weight

N = 100
CUTOFF = Q(7, 4)
DISK = Q(19, 10)  # radius in xi, where s = xi^2
SMALL_DISK = Q(11, 10)


def density_cap(radius, line_constant):
    """Absolute majorant of the subtracted 1PI density, including s^4."""
    lam = radius / 2
    assert 0 < lam < 1 and line_constant**2 * (1 - lam)**2 >= 2*(1 + lam)**2
    one = 96 * line_constant**5
    two = 240 * 528 * line_constant**9 * Q(37, 24) + Q(5, 8) * one
    return Q(one * two, 192)


def poly_cap(radius):
    return sum(abs(c)*radius**(2*p) for p, c in enumerate(TAYLOR_1PI, 4))


def p7(s):
    return sum(ball(c)*s**p for p, c in enumerate(TAYLOR_1PI, 4))


def ellipse_error(u, prefactor):
    rho = ball(Q(7, 4))
    half = ball(CUTOFF / 2)
    semi_axis = half*(rho + 1/rho)/2
    x_max = half + semi_axis
    assert x_max < ball(DISK)
    on_ellipse = ball(density_cap(DISK, 56) + poly_cap(DISK))
    on_ellipse *= prefactor * 2*x_max*(2+x_max) * (u*(semi_axis-half)).exp()
    return 4*ball(CUTOFF)*on_ellipse*rho**(-2*N)/(1-1/rho)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nodes", action="store_true")
    parser.add_argument("--enclosures", type=Path)
    args = parser.parse_args()
    ctx.prec = 256
    thesis = json.loads((ROOT / "output/data/e4_budget_window.json").read_text())["thesis"]
    ends = [arb(thesis[k]) for k in ("u_minus", "u_plus")]
    budget = arb(thesis["margin"]) / 2
    prefactor = (ball(ALPHA)/arb.pi())**5
    small_gain = ball((density_cap(SMALL_DISK, 5) + poly_cap(SMALL_DISK))/SMALL_DISK**16)
    x0 = arb("0.03")
    low = prefactor * small_gain * (4*gamma_weight(18, ends[0], x0)
                                    - 2*gamma_weight(19, ends[0], x0))
    print("disk cap, |xi| <= 1.9:", ball(density_cap(DISK, 56)).str(13))
    print("small-disk gain, |F-P7| / x^16:", small_gain.str(13))
    print("physical-integral bound on [0, 0.03], both ends:", low.str(13))
    assert 0 < low < arb("4.15e-28")
    if args.nodes:
        print("index | x | s | admissible |F5-P7| | source")
    supplied = json.loads(args.enclosures.read_text()) if args.enclosures else None
    if supplied is not None and not isinstance(supplied, dict):
        raise ValueError("Expected a JSON object indexed by real Gauss-node number.")
    automatic = []
    needed = set()
    design = [arb(0), arb(0)]
    measured = [arb(0), arb(0)]
    for i in range(N):
        root, weight = arb.legendre_p_root(N, N-1-i, weight=True)
        x = ball(CUTOFF / 2) * (1+root)
        weight *= ball(CUTOFF / 2)
        assert 0 < x < ball(CUTOFF) and weight > 0
        s = x*x
        tolerance = arb("1e-11") + arb("2e-4")*s**8
        is_auto = x < ball(SMALL_DISK) and small_gain*s**8 < tolerance
        if is_auto:
            automatic.append(i)
            cap = small_gain*s**8
            residual = arb(0, cap.abs_upper())
        else:
            needed.add(str(i))
            if supplied is not None:
                lo, hi = supplied[str(i)]
                if not isinstance(lo, str) or not isinstance(hi, str) or Q(lo) > Q(hi):
                    raise ValueError(f"Expected ordered decimal-string endpoints at node {i}")
                residual = ball(Q(lo)).union(ball(Q(hi))) - p7(s)
        if args.nodes:
            print(i, x.str(30), s.str(30), tolerance.str(12),
                  "analytic" if is_auto else "physical interval required", sep=" | ")
        for side, u in enumerate(ends):
            factor = weight * prefactor * 2*x*(2-x)*(-u*x).exp()
            design[side] += factor*tolerance
            if supplied is not None:
                measured[side] -= factor*residual   # project kernel is x-2
    if supplied is not None and set(supplied) != needed:
        raise ValueError("Provide precisely the indices marked 'physical interval required'.")
    print("nodes covered by the small disk:", automatic, "physical inputs needed:", len(needed))
    fits = []
    for side, u in enumerate(ends):
        discretization = ellipse_error(u, prefactor)
        target = design[side] + discretization
        print(f"end {side}: Gauss error {discretization.str(10)}, "
              f"conditional envelope total {target.str(12)}, allocation {budget.str(6)}")
        assert discretization < arb("2.14e-29") and target < budget
        if supplied is not None:
            enclosure = measured[side] + arb(0, discretization.abs_upper())
            fits.append(enclosure.abs_upper() < budget)
            print("signed integral from supplied physical intervals:", enclosure.str(15))
    if supplied is not None and not all(fits):
        raise SystemExit("The supplied enclosures do not establish the allocation at both ends.")
    if supplied is None:
        print("No physical node intervals supplied. Full low-energy budget is conditional.")


if __name__ == "__main__":
    main()
