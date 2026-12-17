"""Sensitivity of the one-node result to the unchecked one-loop norms (run N12, revision 2).

Computational assistance: Claude Opus, 16 December 2026. Single model, unreviewed.
Astra's crosschecks.json compares his integer products with the legacy
PRODUCTS_K22 for degrees <= 22 (55 pairs, 5.8e-15), so M_2 .. M_11 are
checked against independent code. A norm M_j with j >= 12 first enters the
integrated cap at p >= 14 (two-loop degree >= 4). This script multiplies the
integrated caps for p >= 14 by a factor f and reports the certified radius at
x = 1 (upper end, worse end), and the same with the legacy caps for p >= 14.
"""
from fractions import Fraction as Q
import json
import sys

from radius import ALLOC, HERE, ball, certify, setup
from review_astra_caps import caps

sys.set_int_max_str_digits(0)


def main():
    ends, a5, H, mu, mu0 = setup()
    _, up = caps("integrated")
    up = [h if h is not None else H[j] for j, h in enumerate(up)]
    out = {"note": "j index: cap of p = 8 + j + 1; p >= 14 means list index >= 5"}
    variants = {f"x{f}": [h * (Q(f) if 9 + j >= 14 else 1) for j, h in enumerate(up)]
                for f in ("2.05", "4.2", "10")}
    variants["legacy_for_p_ge_14"] = [H[j] if 9 + j >= 14 else h for j, h in enumerate(up)]
    for name, cp in variants.items():
        worst = None
        for k in mu:
            _, u, _, _ = certify(cp, mu[k], mu0[k], [Q(1)])
            r = a5 * u / ALLOC
            worst = r if worst is None or r.mid() > worst.mid() else worst
        out[name] = worst.str(5)
        print(name, out[name], flush=True)
    (HERE / "mj_sensitivity.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
