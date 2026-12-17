"""Review of Astra's integrated coefficient caps (16 December) by the radius of information.

Computational assistance: Claude Opus, 16 December 2026, after the initial inputs were frozen. Reads research/astra_audit_2026_12_16/bounds.json read-only.

Weak duality gives a falsification test. Every valid rule error must be at
least the radius of information r_u of the same class. If Astra's one-node
error (certificate.json) were below the certified lower bound computed here,
his class or his rule would be inconsistent.
For each node set and end this script reports a^5 r_u as a certified
interval: the lower end comes from a fooling vector inside the box built
from the lower ends of Astra's caps; the upper end comes from a rational
dual rule under the upper ends, plus a tail. The tail uses the legacy
convolution bound, valid because Astra's caps do not exceed the legacy caps
(checked for p <= 223 here; for p >= 224 his construction uses the legacy
one-loop factor divided by sqrt 2).
"""
from fractions import Fraction as Q
import json
import sys

from flint import arb

from radius import ALLOC, HERE, J, NODES4, ROOT, ball, certify, setup

sys.set_int_max_str_digits(0)


def caps(column):
    rows = json.loads((ROOT / "research/astra_audit_2026_12_16/bounds.json").read_bytes())
    by_p = {r["p"]: arb(r[column]) for r in rows}
    legacy = {r["p"]: arb(r["legacy"]) for r in rows}
    assert all(by_p[p].upper() <= legacy[p].upper() for p in by_p)
    top = max(by_p)                     # 223: the file covers p = 4 .. 223
    lo = [Q(str(by_p[8 + j].lower().mid().str(40, radius=False))) for j in range(1, top - 7)]
    up = [Q(str(by_p[8 + j].upper().mid().str(40, radius=False))) for j in range(1, top - 7)]
    # widen by one part in 1e30 to absorb the decimal rendering
    lo = [v * (1 - Q(1, 10**30)) for v in lo]
    up = [v * (1 + Q(1, 10**30)) for v in up]
    # p = 224 (j = 216): lower run fixes the coefficient to zero, upper run
    # uses the legacy cap, which dominates Astra's construction there.
    return lo + [Q(0)] * (J - len(lo)), up + [None] * (J - len(up))


def main():
    ends, a5, H, mu, mu0 = setup()
    lo_caps, up_caps = caps("integrated")
    up_caps = [h if h is not None else H[j] for j, h in enumerate(up_caps)]
    zero = tuple(j for j, h in enumerate(lo_caps) if h == 0)
    lo_caps = [h if h != 0 else H[j] for j, h in enumerate(lo_caps)]   # placeholder, fixed to zero
    x1, x2 = [Q(s) for s in NODES4[:2]]
    sets = {"x=1": [Q(1)], "x2": [x2], "x1": [x1], "x1,x2": [x1, x2],
            "x=1 with x1": [x1, Q(1)]}
    out = {"caps": "integrated column of research/astra_audit_2026_12_16/bounds.json",
           "single_model_review": "Opus reviewing Astra (second model)", "sets": {}}
    for name, xs in sets.items():
        row = {}
        for k in mu:
            lo, _, _, _ = certify(lo_caps, mu[k], mu0[k], xs, zero)
            _, up, det, _ = certify(up_caps, mu[k], mu0[k], xs)
            row[k] = dict(a5_r_lower=(a5 * lo).str(8) if lo is not None else None,
                          a5_r_upper=(a5 * up).str(8),
                          in_alloc_upper=(a5 * up / ALLOC).str(6),
                          weights=det["weights"])
        out["sets"][name] = row
        print(name, {k: (v["a5_r_lower"], v["a5_r_upper"]) for k, v in row.items()}, flush=True)
    # no node at all: the absolute sum
    nn = {}
    for k in mu:
        s = a5 * sum(ball(h) * m for h, m in zip(up_caps, mu[k]))
        nn[k] = s.str(8)
    out["no_node_absolute"] = nn
    print("no node", nn, flush=True)
    (HERE / "review_astra_caps.json").write_text(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
