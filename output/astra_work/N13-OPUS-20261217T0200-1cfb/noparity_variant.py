"""Lemma C without the parity count (run N13).

Computational assistance: Claude Opus, 17 December 2026. Single model, unreviewed.

The integrated caps of research/astra_audit_2026_12_16/bounds.json use 12
polarization components in the Cauchy-Schwarz step (the parity-even ones).
Without parity the same step counts all 24, and every cap grows by exactly
sqrt 2 (for j > 60 Astra's legacy/sqrt 2 becomes the legacy factor itself).
Here the caps are multiplied by 1.41422 > sqrt 2 and the certified radius,
the room and the admissible F(1) interval are recomputed at x = 1, x2 and
(x1, x2), as in N12/astra_caps_widths.py. Then the admissible interval at
x = 1 is narrowed by Astra's schedule density error 6.637317707e-5
(research/astra_audit_2026_12_16/schedule.json) to the acceptable-centre
interval, and the floating value 2.6982e-5 (pilot.json) is tested against it.
"""
from fractions import Fraction as Q
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
N12 = HERE.parent / "N12-OPUS-20261216T0505-51a7"
sys.path.insert(0, str(N12))

from flint import arb  # noqa: E402

from radius import ALLOC, NODES4, ROOT, ball, certify, setup  # noqa: E402
from forest_coefficients import p7  # noqa: E402
from review_astra_caps import caps  # noqa: E402

sys.set_int_max_str_digits(0)
C8 = Q(2680015970336681, 10276515941852160000000)
ROOT2 = Q(141422, 100000)


def main():
    ends, a5, H, mu, mu0 = setup()
    _, up = caps("integrated")
    up = [h if h is not None else H[j] for j, h in enumerate(up)]
    x1, x2 = [Q(s) for s in NODES4[:2]]
    sched = json.loads((ROOT / "research/astra_audit_2026_12_16/schedule.json").read_bytes())[0]
    dens = arb(sched["density_error"].split("+/-")[0].strip("[ "))
    pilot = json.loads((ROOT / "research/astra_audit_2026_12_16/pilot.json").read_bytes())["results"][-1]["mixed"]
    out = {"factor": str(ROOT2), "schedule_density_error": dens.str(10), "pilot_F1": pilot}
    for label, factor in (("parity_12", Q(1)), ("no_parity_24", ROOT2)):
        cp = [h * factor for h in up]
        block = {}
        for name, xs in {"x=1": [Q(1)], "x2": [x2], "x1,x2": [x1, x2]}.items():
            row = {}
            for k in mu:
                _, u, det, _ = certify(cp, mu[k], mu0[k], xs)
                w = [Q(s) for s in det["weights_exact"]]
                rule = a5 * u
                corr = a5 * abs(ball(C8) * (mu0[k] - sum(ball(wi) for wi in w)))
                room = ALLOC - rule - corr
                nodes = []
                for x, wi in zip(xs, w):
                    dF = room / (a5 * abs(ball(wi))) * ball(x)**16
                    c = p7(ball(x)**2)
                    nodes.append(dict(x=float(x), allowed_abs_F_minus_P7=dF.str(5),
                                      F_lo=(c - dF).str(6), F_hi=(c + dF).str(6)))
                row[k] = dict(radius_in_alloc=(rule / ALLOC).str(5), room_in_alloc=(room / ALLOC).str(5),
                              nodes=nodes)
            block[name] = row
        # x = 1: intersect both ends, then subtract the schedule's density error
        lo = max(arb(block["x=1"][k]["nodes"][0]["F_lo"].split("+/-")[0].strip("[ ")) for k in mu)
        hi = min(arb(block["x=1"][k]["nodes"][0]["F_hi"].split("+/-")[0].strip("[ ")) for k in mu)
        centre_lo, centre_hi = lo + dens, hi - dens
        block["x=1_acceptable_centre"] = [centre_lo.str(5), centre_hi.str(5)]
        block["pilot_inside"] = bool(centre_lo < arb(pilot) < centre_hi)
        out[label] = block
        print(label, {n: {k: block[n][k]["radius_in_alloc"] for k in mu} for n in ("x=1", "x2", "x1,x2")},
              block["x=1_acceptable_centre"], block["pilot_inside"], flush=True)
    (HERE / "noparity_variant.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
