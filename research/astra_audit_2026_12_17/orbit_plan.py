"""Offline index checker for the proposed x=1 folds. No physics engine or job launch.

Run with Python 3.10+ and its standard library. Reads three saved design files,
writes JSON to stdout only. The sign map acts on weighted real two-loop entries.
The exact-inner symmetry and uniform quadrature hypotheses are external premises.
"""
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path


SOURCE = Path(__file__).resolve().parent.parent / "astra_audit_2026_12_16"
MODES = ("baseline", "inversion", "aligned", "realigned")
EVEN = tuple(key for key in product(range(3), range(2), range(2), range(2))
             if ((key[0] == 2) + key[1:].count(0)) % 2 == 0)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def geometry(y, mode):
    """Return indices into the original y, and whether to fold the y mirror.

    A nonidentity frame invalidates saved J1 components and requires a new A1.
    """
    require(mode in MODES, "Unknown fold")
    a, b, c = map(Fraction, y)
    require(min(a, b, c) > 0 and a + b + c == 1, "Invalid Dalitz point")
    if mode == "realigned" and a == b != c:
        return (2, 0, 1), True
    return (0, 1, 2), mode in ("aligned", "realigned") and b == c != a


def sectors(m, mirror):
    """Yield (azimuth, use signed partner) after inversion, keeping original m."""
    require(m > 0 and m % 2 == 0, "Inversion requires an even azimuth order")
    h = m // 2
    for a in range((h + 1) // 2 if mirror else h):
        yield a, mirror and a != h - 1 - a


def signed_partner(key):
    d, i, j, k = key
    return (d, i, k, j), (-1 if ((d == 1) + i + j + k) % 2 else 1)


def folded_terms(weighted_real, paired):
    """Combine already weighted real entries before integer quantization.

    Only for inversion, aligned and realigned. Pass the flag from sectors().
    Preserve the caller's exact or ball types. Never multiply by the weight twice.
    """
    result = {}
    for key in EVEN:
        value = weighted_real[key]
        if paired:
            other, sign = signed_partner(key)
            value = value + sign * weighted_real[other]
        result[key] = 8 * value
    return result


def check_routes():
    """Check all six ordered words, including the restricted triangle offsets."""
    def masks(word):
        return tuple(sum(1 << (leg - 1) for leg in word[o:]) for o in range(4))
    for word in permutations((1, 2, 3)):
        fwd, rev = masks(word), masks(word[::-1])
        for length in (1, 2, 3):
            slots = range(2 if length == 3 else 4)
            for o in slots:
                new = (4 - length - o) % 4
                require(new in slots, "Insertion leaves allowed offsets")
                for j in range(length):
                    require(fwd[(o + j) % 4] + rev[(new + length - 1 - j) % 4] == 7,
                            "Failure of mask complementation")
    require(len(EVEN) == 12, "Unexpected even basis")
    for key in EVEN:
        other, sign = signed_partner(key)
        require(other in EVEN and signed_partner(other) == (key, sign), "Bad involution")
        require(sign == (-1 if key[0] == 0 else 1), "Bad reflection sign")
    # With distinguishable entries, summing the two components is not doubling.
    basis = dict(zip(EVEN, range(1, 13)))
    single, pair = folded_terms(basis, False), folded_terms(basis, True)
    for d, i, j, k in EVEN:
        key = d, i, j, k
        require(single[key] == 8 * basis[key], "Fixed sector counted twice")
        require(pair[key] == 8 * (basis[key] + (-1 if d == 0 else 1) * basis[d, i, k, j]),
                "Bad mirror reconstruction")


def check_partition(m, mirror):
    """Check the partition and stabilizers without visiting any loop nodes."""
    covered = []
    count = 0
    for a, paired in sectors(m, mirror):
        count += 1
        covered.extend((a, a + m // 2))
        if paired:
            covered.extend((m - 1 - a, m // 2 - 1 - a))
    require(sorted(covered) == list(range(m)), "Azimuth missing or repeated")
    require(count == ((m + 3) // 4 if mirror else m // 2), "Wrong representative count")
    return count


def main():
    check_routes()
    for m, use_mirror in product(range(2, 66, 2), (False, True)):
        check_partition(m, use_mirror)
    saved = {name: (SOURCE / name).read_bytes()
             for name in ("schedule.json", "simplex.json", "timing.json")}
    design = json.loads(saved["schedule.json"])[0]
    simplex = json.loads(saved["simplex.json"])
    pts = simplex["studies"][0]
    timing = json.loads(saved["timing.json"])
    require(design["x"] == pts["x"] == "1" and timing["workers"] == 10, "Wrong study")
    require(tuple(map(tuple, simplex["labels"])) == EVEN, "Unexpected label order")
    require(len(pts["points"]) == 10 and len(design["panels"]) == 11, "Wrong shape")
    plans = {mode: [geometry(pt["y"], mode) for pt in pts["points"]] for mode in MODES}
    changes = [i for i, (order, _) in enumerate(plans["realigned"]) if order != (0, 1, 2)]
    require(changes == [0, 1], "Revisit proposed reorientation")
    totals = dict.fromkeys(MODES, 0)
    hours = dict.fromkeys(MODES, 0.0)
    panels = []
    for panel, mean in zip(design["panels"], timing["mean_worker_seconds"], strict=True):
        p, m, nr, lower = (panel[key] for key in ("p", "m", "nr", "lower"))
        require(p > 0 and p % 2 == 0 and nr > 0, "Polar pairing failed")
        records = [r for r in timing["records"] if r["panel"] == lower and r["bits"] == 144]
        require(sorted(r["index"] for r in records) == list(range(10)), "Timing sample mismatch")
        require(abs(sum(r["elapsed"] for r in records) / 10 - mean) < 1e-10, "Mean mismatch")
        base = nr * (p // 2) ** 2
        require(base * m == panel["orbits"], "Baseline mismatch")
        counts = {"baseline": 10 * base * m}
        for mode in MODES[1:]:
            counts[mode] = base * sum(check_partition(m, flag) for _, flag in plans[mode])
        for mode, n in counts.items():
            totals[mode] += n
            hours[mode] += n * mean / (3600 * timing["workers"])
        panels.append({"lower": lower, **counts})
    require(totals["baseline"] == design["total_orbits"], "Baseline total mismatch")
    require(tuple(totals.values()) == (1411720, 705860, 571452, 504248), "Review changed inputs")
    require(abs(hours["baseline"] - timing["stratified_hours_at_full_utilization"]) < 1e-8,
            "Revisit baseline extrapolation")
    return {"scope": "Structural checks only. No amplitude evaluation or runtime measurement.",
            "input_sha256": {k: sha256(v).hexdigest() for k, v in saved.items()},
            "panels": panels, "total_representatives": totals,
            "conditional_hours_at_unchanged_panel_cost": hours, "frames_to_rebuild": changes}


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
