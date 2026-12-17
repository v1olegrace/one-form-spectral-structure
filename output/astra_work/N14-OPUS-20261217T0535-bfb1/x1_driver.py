"""Driver for the certified evaluation of F(1) at x = 1 (Opus, N14, 17 December 2026).

Nothing runs at import.  Subcommands (pinned environment, repository root):
  plan      counts and projected chunk numbers per fold
  validate  small rule (nr=2, p=4, m=8 or 6) on Dalitz rows 2 (aligned) and 6 (scalene), all three
            folds through the production code path, then a comparison of the integer totals
  run       --fold {four,eight,aligned} [--workers 10] [--rows 0,...,9] [--small]   (production when not --small)
  assemble  --fold ... [--small] [--rows ...]
  j1check   all ten rows, medium outer rule (nr=6, p=8, m=12 or 10), minimal inner orders, aligned fold:
            the outer-rule one-loop amplitude against the stored one_loop.py values, tuple by tuple
            (frame, photon labels, polarization signs, measure and fold factor in one comparison).
            Its 1e-3 criterion failed as designed: the outer rule omits r < e^-3 and r > e^8, which
            carry up to 4e-3 of the one-loop amplitude at row 5 (j1_tail_check.py).
  j1tail    --fold ... [--rows ...]: the one-loop parts on unit panels below e^-3 and above e^8
            (lower = -12..-4, 8, 9; nr=4, p=8, m=8), so that assemble compares the stored one-loop
            values with rule + tails.  `run` (production) calls it after the main chunks.

Engine, read only: research/astra_audit_2026_12_15/P1validation/ball_engine.weighted with
finite_rule.analytic and P1inner/rounding.quantize.  Design, read only:
research/astra_audit_2026_12_16/schedule.json and simplex.json (x = 1, ten Bose-orbit rows).

Folds of the outer angular rule (original orders, angles and weights; fold applied to the exact-inner
integrand, see N14 REPORT and research/astra_audit_2026_12_17/REPORT.md):
  four     conj (psi) x plane (theta): all m azimuths, 4 Re f          (schedule.py, 1,411,720 terms)
  eight    plus the antipode P -> -P: azimuths a < m/2, 8 Re f            (705,860 terms)
  aligned  plus the signed mirror on rows with y1 = y2 != y0: ceil(m/4) sectors,
           8 Re(f_l + s_l f_sigma(l)) on distinct pairs, 8 Re f_l on the fixed sector (571,452 terms)
Each folded, weighted real component is quantized once (|2^52 v - k| <= 1, else the term is recomputed
at 224 and then 320 bits).  Integer sums are exact.  Chunks are appended to a JSONL log, so a stopped
run resumes where it ended.  Workers run at below-normal priority on Windows.
"""
import argparse
import hashlib
import json
import sys
import time
from fractions import Fraction as Q
from multiprocessing import get_context
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ASTRA16 = ROOT / "research/astra_audit_2026_12_16"
VALID = ROOT / "research/astra_audit_2026_12_15/P1validation"
UNIT = 2 ** 52
BITS = (144, 224, 320)
FOLDS = ("four", "eight", "aligned")
SMALL_ROWS = (2, 6)
TAIL_LOWERS = tuple(range(-12, -3)) + (8, 9)
J1_TOLERANCE = 1e-5  # relative, stored against rule + tails; fixed before any production row beyond 5 and 9


def even_keys():
    from itertools import product
    return tuple(k for k in product(range(3), range(2), range(2), range(2))
                 if ((k[0] == 2) + k[1:].count(0)) % 2 == 0)


EVEN = even_keys()


def signed_partner(key):
    d, b1, b2, b3 = key
    return (d, b1, b3, b2), (-1 if ((d == 1) + b1 + b2 + b3) % 2 else 1)


def load_design(small, medium=False):
    sched = json.loads((ASTRA16 / "schedule.json").read_bytes())[0]
    simplex = json.loads((ASTRA16 / "simplex.json").read_bytes())
    assert sched["x"] == simplex["studies"][0]["x"] == "1"
    assert tuple(map(tuple, simplex["labels"])) == EVEN
    panels = [dict(lower=p["lower"], nr=p["nr"], p=p["p"], m=p["m"], nv=p["nv"], nt=p["nt"]) for p in sched["panels"]]
    if small:
        panels = [dict(q, nr=2, p=4, m=8 if q["lower"] % 2 == 0 else 6) for q in panels]
    if medium:
        panels = [dict(q, nr=6, p=8, m=12 if q["lower"] % 2 == 0 else 10, nv=2, nt=2) for q in panels]
    return sched, simplex, panels


def mirrored(y):
    a, b, c = (Q(v) for v in y)
    return b == c != a


def sectors(m, fold, mirror):
    assert m % 2 == 0
    if fold == "four":
        return [(a, False) for a in range(m)]
    h = m // 2
    if fold == "aligned" and mirror:
        return [(a, a != h - 1 - a) for a in range((h + 1) // 2)]
    return [(a, False) for a in range(h)]


def chunks(fold, small, rows, medium=False):
    _, simplex, panels = load_design(small, medium)
    pts = simplex["studies"][0]["points"]
    out = []
    for o in rows:
        mirror = mirrored(pts[o]["y"])
        for q in panels:
            for ir in range(q["nr"]):
                for ip in range(q["p"] // 2):
                    out.append((f"{o}:{q['lower']}:{ir}:{ip}", o, pts[o]["y"], q, ir, ip, fold, mirror))
    return out


def expected_terms(fold, small, rows, medium=False):
    _, simplex, panels = load_design(small, medium)
    pts = simplex["studies"][0]["points"]
    return {o: sum(q["nr"] * (q["p"] // 2) ** 2 * len(sectors(q["m"], fold, mirrored(pts[o]["y"]))) for q in panels)
            for o in rows}


def init_worker():
    if str(VALID) not in sys.path:
        sys.path.insert(0, str(VALID))
    try:
        import ctypes
        k = ctypes.windll.kernel32
        k.SetPriorityClass(k.GetCurrentProcess(), 0x4000)  # BELOW_NORMAL_PRIORITY_CLASS
    except Exception:
        pass


def geometry(y, q, ir, ip, it, ia):
    """Outer node and weight exactly as in research/astra_audit_2026_12_16/timing.py."""
    from flint import arb, acb
    y = [arb(Q(v).numerator) / Q(v).denominator for v in y]
    e, f = (1 - y[0]) / 2, (1 - y[1]) / 2
    c = 1 - y[2] / (2 * e * f)
    k = [[e, e, arb(0), arb(0)], [f, f * c, f * (1 - c ** 2).sqrt(), arb(0)]]
    k.append([int(j == 0) - k[0][j] - k[1][j] for j in range(4)])
    K = [[arb(int(j == 0)) / 2 - sum(v[j] for h, v in enumerate(k) if mask & (1 << h))
          for j in range(4)] for mask in range(8)]
    lo, nr, p, m = q["lower"], q["nr"], q["p"], q["m"]
    u, wu = arb.legendre_p_root(nr, ir, weight=True)
    r = (lo + (1 + u) / 2).exp()
    psi = arb.pi() * (ip + 1) / (p + 1)
    phi = arb.pi() * (2 * ia + 1) / m
    ct, wt = arb.legendre_p_root(p, it, weight=True)
    st = (1 - ct * ct).sqrt()
    P = [acb(0, r * psi.cos()), r * psi.sin() * st * phi.cos(), r * psi.sin() * st * phi.sin(), r * psi.sin() * ct]
    w = r ** 4 * wu * psi.sin() ** 2 * wt / ((p + 1) * m)
    return P, K, w


def term(y, q, ir, ip, it, a, paired, factor):
    from flint import arb, ctx
    from finite_rule import analytic
    from ball_engine import weighted, quantize
    for bits in BITS:
        ctx.prec = bits
        try:
            P, K, w = geometry(y, q, ir, ip, it, a)
            values = weighted(P, K, w, arb(1), q["nv"], q["nt"], moment_rule=analytic)
            ints, ones = {}, {}
            for key in EVEN:
                v, u = values[key][1], values[key][0]
                if paired:
                    partner, sign = signed_partner(key)
                    v = v + sign * values[partner][1]
                    u = u + sign * values[partner][0]
                ints[key] = quantize(factor * v.real)
                ones[key] = quantize(factor * u.real)
            return ints, ones, bits
        except ArithmeticError:
            if bits == BITS[-1]:
                raise
    raise AssertionError("unreachable")


def run_chunk(job):
    cid, o, y, q, ir, ip, fold, mirror = job
    from ball_engine import EVEN as engine_even
    assert tuple(engine_even) == EVEN
    start = time.perf_counter()
    factor = 4 if fold == "four" else 8
    sums = {key: 0 for key in EVEN}
    sums1 = {key: 0 for key in EVEN}
    count, top = 0, BITS[0]
    for it in range(q["p"] // 2):
        for a, paired in sectors(q["m"], fold, mirror):
            ints, ones, bits = term(y, q, ir, ip, it, a, paired, factor)
            for key in EVEN:
                sums[key] += ints[key]
                sums1[key] += ones[key]
            count += 1
            top = max(top, bits)
    return dict(chunk=cid, row=o, lower=q["lower"], count=count, bits=top,
                seconds=round(time.perf_counter() - start, 3), sums={str(k): v for k, v in sums.items()},
                sums1={str(k): v for k, v in sums1.items()})


def log_path(fold, small, medium=False):
    return HERE / ("runs_j1" if medium else "runs_small" if small else "runs") / f"chunks_{fold}.jsonl"


def run(fold, workers, small, rows, medium=False):
    log = log_path(fold, small, medium)
    log.parent.mkdir(exist_ok=True)
    done = set()
    if log.exists():
        done = {json.loads(line)["chunk"] for line in log.read_text().splitlines() if line.strip()}
    jobs = [j for j in chunks(fold, small, rows, medium) if j[0] not in done]
    meta = dict(fold=fold, small=small, medium=medium, rows=list(rows), workers=workers, pending_chunks=len(jobs),
                started_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                inputs={n: hashlib.sha256((ASTRA16 / n).read_bytes()).hexdigest() for n in ("schedule.json", "simplex.json")})
    (log.parent / f"meta_{fold}.json").write_text(json.dumps(meta, indent=1))
    if not jobs:
        return
    with get_context("spawn").Pool(workers, initializer=init_worker) as pool, log.open("a") as fh:
        for i, r in enumerate(pool.imap_unordered(run_chunk, jobs, chunksize=1), 1):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            if i % 50 == 0 or i == len(jobs):
                print(f"{fold}: {i}/{len(jobs)} chunks", flush=True)


def tail_sums(fold, workers, rows, compute=True):
    """One-loop totals on the panels outside the outer rule (TAIL_LOWERS), log runs_j1tail/.

    Swaps this module's design and log path for the duration of the call; the workers receive
    complete jobs and do not read either.  Returns None if the log is incomplete and compute is False.
    """
    g = globals()
    saved = g["load_design"], g["log_path"]

    def design(small, medium=False):
        sched, simplex, _ = saved[0](False)
        return sched, simplex, [dict(lower=lo, nr=4, p=8, m=8, nv=2, nt=2) for lo in TAIL_LOWERS]

    g["load_design"] = design
    g["log_path"] = lambda f, small, medium=False: HERE / "runs_j1tail" / f"chunks_{f}.jsonl"
    try:
        if compute:
            run(fold, workers, False, rows)
        elif not g["log_path"](fold, False).exists():
            return None
        try:
            return totals(fold, False, rows, one_loop=True)[0]
        except AssertionError:
            if compute:
                raise
            return None
    finally:
        g["load_design"], g["log_path"] = saved


def totals(fold, small, rows, medium=False, one_loop=False):
    """Exact integer totals per row and key, after checking that every chunk occurs exactly once."""
    lines = [json.loads(s) for s in log_path(fold, small, medium).read_text().splitlines() if s.strip()]
    ids = [r["chunk"] for r in lines]
    want = [j[0] for j in chunks(fold, small, rows, medium)]
    assert len(ids) == len(set(ids)), "duplicate chunk"
    assert set(want) <= set(ids), f"missing chunks: {len(set(want) - set(ids))}"
    sums = {o: {key: 0 for key in EVEN} for o in rows}
    counts = {o: 0 for o in rows}
    bits = 0
    field = "sums1" if one_loop else "sums"
    for r in lines:
        if r["chunk"] in want:
            for key in EVEN:
                sums[r["row"]][key] += r[field][str(key)]
            counts[r["row"]] += r["count"]
            bits = max(bits, r["bits"])
    assert counts == expected_terms(fold, small, rows, medium), "term count mismatch"
    return sums, counts, bits


def compare_one_loop(sums1, rows, simplex, tails=None):
    """Outer-rule one-loop totals (plus the tails, if given) against the stored one_loop.py values."""
    from flint import arb
    pts = simplex["studies"][0]["points"]
    out = {}
    for o in rows:
        stored = [arb(v) for v in pts[o]["one_loop"]]
        scale = max(float(abs(s).upper()) for s in stored)
        worst, flips = 0.0, 0
        for s, key in zip(stored, EVEN):
            quad = arb(sums1[o][key] + (tails[o][key] if tails else 0)) / UNIT
            worst = max(worst, float(abs(quad - s).upper()) / scale)
            if float(abs(s).lower()) > 1e-3 * scale and (quad * s) < 0:
                flips += 1
        out[str(o)] = dict(max_relative_difference=worst, sign_flips=flips)
    return out


def assemble(fold, small, rows):
    from flint import arb, ctx
    ctx.prec = 256
    sched, simplex, panels = load_design(small)
    sums, counts, bits = totals(fold, small, rows)
    pts = simplex["studies"][0]["points"]
    lines = log_path(fold, small).read_text().splitlines()
    j1 = tails = None
    if lines and "sums1" in json.loads(lines[0]):
        if not small:
            tails = tail_sums(fold, 0, rows, compute=False)
        j1 = compare_one_loop(totals(fold, small, rows, one_loop=True)[0], rows, simplex, tails)
    out = dict(fold=fold, small=small, rows=list(rows), terms=counts, max_bits=bits, one_loop_check=j1,
               one_loop_tails_included=tails is not None,
               J2={str(o): {str(k): str(v) for k, v in sums[o].items()} for o in rows})
    if small or sorted(rows) != list(range(10)):
        return out
    F = arb(0)
    for o in rows:
        J1 = [arb(v) for v in pts[o]["one_loop"]]
        F += arb(pts[o]["weight"]) * sum(j1 * arb(sums[o][k]) for j1, k in zip(J1, EVEN)) / (2304 * arb(UNIT))
    row = simplex["studies"][0]
    low, high = arb(sched["low"]), arb(sched["high"])
    e2 = low + high + sum(arb(p["error"]) for p in sched["panels"]) + arb(max(counts.values())) / UNIT
    density = (arb(row["A1"]) * e2 + arb(row["box_error"]) + arb(row["degree14_rounding"]) + arb(row["high_degree"])
               + arb(120) / UNIT)
    lo, hi = F - density, F + density
    consistent = (j1 is not None and tails is not None
                  and all(r["sign_flips"] == 0 and r["max_relative_difference"] < J1_TOLERANCE for r in j1.values()))
    out.update(F=F.str(15), e2=e2.str(10), density_error=density.str(10), enclosure=[lo.lower().str(12), hi.upper().str(12)],
               one_loop_consistent=consistent,
               inside_gates=bool(consistent and arb("-0.00015") < lo and hi < arb("0.00020")))
    return out


def validate(workers):
    for fold in FOLDS:
        run(fold, workers, True, SMALL_ROWS)
    t = {fold: totals(fold, True, SMALL_ROWS) for fold in FOLDS}
    report = {}
    for o in SMALL_ROWS:
        base, nb = t["four"][0][o], t["four"][1][o]
        scale = max(abs(v) for v in base.values())
        row = dict(scale_units=scale, terms={f: t[f][1][o] for f in FOLDS})
        for f in ("eight", "aligned"):
            diff = max(abs(t[f][0][o][k] - base[k]) for k in EVEN)
            row[f] = dict(max_abs_diff_units=diff, allowed_units=nb + t[f][1][o], relative=diff / scale)
        report[str(o)] = row
    ok = all(r[f]["max_abs_diff_units"] <= r[f]["allowed_units"] for r in report.values() for f in ("eight", "aligned"))
    out = dict(scope="Small rule (nr=2, p=4, m=8/6) through the production code path; not a physical value.",
               rows={"2": "aligned isosceles y1 = y2", "6": "scalene"}, comparison=report, passes=ok,
               max_bits={f: t[f][2] for f in FOLDS})
    (HERE / "driver_validation.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


def j1check(workers):
    rows = tuple(range(10))
    run("aligned", workers, False, rows, medium=True)
    _, simplex, _ = load_design(False)
    sums1, counts, bits = totals("aligned", False, rows, medium=True, one_loop=True)
    cmp = compare_one_loop(sums1, rows, simplex)
    out = dict(scope="Medium outer rule (nr=6, p=8, m=12/10), inner orders 2 (the one-loop part does not use them), "
                     "aligned fold, all ten rows: outer-rule J1 against the stored one_loop.py values.",
               terms=counts, max_bits=bits, comparison=cmp,
               passes=all(r["sign_flips"] == 0 and r["max_relative_difference"] < 1e-3 for r in cmp.values()))
    (HERE / "j1_check.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


def plan():
    out = {}
    for fold in FOLDS:
        terms = expected_terms(fold, False, range(10))
        out[fold] = dict(terms=sum(terms.values()), chunks=len(chunks(fold, False, range(10))),
                         max_terms_per_row=max(terms.values()))
    print(json.dumps(out, indent=1))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("command", choices=("plan", "validate", "run", "assemble", "j1check", "j1tail"))
    ap.add_argument("--fold", choices=FOLDS, default="aligned")
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--rows", default=",".join(map(str, range(10))))
    ap.add_argument("--small", action="store_true")
    a = ap.parse_args()
    rows = tuple(int(v) for v in a.rows.split(","))
    if a.command == "plan":
        plan()
    elif a.command == "validate":
        validate(a.workers)
    elif a.command == "run":
        run(a.fold, a.workers, a.small, rows)
        if not a.small:
            tail_sums(a.fold, a.workers, rows)
    elif a.command == "j1check":
        j1check(a.workers)
    elif a.command == "j1tail":
        tail_sums(a.fold, a.workers, rows)
    else:
        print(json.dumps(assemble(a.fold, a.small, rows), indent=1))


if __name__ == "__main__":
    main()
