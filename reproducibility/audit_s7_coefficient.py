"""E4: the a^5 s^7 coefficient of the three-photon spectral density.

With a = alpha/pi and J_n^(L) the amputated L-loop amplitude of degree n in
the external momenta (couplings stripped, the project's J sign),

    C7_1PI = 2<J4^(1),J10^(2)> + 2<J6^(1),J8^(2)> + 2<J8^(1),J6^(2)> + 2<J10^(1),J4^(2)>,
    C7_dressed = C7_1PI - 2 (c2/15 + c1/140 + c0/945),

where <A,B> integrates sum_pol Re(A* B)/4608 over the Dalitz triangle.

Method, in four stages:
1. One-loop amplitudes J4..J10 at twelve rational Dalitz points for the 24
   physical polarizations (exact reduction). The Dalitz integrand of s^7 is
   a symmetric polynomial of degree seven: eight points fit it, four check it.
   Controls: c0, c1, 2<J4,J8>, the two Euler-Heisenberg interferences of
   editions 01-03, and c2, c3 against the stored series.
2. For each two-loop piece 2<Ja^(1),Jb^(2)>, the target row over the
   degree-b graph columns (qed_graph_columns). A rank selection modulo a prime
   picks on-shell rows (integrator values stored in e4_linear_polarizations)
   and the fewest virtual fixtures whose span contains the target; the weights
   are solved over Q and verified on every column.
3. Exact one- and two-loop integrations of the selected virtual fixtures,
   and the four Ward substitutions at degree ten.
4. Assembly. Controls: the same weights on one-loop values reproduce the
   direct one-loop interferences of stage 1; the degree-eight projection
   reproduces 2<J4^(1),J8^(2)> of edition 03; no poles; Ward gives zero.
   C7 is pinned, and C7/C6 must fall in the range registered before stage 3.
5. Budget: the shift of d from the 1PI s^7 term at u0 and at the window
   ends, and the outward rounding of the edition-03 intervals. The Cauchy
   multiplier with the remainder from s^8 is in audit_threshold_remainder.py.

Usage, from the project root:
    python reproducibility/audit_s7_coefficient.py              # stored two-loop data
    python reproducibility/audit_s7_coefficient.py --recompute  # all stages, ~3.5 min on 6 workers
"""
import argparse
import contextlib
import io
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import reduce
from math import factorial, lcm
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from audit_exact_virtual_projection import invariant_parts, polarization_batch  # noqa: E402
from audit_dalitz_and_charge import ALPHA_DENOMINATOR, ROOT  # noqa: E402
from audit_order8_projector import EXTRA_CONFIGS  # noqa: E402
from integrate_two_loop_virtual import Reduction, calculate  # noqa: E402
from qed_graph_columns import ncols, weighted_columns  # noqa: E402
from run_linear_polarizations import NORMAL, POINTS, in_plane  # noqa: E402
from three_photon_amplitude import SERIES  # noqa: E402
from three_photon_window import CONFIGS, _three_body  # noqa: E402

DATA = HERE.parent / "output" / "data"
ONE_LOOP_FILE = DATA / "e4_s7_one_loop.json"
SELECTION_FILE = DATA / "e4_s7_selection.json"
FIXTURE_FILE = DATA / "e4_s7_fixtures.jsonl"
LINEAR_FILE = DATA / "e4_linear_polarizations.jsonl"

PRIME = 2**61 - 1
DEGREES = (4, 6, 8, 10)
EH2 = (F(40, 9), F(1315, 252))
NEW_CONFIGS = (
    (10, (F(3, 5), F(4, 5), 0), 17, (F(15, 17), F(-8, 17), 0), 21, (-1, 0, 0)),
    (13, (F(5, 13), F(12, 13), 0), 20, (F(4, 5), F(-3, 5), 0), 21, (-1, 0, 0)),
    (5, (F(4, 5), F(3, 5), 0), 5, (F(4, 5), F(-3, 5), 0), 8, (-1, 0, 0)),
)
ALL_CONFIGS = (*CONFIGS, *EXTRA_CONFIGS, *NEW_CONFIGS)
PAIRS = ((8, 6), (6, 8), (4, 8), (4, 10))
WARD_LABEL = "interior-345-3"

C0, C1 = F(17, 11664000), F(67, 97977600)
KNOWN = {
    "<J4,J4>": C0,
    "2<J4,J6>": C1,
    "2<J4,J8>": F(131, 914457600),
    "2<J6,J4^(2)>": F(85453, 16884)*C1,
    "2<J8,J4^(2)>": F(71369, 98761420800),
}
REGRESSION_4_8 = F(1867001, 1646023680000)  # 2<J4^(1),J8^(2)>, edition 03
C6_1PI = F(14416757, 4938071040000)
# The result of 8 December 2026, the same with PYTHONHASHSEED 17 and 93.
C7_1PI = F(871632407627, 958183304601600000)
C7_DRESSED = F(830722344587, 958183304601600000)
PREDICTED_RATIO = (0.20, 0.45)  # C7_1PI/C6_1PI, registered before the degree-ten runs


def momenta(fixture):
    q, photons, y = _three_body(*fixture)
    p = [q, *[[-v for v in k] for k in photons]]
    assert all(F(v).denominator == 1 for row in p for v in row)
    return [[int(v) for v in row] for row in p], [F(v) for v in y]


VIRTUAL_KINEMATICS = (
    ("boundary-112", ((4, 0, 0, 0), (-1, -1, 0, 0), (-1, -1, 0, 0), (-2, 2, 0, 0))),
    ("interior-345", ((12, 0, 0, 0), (-3, -3, 0, 0), (-4, 0, -4, 0), (-5, 3, 4, 0))),
    *((f"dalitz-{i}", tuple(map(tuple, momenta(ALL_CONFIGS[i])[0]))) for i in (1, 11, 3, 4)),
)


# ---------------------------------------------------------------- stage 1

def one_config(index):
    p, y = momenta(ALL_CONFIGS[index])
    pols, norms = polarization_batch(np.array(p, dtype=np.int64))
    out = {"index": index, "p": p, "y": [str(v) for v in y], "norms": [int(n) for n in norms],
           "pols": [[[int(x) for x in v] for v in row] for row in pols], "J": {}, "EH": []}
    for n in DEGREES:
        red = Reduction((-1, 1, 1, 1), n)
        out["J"][str(n)] = [
            str(F(-red.integrate_one_loop(tuple(map(tuple, p)),
                                          tuple(tuple(int(x) for x in v) for v in e)).get(1, 0),
                  p[0][0]**n))
            for e in pols]
    for e in pols:
        jx, jy = invariant_parts(np.array(p, dtype=np.int64), np.array(e, dtype=np.int64))
        out["EH"].append([str(F(jx)/p[0][0]**4), str(F(jy)/p[0][0]**4)])
    return out


def symmetric_basis(a, b, c):
    e2, e3 = a*b+b*c+c*a, a*b*c
    return [1, e2, e3, e2**2, e2*e3, e2**3, e3**2, e2**2*e3]


def dalitz_moments():
    a, b = sp.symbols("a b")
    result = []
    for term in symmetric_basis(a, b, 1-a-b):
        poly = sp.Poly(sp.expand(term), a, b)
        result.append(sum(w*sp.Rational(factorial(i)*factorial(j), factorial(i+j+2))
                          for (i, j), w in poly.terms()))
    return result


def fit_maps(data, nfit=8):
    """u with integral = sum_c u_c V_c; hold-out maps with V_k = sum_c h_kc V_c."""
    x = sp.Matrix([symmetric_basis(*[sp.Rational(v) for v in d["y"]]) for d in data])
    inv = x[:nfit, :].inv()
    u = [F(str(v)) for v in (sp.Matrix([dalitz_moments()])*inv)]
    holds = [[F(str(v)) for v in (x[k, :]*inv)] for k in range(nfit, len(data))]
    return u, holds


def interference(data, left, right, factor, maps):
    u, holds = maps
    values = [sum(left(d, h)*right(d, h)/n for h, n in enumerate(d["norms"]))*factor/4608
              for d in data]
    for k, h in enumerate(holds):
        assert sum(hc*v for hc, v in zip(h, values)) == values[len(u)+k], "Dalitz hold-out"
    return sum(uc*v for uc, v in zip(u, values))


def one_loop_stage(data):
    maps = fit_maps(data)
    J = lambda n: (lambda d, h: F(d["J"][str(n)][h]))
    EH = lambda d, h: EH2[0]*F(d["EH"][h][0]) + EH2[1]*F(d["EH"][h][1])
    for d in data:
        for h in range(len(d["norms"])):
            assert J(4)(d, h) == F(d["EH"][h][0]) + F(d["EH"][h][1]), "J4 = J4X + J4Y"
    r = {}
    for name, left, right, factor in (
            ("<J4,J4>", J(4), J(4), 1), ("2<J4,J6>", J(4), J(6), 2), ("2<J4,J8>", J(4), J(8), 2),
            ("2<J6,J4^(2)>", J(6), EH, 2), ("2<J8,J4^(2)>", J(8), EH, 2), ("<J6,J6>", J(6), J(6), 1),
            ("2<J4,J10>", J(4), J(10), 2), ("2<J6,J8>", J(6), J(8), 2),
            ("2<J10,J4^(2)>", J(10), EH, 2)):
        r[name] = interference(data, left, right, factor, maps)
        tag = "" if name not in KNOWN else ("control ok" if r[name] == KNOWN[name] else "CONTROL FAILS")
        print(f"{name:15s} {r[name]}  {tag}", flush=True)
        assert name not in KNOWN or r[name] == KNOWN[name]
    r["c2"] = r["2<J4,J8>"] + r["<J6,J6>"]
    r["c3"] = r["2<J4,J10>"] + r["2<J6,J8>"]
    for name, k in (("c2", 2), ("c3", 3)):
        rel = abs(float(r[name])/SERIES[k]-1)
        print(f"{name} {r[name]}  stored series relative difference {rel:.1e}", flush=True)
        assert rel < 5e-15
    r["reducible"] = -2*(r["c2"]/15 + C1/140 + C0/945)
    print("reducible s^7", r["reducible"], flush=True)
    return r


# ---------------------------------------------------------------- stage 2

def target_row(data, a, b, maps=None):
    u, holds = fit_maps(data) if maps is None else maps
    per = []
    for d in data:
        w = [F(d["J"][str(a)][h])/n for h, n in enumerate(d["norms"])]
        den = reduce(lcm, (x.denominator for x in w), 1)
        cols = weighted_columns(d["p"], d["pols"], [int(x*den) for x in w], b)
        per.append((cols, den*d["p"][0][0]**b*2304))
    nfit = len(u)
    col = lambda c, j: F(int(per[c][0][j]), per[c][1])
    for k, h in enumerate(holds):
        assert all(sum(col(c, j)*h[c] for c in range(nfit)) == col(nfit+k, j)
                   for j in range(ncols(b))), "Dalitz hold-out on a graph column"
    return [sum(col(c, j)*u[c] for c in range(nfit)) for j in range(ncols(b))]


def onshell_candidates(b):
    out = []
    for line in open(LINEAR_FILE, encoding="utf-8"):
        r = json.loads(line)
        if r["degree"] != b:
            continue
        mom = POINTS[r["point"]][0]
        pols, scale = [], 1
        for leg, kind in zip(mom, r["config"]):
            if kind == "N":
                pols.append(NORMAL)
            else:
                v, norm = in_plane(leg)
                pols.append(v)
                scale *= norm
        cols = weighted_columns(mom, [pols], [1], b)
        out.append({"kind": "onshell", "label": f'{r["point"]}-{r["config"]}', "p": [list(v) for v in mom],
                    "e": [list(v) for v in pols], "row": [F(int(x), scale) for x in cols],
                    "one": r["one_loop"], "two": r["two_loop"]})
    return out


def virtual_candidates(b):
    out = []
    for name, mom in VIRTUAL_KINEMATICS:
        pols, _ = polarization_batch(np.array(mom, dtype=np.int64))
        for h, e in enumerate(pols):
            e = [[int(x) for x in v] for v in e]
            cols = weighted_columns(mom, [e], [1], b)
            out.append({"kind": "virtual", "label": f"{name}-{h}", "p": [list(v) for v in mom], "e": e,
                        "row": [F(int(x), mom[0][0]**b) for x in cols]})
    return out


def modrow(row):
    return [x.numerator % PRIME * pow(x.denominator, -1, PRIME) % PRIME for x in row]


def rank(rows):
    import flint
    if not rows:
        return 0
    return flint.nmod_mat(len(rows), len(rows[0]), [v for r in rows for v in r], PRIME).rank()


def select(target, onshell, virtual):
    t = modrow(target)
    chosen, base = [], []
    for c in onshell:
        m = modrow(c["row"])
        if rank(base+[m]) > len(base):
            base.append(m)
            chosen.append(c)
    n_on = len(chosen)
    if rank(base+[t]) > len(base):
        for c in virtual:
            m = modrow(c["row"])
            if rank(base+[m]) > len(base):
                base.append(m)
                chosen.append(c)
                if rank(base+[t]) == len(base):
                    break
        else:
            raise RuntimeError("target not reached")
        i = len(chosen)-1
        while i >= n_on:
            trial = base[:i]+base[i+1:]
            if rank(trial+[t]) == len(trial):
                del base[i], chosen[i]
            i -= 1
    return chosen


def exact_weights(target, chosen):
    import flint
    rows = [c["row"] for c in chosen]
    k = len(rows)
    rref, rk = flint.nmod_mat(k, len(target), [v for r in rows for v in modrow(r)], PRIME).rref()
    assert rk == k
    pivots, col = [], 0
    for i in range(k):
        while int(rref[i, col]) == 0:
            col += 1
        pivots.append(col)
        col += 1
    a = flint.fmpq_mat(k, k, [flint.fmpq(r[j].numerator, r[j].denominator) for r in rows for j in pivots])
    rhs = flint.fmpq_mat(k, 1, [flint.fmpq(target[j].numerator, target[j].denominator) for j in pivots])
    sol = a.transpose().solve(rhs)
    w = [F(int(sol[i, 0].p), int(sol[i, 0].q)) for i in range(k)]
    for j in range(len(target)):
        assert sum(wi*r[j] for wi, r in zip(w, rows)) == target[j], f"weights fail on column {j}"
    return w


def selection_stage(data):
    selection, cache = {}, {}
    for a, b in PAIRS:
        target = target_row(data, a, b)
        if b not in cache:
            cache[b] = (onshell_candidates(b), virtual_candidates(b))
        chosen = select(target, *cache[b])
        w = exact_weights(target, chosen)
        selection[f"{a},{b}"] = [{k: c[k] for k in ("kind", "label", "p", "e", "one", "two") if k in c}
                                 | {"weight": str(wi)} for c, wi in zip(chosen, w)]
        n_on = sum(c["kind"] == "onshell" for c in chosen)
        print(f"projector ({a},{b}): {ncols(b)} columns, {n_on} on-shell and {len(chosen)-n_on} virtual"
              " fixtures; weights exact on every column", flush=True)
    return selection


# ---------------------------------------------------------------- stage 3

def fixture_job(label, degree, p, e, ward_leg=None):
    if ward_leg is not None:
        e = [p[i] if i == ward_leg else v for i, v in enumerate(e)]
    t0 = time.perf_counter()
    with contextlib.redirect_stdout(io.StringIO()):
        one, jet = calculate(tuple(map(tuple, p)), tuple(map(tuple, e)), (-1, 1, 1, 1), degree)
    scale = p[0][0]**degree
    return {"label": label, "degree": degree, "ward_leg": ward_leg,
            "one": str(F(one, scale)), "two": str(F(jet.get(2, 0), 4*scale)),
            "poles": {k: str(v) for k, v in jet.items() if k < 2 and v},
            "seconds": round(time.perf_counter()-t0, 1), "hashseed": os.environ.get("PYTHONHASHSEED")}


def fixture_stage(selection, workers, out):
    jobs = {}
    for pair, fixtures in selection.items():
        b = int(pair.split(",")[1])
        for fx in fixtures:
            if fx["kind"] == "virtual":
                jobs[(fx["label"], b, None)] = (fx["p"], fx["e"])
    p, e = jobs[(WARD_LABEL, 10, None)]
    for leg in range(4):
        jobs[(WARD_LABEL, 10, leg)] = (p, e)
    results = []
    with ProcessPoolExecutor(workers) as pool:
        futures = [pool.submit(fixture_job, k[0], k[1], *jobs[k], k[2]) for k in sorted(jobs, key=lambda k: -k[1])]
        for fut in as_completed(futures):
            results.append(fut.result())
            print("fixture", results[-1]["label"], "degree", results[-1]["degree"],
                  "ward", results[-1]["ward_leg"], results[-1]["seconds"], "s", flush=True)
    with open(out, "w", encoding="utf-8") as fh:
        for r in sorted(results, key=lambda r: (r["degree"], r["label"], r["ward_leg"] is not None,
                                                r["ward_leg"] or 0)):
            fh.write(json.dumps(r)+"\n")
    return results


# ---------------------------------------------------------------- stage 4

def assemble(selection, results, one_loop):
    assert not any(r["poles"] for r in results), "poles left after renormalization"
    for r in results:
        if r["ward_leg"] is not None:
            assert F(r["one"]) == 0 and F(r["two"]) == 0, f"Ward leg {r['ward_leg']}"
    print("Ward substitutions at degree 10, legs 0-3: zero at one and two loops; no poles in",
          len(results), "integrations", flush=True)
    values = {(r["label"], r["degree"]): r for r in results if r["ward_leg"] is None}
    direct = {"8,6": one_loop["2<J6,J8>"], "6,8": one_loop["2<J6,J8>"],
              "4,8": one_loop["2<J4,J8>"], "4,10": one_loop["2<J4,J10>"]}
    parts = {}
    for pair, fixtures in selection.items():
        b = int(pair.split(",")[1])
        one = two = F(0)
        for fx in fixtures:
            src = fx if fx["kind"] == "onshell" else values[(fx["label"], b)]
            one += F(fx["weight"])*F(src["one"])
            two += F(fx["weight"])*F(src["two"])
        assert one == direct[pair], f"one-loop control of projector {pair}"
        parts[pair] = two
        a = pair.split(",")[0]
        print(f"2<J{a}^(1),J{b}^(2)> = {two}  (one-loop control ok)", flush=True)
    assert parts["4,8"] == REGRESSION_4_8, "degree-eight regression against edition 03"
    print("2<J4^(1),J8^(2)> reproduces edition 03", flush=True)
    c7 = parts["4,10"] + parts["6,8"] + parts["8,6"] + one_loop["2<J10,J4^(2)>"]
    return c7, c7 + one_loop["reducible"], parts


# ---------------------------------------------------------------- stage 5

# Budget intervals of edition 03 (s^6 included) and their outward rounding
# after the 1PI s^7 term, at u0 -/+ 0.01 (units of 1/m).
EDITION03_BUDGET = {"-.01": ("3.832e-26", "4.012e-26"), ".01": ("-8.673e-26", "-8.500e-26")}
S7_BUDGET = {"-.01": ("3.813e-26", "3.994e-26"), ".01": ("-8.692e-26", "-8.518e-26")}


def radiative_shift(coefficient, n, u):
    """Change of d(u) from a^5*coefficient*s^n below the photon threshold s = 4.

    Same weight as audit_dalitz_and_charge.photon_s5_radiative_sensitivity,
    which is the case n = 5.
    """
    alpha = 1/mp.mpf(ALPHA_DENOMINATOR)
    weight = 2*(alpha/mp.pi)**5*mp.mpf(coefficient.numerator)/coefficient.denominator
    return weight*(mp.gammainc(2*n+3, 0, 2*u)/u**(2*n+3) - 2*mp.gammainc(2*n+2, 0, 2*u)/u**(2*n+2))


def budget_stage(c7):
    with mp.workdps(35):
        u0 = mp.mpf(ROOT)
        six, seven = radiative_shift(C6_1PI, 6, u0), radiative_shift(c7, 7, u0)
        assert abs(six/mp.mpf("-1.2791537e-27") - 1) < 1e-7, "s^6 shift of edition 03"
        print("u0", ROOT, "shift of d from s^6", mp.nstr(six, 8), "from s^7", mp.nstr(seven, 8),
              "ratio", mp.nstr(seven/six, 5), flush=True)
        assert 0.142 < seven/six < 0.143
        for delta, (lower, upper) in EDITION03_BUDGET.items():
            u = u0 + mp.mpf(delta)
            shift = radiative_shift(c7, 7, u)
            new = mp.mpf(lower) + shift, mp.mpf(upper) + shift
            rounded = tuple(map(mp.mpf, S7_BUDGET[delta]))
            assert rounded[0] <= new[0] and new[1] <= rounded[1], "outward rounding"
            print("u", mp.nstr(u, 13), "shift", mp.nstr(shift, 8), "interval",
                  mp.nstr(new[0], 8), mp.nstr(new[1], 8), "rounded outwards", *S7_BUDGET[delta], flush=True)
        assert mp.mpf(S7_BUDGET["-.01"][0]) > 0 > mp.mpf(S7_BUDGET[".01"][1]), "opposite signs"
    print("the budget keeps opposite signs at the two ends of the window", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--recompute", action="store_true", help="recompute all stages and rewrite the data files")
    parser.add_argument("--workers", type=int, default=6)
    options = parser.parse_args()
    if options.recompute:
        with ProcessPoolExecutor(options.workers) as pool:
            data = list(pool.map(one_config, range(len(ALL_CONFIGS))))
        json.dump(data, open(ONE_LOOP_FILE, "w"))
    else:
        data = json.load(open(ONE_LOOP_FILE))
    one_loop = one_loop_stage(data)
    selection = selection_stage(data)
    if options.recompute:
        json.dump(selection, open(SELECTION_FILE, "w"), indent=1)
        results = fixture_stage(selection, options.workers, FIXTURE_FILE)
    else:
        stored = json.load(open(SELECTION_FILE))
        assert stored == selection, "the stored selection differs from the recomputed one"
        results = [json.loads(line) for line in open(FIXTURE_FILE, encoding="utf-8")]
    c7, dressed, _ = assemble(selection, results, one_loop)
    print("C7_1PI", c7, f"{float(c7):.10e}")
    print("C7_dressed", dressed, f"{float(dressed):.10e}")
    print("C7_1PI/C6_1PI", f"{float(c7/C6_1PI):.6f}")
    assert c7 == C7_1PI and dressed == C7_DRESSED, "C7 differs from the pinned value"
    assert PREDICTED_RATIO[0] < c7/C6_1PI < PREDICTED_RATIO[1], "outside the registered prediction"
    print("matches the pinned C7 and the registered prediction 0.20 < C7/C6 < 0.45")
    budget_stage(c7)


if __name__ == "__main__":
    main()
