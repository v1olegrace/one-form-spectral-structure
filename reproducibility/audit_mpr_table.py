"""The one-loop three-photon series against Table I of McDermott, Patel and Ramani.

Their Eq. (9), Gamma/Gamma_EH = 1 + sum_k c_k (m'^2/m_e^2)^k (arXiv:1705.00619), has
c_k = c_(4+k)/c_4 in our rho/(alpha/pi)^4 = sum_p c_p s^p with s = q^2/m^2. The series
here is the anti-diagonal sum of PRODUCTS_K22. Through k = 5 the two agree (exactly for
k <= 3 with the fractions derived in audit_exact_virtual_projection.py and
audit_s7_coefficient.py); at k = 6 our ratio is 37% larger. The unexpanded one-loop
density (density_full, same box integrand without the expansion) decides between them,
with a criterion written before the values at s = 1.5 and 2.0 were read; the job was
already running, and the comparison at s = 2.5 and 3.0 from the T5 data had been seen
(RESEARCH_LOG, 9 December 2026):

    gap(s) = (F(s) - sum_{p <= 13} c_p s^p)/F(s), F from the (11, 8) rule;
    s = 1.5: our c_6 predicts the tail beyond s^13, +0.0098%; theirs +0.1075%; line 0.06%.
    s = 2.0: ours +0.149%, theirs +0.533%; line 0.34%.

It also bounds what the choice of c_6 changes in the budget: one-loop terms beyond s^9
enter only the subthreshold box interval of e4_budget_window.py.

The independent control is their own exact width (Package-X), published as the arXiv
ancillary file enhancement.txt (m' in MeV with m_e = 0.511 MeV, Gamma/Gamma_EH). It is
not redistributed: put it in data/external/mpr_2017/; the script checks its SHA-256. The
file tends to a constant 0.9941 instead of 1 as s -> 0; after that one constant it is
compared with our series (s <= 2) and with the unexpanded densities.

Run: python audit_mpr_table.py [--recompute]   (--recompute: about 16 min, four processes)
"""
import argparse
import hashlib
import json
from fractions import Fraction as Q
from multiprocessing import Pool
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.interpolate import CubicSpline

import t5_cauchy_scan as t5
import three_photon_amplitude as tpa
from audit_dalitz_and_charge import ALPHA_DENOMINATOR

ROOT = Path(__file__).resolve().parents[1]
DENSITY = ROOT/"output"/"data"/"mpr_c6_density.json"
WINDOW = ROOT/"output"/"data"/"e4_budget_window.json"
MPR_FILE = ROOT/"data"/"external"/"mpr_2017"/"enhancement.txt"
MPR_URL = "https://arxiv.org/src/1705.00619v1/anc/enhancement.txt"
MPR_SHA256 = "883a02811f5b436d6bfb3ebcc2da1ad5344f4b1842806ff5559beb9875f4557c"
MPR_ME = 0.511
POINTS, RULES = (1.5, 2.0), ((8, 6), (11, 8))
LINES = {1.5: 6e-4, 2.0: 3.4e-3}
C0 = Q(17, 11664000)
# Table I, as printed (their column c_k 4^k prints 5.92 at k = 4, where the fraction gives 2.96).
TABLE_I = (Q(335, 714), Q(128941, 839664), Q(44787, 1026256), Q(1249649333, 108064756800),
           Q(36494147, 12382420050), Q(867635449, 1614300688000))


def series():
    """c_p for p = 4 ... 13 from the anti-diagonals of PRODUCTS_K22."""
    exact, _, _ = t5.one_loop_exact()
    return {p: v for p, v in exact.items() if p <= 13}


def compare_table(c):
    rows = []
    for k, theirs in enumerate(TABLE_I, start=1):
        ours = c[4 + k]/c[4]
        rows.append(dict(k=k, ours=ours, theirs=float(theirs), relative=ours/float(theirs) - 1,
                         ours_times_4k=ours*4**k, theirs_times_4k=float(theirs)*4**k))
    return rows


def _job(args):
    s, feyn, dal = args
    return dict(s=s, feyn=feyn, dal=dal, value=tpa.density_full(s, feyn, dal))


def recompute():
    with Pool(4) as pool:
        rows = pool.map(_job, [(s, f, d) for s in POINTS for f, d in RULES])
    DENSITY.write_text(json.dumps(dict(
        note="rho/(alpha/pi)^4 of the unexpanded one-loop amplitude, three_photon_amplitude.density_full",
        rules=RULES, rows=rows), indent=1) + "\n", encoding="utf-8")


def gaps(c):
    """Rule change, our gap, the gap with their c_6, and the tail that our c_6 predicts."""
    rows = json.loads(DENSITY.read_text(encoding="utf-8"))["rows"]
    t5_rows = json.loads(t5.DENSITY.read_text(encoding="utf-8"))["rows"]
    kappa, _ = t5.fit_kappa(c, t5.true_one_loop(t5_rows))
    logc = t5.one_loop_series(c, kappa)
    theirs6 = float(TABLE_I[5]*C0)
    out = {}
    for s in POINTS:
        value = {(r["feyn"], r["dal"]): r["value"] for r in rows if r["s"] == s}
        fine, coarse = value[RULES[-1]], value[RULES[0]]
        partial = sum(v*s**p for p, v in c.items())
        full = t5.series_value(logc, s)
        out[s] = dict(rule_change=(fine - coarse)/fine, gap_ours=(fine - partial)/fine,
                      gap_theirs=(fine - partial + (c[10] - theirs6)*s**10)/fine,
                      predicted_tail=(full - partial)/full, line=LINES[s])
    return kappa, out


def read_mpr_file(path=MPR_FILE):
    """(s, Gamma/Gamma_EH) from their ancillary file, after checking its SHA-256."""
    raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != MPR_SHA256:
        raise ValueError(f"{path}: SHA-256 differs from the arXiv ancillary file {MPR_URL}")
    rows = [tuple(map(float, line.split(","))) for line in raw.decode("utf-8").splitlines()
            if line.strip() and not line.startswith("#")]
    data = np.array(rows)
    return (data[:, 0]/MPR_ME)**2, data[:, 1]


def file_comparison(c, path=MPR_FILE):
    """Their exact width against our series and densities, after one constant factor."""
    s, ratio = read_mpr_file(path)
    t5_rows = json.loads(t5.DENSITY.read_text(encoding="utf-8"))["rows"]
    kappa, _ = t5.fit_kappa(c, t5.true_one_loop(t5_rows))
    logc = t5.one_loop_series(c, kappa)
    c0, theirs6 = c[4], float(TABLE_I[5]*C0)
    ours = np.array([t5.series_value(logc, x)/(c0*x**4) for x in s])
    swapped = ours - (c[10] - theirs6)*s**6/c0
    low = s < 1
    norm = float(np.mean(ratio[low]/ours[low]))
    upto2 = s <= 2
    drift = lambda model: float(np.max(np.abs(ratio[upto2]/(norm*model[upto2]) - 1)))
    spline = CubicSpline(s, np.log(ratio))
    rows = json.loads(t5.DENSITY.read_text(encoding="utf-8"))["rows"]
    rows += json.loads(DENSITY.read_text(encoding="utf-8"))["rows"]
    density = {}
    for r in rows:
        if (r["feyn"], r["dal"]) == (11, 8):
            mine = r["value"]/(c0*r["s"]**4)
            density[r["s"]] = mine*norm/float(np.exp(spline(r["s"]))) - 1
    return dict(norm=norm, norm_spread=float(np.ptp(ratio[low]/ours[low])),
                drift_ours=drift(ours), drift_theirs=drift(swapped),
                density=dict(sorted(density.items())))


def budget_shift(c):
    """Change of d at the window ends if c_10 took their value: a^4 delta int (x-2) 2x e^(-ux) x^20."""
    ends = json.loads(WINDOW.read_text(encoding="utf-8"))["thesis"]
    with mp.workdps(30):
        a4 = (1/(mp.pi*mp.mpf(ALPHA_DENOMINATOR)))**4
        delta = mp.mpf(c[10]) - mp.mpf(TABLE_I[5].numerator)/TABLE_I[5].denominator*mp.mpf(C0.numerator)/C0.denominator
        shift = {}
        for side in ("u_minus", "u_plus"):
            u = mp.mpf(ends[side])
            shift[side] = float(a4*delta*mp.quad(lambda x: (x - 2)*2*x*mp.e**(-u*x)*x**20, [0, 1, 2]))
    return shift, float(mp.mpf(ends["margin"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--recompute", action="store_true")
    if parser.parse_args().recompute:
        recompute()
    c = series()
    for row in compare_table(c):
        print("k {k}  ours {ours:.15e}  Table I {theirs:.15e}  relative {relative:+.2e}  "
              "4^k: {ours_times_4k:.4f} / {theirs_times_4k:.4f}".format(**row))
    kappa, result = gaps(c)
    print("kappa of the tail beyond s^13:", round(kappa, 4))
    for s, g in result.items():
        verdict = "ours" if g["gap_ours"] < g["line"] < g["gap_theirs"] else "undecided"
        print(f"s {s}: rule change {g['rule_change']:+.1e}  gap ours {g['gap_ours']:+.4%}  "
              f"gap theirs {g['gap_theirs']:+.4%}  predicted tail {g['predicted_tail']:+.4%}  -> {verdict}")
    shift, margin = budget_shift(c)
    for side, value in shift.items():
        print(f"{side}: d moves by {value:.2e} if c_6 took their value ({abs(value)/margin:.1e} of the margin)")
    if not MPR_FILE.exists():
        print(f"their exact width: not in {MPR_FILE.parent} (see {MPR_URL}); comparison skipped")
        return
    f = file_comparison(c)
    print(f"their file / our series for s < 1: {f['norm']:.6f} (spread {f['norm_spread']:.1e})")
    print(f"after that factor, largest deviation for s <= 2: our series {f['drift_ours']:.1e}, "
          f"with their c_6 {f['drift_theirs']:.1e}")
    for s, dev in f["density"].items():
        print(f"s {s}: our unexpanded density / their file, normalized: {dev:+.1e}")


if __name__ == "__main__":
    main()
